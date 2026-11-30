"""Opt-in physical event for multi-cell deltas with hydraulic transport capacity (issue 24).

Mirrors ``coastal_delta_multicell.advance_event`` (which stays unchanged and
remains the default) but the channel exchange uses
``coastal_delta_hydraulic_capacity``: capacity from actual Q, depth, width and
Manning friction slope, erosion only for under-loaded nodes, finite settling
for over-loaded nodes, and transport substeps dt <= L/v inside every marine step.
"""
from dataclasses import replace
import copy
import math

import numpy as np

from .coastal_delta_routes import node_control_length, route_metrics
from .coastal_marine_sediment import RiverPacket, advance as marine_advance
from . import coastal_delta_hydraulic_capacity as hc

BED = hc.BED
MOBILE = hc.MOBILE


def _require_common_transport_step(rule,pool,outgoing,widths,stages,level,dt,length_of,max_velocity):
    """Reject if the unchanged capacity kernel would need a shorter subcadence.

    This first consumer transfers at one common fixed source clock. It does not
    accumulate several upstream substeps into a differently timed receiver step.
    """
    for node,edges in outgoing.items():
        depth=stages.get(node,level)-pool.section_bed(node)
        if depth<=0:
            continue
        usable=[edge for edge in edges if tuple(edge['to_zx']) not in widths or
                stages.get(tuple(edge['to_zx']),level)>pool.section_bed(tuple(edge['to_zx']))]
        q=math.fsum(edge['discharge_m3_s'] for edge in usable)
        if q<=0:
            continue
        velocity=min(max_velocity,q/(widths[node]*depth))
        advective=length_of(node)/velocity
        limit=advective
        if rule.settling_velocity_m_s>0:
            limit=min(limit,rule.substep_settling_fraction*max(depth/rule.settling_velocity_m_s,advective))
        if dt>limit+1e-12:
            raise ValueError('signed receiver common cadence exceeds upstream transport substep support')


def _plain_signed(value):
    if isinstance(value,np.ndarray):
        return value.tolist()
    if isinstance(value,np.generic):
        return value.item()
    if isinstance(value,dict):
        return {key:_plain_signed(item) for key,item in value.items()}
    if isinstance(value,(tuple,list)):
        return [_plain_signed(item) for item in value]
    return value


def _prepare_signed_receiver(state, progress, context, duration_s, marine_config):
    from .delta_mouth_receiver import project_receiver,receiver_stages
    if (not isinstance(context,dict) or set(context)!={'prepared','run','terminal_zx','cut_edge_zx'}
            or progress.get('hydraulics_backend')!='physical_edge_graph'):
        raise ValueError('explicit signed receiver context and physical edge graph required')
    # Frozen dataclasses contain mutable State arrays: isolate the entire trial.
    signed = copy.deepcopy(context)
    prepared,run = signed['prepared'],signed['run']
    terminal = tuple(signed.pop('terminal_zx'))
    edge = list(signed['cut_edge_zx'])
    if len(edge)!=4 or tuple(edge[2:])!=terminal or not all(isinstance(v,(int,np.integer)) for v in edge):
        raise ValueError('signed terminal cut account identity invalid')
    cadence = prepared.cadence_s
    steps = duration_s/cadence
    if (prepared.head_boundary_mode!='live-upstream-cut' or cadence!=marine_config.step_s
            or not math.isclose(steps,round(steps),rel_tol=0,abs_tol=1e-10)
            or round(steps)<1 or run.state.time_s!=state.time_s):
        raise ValueError('signed receiver requires synchronous whole fixed common steps and live head mode')
    force = prepared.forcing
    if (force.mean_stage_m!=marine_config.sea_level_m or force.amplitude_m!=marine_config.tide_amplitude_m
            or force.period_s!=marine_config.tide_period_s or force.phase_rad!=0.):
        raise ValueError('signed and marine sea forcing differs')
    if (prepared.receiver_owner_mask.shape!=state.base_bed_m.shape or
            prepared.terminal_owner_mask.shape!=state.base_bed_m.shape):
        raise ValueError('signed ownership shape differs from current river')
    signed['terminal'] = terminal
    signed['cut_edge_zx'] = edge
    signed['excluded'] = prepared.receiver_owner_mask | prepared.terminal_owner_mask
    signed['baseline_run'] = run
    mirror = project_receiver(prepared,run,baseline_run=run)
    rows = [row for row in progress['node_footprints'] if tuple(row[:2])==terminal]
    if len(rows)!=1 or not np.array_equal(np.asarray(rows[0][2]),np.asarray(mirror['terminal_parts'])):
        raise ValueError('terminal grid mirror differs from signed current authority')
    for row in progress['node_footprints']:
        if any(prepared.receiver_owner_mask[r,c] for r,c,*_ in row[2]):
            raise ValueError('receiver overlaps current channel owner')
    rr,cc = prepared.receiver_rc.T
    if (not np.allclose(state.bed_m[rr,cc],prepared.held_receiver_bed_m+
            run.state.bed_solid_m3[1:]/((1-prepared.geometry.porosity)*prepared.geometry.area_m2[1:]),rtol=0,atol=1e-8)
            or not np.array_equal(state.mobile_solid_m3[rr,cc],run.state.mobile_solid_m3[1:])
            or not np.array_equal(state.stranded_solid_m3[rr,cc],run.stranded_solid_m3[1:])):
        raise ValueError('receiver grid mirror differs from signed current authority')
    previous = progress.get('signed_receiver')
    if previous is not None and (previous['identity_sha256']!=prepared.identity_sha256
            or previous['completed_steps']!=run.completed_steps or previous['time_s']!=state.time_s):
        raise ValueError('saved signed receiver identity or joint commit differs')
    receiver_stages(prepared,run)
    return signed


def _solve_signed_boundary(state,progress,signed,level,config,*,commit=True):
    from .delta_mouth_receiver import receiver_stages
    from .coastal_delta_hydraulics import solve
    from .coastal_delta_branching import segment_fluxes
    head = float(receiver_stages(signed['prepared'],signed['run'])[0][0])
    result = solve(state,progress,level,config,terminal_cut={
        'schema':'single-terminal-tailwater-v1','edge_zx':signed['cut_edge_zx'],'tailwater_stage_m':head})
    if commit:
        progress['river_hydraulics'] = result
        progress['active'] = result['active']
        progress['actual_shares'] = result['actual_shares']
        progress['segments'] = segment_fluxes(progress)
    return result


def _canonical_receiver_stocks(changes,state,signed):
    """Canonicalize exclusive R mirror only; reject anything beyond roundoff.

    The baseline must still be exact authority before its one-step delta. This
    is a representation projection, never a physical source or clipping rule.
    """
    rr,cc=signed['prepared'].receiver_rc.T
    corrections={}
    for name in (MOBILE,'stranded_solid_m3'):
        old=(signed['baseline_run'].state.mobile_solid_m3[1:] if name==MOBILE
             else signed['baseline_run'].stranded_solid_m3[1:])
        new=(signed['run'].state.mobile_solid_m3[1:] if name==MOBILE
             else signed['run'].stranded_solid_m3[1:])
        if not np.array_equal(getattr(state,name)[rr,cc],old):
            raise ValueError('receiver canonical projection baseline is not exact authority')
        delta=new-old
        expected=old+delta
        actual=changes[name][rr,cc]
        if not np.array_equal(actual,expected):
            raise ValueError('receiver canonical projection differs from expected one-step delta')
        difference=new-actual
        # Two basic float operations: sum of local ULP scales bounds their
        # representation error without permitting physical inventory drift.
        bound=2.*(np.abs(np.spacing(old))+np.abs(np.spacing(new))+np.abs(np.spacing(delta)))
        if (not np.isfinite(new).all() or np.any(new<0) or np.any(np.abs(difference)>bound)):
            raise ValueError('receiver canonical difference exceeds floating-point roundoff')
        corrections[name]={'changed_cells':int(np.count_nonzero(difference)),
            'signed_difference_m3':math.fsum(difference.tolist()),
            'maximum_absolute_difference_m3':float(np.max(np.abs(difference),initial=0.)),
            'maximum_allowed_roundoff_m3':float(np.max(bound,initial=0.))}
        changes[name][rr,cc]=new
    return {'numerical_identity':'exclusive-receiver-canonical-mobile-stranded-v1',
            'semantics':'authority mirror roundoff only; not source/export/erosion', 'corrections':corrections}


def _project_signed_mirror(state,progress,signed):
    from .delta_mouth_receiver import project_receiver
    projection = project_receiver(signed['prepared'],signed['run'],baseline_run=signed['baseline_run'])
    terminal = signed['terminal']
    p = copy.deepcopy(progress)
    previous = p.get('signed_receiver_mirror')
    baseline_steps = projection['baseline_steps']
    transfer_id = [signed['prepared'].identity_sha256,baseline_steps,projection['target_steps']]
    if previous is None:
        if baseline_steps!=0:
            raise ValueError('signed mirror lacks initial joint commit sequence')
    elif (previous['identity_sha256']!=signed['prepared'].identity_sha256
            or previous['target_steps']!=baseline_steps or previous['mirror_transfer_id']==transfer_id):
        raise ValueError('signed mirror delta duplicate or baseline sequence mismatch')
    p['signed_receiver_mirror'] = {'identity_sha256':signed['prepared'].identity_sha256,
        'baseline_steps':baseline_steps,'target_steps':projection['target_steps'],'mirror_transfer_id':transfer_id,
        'terminal_mobile_role':'well-mixed lumped area redistribution; not additional erosion or source'}
    target = next(row for row in p['node_footprints'] if tuple(row[:2])==terminal)
    old = {tuple(row[:2]):row for row in target[2]}
    owners = {tuple(row[:2]):row for row in p['integrated']['owner_cells']}
    for row in projection['terminal_parts']:
        r,c = map(int,row[:2])
        if (r,c) not in old or old[r,c][2]!=row[2]:
            raise ValueError('signed terminal part ownership changed')
        owner = owners[r,c]
        for i in range(3):
            owner[3+i] += row[3+i]-old[r,c][3+i]
    target[2] = [[int(row[0]),int(row[1]),*row[2:]] for row in projection['terminal_parts']]
    for row in p['hydraulic_sections']['nodes']:
        if tuple(row[:2])==terminal:
            row[2] = projection['terminal_section_bed_m']
    changes = {name:getattr(state,name)+delta for name,delta in projection['grid_delta'].items()}
    canonical=_canonical_receiver_stocks(changes,state,signed)
    p['signed_receiver_mirror']['canonical_projection']=canonical
    if any(not np.isfinite(array).all() or np.any(array<0) for array in changes.values()):
        raise ValueError('signed projection produces invalid mirror inventory')
    return replace(state,**changes),p


def advance_event_hydraulic(state, progress, duration_s, marine_config, *, input_id, hydraulic_config,
                            inlet_solid_rate_m3_s, capacity_rule, active_layer_m=.1, max_velocity_m_s=2.,
                            fixed_topology=False, floodplain_config=None, signed_receiver=None):
    from .coastal_delta_node_inventory import ChannelInventory
    from .coastal_delta_branching import _record, _update_activity, _mouth_forcing, _clean_roundoff
    from .coastal_delta_multicell import _prepare, _budgets, _after_grid, _edges, _width_feedback
    if not isinstance(capacity_rule, hc.HydraulicCapacityRule):
        raise ValueError('capacity_rule must be a HydraulicCapacityRule')
    if (not input_id or input_id in progress['integrated']['consumed_year_inputs']
            or any(r['input_id'] == input_id or r['input_id'].startswith(input_id + ':stage:')
                   for r in state.consumed_packets)
            or hydraulic_config is None or not np.isfinite([duration_s, inlet_solid_rate_m3_s,
                active_layer_m, max_velocity_m_s, marine_config.step_s]).all()
            or duration_s <= 0 or inlet_solid_rate_m3_s < 0
            or active_layer_m < 0 or max_velocity_m_s <= 0 or marine_config.step_s <= 0):
        raise ValueError('invalid or duplicate multi-cell event')
    identity = capacity_rule.identity()
    saved = progress.get('hydraulic_capacity_rule')
    if saved is not None and saved != identity:
        raise ValueError('hydraulic capacity rule differs from the saved case identity')
    if progress.get('floodplain_coupling') and floodplain_config is None:
        raise ValueError('saved floodplain process requires its configuration')
    if floodplain_config is not None and not fixed_topology:
        raise ValueError('floodplain coupling currently requires fixed topology')
    signed = None
    if progress.get('signed_receiver') and signed_receiver is None:
        raise ValueError('saved signed owner requires synchronous receiver continuation')
    if signed_receiver is not None:
        if (not fixed_topology or floodplain_config is not None or progress.get('floodplain_coupling')
                or progress.get('dynamic_plan') or state.floodplain_water_m3 is not None):
            raise ValueError('signed receiver requires fixed topology without floodplain or source branching')
        signed = _prepare_signed_receiver(state, progress, signed_receiver, duration_s, marine_config)
    state, p = _prepare(state, progress)
    flood = None
    layout = None
    if floodplain_config is not None:
        from . import coastal_delta_floodplain_coupling as flood
        state, p = flood.initialize_water(state, p, floodplain_config)
        layout = flood.bank_layout(state, p, marine_config.sea_level_m, floodplain_config)
    from .coastal_delta_multicell_avulsion import initialize_baseline
    initialize_baseline(p)
    p['hydraulic_capacity_rule'] = identity
    inlet = tuple(p['routes'][0][0])
    pool = ChannelInventory(state, p)
    budgets = _budgets(pool)
    caps = {tuple(row[:2]): min(pool.amount(tuple(row[:2]), BED), active_layer_m * state.spacing_m ** 2 *
            sum(part[2] * (1 - state.porosity[part[0], part[1]]) for part in row[2]))
            for row in p['node_footprints']}
    if signed is not None:
        caps.pop(signed['terminal'], None)
    start = state.time_s
    initial_system_solid = None
    if signed is not None:
        initial_system_solid = (math.fsum(float(getattr(state,name).sum()) for name in
            ('bed_solid_m3','mobile_solid_m3','stranded_solid_m3'))+state.exported_solid_m3+state.unresolved_solid_m3
            + signed['run'].state.sea_solid_out_m3)
    signed_transfers = []
    delivered_water = delivered_solid = moved = eroded_total = 0.
    deliveries = {}
    outlet_water = {}
    diag = {}
    flood_totals = dict(bank_out_water_m3=0., bank_return_water_m3=0.,
        bank_out_solid_m3=0., bank_return_solid_m3=0., deposited_solid_m3=0., receiving_water_m3=0.)
    while state.time_s < start + duration_s - 1e-9:
        dt = min(marine_config.step_s, start + duration_s - state.time_s)
        phase = 2 * math.pi * (state.time_s + dt / 2) / marine_config.tide_period_s
        level = marine_config.sea_level_m + marine_config.tide_amplitude_m * math.sin(phase)
        if flood is not None:
            p.pop('river_lateral_exchange', None)
        if signed is None:
            _update_activity(state, p, level, input_id, hydraulic_config)
        else:
            _solve_signed_boundary(state,p,signed,level,hydraulic_config)
        plan = None
        if flood is not None:
            plan = flood.plan_exchange(state, p, layout, dt, floodplain_config)
            p['river_lateral_exchange'] = plan['river']
            _update_activity(state, p, level, input_id + ':lateral', hydraulic_config)
        hydraulic = p['river_hydraulics']
        interval_hydraulic = copy.deepcopy(hydraulic)
        accepted = hydraulic['accepted_q_m3_s']
        for z, x, q in hydraulic.get('mouth_q_m3_s', []):
            mouth = (int(z), int(x))
            outlet_water[mouth] = outlet_water.get(mouth, 0.) + q * dt
        water = accepted * dt
        solid = capacity_rule.inlet_solid(inlet_solid_rate_m3_s * dt * accepted / p['discharge_m3_s'], accepted, dt)
        delivered_water += water
        delivered_solid += solid
        pool = ChannelInventory(state, p)
        returned_solid = 0.
        if flood is not None:
            state, p, returned_solid = flood.apply_returns(state, p, pool, plan)
        outgoing = _edges(state, p, level)
        spill_volumes = {}
        if flood is not None:
            spill_edges, spill_volumes = flood.sink_edges(p, plan, dt)
            for node, edges in spill_edges.items():
                outgoing.setdefault(node, []).extend(edges)
        widths = {tuple(n[:2]): n[3] for n in p['hydraulic_sections']['nodes']}
        roughness = {tuple(n[:2]): (n[5] if len(n) == 6 else hydraulic_config.roughness)
                     for n in p['hydraulic_sections']['nodes']}
        stages = {tuple(n[:2]): n[2] for n in hydraulic['nodes']}
        if signed is not None:
            terminal = signed['terminal']
            outgoing.pop(terminal,None)
            widths.pop(terminal,None)
            roughness.pop(terminal,None)
            stages.pop(terminal,None)
        metrics = route_metrics(p, state.spacing_m)
        if signed is not None:
            _require_common_transport_step(capacity_rule,pool,outgoing,widths,stages,level,dt,
                lambda node:node_control_length(p,node,state.spacing_m,metrics),max_velocity_m_s)
        ocean_delivery, step_moved, step_eroded = hc.river_transport(
            capacity_rule, pool, state, level, dt, outgoing, widths, stages, roughness,
            lambda node: node_control_length(p, node, state.spacing_m, metrics),
            caps, budgets, diag, max_velocity_m_s, inlet=inlet, inlet_solid_m3=solid)
        moved += step_moved
        eroded_total += step_eroded
        state, p = pool.commit(state, p)
        if signed is not None:
            from .delta_mouth_receiver import advance_trial
            cut = tuple(signed['cut_edge_zx'])
            cut_q = hydraulic['cut_q_m3_s'][0][-1]
            selected = [row for row in ocean_delivery if (*row[0],*row[1])==cut]
            ocean_delivery = [row for row in ocean_delivery if (*row[0],*row[1])!=cut]
            if any(signed['excluded'][tuple(row[1])] for row in ocean_delivery):
                raise ValueError('other mouth delivery enters exclusive signed receiver support')
            selected_solid = math.fsum(row[2] for row in selected)
            other_water = math.fsum(row[2] for row in hydraulic['mouth_q_m3_s'])*dt
            if abs(other_water+cut_q*dt-water)>max(1e-5,abs(water)*1e-9):
                raise ValueError('cut and other mouth water do not sum to accepted inlet')
            step_id = f'{input_id}:signed:{signed["run"].completed_steps}'
            trial_run, transfer = advance_trial(signed['prepared'],signed['run'],input_id=step_id,
                start_time_s=state.time_s,water_m3=cut_q*dt,solid_m3=selected_solid,
                upstream_stage_limit_m=hydraulic['cut_boundary']['upstream_stage_m'])
            signed['baseline_run'] = signed['run']
            signed['run'] = trial_run
            _solve_signed_boundary(state,p,signed,level,hydraulic_config,commit=False)
            transfer.update(cut_edge_zx=list(cut),actual_cut_q_m3_s=cut_q,
                other_mouth_water_m3=other_water,selected_marine_water_m3=0.,selected_marine_solid_m3=0.)
            signed_transfers.append(_plain_signed(transfer))
        if flood is not None:
            state, p, ocean_delivery, flood_solid, flood_report, deposition = flood.spread_and_settle(
                state, p, pool, plan, spill_volumes, ocean_delivery, layout, dt, floodplain_config)
            spilled = math.fsum(spill_volumes.values())
            returned = math.fsum(row[2] for row in plan['sources'])
            receiving_water = water - spilled + returned
            if receiving_water < -1e-6:
                raise ValueError('lateral water budget exceeds accepted river input')
            receiving_water = max(0., receiving_water)
            increments = dict(bank_out_water_m3=spilled, bank_return_water_m3=returned,
                bank_out_solid_m3=flood_solid, bank_return_solid_m3=returned_solid,
                deposited_solid_m3=deposition, receiving_water_m3=receiving_water)
            ledger = p['floodplain_coupling']
            ledger['accepted_river_water_m3'] += water
            ledger['completed_steps'] += 1
            ledger['last_spreading_report'] = flood_report
            for name, value in increments.items():
                ledger[name] += value
                flood_totals[name] += value
        else:
            receiving_water = other_water if signed is not None else water
        held = {}
        held_parts = ({node:[(part[4],part[5]) for part in pool._parts[node]] for node in pool.node_keys}
                      if signed is not None else None)
        for node in pool.node_keys:
            held[node] = (pool.take(node, MOBILE, pool.amount(node, MOBILE)),
                          pool.take(node, 'stranded_solid_m3', pool.amount(node, 'stranded_solid_m3')))
        state, p = pool.commit(state, p)
        held_floodplain = None
        if flood is not None:
            mask = layout['allowed']
            held_floodplain = (np.where(mask, state.mobile_solid_m3, 0.),
                               np.where(mask, state.stranded_solid_m3, 0.))
            after = replace(state, mobile_solid_m3=state.mobile_solid_m3 - held_floodplain[0],
                stranded_solid_m3=state.stranded_solid_m3 - held_floodplain[1])
            state, p = _after_grid(pool, state, after, p)
        before = state
        if ocean_delivery:
            mobile = state.mobile_solid_m3.copy()
            for mouth, destination, amount in ocean_delivery:
                mobile[destination] += amount
                key = (mouth, destination)
                deliveries[key] = deliveries.get(key, 0.) + amount
            state = replace(state, mobile_solid_m3=mobile)
        packet = []
        internal_id = f'{input_id}:stage:{state.time_s - start:.9f}'
        if receiving_water > 0:
            direction = np.asarray(p['routes'][0][1][::-1]) - np.asarray(p['routes'][0][0][::-1])
            packet = [RiverPacket(internal_id, 'multi-cell-inlet', state.time_s, state.time_s + dt,
                inlet[0], inlet[1], receiving_water, 0., True, tuple(direction), widths[inlet],
                max(stages[inlet] - pool.section_bed(inlet), .001))]
        if signed is None:
            state = marine_advance(state, packet, dt, marine_config, mouth_forcing=_mouth_forcing(p))
        else:
            excluded = signed['excluded']
            original_valid,original_seeds = state.valid_mask,state.ocean_seed_mask
            held_grid = {name:np.where(excluded,getattr(state,name),0.) for name in (MOBILE,'stranded_solid_m3')}
            temporary = replace(state,valid_mask=original_valid & ~excluded,
                ocean_seed_mask=original_seeds & ~excluded,
                **{name:getattr(state,name)-value for name,value in held_grid.items()})
            temporary = marine_advance(temporary,packet,dt,marine_config,mouth_forcing=_mouth_forcing(p))
            state = replace(temporary,valid_mask=original_valid,ocean_seed_mask=original_seeds,
                **{name:getattr(temporary,name)+value for name,value in held_grid.items()})
        state = _clean_roundoff(state)
        state, p = _after_grid(pool, before, state, p)
        if held_floodplain is not None:
            after = replace(state, mobile_solid_m3=state.mobile_solid_m3 + held_floodplain[0],
                stranded_solid_m3=state.stranded_solid_m3 + held_floodplain[1])
            state, p = _after_grid(pool, state, after, p)
        for node, (mobile, stranded) in held.items():
            if signed is None:
                pool.add(node, MOBILE, mobile)
                pool.add(node, 'stranded_solid_m3', stranded)
            else:
                # Holding a whole native cell must not mix another node's
                # existing fractional parts merely by taking/restoring its sum.
                for part,(old_mobile,old_stranded) in zip(pool._parts[node],held_parts[node]):
                    part[4] += old_mobile
                    part[5] += old_stranded
        state, p = pool.commit(state, p)
        if signed is not None:
            state,p = _project_signed_mirror(state,p,signed)
            signed_transfers[-1]['canonical_projection']=copy.deepcopy(p['signed_receiver_mirror']['canonical_projection'])
            if state.time_s != signed['run'].state.time_s:
                raise ValueError('signed and river clocks differ after common step')
        state = replace(state, consumed_packets=tuple(r for r in state.consumed_packets if r['input_id'] != internal_id))
    if flood is not None:
        p.pop('river_lateral_exchange', None)
    final_level = marine_config.sea_level_m + marine_config.tide_amplitude_m * math.sin(2*math.pi*state.time_s/marine_config.tide_period_s)
    if signed is None:
        _update_activity(state, p, final_level, input_id, hydraulic_config)
    else:
        _solve_signed_boundary(state,p,signed,final_level,hydraulic_config)
    total_water = p['discharge_m3_s'] * duration_s
    total_solid = inlet_solid_rate_m3_s * duration_s
    items = [{'mouth_zx': list(a), 'exterior_face_zx': list(b), 'gross_solid_m3': v}
             for (a, b), v in sorted(deliveries.items())]
    water_items = [{'mouth_zx': list(mouth), 'water_m3': volume}
                   for mouth, volume in sorted(outlet_water.items())]
    record = {'input_id': input_id, 'source_id': 'branch-event-inlet', 'start_s': start, 'end_s': state.time_s,
              'known': True, 'row': inlet[0], 'col': inlet[1], 'direction_xz': [1., 0.],
              'water_m3': total_water, 'solid_m3': total_solid, 'delivered_water_m3': delivered_water,
              'delivered_solid_m3': delivered_solid, 'pending_solid_m3': 0.,
              'undelivered_water_m3': total_water - delivered_water, 'undelivered_solid_m3': total_solid - delivered_solid,
              'record_kind': 'branch_event', 'outlet_delivery': items, 'outlet_water': water_items}
    if flood is not None:
        record['floodplain'] = flood_totals
    if signed is not None:
        final_system_solid = (math.fsum(float(getattr(state,name).sum()) for name in
            ('bed_solid_m3','mobile_solid_m3','stranded_solid_m3'))+state.exported_solid_m3+state.unresolved_solid_m3
            +signed['run'].state.sea_solid_out_m3)
        residual = final_system_solid-initial_system_solid-delivered_solid
        if abs(residual)>max(1e-6,abs(initial_system_solid)*1e-12):
            raise ValueError('signed joint solid ledger failed')
        record['signed_receiver'] = {'algorithm':'live-cut-signed-receiver-event-v1',
            'identity_sha256':signed['prepared'].identity_sha256,'cut_edge_zx':signed['cut_edge_zx'],
            'completed_steps':signed['run'].completed_steps,'time_s':signed['run'].state.time_s,
            'joint_solid_residual_m3':residual,'transfers':signed_transfers,
            'receiver_sea_solid_out_m3':signed['run'].state.sea_solid_out_m3,
            'receiver_sea_water_in_m3':signed['run'].state.sea_water_in_m3,
            'receiver_sea_water_out_m3':signed['run'].state.sea_water_out_m3,
            'receiver_export_role':'independent receiver export, added once to system ledger, not MarineState.exported_solid_m3',
            'inventory_role':'signed sole authority; global grid is mirror, counted once',
            'marine_partition':'receiver and terminal-touch native cells closed to old marine'}
        p['signed_receiver'] = copy.deepcopy(record['signed_receiver'])
    state = replace(state, consumed_packets=state.consumed_packets + (record,))
    state = _record(state, p)
    if fixed_topology:
        mouth_update = {'extended': False, 'trigger': 'explicit_fixed_topology'}
        avulsion = {'activated': False, 'trigger': 'explicit_fixed_topology'}
    else:
        from .coastal_delta_avulsion import extend_mouths, activate_candidate
        state, p, mouth_update = extend_mouths(state, p, hydraulic_config=hydraulic_config,
                                               sea_level_m=marine_config.sea_level_m)
        state, p, avulsion = activate_candidate(_record(state, p), p, hydraulic_config=hydraulic_config,
                                                sea_level_m=marine_config.sea_level_m)
        _update_activity(state, p, marine_config.sea_level_m, input_id + ':shoreline', hydraulic_config)
        state, p = _width_feedback(state, p, budgets, input_id)
    if 'last_feedback' in p['fixed_channel_footprint']:
        p['fixed_channel_footprint']['last_feedback']['interval_used'] = {
            'last_substep_hydraulics': interval_hydraulic,
            'note': 'last physical substep; tide may vary during the interval'}
    if not fixed_topology:
        _update_activity(state, p, marine_config.sea_level_m, input_id + ':next-width', hydraulic_config)
    state = _record(state, p)
    return state, {**{k: record[k] for k in ('input_id', 'water_m3', 'solid_m3', 'delivered_water_m3',
        'delivered_solid_m3', 'undelivered_water_m3', 'undelivered_solid_m3')},
        'internal_transfer_solid_m3': moved, 'entrained_solid_m3': eroded_total,
        'river_deposited_solid_m3': math.fsum(r['deposited_m3'] for r in diag.values()),
        'node_exchange': hc.summarize(diag), 'hydraulic_capacity_rule': identity,
        'outlet_delivery': items, 'outlet_water': water_items, 'mouth_update': mouth_update, 'avulsion': avulsion,
        **({'floodplain': flood_totals} if flood is not None else {}),
        **({'signed_receiver':record['signed_receiver'], 'updated_signed_receiver':{
            'prepared':signed['prepared'],'run':signed['run'],'terminal_zx':list(signed['terminal']),
            'cut_edge_zx':signed['cut_edge_zx']}} if signed is not None else {}), 'updated_progress': p}
