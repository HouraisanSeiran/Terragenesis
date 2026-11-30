"""Saved-liquid finite year: TG CSR reservoirs, not instant single-pool settling."""
from __future__ import annotations

from types import SimpleNamespace
import time
import numpy as np

from .world_lake_year import SCHEMA, MESH_SEED, MONTH_DAYS, PARAMETERS, land_bucket_step
from .world_csr_reservoir_adapter import build_csr_reservoirs

VERSION = 'dream-csr-finite-conductance-1'
BACKEND = 'tg-csr-reservoir-finite-conductance'


def build_network(bed, mesh, ocean, *, lagoon=None, finite_boundary=True, area_m2=1.,
                  max_owners=10000, face_width_m=1., face_conductance_m_s=.6, closed_sinks_only=False):
    """All native nonterminal land supplies full owner hypsometry, not clipped banks.

    Hillslopes remain true-bed routed; grouping their supply into sink owners is
    the lumped-catchment forcing of TG's reservoir backend, not channel travel.
    """
    from .world_lake_basin_geometry import _bed_routes
    z = np.asarray(bed, float).ravel()
    shape = np.asarray(bed).shape
    terminal = np.asarray(ocean, bool).reshape(shape).copy()
    if lagoon is not None:
        terminal |= np.asarray(lagoon, bool).reshape(shape)
    if finite_boundary:
        if len(shape) != 2:
            raise ValueError('finite rim requires a 2D native grid')
        terminal[[0, -1], :] = True
        if not getattr(mesh, 'period_x_m', None):   # an east-west wrapped mesh has no east/west rim
            terminal[:, [0, -1]] = True
    receiver, order, sink = _bed_routes(z, mesh.indptr, mesh.indices, terminal.ravel())
    active = ~terminal.ravel()
    if closed_sinks_only:
        active &= ~terminal.ravel()[sink]
    faces = []
    for c in np.flatnonzero(active):
        for j in mesh.indices[mesh.indptr[c]:mesh.indptr[c + 1]]:
            if not active[j]:
                faces.append(dict(cell_id=int(c), receiver_cell_id=int(j), sill_m=float(max(z[c], z[j])),
                                  width_m=float(face_width_m), kind='ocean'))
    # Boundary metadata below distinguishes native ocean, lagoon and finite rim.
    g = None if not active.any() else build_csr_reservoirs(z, mesh, area_m2,
        cell_mask=active, boundary_faces=faces, face_width_m=face_width_m,
        face_conductance_m_s=face_conductance_m_s, boundary_conductance_m_s=face_conductance_m_s)
    if g is not None and g.owner_count > max_owners:
        raise ValueError('CSR owner budget exceeded')
    if g is not None:
        from .world_csr_reservoir_adapter import _tg
        for face in g.topology['engineering_boundaries']:
            j = face['receiver_cell_id']
            face['terminal_kind'] = ('ocean' if np.asarray(ocean).ravel()[j] else
                                     'lagoon' if lagoon is not None and np.asarray(lagoon).ravel()[j] else 'finite-rim')
        g.topology['identity_sha256'] = _tg()._topology_identity(g.topology)
    return SimpleNamespace(reservoirs=g, bed_m=z, area_m2=np.broadcast_to(area_m2, shape).ravel().copy(),
                           receiver=receiver, order=order, sink=sink, terminal=terminal.ravel(),
                           shape=shape, mesh=mesh, ocean=np.asarray(ocean, bool).ravel())


def compute_year(network, liquid_mm, pet_mm, parameters, land, *, month_days=MONTH_DAYS,
                 max_cells=1024, max_steps=4096, max_wet_iterations=32, wall_seconds=1200.,
                 output_sink=None, cell_coords_xz_m=None, progress=None):
    from .world_graph_hydrology import load_terragenesis
    drainage, _ = load_terragenesis()
    started = time.monotonic()
    n, shape, g = network.bed_m.size, network.shape, network.reservoirs
    land = np.asarray(land, bool).reshape(shape)
    liquid, pet = np.asarray(liquid_mm), np.asarray(pet_mm)
    days = np.asarray(month_days, float)
    if n > max_cells or liquid.shape != (12,) + shape or pet.shape != liquid.shape:
        raise ValueError('cell/month input budget or shape differs')
    if days.shape != (12,) or not np.isfinite(days).all() or (days <= 0).any():
        raise ValueError('positive finite month calendar required')
    if max_steps < 1 or max_wet_iterations < 1 or not np.isfinite(wall_seconds) or wall_seconds <= 0:
        raise ValueError('positive integration/wet/wall budgets required')
    area = network.area_m2.reshape(shape)
    soil = np.zeros(shape)
    stocks = np.zeros(0 if g is None else g.owner_count)
    def geometry():
        if g is not None:
            return g.geometry_at_volumes(stocks)
        return dict(wet_mask=np.zeros(n, bool), stage_by_cell_m=network.bed_m.copy(),
                    depth_by_cell_m=np.zeros(n), volume_by_cell_m3=np.zeros(n))
    state, histories, accounts, routes, work, ledgers = geometry(), {}, [], [], [], []
    coords = None if cell_coords_xz_m is None else np.asarray(cell_coords_xz_m)
    for month in range(12):
        if time.monotonic() - started > wall_seconds:
            raise ValueError('CSR year wall budget exceeded')
        rain, demand_depth = np.asarray(liquid[month], float), np.asarray(pet[month], float)
        if any(not np.isfinite(v).all() or (v < 0).any() for v in (rain, demand_depth)):
            raise ValueError('finite nonnegative saved liquid/PET required')
        month_started = time.monotonic()
        old_soil, old_lake = float((soil * area / 1000.).sum()), float(stocks.sum())
        oldwet = state['wet_mask'].reshape(shape) & land
        transfers = np.where(oldwet, soil * area / 1000., 0.)
        start_transfers = transfers.copy()
        end_transfers = np.zeros(shape)
        soil = np.where(oldwet, 0., soil)
        bucket = land_bucket_step(rain, demand_depth, parameters, land & ~oldwet, soil)
        soil = bucket['soil_mm']
        direct = np.where(oldwet, rain * area / 1000., 0.)
        source = bucket['runoff_mm'] * area / 1000. + direct + transfers
        demand = np.where(oldwet, demand_depth * area / 1000., 0.)
        terminal = np.where(network.terminal.reshape(shape), source, 0.).copy()
        actual = np.zeros(shape)
        forward = reverse = np.zeros(0)
        if g is not None:
            owner_demand = g.aggregate_cells(demand.ravel())
            # Explicit engineering split: monthly source impulse, old-wet ET,
            # then exactly ONE month of finite-conductance TG exchange.
            available = stocks + g.aggregate_cells(source.ravel())
            result = g.advance(available, np.zeros(g.owner_count), days[month] * 86400.,
                               withdrawal_m3=owner_demand, max_steps=max_steps)
            stocks = result['owner_stocks_m3']
            ratio = np.divide(result['withdrawn_m3'], owner_demand, out=np.zeros_like(owner_demand), where=owner_demand > 0)
            selected = g.cell_owner >= 0
            actual.ravel()[selected] = demand.ravel()[selected] * ratio[g.cell_owner[selected]]
            for face, amount in zip(g.topology['engineering_boundaries'], result['boundary_exports_m3']):
                terminal.ravel()[face['receiver_cell_id']] += amount
            forward, reverse = result['face_forward_m3'], result['face_reverse_m3']
            work.append(result['metadata'])
            ledgers.append(dict(month=month+1, face_forward_m3=forward.tolist(), face_reverse_m3=reverse.tolist(),
                face_net_m3=(forward-reverse).tolist(), boundary_exports_m3=result['boundary_exports_m3'].tolist(),
                owner_initial_m3=available.tolist(), owner_withdrawn_m3=result['withdrawn_m3'].tolist(),
                owner_after_exchange_m3=stocks.tolist(), owner_residual_m3=result['budget']['owner_residual_m3'].tolist(),
                roundoff_correction_by_owner_m3=result['budget']['roundoff_correction_by_owner_m3'].tolist()))
        state = geometry()
        maximum_wet = oldwet.ravel() | state['wet_mask']
        # Soil transfer is internal stock conversion at month end, not another dt.
        for _ in range(max_wet_iterations):
            wet_soil = state['wet_mask'].reshape(shape) & land & (soil > 0.)
            if not wet_soil.any():
                break
            extra = np.where(wet_soil, soil * area / 1000., 0.)
            transfers += extra; end_transfers += extra; soil = np.where(wet_soil, 0., soil)
            stocks += g.aggregate_cells(extra.ravel())
            state = geometry(); maximum_wet |= state['wet_mask']
        else:
            if (state['wet_mask'].reshape(shape) & (soil > 0)).any():
                raise ValueError('CSR month-end soil support budget exceeded')
        cut = np.where(maximum_wet, -1, network.receiver)
        hillslope = drainage.accumulate_graph(cut, network.order, (bucket['runoff_mm'] * area / 1000.).ravel())
        support = land.ravel() & ~maximum_wet & (network.receiver >= 0)
        hillslope[~support] = np.nan
        current_routes = []
        if g is not None and coords is not None:
            for index, (face, volume) in enumerate(zip(g.topology['faces'], forward - reverse)):
                a, b = face['cell_ids']
                if abs(volume) <= 1e-12 or (maximum_wet[a] and maximum_wet[b]):
                    continue
                if volume < 0:
                    a, b = b, a
                current_routes.append(dict(id=f'csr-m{month+1:02d}-{index}', month=month+1, nodes=[a,b],
                    points_xz_m=coords[[a,b]].tolist(), net_transferred_volume_m3=abs(float(volume)),
                    symbol_mean_m3_s=abs(float(volume))/(days[month]*86400.), blue=True, symbol_width=1.,
                    path_semantics='actual TG owner-face net quadrature on one true CSR edge; not lake-interior channel Q'))
        routes.append(current_routes)
        values = dict(soil_mm=soil, runoff_mm=bucket['runoff_mm'], land_actual_et_mm=bucket['actual_et_mm'],
            lake_volume_m3=state['volume_by_cell_m3'].reshape(shape), lake_stage_m=state['stage_by_cell_m'].reshape(shape),
            lake_depth_m=state['depth_by_cell_m'].reshape(shape), wet_mask=state['wet_mask'].reshape(shape),
            lake_et_demand_m3=demand, soil_to_lake_m3=transfers, direct_lake_liquid_m3=direct,
            terminal_overflow_m3=terminal, hillslope_routed_volume_m3=hillslope.reshape(shape),
            hillslope_discharge_m3_s=hillslope.reshape(shape)/(days[month]*86400.),
            hillslope_q_support=support.reshape(shape), lake_actual_et_m3=actual, flow_wet_support=maximum_wet.reshape(shape))
        if output_sink is None:
            for name, value in values.items():
                histories.setdefault(name, []).append(value.copy())
        else:
            output_sink(month, values)
        input_m3, land_et = float((np.where(land, rain, 0.) * area / 1000.).sum()), float((bucket['actual_et_mm'] * area / 1000.).sum())
        final_soil, final_lake = float((soil * area / 1000.).sum()), float(stocks.sum())
        correction_m3 = 0. if g is None else result['budget']['roundoff_correction_m3']
        residual = old_soil + old_lake + input_m3 + correction_m3 - final_soil - final_lake - land_et - actual.sum() - terminal.sum()
        if not np.isfinite(residual) or abs(residual) > 1e-9 * max(1., old_soil + old_lake + input_m3):
            raise ValueError('CSR monthly source/soil/lake/ET/export budget failed')
        accounts.append(dict(month=month+1, liquid_input_m3=input_m3, initial_soil_m3=old_soil, initial_lake_m3=old_lake,
            final_soil_m3=final_soil, final_lake_m3=final_lake, land_et_m3=land_et, lake_et_m3=float(actual.sum()),
            lake_et_unmet_m3=float(demand.sum()-actual.sum()), soil_transfer_m3=float(transfers.sum()),
            terminal_overflow_m3=float(terminal.sum()), roundoff_correction_m3=correction_m3, residual_m3=float(residual)))
        if g is not None:
            ledgers[-1].update(owner_final_m3=stocks.tolist(),
                owner_month_start_soil_transfer_m3=g.aggregate_cells(start_transfers.ravel()).tolist(),
                owner_postexchange_soil_transfer_m3=g.aggregate_cells(end_transfers.ravel()).tolist())
        if progress is not None:
            progress(dict(month=month+1, owner_count=0 if g is None else g.owner_count,
                accepted_steps=0 if g is None else work[-1]['accepted_steps'], nfev=0 if g is None else work[-1]['nfev'],
                elapsed_s=time.monotonic()-started, month_elapsed_s=time.monotonic()-month_started))
    identity = 'no-reservoirs' if g is None else g.topology['identity_sha256']
    return dict(schema=SCHEMA, backend=BACKEND, geometry_version=VERSION, status='finite-year-surface-water', publishable=True,
        arrays={k:np.stack(v) for k,v in histories.items()}, accounts=accounts, spill_routes=routes,
        integration_work=work, face_ledgers=ledgers, hydraulic_ready=False, natural_outlet_verified=False,
        geometry_numerics='cell depth from TG relative owner head minus bed relative to owner bottom; absolute stage for display',
        geometry_identity=identity, geometry_certification=dict(status='engineering-csr-adapter', original_source_certified=False,
            natural_outlet_verified=False, hydraulic_ready=False), geometry_node_semantics='independent downhill owners coupled by real CSR saddle faces; no merge tree',
        month_days=days.tolist(), initial_stocks='soil=0, lake=0; saved liquid/SWE/ice immutable', seepage_m3=0.,
        splitting='month-start input impulse; month-start-wet owner-local ET availability; one month TG finite exchange; month-end soil-to-lake geometry-only transfer (may drain next month)',
        lake_evaporation='PET coefficient 1; old wet only; owner-local, not whole-connected-pool withdrawal',
        flow_scope='true-bed hillslope runoff to first monthly wet support; wet-interior Q unknown; lumped owner supplies have no channel travel time',
        lake_actual_et_map_semantics='owner-local demand attribution, not column extraction', channel_q_available=False,
        scope='one finite empty-stock year; engineering conductance, no steady/perennial/hydraulic certification')


