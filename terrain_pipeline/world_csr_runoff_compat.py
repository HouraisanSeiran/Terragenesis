"""The established world terrain defaults: monthly finite-conductance CSR runoff."""
import numpy as np

from .world_graph_hydrology import WET_TOL, load_terragenesis, water_forcing


def flow_hydrology(elevation, hyd, mesh, ocean, spacing, threshold, *, world_seed,
                   first_xz_m, params, forcing=None, protected=None, lagoon=None):
    """TG-backed monthly runoff, conserved lake storage and flow-selected rivers.

    All physical depressions participate, including ones below display thresholds.
    No catchment-to-lake area ratio is used to invent stored water.
    """
    drain, _ = load_terragenesis()
    from terrain_pipeline.common_infra import identity
    from terrain_pipeline.world_process_hydrology import route_csr_water_interval
    from terrain_pipeline.world_csr_reservoir_year import build_network
    from terrain_pipeline.world_environment import _constant_month_bucket, diagnostic_snow_ice
    from terrain_pipeline.runoff import RunoffParameters, _close, _first_object
    from terrain_pipeline.soil_water import temperature_index_pet_rate_mm_h
    bed = np.asarray(elevation, np.float64)
    shape = bed.shape
    area = float(spacing)**2
    salt = np.asarray(ocean, bool).copy()
    if lagoon is not None:
        salt |= np.asarray(lagoon, bool)
    original = hyd['original_route']
    receiver = np.asarray(original['receiver'], np.int64).ravel().copy()
    order = np.asarray(original['order'], np.int64)
    filled = np.asarray(original['filled'], np.float64)
    pools = np.asarray(original['lake_id'], np.int32).copy()
    pools[salt] = 0
    # Frozen island support must not acquire new world-water bodies.
    if protected is not None:
        excluded = np.unique(pools[np.asarray(protected, bool)])
        pools[np.isin(pools, excluded[excluded > 0])] = 0
    fields, seconds, source = water_forcing(bed, salt, spacing, first_xz_m, world_seed, forcing)
    spinup = int(params.get('water_spinup_years', 2))
    output = int(params.get('water_output_years', 1))
    if not 0 <= spinup <= 5 or not 1 <= output <= 3:
        raise ValueError('water spinup must be 0..5 years and output 1..3 years')
    network = build_network(bed, mesh, salt, area_m2=area, max_owners=bed.size, closed_sinks_only=True)
    receiver, order = network.receiver, network.order
    stock = None
    wet = np.zeros(shape, bool)
    soil = np.zeros((3, bed.size))
    snow = np.zeros(shape)
    rp = RunoffParameters()
    output_q, output_runoff, ledgers, warmup_ledger, soil_ledgers = [], [], [], [], []
    saddle_transfer_months = []
    for year in range(spinup + output):
        for month in range(12):
            if 'monthly_runoff_m3' in fields:
                local = np.where(salt | wet, 0., fields['monthly_runoff_m3'][month])
            else:
                dry = (~salt & ~wet).ravel()
                before_soil = float(soil.sum()*area/1000.)
                before_snow = float(snow.sum()*area/1000.)
                # Do not run a shadow snow/soil column under an actual lake.
                # Existing submerged stores stay frozen until exposed again.
                snow_result = diagnostic_snow_ice(fields['monthly_temperature_c'][month:month+1],
                    fields['monthly_precipitation_mm'][month:month+1], ocean_mask=salt | wet,
                    initial_snow_swe_mm=np.where(salt | wet, 0., snow), start_month=month+1,
                    parameters={'year_end_snow_to_ice_fraction': 0.})
                liquid = snow_result['arrays']['monthly_liquid_water_input_to_bucket_mm'][0]
                snow.ravel()[dry] = snow_result['state']['snow_swe_mm'].ravel()[dry]
                state = soil[:, dry].copy()
                pet = temperature_index_pet_rate_mm_h(fields['monthly_temperature_c'][month].ravel()[dry])
                runoff_mm, et = _constant_month_bucket(liquid.ravel()[dry], state, pet,
                    int(round(seconds[month]/3600.)), rp.infiltration_capacity_mm_h, rp.soil_capacity_mm,
                    rp.percolation_mm_h, rp.fast_tau_s, rp.slow_tau_s)
                soil[:, dry] = state
                local = np.zeros(bed.size)
                local[dry] = runoff_mm * area/1000.
                local = local.reshape(shape)
                soil_ledgers.append(dict(year=year, month=month+1,
                    input_liquid_m3=float(liquid.ravel()[dry].sum()*area/1000.),
                    initial_storage_m3=before_soil, final_storage_m3=float(soil.sum()*area/1000.),
                    initial_snow_m3=before_snow, final_snow_m3=float(snow.sum()*area/1000.),
                    actual_et_m3=float(et.sum()*area/1000.), runoff_m3=float(local.sum())))
            result = route_csr_water_interval(network, local,
                fields['monthly_precipitation_mm'][month],
                fields['monthly_evaporation_mm'][month], seconds[month], initial_storage_m3=stock)
            stock = result['arrays']['lake_storage_m3']
            wet = result['arrays']['wet_mask']
            row = dict(result['metadata']['monthly_ledger'][0], year=year, month=month+1)
            if 'monthly_runoff_m3' not in fields:
                s = soil_ledgers[-1]
                row['precipitation_m3'] = float(fields['monthly_precipitation_mm'][month][~salt].sum()*area/1000.)
                row['soil_et_m3'] = s['actual_et_m3']
                row['whole_water_residual_m3'] = (row['precipitation_m3'] + row['storage_before_m3']
                    + s['initial_storage_m3'] + s['initial_snow_m3'] - row['storage_after_m3']
                    - s['final_storage_m3'] - s['final_snow_m3'] - row['evaporation_m3']
                    - s['actual_et_m3'] - row['export_m3'])
            (warmup_ledger if year < spinup else ledgers).append(row)
            if year >= spinup:
                output_q.append(result['arrays']['monthly_discharge_m3_s'][0])
                output_runoff.append(local)
                saddle_transfer_months.append(dict(year=year, month=month+1, transfers=result['metadata']['transfers']))
    arrays = result['arrays']
    surface = arrays['water_surface_m']
    labels = np.where(wet, arrays['owner_id'], 0).astype(np.int32)
    anchors = arrays['lake_anchor_cell_id']
    channel_receiver = arrays['channel_receiver']
    channel_order = arrays['channel_order']
    channel_q = arrays['monthly_discharge_m3_s'][0].ravel()
    channel_area = np.asarray(drain.accumulate_graph(channel_receiver, channel_order, np.full(bed.size, area))).ravel()
    mean_q = np.sum(np.asarray(output_q)*np.tile(seconds, output)[:, None, None], axis=0)/(seconds.sum()*output)
    wet_count = np.count_nonzero(np.asarray(output_q) >= float(params.get('river_active_q_m3_s', .001)), axis=0)
    seeds = (channel_area >= np.asarray(threshold).ravel()) & (channel_q >= float(params.get('river_min_mean_q_m3_s', 2.)))
    seeds &= ~salt.ravel() & (channel_q > 0)
    # Display persistence is evaluated on land after full water accounting.
    # Lowland suppression cannot delete local rainfall or stop inherited trunks.
    seeds &= wet_count.ravel() >= int(params.get('river_seasonal_months', 2))*output
    active = _close(seeds, channel_receiver, channel_order[::-1]) & ~salt.ravel() & (channel_q > 0)
    owner, _ = _first_object(active.astype(np.uint8), channel_receiver, channel_order[::-1])
    channel_nodes = np.flatnonzero(active & (channel_receiver >= 0))
    channel_head = np.where(wet, surface, bed).ravel()
    channel_rise = channel_head[channel_receiver[channel_nodes]] - channel_head[channel_nodes]
    uphill = channel_rise > WET_TOL
    physical_area = np.asarray(drain.accumulate_graph(receiver, order, np.full(bed.size, area))).ravel()
    hydro = dict(hyd, bed=bed.copy(), filled=np.where(wet, surface, bed), receiver=receiver, order=order,
        area_m2=physical_area, lake_id=labels, channel_receiver=channel_receiver,
        channel_order=channel_order, channel_area_m2=channel_area,
        candidate_lake_id=pools, candidate_water_surface_m=np.where(pools > 0, filled, np.nan))
    water_arrays = dict(discharge_m3_s=mean_q, monthly_discharge_m3_s=np.asarray(output_q),
        monthly_runoff_m3=np.asarray(output_runoff), monthly_precipitation_mm=np.tile(fields['monthly_precipitation_mm'], (output, 1, 1)),
        monthly_temperature_c=np.tile(fields['monthly_temperature_c'], (output, 1, 1)),
        monthly_evaporation_mm=np.tile(fields['monthly_evaporation_mm'], (output, 1, 1)),
        lake_storage_m3=np.where(wet, np.nan_to_num(surface-bed)*area, 0.),
        channel_discharge_m3_s=channel_q.reshape(shape), channel_mask=active.reshape(shape),
        channel_receiver=channel_receiver.reshape(shape).astype(np.int32),
        first_receiving_channel_node_id=owner.reshape(shape), wet_month_count=wet_count.astype(np.uint8))
    metadata = dict(algorithm='terragenesis-csr-runoff-lakes-2', forcing=source, forcing_identity=source['identity'],
        spinup_years=spinup, output_years=output, month_seconds=np.tile(seconds, output).tolist(),
        water_ledger=ledgers, spinup_ledger=warmup_ledger, soil_ledger=soil_ledgers,
        pool_ids=arrays['lake_pool_ids'].tolist(), pool_storage_m3=stock.tolist(),
        lake_anchor_cell_id=anchors.tolist(),
        discharge='time-weighted real-head hillslope discharge; CSR saddle transfers separate',
        channel_discharge='last output month real-head hillslope route; CSR saddle transfers saved separately',
        channel_policy='TG runoff._close/_first_object; terrain thresholds seed channels only, all land runoff remains routed',
        lake_policy=result['metadata'], saddle_transfers=result['metadata']['transfers'],
        monthly_saddle_transfers=saddle_transfer_months, calibrated=False, equilibrium_claim=False,
        limitations=['finite graph with explicit external boundary exports',
            'exclusive real-bed sink reservoirs; engineering face width 1 m and conductance .6 m/s',
            'wet area frozen at month start; potential lake evaporation supplied or temperature-index proxy',
            'submerged soil/snow stocks frozen; no heat or lake ice model',
            'no lake seepage, calibrated outlet rating curve, channel travel time or backwater',
            'last-month river snapshot and end-month lake stage; annual discharge is a separate layer',
            'monthly source impulse then backward Euler saddle exchange; no channel travel time'])
    metadata['identity'] = identity(water_arrays, metadata)
    stats = dict(policy='runoff-lakes-v2', accepted_lakes=int(np.unique(labels[labels > 0]).size),
        candidate_lakes=int(np.unique(pools[pools > 0]).size), changed_cells=0, max_cut_m=0., cut_volume_m3=0.,
        active_receiver_edges=int(channel_nodes.size), residual_uphill_edges=int(uphill.sum()),
        max_residual_rise_m=float(channel_rise[uphill].max(initial=0.)),
        lake_policy='actual TG monthly water stock; no geometric supply assumption',
        scope='finite graph and explicit monthly forcing; no new terrain excavation')
    return hydro, active, stats, dict(arrays=water_arrays, metadata=metadata)
