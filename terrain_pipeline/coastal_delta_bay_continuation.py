"""Marine-only continuation of finite in-place retained sediment stocks.

The explicit selected domain advances under prescribed background forcing;
river/floodplain state is held. This is not fully coupled river continuation.
"""
from dataclasses import asdict, replace

import numpy as np

from .coastal_marine_longterm import LongtermConfig, advance
from .coastal_marine_sediment import MarineState


def advance_retained_marine_stock(state, duration_s, *, flow_mask, config):
    """Return a new full MarineState and a finite, difference-based report.

    flow_mask is a matching boolean subset of valid cells. The caller excludes
    saved river owners and nonmarine cells. Only existing selected mobile and
    stranded stock can move; no source, mouth forcing or wet-mask override is
    supplied. The reused solver reclassifies seed-connected D4 ocean after bed
    changes. Selected bed stock receives deposition but is never entrained.
    Outside cells and all water, provenance and packet fields remain exact.
    """
    if not isinstance(state, MarineState):
        raise ValueError('state must be a MarineState')
    if (isinstance(duration_s, (bool, np.bool_))
            or not isinstance(duration_s, (int, float, np.integer, np.floating))
            or not np.isfinite(duration_s) or duration_s <= 0):
        raise ValueError('duration_s must be finite and positive')
    if not isinstance(config, LongtermConfig):
        raise ValueError('config must be a LongtermConfig')
    selected = np.asarray(flow_mask)
    if (selected.shape != state.base_bed_m.shape or selected.dtype.kind != 'b'
            or np.any(selected & ~state.valid_mask)):
        raise ValueError('flow_mask must be a matching boolean subset of valid cells')
    stranded = (np.zeros_like(state.mobile_solid_m3) if state.stranded_solid_m3 is None
                else state.stranded_solid_m3)
    isolated = replace(state, valid_mask=selected.copy(),
        ocean_seed_mask=state.ocean_seed_mask & selected,
        bed_solid_m3=np.where(selected, state.bed_solid_m3, 0.),
        mobile_solid_m3=np.where(selected, state.mobile_solid_m3, 0.),
        stranded_solid_m3=np.where(selected, stranded, 0.),
        exported_solid_m3=0.)
    continued, solver_report = advance(isolated, float(duration_s), config,
        source_rate_m3_s=None, allowed_mask=selected, bed_ceiling_m=config.sea_level_m)
    bed = state.bed_solid_m3.copy()
    mobile = state.mobile_solid_m3.copy()
    parked = stranded.copy()
    bed[selected] = continued.bed_solid_m3[selected]
    mobile[selected] = continued.mobile_solid_m3[selected]
    parked[selected] = continued.stranded_solid_m3[selected]
    exported_increment = float(continued.exported_solid_m3)
    result = replace(state, bed_solid_m3=bed, mobile_solid_m3=mobile,
        stranded_solid_m3=parked, exported_solid_m3=state.exported_solid_m3 + exported_increment,
        time_s=continued.time_s)
    deposited = float((bed[selected] - state.bed_solid_m3[selected]).sum())
    mobile_delta = float((mobile[selected] - state.mobile_solid_m3[selected]).sum())
    stranded_delta = float((parked[selected] - stranded[selected]).sum())
    held = ~selected
    exact_holds = {
        'bed_solid': bed[held].tobytes() == state.bed_solid_m3[held].tobytes(),
        'mobile_solid': mobile[held].tobytes() == state.mobile_solid_m3[held].tobytes(),
        'stranded_solid': parked[held].tobytes() == stranded[held].tobytes(),
        'base_bed': result.base_bed_m is state.base_bed_m,
        'porosity': result.porosity is state.porosity,
        'valid_mask': result.valid_mask is state.valid_mask,
        'ocean_seed_mask': result.ocean_seed_mask is state.ocean_seed_mask,
        'floodplain_water': result.floodplain_water_m3 is state.floodplain_water_m3,
        'source_identity': result.source_identity == state.source_identity,
        'origin_spacing': (result.origin_xz_m == state.origin_xz_m and result.spacing_m == state.spacing_m),
        'consumed_packets': result.consumed_packets == state.consumed_packets,
        'water_input': result.water_input_m3 == state.water_input_m3,
        'unresolved_solid': result.unresolved_solid_m3 == state.unresolved_solid_m3,
    }
    report = dict(selected_cell_count=int(selected.sum()),
        initial_mobile_solid_m3=float(state.mobile_solid_m3[selected].sum()),
        final_mobile_solid_m3=float(mobile[selected].sum()),
        initial_stranded_solid_m3=float(stranded[selected].sum()),
        final_stranded_solid_m3=float(parked[selected].sum()),
        deposited_solid_m3=deposited, exported_solid_m3=exported_increment,
        held_bed_solid_m3=float(state.bed_solid_m3[held].sum()),
        held_mobile_solid_m3=float(state.mobile_solid_m3[held].sum()),
        held_stranded_solid_m3=float(stranded[held].sum()),
        external_solid_m3=0., external_water_m3=0.,
        solid_residual_m3=deposited + mobile_delta + stranded_delta + exported_increment,
        exact_hold_checks=exact_holds, physical_start_s=float(state.time_s),
        physical_end_s=float(result.time_s), physical_duration_s=float(duration_s),
        reused_solver_report=solver_report,
        identity=dict(algorithm='marine-only-retained-stock-continuation-v1',
            reused_algorithm='terrain_pipeline.coastal_marine_longterm.advance', forcing=asdict(config),
            semantics='bounded marine-only physical continuation; river and floodplain held, not fully coupled river cadence',
            stock='existing selected in-place mobile/stranded only; no entrainment, river reinjection, external supply or mouth forcing',
            connectivity='dynamic classify_ocean: selected valid cells and original selected seeds, D4 bed below sea level; no fixed wet mask',
            export='isolated export starts at zero; increment added to parent cumulative export'))
    return result, report
