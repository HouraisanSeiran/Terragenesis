"""Immutable annual climate baselines and explicit designer forcing scenarios.

Only saved, converged, independently audited layered products can be frozen.
Scenario recipes alter forcing for consumers; they never inherit the coupled
solver's convergence or water/heat audit. Queries never advance a simulation.
"""
from __future__ import annotations

from copy import deepcopy
import json
import os
from pathlib import Path

import numpy as np

from terrain_pipeline import world_climate as climate
from terrain_pipeline.climate_classification import classify_climate, monsoon_diagnostics

BASELINE_SCHEMA = 'terragenesis-annual-climate-baseline-v1'
SCENARIO_SCHEMA = 'terragenesis-annual-climate-scenario-v1'
MONTHLY_FIELDS = ('monthly_temperature_c', 'monthly_precipitation_mm',
    'monthly_wind_x_m_s', 'monthly_wind_z_m_s', 'monthly_sea_temperature_c',
    'monthly_current_x_m_s', 'monthly_current_z_m_s')
EDITABLE_FIELDS = MONTHLY_FIELDS[:4]
SUPPORT_FIELDS = ('ocean_mask', 'valid_mask', 'latitude_deg')
MONTH_EDGES = np.r_[0., np.cumsum(climate.MONTH_DAYS)]
MONTH_CENTRES = (MONTH_EDGES[:-1]+MONTH_EDGES[1:])/2.


def _save(root, record):
    root = Path(root)
    root.mkdir(parents=True, exist_ok=False)
    record = deepcopy(record)
    record['identity'] = climate._manifest_hash(record)
    climate._write_json(root/'annual.json', record)
    return record


def _read(root):
    record = json.loads((Path(root)/'annual.json').read_text(encoding='utf-8'))
    expected = record.pop('identity')
    if climate._manifest_hash(record) != expected:
        raise ValueError('Annual climate descriptor identity differs')
    record['identity'] = expected
    if record['schema'] not in (BASELINE_SCHEMA, SCENARIO_SCHEMA):
        raise ValueError('Unknown annual climate schema')
    return record


def _validate_product(loaded):
    m, arrays = loaded['metadata'], loaded['arrays']
    if (m['algorithm'] not in ('regional-coupled-layered-climate-1', 'regional-dual-grid-layered-climate-1')
            or m['status'] != 'complete' or not m['convergence']['converged']):
        raise ValueError('Annual baseline requires a complete converged layered product')
    if m['calendar'] != 'noleap365' or m['month_days'] != climate.MONTH_DAYS.tolist():
        raise ValueError('Annual baseline requires the explicit noleap365 calendar')
    shape = tuple(m['shape_zx'])
    wet = arrays['ocean_mask']
    if wet.shape != shape or arrays['valid_mask'].shape != shape or not arrays['valid_mask'].all():
        raise ValueError('Complete annual support required')
    for key in MONTHLY_FIELDS:
        value = arrays[key]
        support = wet if key in MONTHLY_FIELDS[4:] else np.ones(shape, bool)
        if value.shape != (12, *shape) or not np.isfinite(value[:, support]).all():
            raise ValueError('Twelve finite monthly fields on declared support required: '+key)
        if key in MONTHLY_FIELDS[4:] and not np.isnan(value[:, ~wet]).all():
            raise ValueError('Marine forcing must remain masked on land')
    if np.any(arrays['monthly_precipitation_mm'] < 0.):
        raise ValueError('Negative annual baseline precipitation')


def _validate_audit(audit, loaded):
    if (audit.get('status') != 'passed-independent-layered-stocks-and-transfers'
            or audit.get('product_identity') != loaded['metadata']['identity']
            or audit.get('manifest_identity') != loaded['manifest_identity']
            or audit.get('product_status') != 'complete'
            or audit.get('air_soil_land_heat_month_boundary_continuity_exact') is not True
            or audit.get('ocean_heat', {}).get('month_boundary_temperature_continuity_exact') is not True
            or [month.get('month') for month in audit.get('months', [])] != list(range(1, 13))):
        raise ValueError('Independent annual audit does not match the saved complete product')
    residuals = [audit[key] for key in ('maximum_cell_water_relative_residual',
        'maximum_global_water_relative_residual', 'maximum_global_air_carrier_relative_residual',
        'maximum_cell_air_carrier_relative_residual',
        'maximum_soil_relative_residual', 'maximum_global_soil_relative_residual',
        'maximum_land_heat_relative_residual')]
    residuals.extend(audit['ocean_heat'][key] for key in ('max_cell_relative_residual', 'max_global_relative_residual'))
    if not np.isfinite(residuals).all() or np.any(np.asarray(residuals) < 0.) or max(residuals) > 1.e-8:
        raise ValueError('Independent annual audit exceeds residual tolerance')


def freeze_baseline(product, output, *, audit_report, name):
    """Pin immutable monthly arrays and a matching audit; do not solve or copy fields."""
    loaded = climate.query_climate(product, fields=MONTHLY_FIELDS+SUPPORT_FIELDS)
    _validate_product(loaded)
    audit_bytes = Path(audit_report).read_bytes()
    audit = json.loads(audit_bytes.decode('utf-8'))
    _validate_audit(audit, loaded)
    if not isinstance(name, str) or not name.strip():
        raise ValueError('A baseline name is required')
    m = loaded['metadata']
    record = dict(schema=BASELINE_SCHEMA, name=name, status='frozen-audited-baseline',
        product=os.path.relpath(Path(product).resolve(), Path(output).resolve()),
        product_identity=m['identity'], product_manifest_identity=loaded['manifest_identity'],
        source_identity=m['source_identity'], world_seed=m['world_seed'],
        shape_zx=m['shape_zx'], first_xz_m=m['first_xz_m'], spacing_m=m['spacing_m'],
        atmosphere_grid=m.get('atmosphere_grid', m['macro_grid']), ocean_grid=m.get('ocean_grid', m['macro_grid']),
        calendar=m['calendar'], month_days=m['month_days'], semantics=m['semantics'],
        audit=audit, audit_file_sha256=climate._digest(audit_report),
        day_sampling='T/vector/SST periodic linear between month centres; rain piecewise monthly daily rate',
        simulation_role='saved forcing cycle; no native stock advancement')
    return _save(output, record)


def _changes(changes, shape):
    if not isinstance(changes, list) or not changes:
        raise ValueError('A nonempty list of explicit scenario changes is required')
    checked = []
    for change in changes:
        if not isinstance(change, dict) or set(change)-{'field', 'value', 'months', 'window', 'support'}:
            raise ValueError('Unknown scenario change fields')
        field, value = change.get('field'), change.get('value')
        if field not in EDITABLE_FIELDS:
            raise ValueError('Scenario field must be temperature, precipitation or wind components')
        if isinstance(value, bool) or not isinstance(value, (float, int)) or not np.isfinite(value):
            raise ValueError('A finite scalar scenario value is required')
        if field == 'monthly_precipitation_mm' and value < 0.:
            raise ValueError('Precipitation multiplier must be nonnegative')
        months = change.get('months', list(range(1, 13)))
        if (not isinstance(months, list) or not months or len(set(months)) != len(months)
                or any(type(month) is not int or month not in range(1, 13) for month in months)):
            raise ValueError('Scenario months must be unique integers 1..12')
        window = _window(change.get('window'), shape)
        support = change.get('support', 'all')
        if support not in ('all', 'land', 'ocean'):
            raise ValueError('Scenario support must be all, land or ocean')
        checked.append(dict(field=field, value=float(value), months=sorted(months), window=window, support=support))
    return checked


def _window(window, shape):
    window = [0, 0, *shape] if window is None else window
    if (not isinstance(window, (list, tuple)) or len(window) != 4
            or any(type(i) is not int for i in window)
            or not 0 <= window[0] < window[2] <= shape[0]
            or not 0 <= window[1] < window[3] <= shape[1]):
        raise ValueError('Window must be integer z0,x0,z1,x1 inside annual support')
    return list(window)


def save_scenario(baseline, output, *, changes, name):
    """Save a forcing recipe. Ordered overlapping changes compose in list order.

    Temperature uses additive degrees C, wind additive m/s, and rain a
    dimensionless multiplier. No ocean transport or physical budgets are rerun.
    """
    original = _read(baseline)
    if original['schema'] != BASELINE_SCHEMA:
        raise ValueError('A scenario must derive directly from a frozen baseline')
    # Read now so a damaged or incomplete parent cannot acquire a new recipe.
    query_annual_climate(baseline)
    if not isinstance(name, str) or not name.strip():
        raise ValueError('A scenario name is required')
    checked = _changes(changes, original['shape_zx'])
    return _save(output, dict(schema=SCENARIO_SCHEMA, name=name, status='designer-forcing-scenario',
        baseline=os.path.relpath(Path(baseline).resolve(), Path(output).resolve()),
        baseline_identity=original['identity'], changes=checked,
        coupled_convergence='not-recomputed', water_heat_audit='not-applicable-to-edited-forcing',
        semantics='explicit modifications to a repeating saved annual climatology; not weather or a coupled re-solve'))


def query_annual_climate(path, *, months=None, window=None, reader=None):
    """Read baseline/scenario monthly forcing and recompute annual classifications.

    Keep all twelve months for classification before selecting the return order.
    Spatial edits use parent-grid windows even when the query itself is cropped.
    A ClimateReader for the frozen product can be reused across window queries.
    """
    root = Path(path)
    record = _read(root)
    scenario = record['schema'] == SCENARIO_SCHEMA
    baseline = _read(root/record['baseline']) if scenario else record
    if scenario and (baseline['schema'] != BASELINE_SCHEMA or baseline['identity'] != record['baseline_identity']):
        raise ValueError('Scenario baseline identity differs')
    baseline_root = root/record['baseline'] if scenario else root
    crop = _window(window, baseline['shape_zx'])
    product = baseline_root/baseline['product']
    fields = MONTHLY_FIELDS + SUPPORT_FIELDS
    if reader is None:
        loaded = climate.query_climate(product, fields, window=crop)
    else:
        if reader.product_path != product.resolve():
            raise ValueError('Climate reader differs from frozen annual baseline product')
        if reader.status != 'complete':
            raise ValueError('Climate product is not converged and complete')
        loaded = reader.query(fields, window=crop)
    if (loaded['manifest_identity'] != baseline['product_manifest_identity']
            or loaded['metadata']['identity'] != baseline['product_identity']):
        raise ValueError('Frozen annual baseline product identity differs')
    _validate_audit(baseline['audit'], loaded)
    # Validate against the full product shape only at freeze. Cropped fields
    # still go through the same support/finite-value checks on their own shape.
    selected = dict(loaded, metadata=dict(loaded['metadata'], shape_zx=[crop[2]-crop[0], crop[3]-crop[1]]))
    _validate_product(selected)
    arrays = dict(loaded['arrays'])
    if scenario:
        for key in EDITABLE_FIELDS:
            arrays[key] = np.array(arrays[key], dtype=np.float64, copy=True)
        for change in _changes(record['changes'], baseline['shape_zx']):
            z0, x0, z1, x1 = change['window']
            iz0, ix0 = max(z0, crop[0]), max(x0, crop[1])
            iz1, ix1 = min(z1, crop[2]), min(x1, crop[3])
            if iz0 >= iz1 or ix0 >= ix1:
                continue
            zs, xs = slice(iz0-crop[0], iz1-crop[0]), slice(ix0-crop[1], ix1-crop[1])
            wet = arrays['ocean_mask'][zs, xs]
            support = np.ones(wet.shape, bool) if change['support'] == 'all' else (wet if change['support'] == 'ocean' else ~wet)
            for month in change['months']:
                target = arrays[change['field']][month-1, zs, xs]
                if change['field'] == 'monthly_precipitation_mm':
                    target[support] *= change['value']
                else:
                    target[support] += change['value']
        _validate_product(dict(selected, arrays=arrays))
    classified = classify_climate(arrays['monthly_temperature_c'], arrays['monthly_precipitation_mm'],
        arrays['latitude_deg'], ocean_mask=arrays['ocean_mask'])
    arrays.update(classified['arrays'])
    monsoon = monsoon_diagnostics(arrays['monthly_precipitation_mm'], arrays['monthly_wind_x_m_s'],
        arrays['monthly_wind_z_m_s'], arrays['latitude_deg'], valid_mask=~arrays['ocean_mask'])
    arrays.update(monsoon['arrays'])
    days = climate.MONTH_DAYS[:, None, None]
    for key in ('temperature_c', 'wind_x_m_s', 'wind_z_m_s', 'sea_temperature_c'):
        arrays[key] = np.sum(arrays['monthly_'+key]*days, axis=0)/365.
    if months is not None:
        if (not isinstance(months, (list, tuple)) or not months
                or any(type(m) is not int or m not in range(1, 13) for m in months)):
            raise ValueError('Months must be integers 1..12')
        arrays = {key: value[np.asarray(months)-1] if value.ndim == 3 else value for key, value in arrays.items()}
    for value in arrays.values():
        value.setflags(write=False)
    metadata = dict(record, baseline_identity=baseline['identity'], product_identity=baseline['product_identity'],
        source_identity=baseline['source_identity'], world_seed=baseline['world_seed'],
        calendar=baseline['calendar'], month_days=baseline['month_days'], selected_months=list(months or range(1, 13)),
        window_zx=crop, first_xz_m=[baseline['first_xz_m'][0]+crop[1]*baseline['spacing_m'],
            baseline['first_xz_m'][1]+crop[0]*baseline['spacing_m']], spacing_m=baseline['spacing_m'],
        classification=classified['metadata'], monsoon=monsoon['metadata'])
    return dict(arrays=arrays, metadata=metadata)


def sample_annual_climate(path, day_of_year, *, window=None, reader=None):
    """Sample repeating climatology at zero-based fractional days, without a clock.

    Rain is piecewise constant P_month/month_days, preserving monthly totals.
    Other fields interpolate periodically at month centres for presentation;
    this interpolation is not a daily forecast or an energy-conserving solver.
    """
    if isinstance(day_of_year, bool) or not np.isscalar(day_of_year) or not np.isfinite(day_of_year):
        raise ValueError('Finite numeric day_of_year required')
    day = float(day_of_year) % 365.
    loaded = query_annual_climate(path, window=window, reader=reader)
    monthly = loaded['arrays']
    month = min(11, int(np.searchsorted(MONTH_EDGES, day, side='right')-1))
    centres = np.r_[MONTH_CENTRES[-1]-365., MONTH_CENTRES, MONTH_CENTRES[0]+365.]
    right = int(np.searchsorted(centres, day, side='right'))
    left = right-1
    weight = (day-centres[left])/(centres[right]-centres[left])
    arrays = {}
    for key in MONTHLY_FIELDS:
        if key == 'monthly_precipitation_mm':
            arrays['precipitation_mm_day'] = monthly[key][month]/climate.MONTH_DAYS[month]
        else:
            arrays[key.removeprefix('monthly_')] = ((1.-weight)*monthly[key][(left-1) % 12]
                +weight*monthly[key][(right-1) % 12])
    for key in SUPPORT_FIELDS:
        arrays[key] = monthly[key]
    for value in arrays.values():
        value.setflags(write=False)
    return dict(arrays=arrays, metadata=dict(loaded['metadata'], day_of_year=day,
        calendar_month=month+1, day_sampling='cyclic month-centre linear T/vectors/SST; P_month/month_days'))
