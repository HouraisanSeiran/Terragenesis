"""Public climate product tests: real coupled solve, persistence and consumers."""
import gc
import hashlib
import json

import numpy as np
import pytest

from terrain_pipeline import world_climate as climate


def source(n=12):
    ocean = np.ones((n,n),bool)
    ocean[n//3:2*n//3,n//3:2*n//3] = False
    bed = np.where(ocean,-100.,500.)
    return dict(elevation_m=bed,ocean_mask=ocean,world_seed=20260903,
        first_xz_m=[-n*5000.+5000.,-n*5000.+5000.],spacing_m=10000.,
        source_identity='fixed-island-fixture',plate_identity='plate-fixture')


def reference():
    latitude = [-80.,0.,80.]
    months = np.arange(12)
    sst = 21.+5*np.cos(2*np.pi*(months-7)/12)
    return dict(schema='terragenesis-climate-reference-v1',latitude_deg=latitude,
        monthly_zonal_sst_c=(sst[:,None]+np.array([-15.,8.,-15.])[None]).tolist(),
        reference_period='fixture-months-not-observations',requests=[])


@pytest.mark.parametrize('configuration', [
    {'rotation_rad_s': 0.},
    {'atmosphere': {'rotation_rate_s_inv': 0., 'months_to_run': 1}},
])
def test_coordinator_owns_rotation_and_full_year_during_warmup(configuration):
    result = climate.compute_climate(source(4), dict(configuration, max_outer_cycles=1), reference())
    assert result['metadata']['convergence']['history'][0]['cycle'] == 1
    assert result['arrays']['monthly_temperature_c'].shape == (12, 4, 4)
    assert np.isfinite(result['arrays']['monthly_wind_x_m_s']).all()


def test_public_coupling_has_seasonal_wind_heat_and_water_accounts():
    s = source()
    result = climate.compute_climate(s,references=reference())
    a,d = result['arrays'],result['diagnostics']
    assert result['metadata']['status'] == 'complete'
    assert a['monthly_temperature_c'].shape == (12,12,12)
    assert np.ptp(a['monthly_wind_z_m_s'][:,~s['ocean_mask']]) > .1
    assert np.nanmax(np.hypot(a['monthly_current_x_m_s'],a['monthly_current_z_m_s'])) > 0.
    assert np.isnan(a['monthly_current_x_m_s'][:,~s['ocean_mask']]).all()
    assert np.isfinite(a['monthly_temperature_c']).all()
    assert a['monthly_precipitation_mm'].min() >= 0
    assert np.isin(a['koppen_geiger_id'][~s['ocean_mask']],range(1,31)).all()
    sea = d['ocean']
    stock_change = (sea['monthly_final_heat_j']-sea['monthly_initial_heat_j']).sum((1,2))
    external = (sea['monthly_surface_heat_j']+sea['monthly_boundary_heat_j']).sum((1,2))
    scale = np.maximum(1,abs(sea['monthly_initial_heat_j']).sum((1,2)))
    assert np.max(abs(stock_change-external)/scale) < 1e-10
    air = d['atmosphere']
    residual = ((air['monthly_initial_column_water_kg_m2']+air['monthly_evaporation_mm']
        +air['monthly_top_moisture_input_kg_m2']-air['monthly_top_vapor_output_kg_m2']
        -air['monthly_precipitation_mm']-air['monthly_final_column_water_kg_m2']).sum((1,2))*10000.**2
        +air['monthly_boundary_moisture_in_kg'].sum(axis=1)
        -air['monthly_boundary_moisture_out_kg'].sum(axis=1))
    water_scale = np.maximum(1,air['monthly_precipitation_mm'].sum((1,2))*10000.**2)
    assert np.max(abs(residual)/water_scale) < 1e-10
    carrier_in = (air['monthly_boundary_air_in_kg'].sum(axis=1)
        +air['monthly_top_air_input_kg'].sum((1,2)))
    carrier_out = (air['monthly_boundary_air_out_kg'].sum(axis=1)
        +air['monthly_top_air_output_kg'].sum((1,2)))
    assert np.max(abs(carrier_in-carrier_out)/np.maximum(1,carrier_in)) < 1e-12


def test_prepare_query_is_immutable_readonly_and_window_order_independent(tmp_path,monkeypatch):
    root = tmp_path/'climate'
    manifest = climate.prepare_climate(source(),root,references=reference())
    assert manifest['status'] == 'complete'
    before = {p.name:hashlib.sha256(p.read_bytes()).hexdigest() for p in root.iterdir()}
    def forbidden(*args,**kwargs):
        raise AssertionError('Query must not compute')
    monkeypatch.setattr(climate,'compute_climate',forbidden)
    first = climate.query_climate(root,['monthly_temperature_c','koppen_geiger_id'],months=[7,1],window=[1,2,8,9])
    all_ = climate.query_climate(root,['koppen_geiger_id','monthly_temperature_c'])
    np.testing.assert_array_equal(first['arrays']['monthly_temperature_c'],all_['arrays']['monthly_temperature_c'][[6,0],1:8,2:9])
    assert before == {p.name:hashlib.sha256(p.read_bytes()).hexdigest() for p in root.iterdir()}
    with pytest.raises(FileExistsError):
        climate.prepare_climate(source(),root,references=reference())
    with pytest.raises(ValueError,match='Months'):
        climate.query_climate(root,['monthly_temperature_c'],months=[0])
    with pytest.raises(ValueError,match='outside'):
        climate.query_climate(root,window=[0,0,13,12])
    saved = root/'monthly_temperature_c.npy'
    payload = bytearray(saved.read_bytes())
    del first,all_
    gc.collect()
    payload[-1] ^= 1
    saved.write_bytes(payload)
    with pytest.raises(ValueError,match='hash'):
        climate.query_climate(root,['monthly_temperature_c'])


def test_unconverged_not_complete_and_cold_continuation_reproduces_cycles(tmp_path):
    s,ref = source(8),reference()
    first = climate.compute_climate(s,dict(max_outer_cycles=1),ref)
    assert first['metadata']['status'] == 'candidate-unconverged'
    state_record = climate._save_tree(first['state'],tmp_path,'cold')
    state_record = json.loads(json.dumps(state_record))
    cold = climate._load_tree(state_record,tmp_path)
    continued = climate.compute_climate(s,dict(max_outer_cycles=1),ref,initial_state=cold)
    uninterrupted = climate.compute_climate(s,dict(max_outer_cycles=2),ref)
    for name,value in continued['arrays'].items():
        np.testing.assert_array_equal(value,uninterrupted['arrays'][name],err_msg=name)
    changed = dict(s,source_identity='different-source')
    with pytest.raises(ValueError,match='binding'):
        climate.compute_climate(changed,dict(max_outer_cycles=1),ref,initial_state=cold)


def test_published_candidate_resumes_to_new_product_with_units(tmp_path):
    s,ref = source(8),reference()
    first = climate.prepare_climate(s,tmp_path/'first',dict(max_outer_cycles=1),ref)
    digest = hashlib.sha256((tmp_path/'first'/'manifest.json').read_bytes()).hexdigest()
    second = climate.prepare_climate(s,tmp_path/'second',dict(max_outer_cycles=1),ref,resume_from=tmp_path/'first')
    assert second['continuation']['parent_climate_identity'] == first['identity']
    assert hashlib.sha256((tmp_path/'first'/'manifest.json').read_bytes()).hexdigest() == digest
    assert second['fields']['monthly_temperature_c']['units'] == 'degC'
    assert second['fields']['monthly_precipitation_mm']['units'] == 'mm/month'
    assert second['fields']['monthly_wind_x_m_s']['units'] == 'm/s'
    expected = climate.compute_climate(s,dict(max_outer_cycles=2),ref)
    loaded = climate.query_climate(tmp_path/'second',allow_candidate=True)
    for name,value in loaded['arrays'].items():
        np.testing.assert_array_equal(value,expected['arrays'][name],err_msg=name)


def test_coarsening_rejects_disconnected_ocean_in_one_macro_cell():
    s = source(8)
    s['ocean_mask'] = np.zeros((8,8),bool)
    s['ocean_mask'][0,0] = s['ocean_mask'][1,1] = True
    s['elevation_m'] = np.where(s['ocean_mask'],-50.,100.)
    with pytest.raises(ValueError,match='pending-topology'):
        climate.compute_climate(s,dict(macro_spacing_m=20000.),reference())


def test_plan_is_bounded_and_unknown_support_not_filled():
    s = source(8)
    plan = climate.plan_climate(s,references=reference())
    assert plan['status']=='ready' and not plan['requires_network']
    s['valid_mask'] = np.ones((8,8),bool)
    s['valid_mask'][0,0] = False
    with pytest.raises(ValueError,match='Unknown'):
        climate.plan_climate(s,references=reference())


def test_inner_sea_does_not_gain_false_open_edges_after_coarsening():
    s = source(8)
    ocean = np.zeros((8,8),bool)
    ocean[1:-1,1:-1] = True
    s.update(ocean_mask=ocean,elevation_m=np.where(ocean,-100.,200.))
    context = climate.prepare_context(s,dict(macro_spacing_m=20000.),reference())
    for edge in ('west','east','north','south'):
        assert np.all(context['ocean_boundary'][edge]['kind'] == 'closed')
        assert np.all(context['ocean_boundary'][edge]['open_width_fraction'] == 0.)
    assert context['ocean_boundary']['wet_area_fraction'].min() == .25


def test_same_input_has_same_identity_and_unknown_boolean_rejected():
    s,ref = source(6),reference()
    a = climate.compute_climate(s,references=ref)
    b = climate.compute_climate(s,references=ref)
    assert a['metadata']['identity'] == b['metadata']['identity']
    bad = dict(s,ocean_mask=s['ocean_mask'].astype(float))
    bad['ocean_mask'][0,0] = np.nan
    with pytest.raises(ValueError,match='unknown'):
        climate.plan_climate(bad,references=ref)
