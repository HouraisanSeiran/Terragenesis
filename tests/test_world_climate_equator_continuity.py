"""Optional continuous latitude season; bounded fixtures, not climate calibration."""
from copy import deepcopy

import numpy as np
import pytest

from terrain_pipeline import world_climate as climate


def source():
    ocean = np.zeros((3, 3), bool)
    ocean[:, 0] = True
    return dict(elevation_m=np.where(ocean, -100., 100.), ocean_mask=ocean,
                receiver=(np.arange(9, dtype=np.int64) - 1).reshape(3, 3),
                order=np.arange(9, dtype=np.int64), world_seed=20260903,
                first_xz_m=[-100., -100.], spacing_m=100., source_identity="equator-fixture")


def reference():
    return dict(schema="terragenesis-climate-reference-v1", latitude_deg=[-80., 0., 80.],
                monthly_zonal_sst_c=np.full((12, 3), 25.).tolist(),
                reference_period="constant-SST-mechanism-fixture-not-observations")


def run(latitude=0., weighting=None):
    cfg = dict(atmosphere_backend="game-diagnostic", macro_spacing_m=100.,
               reference_latitude_deg=latitude, diagnostic={})
    if weighting is not None:
        cfg["diagnostic"]["season_latitude_weighting"] = weighting
    return climate.compute_climate(source(), cfg, reference())


def assert_equal(left, right):
    if isinstance(left, dict):
        assert left.keys() == right.keys()
        for key in left:
            assert_equal(left[key], right[key])
    elif isinstance(left, np.ndarray):
        np.testing.assert_array_equal(left, right)
    elif isinstance(left, (list, tuple)):
        assert len(left) == len(right)
        for a, b in zip(left, right):
            assert_equal(a, b)
    else:
        assert left == right


def test_default_and_explicit_legacy_keep_config_identity_and_every_output(monkeypatch):
    monkeypatch.setattr("time.perf_counter", lambda: 100.)
    monkeypatch.setattr("time.process_time", lambda: 50.)
    default = run()
    legacy = run(weighting="legacy-sign")
    assert "season_latitude_weighting" not in default["metadata"]["config"]["diagnostic"]
    assert_equal(default, legacy)
    continuous = run(weighting="sine-latitude")
    assert continuous["metadata"]["binding"] != default["metadata"]["binding"]
    assert continuous["metadata"]["identity"] != default["metadata"]["identity"]
    assert continuous["metadata"]["config"]["diagnostic"]["season_latitude_weighting"] == "sine-latitude"
    assert "sin(latitude_deg)" in continuous["metadata"]["forcing"]["season_latitude_weighting"]


@pytest.mark.parametrize("epsilon", [1.e-3, 1.e-6])
def test_equatorial_limit_is_continuous_for_temperature_and_meridional_wind(epsilon):
    north, south = run(epsilon, "sine-latitude"), run(-epsilon, "sine-latitude")
    for field, bound in (("monthly_temperature_c", .28), ("monthly_wind_z_m_s", .053)):
        a = north["diagnostics"]["atmosphere"][field][:, 1, 2]
        b = south["diagnostics"]["atmosphere"][field][:, 1, 2]
        assert np.max(np.abs(a-b)) < bound * epsilon
    legacy_north, legacy_south = run(epsilon), run(-epsilon)
    jump = legacy_north["diagnostics"]["atmosphere"]["monthly_temperature_c"][:, 1, 2] - legacy_south["diagnostics"]["atmosphere"]["monthly_temperature_c"][:, 1, 2]
    assert np.max(np.abs(jump)) == pytest.approx(16.)


def test_shared_sine_weight_zero_equator_opposite_phase_and_deterministic(monkeypatch):
    monkeypatch.setattr("time.perf_counter", lambda: 100.)
    monkeypatch.setattr("time.process_time", lambda: 50.)
    result = run(weighting="sine-latitude")
    assert_equal(result, run(weighting="sine-latitude"))
    context = climate.prepare_context(source(), result["metadata"]["config"], reference())
    phase = np.cos(2*np.pi*(np.arange(12)-6)/12)[:, None, None]
    weight = np.sin(np.deg2rad(context["latitude_deg"]))[None]
    atmosphere = result["diagnostics"]["atmosphere"]
    np.testing.assert_allclose(atmosphere["monthly_wind_z_m_s"], 1.5 * phase * weight)
    base = 25. - 1. - .0065 * np.maximum(context["bed_m"], 0.)
    seasonal = atmosphere["monthly_temperature_c"] - base[None]
    expected = 8. * phase * weight * (~context["ocean_mask"])[None]
    np.testing.assert_allclose(seasonal, expected, atol=2.e-15)
    np.testing.assert_array_equal(atmosphere["monthly_wind_z_m_s"][:, 1], 0.)
    np.testing.assert_allclose(seasonal[:, 0, 2], -seasonal[:, 2, 2], atol=2.e-15)
    # Existing zonal seasonal modulation has no hemisphere sign and is unchanged.
    np.testing.assert_array_equal(atmosphere["monthly_wind_x_m_s"],
                                  run()["diagnostics"]["atmosphere"]["monthly_wind_x_m_s"])


def test_unknown_weighting_is_rejected_without_mutating_input():
    cfg = dict(atmosphere_backend="game-diagnostic", diagnostic={"season_latitude_weighting": "step"})
    before = deepcopy(cfg)
    with pytest.raises(ValueError, match="season_latitude_weighting"):
        climate._config(cfg)
    assert cfg == before
