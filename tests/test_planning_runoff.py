"""The planning layer reads one runoff: the arid-retained K8 bucket runoff."""
import numpy as np

from terrain_pipeline.planning_climate import PLANNING_CLIMATE_VERSION
from terrain_pipeline.planning_flow import runoff_factor, upstream_runoff_factor
from terrain_pipeline.planning_scheduler import (
    PET,
    RUNOFF,
    P,
    json_text,
    read_saved_climate,
)
from terrain_pipeline.pyramid_closed_basins import _fu_runoff_mm
from terrain_pipeline.pyramid_river_water import retain_arid_runoff


def test_erosion_factor_is_clipped_after_upstream_runoff_is_averaged():
    expected = [.45, 1., (2000. / 300.) ** .22, 1.6]
    np.testing.assert_allclose(runoff_factor([0., 300., 2000., 100_000.]), expected)
    np.testing.assert_array_equal(upstream_runoff_factor(np.array([2.]), np.array([2.]), 300.), [1.])


def test_saved_climate_runoff_is_arid_retained(tmp_path):
    shape = (12, 3, 4)
    precip = np.broadcast_to(np.array([50., 300., 900., 1500.]) / 12., shape).copy()
    pet = np.full(shape, 1500. / 12.)
    bucket = precip * .6
    meta = {"algorithm": PLANNING_CLIMATE_VERSION, "run_identity": "run", "identity": "k8",
                "grid": {"first_xz_m": [0., 0.], "spacing_m": 40000.}}
    path = tmp_path / "climate-000.npz"
    np.savez(path, meta=json_text(meta), land40=np.ones(shape[1:], dtype=bool),
             **{f"relaxed_{k}": v for k, v in
                                           ((P, precip), (PET, pet), (RUNOFF, bucket))})
    climate, _ = read_saved_climate(path, "run")
    expected, _ = retain_arid_runoff(bucket, precip, pet)
    assert climate.arrays[RUNOFF].tobytes() == expected.tobytes()
    annual = climate.arrays[RUNOFF].sum(axis=0)
    # The driest column (aridity 0.03) is held to the Fu-Budyko yield; the wettest keeps the bucket.
    assert annual[0, 0] <= _fu_runoff_mm(np.array(50.), np.array(1500.)) + 1e-9 < bucket.sum(axis=0)[0, 0]
    assert np.allclose(annual[:, 3], bucket.sum(axis=0)[:, 3])
    with np.load(path) as f:
        assert np.array_equal(f[f"relaxed_{RUNOFF}"], bucket)
