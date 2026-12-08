import hashlib

import numpy as np
import pytest

from terrain_pipeline.mountain_region import MountainRegionConfig, generate_mountain_region


@pytest.fixture(scope="module")
def small_window_results():
    results = {}
    for mode in ("off", "b2", "t8"):
        config = MountainRegionConfig(size_cells=96, integration_steps=6, feedback_iterations=1,
                                      use_plateau_atlas=False, hotspot_outline_fractal=False,
                                      lowland_roughness=mode != "off", lowland_roughness_mode="b2" if mode == "off" else mode)
        results[mode] = (generate_mountain_region(config), generate_mountain_region(config))
    return results


@pytest.mark.parametrize("lowland_roughness", ["off", "b2", "t8"])
def test_small_window_is_deterministic_and_drains(small_window_results, lowland_roughness):
    first, second = small_window_results[lowland_roughness]
    for key in ("bed_m", "land", "lake_id"):
        assert first[key].dtype == second[key].dtype
        assert first[key].tobytes() == second[key].tobytes()
    bed, land = first["bed_m"], first["land"]
    assert bed.shape == (96, 96) and land.any()
    assert np.isfinite(bed).all()
    assert (bed[land] >= 0).all()
    assert bed[land].max() > 1000.0


def test_disabled_roughness_matches_frozen_original_bytes(small_window_results):
    # Frozen before the R27 entry changes, seed 20260903, origin (-599040, -6000000),
    # 96 cells, 960 m, 6 integration steps, one feedback iteration, two threads.
    # Original mountain_region.py SHA-256: 353e323a8fe7b0006b9a7b0adfd9232fa8bdfcc01521fe74e3b292be51dc051c.
    expected = {
        "bed_m": ("float32", "c50ff439fba6f70cb26688e697609fb8096af32cd5d4203ec2efc165322992dd"),
        "land": ("bool", "8329cc5c2776c3c1ec1ef03ae64cc2510a7570d7051914c6f82e13373cfbdd8b"),
        "lake_id": ("int32", "1c0273095382988333e2f2b5ae487cea460737ed9be65cbad9c5de537f95bf75"),
    }
    first, _ = small_window_results["off"]
    for key, (dtype, digest) in expected.items():
        assert first[key].shape == (96, 96)
        assert str(first[key].dtype) == dtype
        assert hashlib.sha256(first[key].tobytes()).hexdigest() == digest


def test_b2_matches_frozen_pre_r29_entry_bytes(small_window_results):
    # Frozen before R29 edits with the same 96-cell configuration above.
    expected = {
        "bed_m": "c50ff439fba6f70cb26688e697609fb8096af32cd5d4203ec2efc165322992dd",
        "land": "8329cc5c2776c3c1ec1ef03ae64cc2510a7570d7051914c6f82e13373cfbdd8b",
        "lake_id": "1c0273095382988333e2f2b5ae487cea460737ed9be65cbad9c5de537f95bf75",
    }
    first, _ = small_window_results["b2"]
    for key, digest in expected.items():
        assert hashlib.sha256(first[key].tobytes()).hexdigest() == digest


@pytest.mark.parametrize("flags,enabled,mode", [([], True, "t8"),
    (["--lowland-roughness-mode", "b2"], True, "b2"), (["--no-lowland-roughness"], False, "t8")])
def test_cli_selects_three_settings(tmp_path, monkeypatch, flags, enabled, mode):
    import terrain_pipeline.mountain_region as entry
    selected = []
    def generate(config, progress=None):
        selected.append(config)
        return dict(bed_m=np.zeros((2, 2), "f4"), land=np.ones((2, 2), bool),
                    lake_id=np.zeros((2, 2), "i4"), origin_m=config.origin, spacing_m=960., stats={})
    monkeypatch.setattr(entry, "generate_mountain_region", generate)
    entry.main(["--out", str(tmp_path), *flags])
    assert not selected[0].use_plateau_atlas and not selected[0].hotspot_outline_fractal
    assert selected[0].lowland_roughness is enabled
    assert selected[0].lowland_roughness_mode == mode
    assert MountainRegionConfig().lowland_roughness_mode == "t8"
