import numpy as np
import pytest

from terrain_pipeline.pyramid_lowland_roughness import generate_roughness, roughness_weight
from terrain_pipeline.pyramid_matched_incision import initial_surface


def test_registered_field_is_deterministic_zero_mean_and_unit_sigma():
    field = generate_roughness((96, 96), 960.)
    assert field.tobytes() == generate_roughness((96, 96), 960.).tobytes()
    assert abs(field.mean()) < 1e-14
    assert abs(field.std() - 1.) < 1e-14
    assert not np.array_equal(field, generate_roughness((96, 96), 960., 20260904))


def test_weight_preserves_mountains_fixed_and_nearby_lowland():
    land = np.ones((8, 500), bool)
    mountain = np.zeros_like(land)
    mountain[:, 0] = True
    fixed = np.zeros_like(land)
    fixed[:, -1] = True
    weights = roughness_weight(land, mountain, fixed, 1000.)
    assert not weights[mountain | fixed].any()
    assert not weights[:, :151].any()
    assert np.all(weights[:, 200] > 0)
    assert np.all(weights[:, 300:-1] == 1.)


def test_no_mountains_does_not_invent_an_external_mountain():
    land = np.ones((64, 64), bool)
    land[:, 0] = False
    weights = roughness_weight(land, np.zeros_like(land), np.zeros_like(land), 960.)
    assert np.all(weights[:, 11:] == 1.)
    assert not weights[:, 0].any()


def test_option_is_disabled_and_preserves_input_arrays():
    residual = np.arange(64 * 64, dtype='f4').reshape(64, 64)
    uplift = np.full_like(residual, .2)
    saved = residual.copy()
    legacy = residual - uplift * 7.39155702645758
    disabled = initial_surface(residual, uplift, 7.39155702645758)
    assert disabled.tobytes() == legacy.tobytes()
    land = np.ones(residual.shape, bool)
    fixed = np.zeros_like(land)
    fixed[[0, -1]] = True
    fixed[:, [0, -1]] = True
    new = initial_surface(residual, uplift, 7.39155702645758, lowland_roughness=True,
                          roughness_land=land, roughness_mountains=np.zeros_like(land), roughness_fixed=fixed)
    assert new.dtype == legacy.dtype
    assert np.array_equal(new[fixed], legacy[fixed])
    assert not np.array_equal(new[~fixed], legacy[~fixed])
    assert np.array_equal(residual, saved)
    with pytest.raises(ValueError, match='requires'):
        initial_surface(residual, uplift, 1., lowland_roughness=True)


@pytest.mark.parametrize("mode", ["b2", "t8"])
def test_registered_modes_match_original_formulas_and_preserve_masks(mode):
    from scipy.ndimage import distance_transform_edt
    land = np.ones((40, 400), bool)
    land[:, -1] = False
    mountain = np.zeros_like(land)
    mountain[:, 0] = True
    fixed = np.zeros_like(land)
    fixed[0] = True
    distance = (distance_transform_edt(~mountain) * 1000.).astype("f4")
    if mode == "b2":
        inland = np.clip((distance - 150000.) / 150000., 0, 1)
    else:
        t = np.clip(distance / 10000., 0, 1)
        inland = t * t * (3 - 2 * t)
    coast = np.clip(distance_transform_edt(land) * 1000. / 10000., 0, 1)
    expected = inland * (coast * coast * (3 - 2 * coast))
    expected[fixed | mountain | ~land] = 0.
    actual = roughness_weight(land, mountain, fixed, 1000., mode=mode)
    assert actual.dtype == expected.dtype
    assert actual.tobytes() == expected.tobytes()
    if mode == "t8":
        assert actual[20, 5] == .5
        assert np.all(actual[20, 10:390] == 1.)
    else:
        assert actual.tobytes() == roughness_weight(land, mountain, fixed, 1000.).tobytes()


@pytest.mark.parametrize("mode", ["b2", "t8"])
def test_initial_surface_uses_selected_weight_before_float32_rounding(mode):
    from terrain_pipeline.pyramid_lowland_roughness import initial_roughness_m
    residual = np.full((64, 400), 100., "f4")
    uplift = np.full_like(residual, .2)
    land = np.ones(residual.shape, bool)
    mountain = np.zeros_like(land)
    mountain[:, 0] = True
    fixed = np.zeros_like(land)
    fixed[0] = True
    expected = residual - uplift * 7.39155702645758
    expected += initial_roughness_m(land, mountain, fixed, 960., mode=mode)
    actual = initial_surface(residual, uplift, 7.39155702645758, lowland_roughness=True,
        roughness_land=land, roughness_mountains=mountain, roughness_fixed=fixed,
        lowland_roughness_mode=mode)
    assert actual.dtype == expected.dtype
    assert actual.tobytes() == expected.tobytes()


def test_unknown_roughness_mode_is_rejected():
    mask = np.ones((64, 64), bool)
    with pytest.raises(ValueError, match="mode"):
        roughness_weight(mask, ~mask, ~mask, 960., mode="unknown")
