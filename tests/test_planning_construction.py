import numpy as np

from terrain_pipeline.planning_construction import PlanningDomain, load_atlas, prepare_plateau_atlas


def test_automatically_prepared_atlas_is_shared_between_spacings(tmp_path, monkeypatch):
    from terrain_pipeline import pyramid_orogen_network, regional_orogen_relief

    origin = (-20_000., -10_000.)
    domain = PlanningDomain(origin, 144_000., 0.)
    calls = []

    def network(seed, extent, **kwargs):
        calls.append((seed, extent))
        return None, {}, None

    def reference(seed, net, origin, shape, spacing, threshold):
        raw = np.zeros(shape, dtype=bool)
        raw[10:32, 9:26] = True
        land = np.ones(shape, dtype=bool)
        return raw, land, land

    monkeypatch.setattr(pyramid_orogen_network, "tectonic_orogen_network", network)
    monkeypatch.setattr(regional_orogen_relief, "historical_plateau_reference", reference)
    path = prepare_plateau_atlas(17, domain, tmp_path)
    assert prepare_plateau_atlas(17, domain, tmp_path) == path
    assert len(calls) == 1
    atlas = load_atlas(path)
    assert np.count_nonzero(atlas.labels) == 22 * 17
    fine = atlas.sample(17, origin, (151, 151), 960.)
    coarse = atlas.sample(17, origin, (13, 13), 12_000.)
    core = (origin[0] + 24_000., origin[1] + 38_400.)
    overlapping = atlas.sample(17, core, (60, 65), 960.)
    for local, full, sampled in zip(overlapping, fine, coarse):
        np.testing.assert_array_equal(local, full[40:100, 25:90])
        # Exact lattice intersections are every 24 km.
        np.testing.assert_array_equal(full[::25, ::25], sampled[::2, ::2])

