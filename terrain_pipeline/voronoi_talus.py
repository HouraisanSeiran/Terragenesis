"""Offline rockfall routing and talus accumulation on a bounded Voronoi graph."""

from collections import defaultdict

import numpy as np

from terrain_pipeline.rockwall_geology import ROCK_ORDER

ALGORITHM_VERSION = "voronoi-talus-1"


def accumulate_talus(graph, rock_solid, void_m3, releases, *, porosity, repose_deg, parcel_m3):
    """Route parcels downhill, letting earlier deposits support later parcels.

    Each release is (cell, lithology index, solid m³). Void capacity is in
    bulk m³; the returned deposits and edge volumes are solid m³ by lithology.
    The graph outlet is the rockfall domain boundary, independent of water.
    """
    n = len(graph.sites)
    if rock_solid.shape != (n,) or void_m3.shape != (n,):
        raise ValueError("talus inputs must match the graph")
    if (not np.isfinite(void_m3).all() or (void_m3 < 0).any() or not 0 <= porosity < 1
            or not 0 < repose_deg < 90 or not np.isfinite(parcel_m3) or parcel_m3 <= 0):
        raise ValueError("invalid void capacity, packing, repose angle, or parcel size")
    materials = len(ROCK_ORDER)
    releases = list(releases)
    for cell, lithology, volume in releases:
        if (not 0 <= cell < n or rock_solid[cell] or graph.fixed[cell] or not 0 <= lithology < materials
                or not np.isfinite(volume) or volume <= 0):
            raise ValueError("release must contain positive rock inventory in a newly open editable cell")

    capacity = np.where(graph.fixed | rock_solid, 0., void_m3 * (1. - porosity))
    space = capacity.copy()
    filled = rock_solid.copy()
    deposited = np.zeros((n, materials))
    exported = np.zeros_like(deposited)
    unresolved = np.zeros_like(deposited)
    released = np.zeros(materials)
    edges = defaultdict(lambda: np.zeros(materials))
    parcel_count = 0
    min_grade = .06  # Filter nearly horizontal centre-to-centre moves in free fall.
    support_grade = .28
    repose_grade = np.sin(np.deg2rad(repose_deg))

    # Process the low sources first so newly filled cells are never used as release origins.
    for origin, lithology, volume in sorted(releases, key=lambda row: (graph.sites[row[0], 1], row[0], row[1])):
        released[lithology] += volume
        count = int(np.ceil(volume / parcel_m3))
        parcel_count += count
        for _ in range(count):
            amount = volume / count
            cell = origin
            while amount > 0.:
                if graph.outlet[cell]:
                    exported[cell, lithology] += amount
                    break
                faces = graph.faces(cell)
                adjacent = graph.neighbors[faces]
                grade = -graph.normals[faces, 1]
                bearing = np.any(filled[adjacent] & (grade >= support_grade))
                clear = ~filled[adjacent]
                downhill = clear & (grade >= min_grade)
                rolling = downhill & (grade >= repose_grade)
                if bearing and not rolling.any() and space[cell] > 0.:
                    take = min(amount, space[cell])
                    deposited[cell, lithology] += take
                    amount -= take
                    space[cell] -= take
                    if space[cell] == 0.:
                        filled[cell] = True
                    if amount == 0.:
                        break
                choices = np.flatnonzero(rolling if bearing and rolling.any() else downhill)
                if not len(choices):
                    unresolved[cell, lithology] += amount
                    break
                # Prefer steeper, wider faces; the graph orders equal scores by neighbour ID.
                score = grade[choices]**2 * np.sqrt(graph.areas_m2[faces][choices])
                target = int(adjacent[choices[np.argmax(score)]])
                edges[cell, target][lithology] += amount
                cell = target

    bulk = deposited.sum(axis=1) / (1. - porosity)
    residual = released - (deposited + exported + unresolved).sum(axis=0)
    np.testing.assert_allclose(residual, 0., atol=1e-10)
    if (bulk > void_m3 + 1e-10).any() or np.any((bulk > 0.) & (graph.fixed | rock_solid)):
        raise RuntimeError("deposits exceeded editable air capacity")
    return {"deposited_m3": deposited, "bulk_m3": bulk, "exported_m3": exported,
            "unresolved_m3": unresolved, "released_m3": released, "residual_m3": residual,
            "filled": filled & ~rock_solid, "edges": edges, "parcel_count": parcel_count}
