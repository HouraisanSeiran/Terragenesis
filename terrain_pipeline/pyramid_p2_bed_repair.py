"""P2 candidate: apply the existing P1 physical-bed rule after all textures."""
import numpy as np
from scipy import ndimage
from .pyramid_p1_candidate import _drain_real_bed
from .pyramid_erosion import _LevelRouting


def repair_and_measure(height, mesh, exits, land, spacing_m, origin_m):
    # Route the actual storage precision so a later float32 cast cannot create ties.
    before = height.astype(np.float32)
    repaired = before.copy()
    routing = _LevelRouting(mesh, exits, None)
    receiver, order = routing.route(repaired.astype(np.float64))
    _drain_real_bed(repaired.ravel(), receiver, order)
    delta = repaired - before
    raised = land & (delta > 0)
    deep = land & (delta > 20.0)
    labels, count = ndimage.label(deep, structure=np.ones((3, 3), dtype=bool))
    sizes = np.bincount(labels.ravel(), minlength=count + 1)
    objects = ndimage.find_objects(labels)
    depressions = []
    for ident in np.flatnonzero(sizes * (spacing_m / 1000)**2 >= 50):
        if ident == 0:
            continue
        section = objects[ident - 1]
        mask = labels[section] == ident
        d = delta[section][mask]
        original = before[section][mask]
        maximum_local = np.unravel_index(np.argmax(np.where(mask, delta[section], -np.inf)), mask.shape)
        z = section[0].start + maximum_local[0]
        x = section[1].start + maximum_local[1]
        depressions.append(dict(
            id=int(ident), cells=int(sizes[ident]), area_km2=float(sizes[ident] * (spacing_m / 1000)**2),
            bbox_xz_km=[(origin_m[0] + section[1].start * spacing_m)/1000,
                        (origin_m[1] + section[0].start * spacing_m)/1000,
                        (origin_m[0] + (section[1].stop-1) * spacing_m)/1000,
                        (origin_m[1] + (section[0].stop-1) * spacing_m)/1000],
            deepest_xz_km=[(origin_m[0]+x*spacing_m)/1000,(origin_m[1]+z*spacing_m)/1000],
            max_raise_m=float(d.max()), mean_raise_m=float(d.mean()), rms_raise_m=float(np.sqrt(np.mean(d.astype(np.float64)**2))),
            minimum_before_bed_m=float(original.min()), maximum_after_bed_m=float(repaired[section][mask].max()),
        ))
    donors = np.flatnonzero((receiver >= 0) & land.ravel())
    before_drop = before.ravel()[donors] - before.ravel()[receiver[donors]]
    report = dict(
        algorithm="P1 _drain_real_bed; unchanged implementation, no tunable parameters",
        precision="float32 bed before routing and repair; same stored precision as 480m",
        raised_cells=int(np.count_nonzero(delta > 0)), raised_land_cells=int(raised.sum()),
        maximum_raise_m=float(delta.max()), rms_raise_m=float(np.sqrt(np.mean(delta.astype(np.float64)**2))),
        land_rms_raise_m=float(np.sqrt(np.mean(delta[land].astype(np.float64)**2))),
        raised_land_percentiles_m=np.percentile(delta[raised], [50,90,99,100]).tolist() if raised.any() else [],
        volume_raise_m3=float(np.sum(delta[land],dtype=np.float64)*spacing_m**2),
        pre_negative_land_cells=int(np.count_nonzero(land & (before < 0))),
        post_negative_land_cells=int(np.count_nonzero(land & (repaired < 0))),
        pre_uphill_edges=int(np.count_nonzero(before_drop < 0)), pre_flat_edges=int(np.count_nonzero(before_drop == 0)),
        deep_definition="land, raise>20m, 8-connected components with cell area sum>=50km2; depth means raise to repaired bed, not modeled lake depth",
        deep_components=depressions,
    )
    return repaired, report, before, delta
