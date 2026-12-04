"""World support and shared construction forcing for terrain base b4."""
from dataclasses import dataclass
from functools import lru_cache
from hashlib import sha256
import os
from pathlib import Path
import tempfile

import numpy as np

from .plateau_atlas import ALGORITHM, PlateauAtlas, edge_distance, warp_labels

CATEGORY = "A"
P1_SLOPE_THRESHOLD = 0.46640313075598255
ATLAS_SPACING_M = 2880.
ATLAS_STRENGTH = 1.
ATLAS_REVISION = "b4-p1-v1"
DEFAULT_CACHE = Path(__file__).resolve().parents[1] / "cache" / "terrain-b4"


@dataclass(frozen=True)
class PlanningDomain:
    """Core lower corner in metres; bounds include the fixed planning apron."""

    core_origin_m: tuple[float, float] = (-2_999_040., -5_999_040.)
    core_side_m: float = 6_000_000.
    apron_m: float = 2_000_000.

    @property
    def support_origin_m(self):
        return tuple(v - self.apron_m for v in self.core_origin_m)

    @property
    def support_side_m(self):
        return self.core_side_m + 2 * self.apron_m


def _atomic_npz(path, **fields):
    fd, name = tempfile.mkstemp(suffix=".npz", dir=path.parent)
    try:
        with os.fdopen(fd, "wb") as stream:
            np.savez_compressed(stream, **fields)
        os.replace(name, path)
    finally:
        Path(name).unlink(missing_ok=True)


def atlas_path(seed, domain=PlanningDomain(), cache_dir=None):
    geometry = (tuple(map(float, domain.core_origin_m)), float(domain.core_side_m), float(domain.apron_m))
    identity = sha256(repr(geometry).encode("ascii")).hexdigest()[:20]
    return (Path(cache_dir) if cache_dir else DEFAULT_CACHE) / f"{ATLAS_REVISION}-{seed}-{identity}.npz"


def prepare_plateau_atlas(seed, domain=PlanningDomain(), cache_dir=None, progress=None):
    """Prepare one B2 atlas using the R34 conservative warp and support raster."""
    from scipy import ndimage as ndi
    from .pyramid_orogen_network import PLATE_WARP, tectonic_orogen_network
    from .regional_orogen_relief import FRACTAL_DEFAULTS, historical_plateau_reference

    if (len(domain.core_origin_m) != 2 or not np.isfinite((*domain.core_origin_m, domain.core_side_m, domain.apron_m)).all()
            or domain.core_side_m <= 0 or domain.apron_m < 0):
        raise ValueError("Invalid planning domain")
    path = atlas_path(seed, domain, cache_dir)
    if path.is_file():
        return path
    path.parent.mkdir(parents=True, exist_ok=True)
    staging = path.with_suffix("")
    staging.mkdir(exist_ok=True)
    origin, dx = domain.support_origin_m, ATLAS_SPACING_M
    side = int(np.ceil(domain.support_side_m / dx)) + 1
    last = tuple(v + (side - 1) * dx for v in origin)
    net, _, _ = tectonic_orogen_network(seed, (*origin, *last), plate_warp=PLATE_WARP)
    cap, halo = 1000, int(np.ceil(150_000. / dx))
    fields = [np.empty((side, side), dtype=bool) for _ in range(3)]
    for r in range(0, side, cap):
        for c in range(0, side, cap):
            r1, c1 = min(side, r + cap), min(side, c + cap)
            tile = staging / f"{r}-{c}.npz"
            if not tile.is_file():
                rb, cb, re, ce = max(0, r-halo), max(0, c-halo), min(side, r1+halo), min(side, c1+halo)
                values = historical_plateau_reference(seed, net, (origin[0]+cb*dx, origin[1]+rb*dx),
                                                      (re-rb, ce-cb), dx, P1_SLOPE_THRESHOLD)
                _atomic_npz(tile, **{f"a{i}": value[r-rb:r1-rb,c-cb:c1-cb] for i, value in enumerate(values)})
            with np.load(tile, allow_pickle=False) as saved:
                for i, whole in enumerate(fields):
                    whole[r:r1, c:c1] = saved[f"a{i}"]
            if progress:
                progress(f"B2 reference tile {r//cap+1},{c//cap+1}")
    raw, eligible, land = fields
    ids, _ = ndi.label(raw)
    cut = np.bincount(ids.ravel()) * dx**2 / 1e6 < FRACTAL_DEFAULTS["plateau_min_km2"]
    labels, _ = ndi.label(raw & ~cut[ids])
    del ids
    warped, audit = warp_labels(labels, eligible, seed, origin, dx, ATLAS_STRENGTH)
    del labels
    _atomic_npz(path, algorithm=np.asarray(ALGORITHM), world_seed=seed, origin_m=origin, spacing_m=dx,
                labels=warped, inside_m=edge_distance(warped, dx), land=land, strength=ATLAS_STRENGTH,
                clipped=np.asarray(audit["clipped"], dtype="i4"),
                adjusted=np.asarray(audit["adjusted"], dtype="i4"),
                unchanged=np.asarray(audit["unchanged"], dtype="i4"))
    return path


@lru_cache(maxsize=1)
def load_atlas(path):
    return PlateauAtlas.load(path)


def build_construction(seed, origin, shape, dx, *, domain=PlanningDomain(), cache_dir=None,
                       use_plateau_atlas=False, atlas_path_override=None, hotspot_outline_fractal=False,
                       plateau_outline_fractal=False, plateau_b3a=False, plateau_b3b=False, progress=None):
    """Shared M1/P2 forcing; both switches off follows the legacy b3 path."""
    from .regional_orogen_relief import window_inputs_fractal
    from .pyramid_orogen_network import tectonic_orogen_network, PLATE_WARP
    from .pyramid_p2_broad_orogen import build_region_broad

    if plateau_outline_fractal and (use_plateau_atlas or atlas_path_override):
        raise ValueError("Select only one P1 plateau candidate")
    if plateau_b3b and not plateau_b3a:
        raise ValueError("B3b requires the fine B3a outline")
    if plateau_b3a and not (use_plateau_atlas or atlas_path_override):
        raise ValueError("B3a requires the b4 plateau atlas")
    atlas = None
    if use_plateau_atlas or atlas_path_override:
        path = (Path(atlas_path_override) if atlas_path_override else
                prepare_plateau_atlas(seed, domain, cache_dir, progress))
        if plateau_b3a:
            from .plateau_b3 import prepare_b3_atlas
            path = prepare_b3_atlas(path, rim_variation=plateau_b3b, progress=progress)
        atlas = load_atlas(path.resolve())
    end = tuple(o + (n - 1) * dx for o, n in zip(origin, shape[::-1]))
    net, _, _ = tectonic_orogen_network(seed, (*origin, *end), plate_warp=PLATE_WARP)
    hist = window_inputs_fractal(seed, net, origin, shape, dx, P1_SLOPE_THRESHOLD, pointwise_rows=64)
    historical = dict(floor=hist["base"].astype(np.float32), land=hist["land"],
                      uplift=hist["uplift"].astype(np.float32), rock=hist["erodibility"].astype(np.float32))
    changed_plateau = plateau_outline_fractal or atlas is not None
    if changed_plateau:
        changed = window_inputs_fractal(seed, net, origin, shape, dx, P1_SLOPE_THRESHOLD,
                                        pointwise_rows=64, plateau_outline_fractal=plateau_outline_fractal,
                                        plateau_atlas=atlas, atlas_native_coast=atlas is not None)
        uplift_delta = changed["uplift"].astype("f4") - historical["uplift"]
        rock_ratio = changed["erodibility"].astype("f4") / historical["rock"]
        historical["floor"] = changed["base"].astype("f4")
        if atlas is not None:
            historical["land"] = changed["land"]
        del changed
    del hist, net
    if not historical["land"].any():
        raise ValueError(
            f"no land in this window (seed {seed}, origin {origin[0]:.0f}, {origin[1]:.0f} m): pick another origin, "
            "or omit the origin to let mountain_region search for a mountain window")
    if progress:
        progress("P1 forcing")
    fields, report = build_region_broad(seed, origin, shape, dx, historical,
                                        hotspot_outline_fractal=hotspot_outline_fractal)
    if changed_plateau:
        fields["uplift"] = np.maximum(fields["uplift"] + uplift_delta, 0.)
        fields["rock"] *= rock_ratio
    return fields, report
