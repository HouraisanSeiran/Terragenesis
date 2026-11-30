"""Offline shaping rules for an X-facing rockwall on a local XYZ lattice."""

import numpy as np
from scipy.ndimage import distance_transform_edt, gaussian_filter1d, map_coordinates

from .rockwall_slabs import SlabPreset, bed_slabs, blend_rockwall_crest, stamp_slabs

ALGORITHM_VERSION = "rockwall-reference-styles-1"
STYLES = ("mixed-blocks", "rounded-shoulder", "cross-joints", "basalt-columns", "swept-bedding")


def _fade(value):
    t = np.clip(value, 0., 1.)
    return t * t * (3. - 2. * t)


def _crest_guide(base, line, x_bounds, y_bounds, z_bounds):
    x, y = np.meshgrid(line[:-1], line, indexing="ij")
    crossing = (base[:-1] > 0.) & (base[1:] <= 0.)
    dx, dy, _ = np.gradient(base)
    steep = -dx[:-1] > 1.1 * np.abs(dy[:-1])
    area = (x >= x_bounds[0]) & (x <= x_bounds[1]) & (y >= y_bounds[0]) & (y <= y_bounds[1])
    guide = np.full((len(line), 2), np.nan)
    for iz in np.flatnonzero((line >= z_bounds[0]) & (line <= z_bounds[1])):
        xs, ys = np.nonzero(crossing[:, :, iz] & steep[:, :, iz] & area)
        if len(ys):
            index = np.lexsort((-xs, ys))[-1]
            ix, iy = xs[index], ys[index]
            a, b = base[ix:ix + 2, iy, iz]
            guide[iz] = (line[ix] + (line[1] - line[0]) * a / (a - b), line[iy])
    return guide


def _x_displace(base, offset, envelope, spacing_m):
    x, y, z = np.ogrid[tuple(slice(n) for n in base.shape)]
    coords = np.broadcast_arrays(x - offset * envelope / spacing_m, y, z)
    displaced = map_coordinates(base, coords, order=1, mode="nearest")
    return np.where(envelope > 0., displaced, base)


def _cross_joints(y, z, y_min, y_max, z_min, z_max, rng, *, vertical_only=False):
    bed = y - .27 * np.sin(.66 * z) + .08 * (z - (z_min + z_max) / 2.)
    incision = np.zeros(bed.shape)
    level = y_min + .35
    while level < y_max:
        width = rng.uniform(.17, .48)
        depth = rng.uniform(.26, .86)
        along = .68 + .32 * np.sin(.53 * z + rng.uniform(0., 2. * np.pi))
        if not vertical_only:
            np.maximum(incision, depth * along * _fade(1. - np.abs(bed - level) / width), out=incision)
        level += rng.uniform(.72, 1.68)
    position = z_min + .7
    while position < z_max:
        start = rng.uniform(y_min - 1.7, y_min + 3.)
        end = min(y_max + 1.5, start + rng.uniform(3.2, 9.4))
        centre = position + rng.uniform(-.21, .21) * (y - start) + .18 * np.sin(1.21 * y)
        run = _fade((y - start) / .65) * _fade((end - y) / .8)
        width = rng.uniform(.2, .49)
        depth = rng.uniform(.62, 1.28)
        relief = depth * run * _fade(1. - np.abs(z - centre) / width)
        np.maximum(incision, relief, out=incision)
        position += rng.uniform(1.2, 3.15)
    return incision


def compose_mixed_wall(raw_inlay, crest_xy_by_z_m, *, spacing_m, seed, frame_m, protected_xz,
                       x_bounds, y_bounds, z_bounds):
    """Test a broader shoulder and shallow, discontinuous vertical joints on mixed blocks."""
    shoulder = blend_rockwall_crest(raw_inlay, spacing_m, crest_xy_by_z_m,
                                    frame_m=frame_m, protected_xz=protected_xz,
                                    sigma_m=.68, across_m=3.1, vertical_m=2.6)
    x, y, z = (axis * spacing_m for axis in np.ogrid[tuple(slice(n) for n in raw_inlay.shape)])
    x_min, x_max = x_bounds
    y_min, y_max = y_bounds
    z_min, z_max = z_bounds
    z_centre = (z_min + z_max) / 2.
    cut = _cross_joints(y, z, y_min, y_max, z_min, z_max, np.random.default_rng(seed), vertical_only=True)
    # Keep the joints sparse and off the shoulder, and combine by subtraction only.
    exposure = np.maximum(np.exp(-((z - z_centre + 2.9) / 1.75)**2),
                          .84 * np.exp(-((z - z_centre - 2.4) / 1.75)**2))
    weight = _fade((x - x_min) / 2.) * _fade((x_max - x) / 2.)
    weight = weight * _fade((y - y_min) / 1.5) * _fade((y_max - 1.4 - y) / 2.)
    weight = weight * _fade((z - z_min) / 2.) * _fade((z_max - z) / 2.)
    clearance = np.minimum(np.minimum(x, (raw_inlay.shape[0] - 1) * spacing_m - x),
                           np.minimum(y, (raw_inlay.shape[1] - 1) * spacing_m - y))
    clearance = np.minimum(clearance, np.minimum(z, (raw_inlay.shape[2] - 1) * spacing_m - z))
    weight *= _fade((clearance - frame_m) / .8)
    if np.any(protected_xz):
        bed_distance = distance_transform_edt(~protected_xz) * spacing_m
        weight *= _fade(bed_distance[:, None, :] / .85)
    shifted = _x_displace(shoulder, .48 * cut * exposure, weight, spacing_m)
    return shoulder, np.maximum(shoulder, shifted)


def _column_field(base, line, x_mid, y_bounds, z_bounds, crest, rng):
    # A staggered, jittered horizontal Voronoi layout gives 5–7 sided rock prisms.
    pitch = 1.43
    lattice_x = np.arange(x_mid - 5. * pitch, x_mid + 6. * pitch, pitch * .89)
    lattice_z = np.arange(z_bounds[0] - 3. * pitch, z_bounds[1] + 3. * pitch, pitch)
    row, col = np.indices((len(lattice_x), len(lattice_z)))
    sites = np.column_stack((lattice_x[row.ravel()], lattice_z[col.ravel()] + .5 * pitch * (row.ravel() % 2)))
    sites += rng.uniform(-.24, .24, sites.shape)
    active = np.flatnonzero((sites[:, 0] > x_mid - 4.) & (sites[:, 0] < x_mid + 4.)
                            & (sites[:, 1] > z_bounds[0] + .55) & (sites[:, 1] < z_bounds[1] - .55))
    # Keep buried column feet inside intact parent rock. Use existing plane and stamp machinery.
    foot = y_bounds[0] - 2.2
    slabs = []
    for index in active:
        site = sites[index]
        ridge = np.interp(site[1], line, crest)
        level = np.clip(.52 + (site[0] - x_mid) * .15, .10, 1.03)
        height = max(.55, min(ridge + .35 - foot, (ridge - foot) * level + rng.uniform(-1.2, 1.12)))
        # A short physical bevel keeps the cap planar even on the tallest columns.
        slabs.extend(bed_slabs(sites, (index,), height_at_anchor_m=foot + height / 2.,
                               bedding_gradient_xz=rng.uniform(-.16, .16, 2), anchor_xz_m=site,
                               preset=SlabPreset(pitch, height, .19, .08)))
    return stamp_slabs(base.shape, line[1] - line[0], slabs)


def shape_rockwall(base, style, *, spacing_m, seed, frame_m, protected_xz, x_bounds, y_bounds, z_bounds):
    """Generate one geometric style inside a local wall window facing negative X.

    Bounds and frame are in local metres. The caller can supply an already
    generated mixed-block inlay; the other four styles use this sampler.
    """
    if style not in STYLES[1:]:
        raise ValueError(f"no sampled wall rule for {style}")
    line = np.arange(len(base)) * spacing_m
    x, y, z = (axis * spacing_m for axis in np.ogrid[tuple(slice(n) for n in base.shape)])
    x_min, x_max = x_bounds
    y_min, y_max = y_bounds
    z_min, z_max = z_bounds
    x_mid, z_mid = np.mean(x_bounds), np.mean(z_bounds)
    guide = _crest_guide(base, line, x_bounds, y_bounds, z_bounds)
    valid = np.isfinite(guide[:, 1])
    if not valid.any():
        raise ValueError("wall style bounds contain no outward steep face")
    crest = gaussian_filter1d(np.interp(line, line[valid], guide[valid, 1]), .65 / spacing_m)
    along = _fade((z - z_min) / 2.0) * _fade((z_max - z) / 2.0)
    across = _fade((x - x_min) / 2.0) * _fade((x_max - x) / 2.2)
    wall_height = _fade((y - y_min) / 1.45) * _fade((crest + 1.7 - y) / 1.25)
    clearance = np.minimum(np.minimum(x, line[-1] - x), np.minimum(y, line[-1] - y))
    clearance = np.minimum(clearance, np.minimum(z, line[-1] - z))
    weight = along * across * wall_height * _fade((clearance - frame_m) / 1.)
    if np.any(protected_xz):
        bed_distance = distance_transform_edt(~protected_xz) * spacing_m
        weight *= _fade(bed_distance[:, None, :] / 1.)

    if style == "rounded-shoulder":
        # One large convex shoulder that curves back above an asymmetric steep face.
        along_ridge = np.clip(1. - ((z - z_mid + 1.05) / 7.7)**2, 0., 1.)
        cap = _fade((y - crest + 3.8) / 4.9)
        offset = 2.55 * cap - 1.65 * along_ridge * (1. - .74 * cap)
        result = _x_displace(base, offset, weight, spacing_m)
        return blend_rockwall_crest(result, spacing_m, guide, frame_m=frame_m,
                                    protected_xz=protected_xz, sigma_m=.97, across_m=3.8, vertical_m=3.4)
    if style == "cross-joints":
        cuts = _cross_joints(y, z, y_min, y_max, z_min, z_max, np.random.default_rng(seed))
        return _x_displace(base, cuts - .44, weight, spacing_m)
    if style == "basalt-columns":
        columns = _column_field(base, line, x_mid, y_bounds, z_bounds, crest, np.random.default_rng(seed))
        cut_back = _x_displace(base, 3.0, weight, spacing_m)
        # Include just the near-wall overlap, blending the cutout into the unmodified slope.
        cut_margin = .28 - 2.8 * weight
        joined = np.minimum(cut_back, np.maximum(columns, cut_margin))
        return cut_back + weight * (joined - cut_back)
    # Bend the whole front into a broad trough; keep finer grooves on curved bedding coordinates.
    span = z - z_mid
    trough = np.exp(-((span + .52 * (y - y_min) - 2.4) / 4.15)**2)
    sweep = 2.45 * trough - 1.75 * np.exp(-((span + 2.5 + .30 * (y - y_min)) / 4.1)**2)
    layer = y - 1.05 * np.sin((span + .25 * (y - y_min)) * .42) + .026 * (span + 1.)**2
    rib_fade = _fade((crest - y) / 1.15)
    ribs = rib_fade * (.33 * np.sin(layer * 4.15 + .35 * np.sin(layer * 1.3)) + .07 * np.sin(layer * 8.9))
    return _x_displace(base, sweep + ribs, weight, spacing_m)
