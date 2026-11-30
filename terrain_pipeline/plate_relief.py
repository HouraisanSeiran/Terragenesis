"""Deterministic plate-contact kinematics and game relief fields on the skeleton grid.

X is periodic; Z ends at the map edges. Strain here is a relative-motion proxy,
with a seeded deformation width, rather than a solved mechanical stress tensor.
"""
from dataclasses import dataclass

import numpy as np
from scipy import ndimage

from .world_config import derive_subseed

MODE = ('nearest', 'wrap')
INTERIOR_RELIEF = {'interior-mixed': (.26, 1_400.), 'interior-rich': (-.10, 1_850.)}
INLAND_LANDFORMS_VERSION = 'hills-and-plateaus-v2'
INLAND_LANDFORMS_PURPOSE = 'continental-relief/hills-and-plateaus-v1'


@dataclass(frozen=True)
class Contact:
    pair: tuple[int, int]
    mask: np.ndarray
    local: np.ndarray
    regional: np.ndarray
    speed_m_per_step: float


def contacts(plate_id, velocities, cell_m):
    """Yield the signed local and regional normal-motion ratio for each contact."""
    pid = np.asarray(plate_id)
    nz, nx = pid.shape
    lon = np.stack([pid.ravel(), np.roll(pid, -1, axis=1).ravel()], axis=1)
    lat = np.stack([pid[:-1].ravel(), pid[1:].ravel()], axis=1)
    pairs = np.unique(np.sort(np.concatenate([lon, lat]), axis=1), axis=0)

    def neighbors(a):
        n = np.roll(a, -1, axis=1) | np.roll(a, 1, axis=1)
        n[1:] |= a[:-1]
        n[:-1] |= a[1:]
        return n

    for a, b in pairs:
        if a == b:
            continue
        v = np.asarray(velocities[a]) - np.asarray(velocities[b])
        speed = float(np.hypot(*v))
        if speed <= 1e-9:
            continue
        ia, ib = pid == a, pid == b
        mask = (ia & neighbors(ib)) | (ib & neighbors(ia))
        field = ib.astype(np.float64) - ia

        def approach(sigma):
            smooth = ndimage.gaussian_filter(field, sigma, mode=MODE)
            dx = (np.roll(smooth, -1, axis=1) - np.roll(smooth, 1, axis=1)) * 0.5
            dz = np.gradient(smooth, axis=0) if nz > 1 else np.zeros_like(smooth)
            return (v[0] * dx + v[1] * dz) / np.maximum(np.hypot(dx, dz) * speed, 1e-9)

        local = approach(2.)
        regional = approach(float(np.clip(420_000 / cell_m, 3., 6.)))
        yield Contact((int(a), int(b)), mask, local, regional, speed)


def nearest(mask):
    """Distance and nearest source indices, with longitude wrapped."""
    cols = mask.shape[1]
    padded = np.tile(mask, (1, 3))
    dist, where = ndimage.distance_transform_edt(~padded, return_indices=True)
    return dist[:, cols:2*cols], (where[0, :, cols:2*cols], where[1, :, cols:2*cols] % cols)


def regional_scale(shape, cell_m):
    return float(np.clip(np.sqrt(max(shape) * cell_m / 40_000_000.), .18, 1.25))


def _patches(shape, rng, length_cells):
    # Blur seeded white noise, then normalize to a signed field with no hard patch boundaries.
    field = ndimage.gaussian_filter(rng.standard_normal(shape), max(0.55, length_cells), mode=MODE)
    return np.tanh((field - field.mean()) / max(float(field.std()), 1e-9))


def _contact_patches(shape, cell_m, scale, world_seed, pair):
    rng = np.random.default_rng([derive_subseed(world_seed, 'plate-relief-v2'), *pair])
    noise = _patches(shape, rng, 270_000. * scale / cell_m)
    long_wave = _patches(shape, rng, 590_000. * scale / cell_m)
    return rng, noise, long_wave


def regional_fields(plate_id, velocities, land, thickness, cell_m, world_seed, plate_contacts):
    """Build per-cell landward compression and rift incision from plate contacts.

    Uses smooth seeded width and strength modulation per pair. Fields are on the
    original skeleton grid. Rift depth is the desired cut before available relief
    and frozen island protection are applied by the terrain builder.
    """
    shape = land.shape
    uplift = np.zeros(shape, np.float32)
    rift = np.zeros(shape, np.float32)
    boundary = np.zeros(shape, bool)
    scale = regional_scale(shape, cell_m)
    speeds = np.max(np.linalg.norm(velocities[:, None, :] - velocities[None, :, :], axis=2))
    for c in plate_contacts:
        boundary |= c.mask
        toward = c.regional
        compression = c.mask & (toward > .10) & (c.local > -.20)
        extension = c.mask & (toward < -.34) & (c.local < -.12)
        if not (compression.any() or extension.any()):
            continue
        rng, noise, long_wave = _contact_patches(shape, cell_m, scale, world_seed, c.pair)
        speed = np.sqrt(c.speed_m_per_step / speeds)
        a, b = c.pair
        plate_side = (plate_id == a) | (plate_id == b)
        if compression.any():
            dist, src = nearest(compression)
            width = rng.uniform(1_020_000., 1_920_000.) * scale * (1. + .38 * long_wave[src])
            strain = np.clip(toward[src], 0., 1.) * (.78 + .22 * noise[src]) * speed
            decay = np.maximum(1. - dist * cell_m / width, 0.)
            thick = .80 + .40 * np.clip((thickness - 30_000.) / 20_000., 0., 1.)
            np.maximum(uplift, strain * decay * thick * plate_side * land, out=uplift)
        if extension.any():
            dist, src = nearest(extension)
            width = max(cell_m, rng.uniform(90_000., 220_000.) * scale) * (1. + .42 * noise[src])
            # A wandering floor and variable-on-strike subsidence, vanishing at the edge.
            radius = np.abs(dist * cell_m - .20 * width * (long_wave + 1.)) / width
            section = np.maximum(1. - radius**2, 0.)**2
            depth = 860. * np.clip((-toward[src] - .28) / .72, 0., 1.) * speed
            depth *= (.68 + .32 * noise[src])
            np.maximum(rift, depth * section * land * plate_side, out=rift)
    if land.all():
        coastal = np.ones(shape, dtype=bool)
    elif land.any():
        coast_dist, _ = nearest(~land)
        coastal = coast_dist > 2.
    else:
        coastal = land
    rift *= coastal
    return uplift, rift, boundary


def rift_flank_support(plate_id, land, cell_m, world_seed, plate_contacts):
    """Smooth relative support for shoulder relief on either side of an extending contact."""
    support = np.zeros(land.shape, np.float32)
    if not land.any():
        return support
    scale = regional_scale(land.shape, cell_m)
    for c in plate_contacts:
        extension = c.mask & (c.regional < -.34) & (c.local < -.12)
        if not extension.any():
            continue
        _, patch, long_wave = _contact_patches(land.shape, cell_m, scale, world_seed, c.pair)
        distance, src = nearest(extension)
        reach = max(1_160_000. * scale, 8. * cell_m) * (1. + .38 * long_wave[src])
        across = np.clip((reach - distance * cell_m) / (.55 * reach), 0., 1.)
        strain = np.clip((-c.regional[src] - .24) / .76, 0., 1.)
        strength = (.40 + .60 * strain) * (.57 + .40 * patch[src])
        sides = (plate_id == c.pair[0]) | (plate_id == c.pair[1])
        np.maximum(support, strength * across * sides, out=support)
    if not land.all():
        coast_distance, _ = nearest(~land)
        support *= (.40 + .60 * np.clip(coast_distance / 4., 0., 1.)) * land
    return support


def sample_relief_field(depth, shape, spacing_m, skeleton_spacing_m, *, periodic_x):
    """Linear cell-centre resampling, with no wrap across latitude edges."""
    ratio = spacing_m / skeleton_spacing_m
    x = (np.arange(shape[1])[None, :] + .5) * ratio - .5
    source = np.asarray(depth)
    if periodic_x:
        source = np.pad(source, ((0, 0), (1, 1)), mode='wrap')
        x += 1.
    out = np.empty(shape, dtype=np.float32)
    for first in range(0, shape[0], 128):
        last = min(first + 128, shape[0])
        z = (np.arange(first, last)[:, None] + .5) * ratio - .5
        out[first:last] = ndimage.map_coordinates(source, np.broadcast_arrays(z, x), order=1, mode='nearest')
    return out


sample_rift_depth = sample_relief_field


def inland_relief_record(relief, cell_m, distribution):
    return dict(distribution=distribution, noise_coordinate_stretch=max(1., cell_m / 1_600.),
                model='independent procedural mountains (regional shape)', native_gullies=False,
                cells_over_300_m=int(np.count_nonzero(relief > 300.)), peak_added_m=float(relief.max()))


def inland_provinces(land, belt, rift, cell_m, origin_xz_m, world_seed, distribution):
    """Build continental hill and massif relief outside the active mountain belts."""
    from .mountain_forms import MountainConfig, sample_procedural_height

    threshold, amplitude_m = INTERIOR_RELIEF[distribution]
    scope = regional_scale(land.shape, cell_m)
    rng = np.random.default_rng(derive_subseed(world_seed, 'continental-relief/provinces'))

    def ramp(t):
        u = np.clip(t, 0., 1.)
        return u * u * (3. - 2. * u)

    provinces = _patches(land.shape, rng, 780_000. * scope / cell_m)
    weight = ramp((provinces - threshold) / .63) * land
    if not land.all():
        dist = nearest(~land)[0]
        weight *= ramp((dist - 2.) / max(2., 195_000. * scope / cell_m))
    occupied = belt | (rift > 95.) if rift is not None else belt
    if occupied.any():
        away = nearest(occupied)[0]
        weight *= ramp((away - 1.) / max(1.5, 210_000. * scope / cell_m))

    # Scale only the horizontal noise coordinates. Four cell-interior samples
    # average the regional shape; the native fine gully stage is not resolved here.
    stretch = max(1., cell_m / 1_600.)
    config = MountainConfig(world_seed=world_seed, detail_strength=0.)
    relief = np.zeros(land.shape, np.float32)
    rows, cols = np.nonzero(weight > 0.)
    for first in range(0, len(rows), 65_536):
        r, c = rows[first:first + 65_536], cols[first:first + 65_536]
        sample = np.zeros(len(r))
        for dx, dz in ((.25, .25), (.25, .75), (.75, .25), (.75, .75)):
            cols_from_west = c + dx
            x = (origin_xz_m[0] + cols_from_west * cell_m) / stretch
            z = (origin_xz_m[1] + (r + dz) * cell_m) / stretch
            h = sample_procedural_height(x, z, config)
            edge_width = min(5., land.shape[1] / 2.)
            seam = .5 * ramp(1. - np.minimum(cols_from_west, land.shape[1] - cols_from_west) / edge_width)
            near_seam = seam > 0.
            if near_seam.any():
                shift = np.where(cols_from_west[near_seam] < edge_width, 1., -1.)
                wrapped = x[near_seam] + shift * land.shape[1] * cell_m / stretch
                opposite = sample_procedural_height(wrapped, z[near_seam], config)
                h[near_seam] += seam[near_seam] * (opposite - h[near_seam])
            sample += h
        shape = np.clip((sample * .25 - 350.) / 1_700., 0., 1.30)
        relief[r, c] = amplitude_m * weight[r, c] * shape
    return relief, inland_relief_record(relief, cell_m, distribution)


def incise_rifts(bed, depth, dry, *, minimum_m):
    """Cut valleys while keeping dry cells dry and leaving water untouched."""
    available = np.maximum(bed - minimum_m, 0.)
    cut = np.minimum(depth, .72 * available)
    return np.where(dry, bed - cut, bed)


def inland_landforms(bed, dry, mountain, rift, spacing_m, world_seed, distribution, *, periodic_x):
    """Regional uplands and rolling country on the playable terrain grid, before erosion."""
    mode = MODE if periodic_x else ('nearest', 'nearest')
    scale = regional_scale(dry.shape, spacing_m)
    seed = derive_subseed(world_seed, INLAND_LANDFORMS_PURPOSE)
    rng = np.random.default_rng(seed)
    rich = distribution == 'interior-rich'

    def smooth(t):
        t = np.clip(t, 0., 1.)
        return t * t * (3. - 2. * t)

    def noise(length_km):
        sigma = max(.85, length_km * 1_000. * scale / spacing_m)
        a = ndimage.gaussian_filter(rng.standard_normal(dry.shape), sigma, mode=mode)
        return np.tanh((a - a.mean()) / max(float(a.std()), 1e-9))

    def inland_of(mask, width_m):
        if not mask.any():
            return 1.
        distance = nearest(mask)[0] if periodic_x else ndimage.distance_transform_edt(~mask)
        return smooth((distance - 1.) / max(1.5, width_m * scale / spacing_m))

    coast = inland_of(~dry, 260_000.)
    outside_belts = inland_of(mountain, 220_000.)
    outside_rifts = 1. - smooth((rift - 30.) / 125.)
    # Tall pre-existing massifs have their own relief; leave the summits alone.
    room = 1. - smooth((bed - 1_550.) / 800.)
    support = dry * coast * outside_belts * outside_rifts * room

    # Broad raised surfaces: wide interior tops, transitional scarps with broken edges,
    # and gentle warping instead of a constant height plane or an isolated conical peak.
    region = .81 * noise(560.) + .19 * noise(215.)
    plateau_extent = smooth((region - (.25 if rich else .42)) / .44)
    plateau_top = 1_525. + 210. * noise(630.)
    plateau = support * plateau_extent * np.clip(plateau_top - bed, 0., 1_420.)

    # Broad open plains survive in the lowest activity areas. Two wavelengths
    # resolve rounded interfluves and valleys even on the coarse terrain grid.
    hill_country = smooth((noise(570.) + (.48 if rich else .30)) / 1.06)
    rolls = .69 * noise(110.) + .31 * noise(56.)
    subdued_tops = 1. - .76 * plateau_extent
    hills = support * hill_country * subdued_tops * (410. if rich else 345.) * (.50 + .50 * rolls)
    record = dict(algorithm=INLAND_LANDFORMS_VERSION, subseed=seed,
                  hill_cells_over_100_m=int(np.count_nonzero(hills > 100.)),
                  plateau_cells_over_350_m=int(np.count_nonzero(plateau > 350.)),
                  peak_hill_addition_m=float(hills.max()), peak_plateau_addition_m=float(plateau.max()))
    return (hills + plateau).astype(np.float32), record
