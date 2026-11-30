"""Candidate tectonic initial surface on an anchored 24 km plate lattice.

Inputs are point samples in (z, x) raster order, with origins in (x, z)
metres. Generate the coarse mesh once and sample it at any pyramid spacing.
For local builds, allow 1,500 km of source padding beyond the requested
output; this also isolates the periodic longitude of the contact solver.
"""
from dataclasses import dataclass, fields

import numpy as np
from scipy import ndimage

from .analytic_uplift_relief import value_noise
from .plate_relief import contacts
from .world_config import derive_subseed

ALGORITHM_ID = 'pyramid-tectonics-v1'
CELL_M = 24_000.0
CONVERGENCE_REFERENCE_M_PER_STEP = 2_000.0  # Opposing regional macro plate velocities.
COMPRESSION_STEPS = 70.0
CRUST_ACCOMMODATION = .20
HOTSPOT_TILE_M = 3_850_000.0
HOTSPOT_MAX_RADIUS_M = 800_000.0


@dataclass(frozen=True)
class TectonicSample:
    """Crust in km, elevations in m (rift_m <= 0), hard/fast support in [0, 1]."""

    thickness_km: np.ndarray
    isostasy_m: np.ndarray
    mantle_uplift_m: np.ndarray
    hotspot_uplift_m: np.ndarray
    rift_m: np.ndarray
    hard_cap: np.ndarray
    fast_subduction: np.ndarray


@dataclass(frozen=True)
class TectonicField:
    """Fixed-grid field; finer windows use bilinear interpolation in world space."""

    first_xz_m: tuple[float, float]
    cell_m: float
    grid: TectonicSample

    def sample(self, first_xz_m, shape, spacing_m):
        """Return field samples; at the mesh perimeter, extend edge values."""
        if not np.isfinite(spacing_m) or spacing_m <= 0 or not np.isfinite(first_xz_m).all():
            raise ValueError('tectonic sampling requires a finite origin and positive spacing')
        if len(shape) != 2 or min(shape) < 1:
            raise ValueError('tectonic sampling requires a nonempty (z, x) shape')
        nz, nx = shape
        x = (first_xz_m[0] + np.arange(nx) * spacing_m - self.first_xz_m[0]) / self.cell_m
        z = (first_xz_m[1] + np.arange(nz) * spacing_m - self.first_xz_m[1]) / self.cell_m
        samples = [np.empty(shape, np.float32) for _ in fields(self.grid)]
        source = [getattr(self.grid, field.name) for field in fields(self.grid)]
        for first in range(0, nz, 64):
            last = min(first + 64, nz)
            coords = np.broadcast_arrays(z[first:last, None], x[None, :])
            for raster, out in zip(source, samples):
                ndimage.map_coordinates(raster, coords, output=out[first:last],
                                        order=1, mode='nearest', prefilter=False)
        return TectonicSample(*samples)


def _ramp(value):
    u = np.clip(value, 0., 1.)
    return u * u * (3. - 2. * u)


def _distance_m(mask, cell_m):
    if not mask.any():
        return np.full(mask.shape, np.inf)
    return ndimage.distance_transform_edt(~mask, sampling=cell_m)


def _contacts(plate_id, velocities, land, cell_m):
    shape = plate_id.shape
    thickening = np.zeros(shape, np.float32)
    rift_depth = np.zeros(shape, np.float32)
    fast_subduction = np.zeros(shape, np.float32)
    # Mantle eligibility uses even stationary and transform boundaries.
    boundary = np.zeros(shape, bool)
    for axis in (0, 1):
        front = [slice(None), slice(None)]
        back = front.copy()
        front[axis] = slice(None, -1)
        back[axis] = slice(1, None)
        pair_boundary = plate_id[tuple(front)] != plate_id[tuple(back)]
        boundary[tuple(front)] |= pair_boundary
        boundary[tuple(back)] |= pair_boundary

    for contact in contacts(plate_id, velocities, cell_m):
        a, b = contact.pair
        local = contact.local
        regional = contact.regional
        mask = contact.mask & boundary
        mask[:, [0, -1]] = False
        # The regional normal controls speed, while local motion suppresses
        # cusps with the opposite sign. Convert relative speed to normal speed.
        compression = mask & (regional > .10) & (local > -.20)
        extension = mask & (regional < -.34) & (local < -.12)
        if not (compression.any() or extension.any()):
            continue
        relative_speed = contact.speed_m_per_step
        # For land-land collisions, deterministic polarity follows the velocity
        # vectors, independent of tile order and window-local plate numbers.
        collision_upper = max((a, b), key=lambda plate: tuple(velocities[plate]))
        for upper, opposite in ((a, b), (b, a)):
            land_side = (plate_id == upper) & land
            if not (contact.mask & land_side).any():
                continue
            other = plate_id == opposite
            # Classify from the immediately adjacent other plate; one-cell
            # faces touching a continental coast favor the collisional case.
            other_land = ndimage.binary_dilation(other & land)
            other_ocean = ndimage.binary_dilation(other & ~land)
            subduction = other_ocean & ~other_land
            selected = compression & land_side & (subduction | (other_land & (upper == collision_upper)))
            if selected.any():
                distance, src = ndimage.distance_transform_edt(
                    ~selected, sampling=cell_m, return_indices=True)
                src = tuple(src)
                speed = relative_speed * np.maximum(regional[src], 0.)
                strength = np.clip(speed / CONVERGENCE_REFERENCE_M_PER_STEP, 0., 1.)
                slab = subduction[src]
                width_m = np.where(slab, 300_000. + 100_000. * strength,
                                   600_000. + 400_000. * strength)
                decay = _ramp(1. - distance / width_m) * land_side
                added_km = speed * (COMPRESSION_STEPS * CRUST_ACCOMMODATION / 1_000.) * decay
                np.maximum(thickening, added_km, out=thickening)
                fast = _ramp((strength - .45) / .30) * slab * decay
                np.maximum(fast_subduction, fast, out=fast_subduction)

            selected = extension & land_side & other_land
            if selected.any():
                distance, src = ndimage.distance_transform_edt(
                    ~selected, sampling=cell_m, return_indices=True)
                speed = -relative_speed * regional[tuple(src)]
                strength = np.clip(speed / CONVERGENCE_REFERENCE_M_PER_STEP, 0., 1.)
                width_m = 60_000. + 60_000. * strength
                cut = 900. * strength * _ramp(1. - distance / width_m) * land_side
                np.maximum(rift_depth, cut, out=rift_depth)
    return thickening, rift_depth, fast_subduction, boundary


def _hotspots(world_seed, x, z, land, coast_distance_m):
    shape = land.shape
    uplift = np.zeros(shape, np.float32)
    cap = np.zeros(shape, np.float32)
    seed = derive_subseed(world_seed, 'pyramid-tectonics/hotspots')
    ix0 = int(np.floor((x[0] - HOTSPOT_MAX_RADIUS_M) / HOTSPOT_TILE_M))
    iz0 = int(np.floor((z[0] - HOTSPOT_MAX_RADIUS_M) / HOTSPOT_TILE_M))
    ix1 = int(np.floor((x[-1] + HOTSPOT_MAX_RADIUS_M) / HOTSPOT_TILE_M))
    iz1 = int(np.floor((z[-1] + HOTSPOT_MAX_RADIUS_M) / HOTSPOT_TILE_M))
    for iz in range(iz0, iz1 + 1):
        for ix in range(ix0, ix1 + 1):
            rng = np.random.default_rng([seed, ix % (2**32), iz % (2**32)])
            dx, dz = rng.random(2)
            cx, cz = (ix + dx) * HOTSPOT_TILE_M, (iz + dz) * HOTSPOT_TILE_M
            radius_m = rng.uniform(300_000., HOTSPOT_MAX_RADIUS_M)
            col = int(np.floor((cx - x[0]) / CELL_M + .5))
            row = int(np.floor((cz - z[0]) / CELL_M + .5))
            if not (0 <= row < len(z) and 0 <= col < len(x) and land[row, col]):
                continue
            reach_m = min(HOTSPOT_MAX_RADIUS_M, 1.10 * radius_m)
            sx = slice(*x.searchsorted([cx - reach_m, cx + reach_m]))
            sz = slice(*z.searchsorted([cz - reach_m, cz + reach_m]))
            xx, zz = np.meshgrid(x[sx], z[sz])
            dist_m = np.hypot(xx - cx, zz - cz)
            rim_warp = .075 * value_noise(xx, zz, 160_000., world_seed, 'pyramid-hotspot-rim')
            rim_warp += .025 * value_noise(xx, zz, 54_000., world_seed, 'pyramid-hotspot-rim-detail')
            rim_radius_m = np.clip(radius_m * (1. + rim_warp), 300_000., HOTSPOT_MAX_RADIUS_M)
            rim = _ramp((1. - dist_m / rim_radius_m) / .22)
            rim *= _ramp(coast_distance_m[sz, sx] / 96_000.) * land[sz, sx]
            np.maximum(cap[sz, sx], rim, out=cap[sz, sx])
            np.maximum(uplift[sz, sx], rng.uniform(900., 1_550.) * rim, out=uplift[sz, sx])
    return uplift, cap


def build_tectonic_field(world_seed, first_xz_m, plate_id, velocities, land, thickness_km, *, cell_m=CELL_M):
    """Build on the 24 km mesh; velocities are (x, z) metres per model step.

    Supply the same world-anchored mesh for adjacent windows. The input
    thickness is the undeformed crust in km (usually 35 on land, 7 at sea).
    """
    pid = np.asarray(plate_id)
    v = np.asarray(velocities)
    land = np.asarray(land, dtype=bool)
    thickness = np.asarray(thickness_km, dtype=np.float32)
    if cell_m != CELL_M or len(first_xz_m) != 2 or not np.isfinite(first_xz_m).all():
        raise ValueError('tectonic fields require a finite origin and the fixed 24 km plate mesh')
    if pid.ndim != 2 or min(pid.shape) < 2 or land.shape != pid.shape or thickness.shape != pid.shape:
        raise ValueError('tectonic inputs must share a (z, x) plate grid at least 2 cells per axis')
    if (not np.issubdtype(pid.dtype, np.integer) or v.ndim != 2 or v.shape[1] != 2
            or pid.min() < 0 or pid.max() >= len(v) or not np.isfinite(v).all()):
        raise ValueError('every plate needs a finite (x, z) velocity vector')
    if not np.isfinite(thickness).all() or np.any(thickness <= 0.):
        raise ValueError('undeformed crust thickness must be positive and finite')

    added_km, rift_depth, fast, boundary = _contacts(pid, v, land, cell_m)
    thickness = thickness + added_km
    isostasy_m = np.maximum(thickness - 35., 0.) * 150. * land
    coast_distance_m = _distance_m(~land, cell_m)
    rift_depth *= _ramp((coast_distance_m - cell_m) / 72_000.) * land
    interior = _ramp((_distance_m(boundary, cell_m) - 400_000.) / 500_000.)
    interior *= _ramp((coast_distance_m - 120_000.) / 240_000.) * land
    x = first_xz_m[0] + np.arange(pid.shape[1]) * cell_m
    z = first_xz_m[1] + np.arange(pid.shape[0]) * cell_m
    xx, zz = np.meshgrid(x, z)
    mantle_noise = .65 * value_noise(xx, zz, 2_750_000., world_seed, 'pyramid-mantle-long')
    mantle_noise += .35 * value_noise(xx, zz, 1_650_000., world_seed, 'pyramid-mantle-short')
    mantle_uplift = (1_200. * _ramp((mantle_noise - .10) / .65) * interior).astype(np.float32)
    hotspot_uplift, hard_cap = _hotspots(world_seed, x, z, land, coast_distance_m)
    grid = TectonicSample(thickness, isostasy_m, mantle_uplift, hotspot_uplift, -rift_depth, hard_cap, fast)
    return TectonicField(tuple(first_xz_m), cell_m, grid)
