"""K8: long-term climate entry for the 12 km planning layer.

The planning loop evolves terrain on a 12 km mesh. Climate is solved on a 40 km
grid built by aggregating the current 12 km bed, then interpolated back to any
12 km point. Only existing TG functions are used; none are modified.
"""
from __future__ import annotations

import hashlib
import json

import numpy as np
from scipy.ndimage import distance_transform_edt, map_coordinates
from scipy.spatial import cKDTree

PLANNING_CLIMATE_VERSION = 'planning-climate-2'
MACRO_SPACING_M = 40000.
LAND_FRACTION = 0.5
LAND_MIN_BED_M = 1.
SEA_MAX_BED_M = -2.
LAND_WATER_FIELDS = frozenset((
    'monthly_precipitation_mm', 'monthly_pet_mm', 'monthly_runoff_mm',
    'monthly_actual_et_mm', 'monthly_soil_water_mm',
))


def macro_grid(first_xz_m, shape_zx, spacing_m, macro_m=MACRO_SPACING_M):
    """40 km grid covering the 12 km domain with one pad cell on every side."""
    origin = np.asarray(first_xz_m, dtype=np.float64)
    nz, nx = (int(v) for v in shape_zx)
    end = origin + (np.array([nx, nz], dtype=np.float64) - 1.) * float(spacing_m)
    lo = np.floor(origin / macro_m) * macro_m - macro_m
    hi = np.ceil(end / macro_m) * macro_m + macro_m
    count = np.round((hi - lo) / macro_m).astype(int) + 1
    return {'first_xz_m': (float(lo[0]), float(lo[1])), 'shape_zx': (int(count[1]), int(count[0])),
                'spacing_m': float(macro_m)}


def aggregate_to_macro(bed_m, land, first_xz_m, spacing_m, macro):
    """Aggregate a 12 km bed and land mask onto the 40 km grid (nearest-centre cells)."""
    bed_m = np.asarray(bed_m, dtype=np.float64)
    land = np.asarray(land, dtype=bool)
    if bed_m.ndim != 2 or land.shape != bed_m.shape:
        raise ValueError('bed_m and land must share a 2-D shape')
    if not np.isfinite(bed_m).all():
        raise ValueError('bed_m must be finite')
    grid = macro_grid(first_xz_m, bed_m.shape, spacing_m, macro)
    nz, nx = grid['shape_zx']
    lo_x, lo_z = grid['first_xz_m']
    nzs, nxs = bed_m.shape
    x = first_xz_m[0] + np.arange(nxs, dtype=np.float64) * spacing_m
    z = first_xz_m[1] + np.arange(nzs, dtype=np.float64) * spacing_m
    # nearest 40 km node, ties up, counted in world coordinates (lo is a multiple of macro), so a sample's
    # cell never depends on the window (numpy round would send ties to the even index, i.e. by window parity)
    ix = np.clip((np.floor(x / macro + 0.5) - np.rint(lo_x / macro)).astype(int), 0, nx - 1)
    iz = np.clip((np.floor(z / macro + 0.5) - np.rint(lo_z / macro)).astype(int), 0, nz - 1)
    cell_z = np.broadcast_to(iz[:, None], bed_m.shape).ravel()
    cell_x = np.broadcast_to(ix[None, :], bed_m.shape).ravel()
    flat = cell_z * nx + cell_x
    count = np.bincount(flat, minlength=nz * nx).astype(np.float64)
    bed_sum = np.bincount(flat, weights=bed_m.ravel(), minlength=nz * nx)
    land_sum = np.bincount(flat, weights=land.ravel().astype(np.float64), minlength=nz * nx)
    filled = count > 0
    if not filled.any():
        raise ValueError('no 12 km samples fall on the 40 km grid')
    with np.errstate(invalid='ignore', divide='ignore'):
        bed40 = (bed_sum / count).reshape(nz, nx)
        land40 = ((land_sum / count) >= LAND_FRACTION).reshape(nz, nx)
    filled = filled.reshape(nz, nx)
    if not filled.all():
        _, (near_z, near_x) = distance_transform_edt(~filled, return_indices=True)
        bed40 = bed40[near_z, near_x]
        land40 = land40[near_z, near_x]
    bed40 = np.where(land40, np.maximum(bed40, LAND_MIN_BED_M), np.minimum(bed40, SEA_MAX_BED_M))
    return np.asarray(bed40, dtype=np.float64), np.asarray(land40, dtype=bool)


def climate_on_macro(bed40, land40, lo, macro, world_seed, centre_xz_m, settings=None):
    """Routing, game configuration, source and compute_climate on a prepared 40 km grid."""
    from terrain_pipeline.drainage import route
    from terrain_pipeline.pyramid_terrain_levels import raster_perimeter
    from terrain_pipeline.world_climate import game_configuration

    bed40 = np.asarray(bed40, dtype=np.float64)
    land40 = np.asarray(land40, dtype=bool)
    routed = route(bed40, ~land40 | raster_perimeter(land40.shape), macro,
                   origin_world_xz=tuple(lo), world_seed=world_seed)
    options = {'geometry': 'flat-plane', 'center_xz_m': [float(v) for v in centre_xz_m]}
    options.update(settings or {})
    cfg = game_configuration(options)
    identity = hashlib.sha256(bed40.tobytes() + land40.tobytes()).hexdigest()
    source = {'receiver': routed.receiver, 'order': routed.order, 'elevation_m': bed40, 'ocean_mask': ~land40,
                  'first_xz_m': tuple(lo), 'spacing_m': macro, 'world_seed': world_seed, 'source_identity': identity}
    return source, cfg


def _solve(bed40, land40, lo, macro, world_seed, centre_xz_m, settings, diagnostic_directory):
    from terrain_pipeline.world_climate import compute_climate

    source, cfg = climate_on_macro(bed40, land40, lo, macro, world_seed, centre_xz_m, settings)
    climate = compute_climate(source, cfg, diagnostic_directory=diagnostic_directory)
    return climate, cfg


def compute_planning_climate(bed_m, land, first_xz_m, spacing_m, world_seed, *, settings=None,
                             diagnostic_directory=None, centre_xz_m=None):
    """Climate of a bed window; ``centre_xz_m`` (default: the window centre) is the
    flat-plane reference point, so a 960 m window can use its planning domain's centre."""
    bed_m = np.asarray(bed_m, dtype=np.float64)
    land = np.asarray(land, dtype=bool)
    first = tuple(float(v) for v in first_xz_m)
    grid = macro_grid(first, bed_m.shape, spacing_m, MACRO_SPACING_M)
    bed40, land40 = aggregate_to_macro(bed_m, land, first, spacing_m, MACRO_SPACING_M)
    nz, nx = bed_m.shape
    end = np.asarray(first) + (np.array([nx, nz], dtype=np.float64) - 1.) * float(spacing_m)
    centre = (np.asarray(first) + end) / 2. if centre_xz_m is None else np.asarray(centre_xz_m, dtype=np.float64)
    climate, cfg = _solve(bed40, land40, grid['first_xz_m'], MACRO_SPACING_M, world_seed, centre,
                          settings, diagnostic_directory)
    identity_parts = [PLANNING_CLIMATE_VERSION.encode(), bed_m.tobytes(), land.tobytes(),
                      json.dumps({'first_xz_m': first, 'spacing_m': float(spacing_m)}, sort_keys=True).encode(),
                      json.dumps(cfg, sort_keys=True, default=str).encode(), str(int(world_seed)).encode()]
    identity = hashlib.sha256(b'\0'.join(identity_parts)).hexdigest()
    return PlanningClimate(grid, climate['arrays'], climate['metadata'], identity, land40=land40)


class PlanningClimate:
    """40 km climate arrays with bilinear access at 12 km (or any metric) points."""

    def __init__(self, grid, arrays, metadata, identity, *, land40=None):
        self.grid = grid
        self.arrays = {key: np.asarray(value) for key, value in arrays.items()
                       if isinstance(value, np.ndarray) and value.ndim in (2, 3)
                       and np.issubdtype(np.asarray(value).dtype, np.floating)}
        self.metadata = metadata
        self.identity = identity
        self.land40 = None if land40 is None else np.asarray(land40, dtype=bool)
        if self.land40 is not None and any(field.shape[-2:] != self.land40.shape for field in self.arrays.values()):
            raise ValueError('40 km land mask and climate arrays must share a grid')
        self._nearest_land = None

    def _water_stencil(self, coords, target_land):
        """Replacement indices and weights only for land points with a marine corner."""
        if self.land40 is None:
            raise ValueError('Land water sampling needs the 40 km land mask')
        points = np.flatnonzero(target_land)
        row, col = coords[:, points]
        row0 = row.astype(np.intp)
        col0 = col.astype(np.intp)
        row1 = np.minimum(row0 + 1, self.land40.shape[0] - 1)
        col1 = np.minimum(col0 + 1, self.land40.shape[1] - 1)
        rows = np.stack((row0, row0, row1, row1))
        cols = np.stack((col0, col1, col0, col1))
        corner_land = self.land40[rows, cols]
        shore = ~corner_land.all(axis=0)
        points, rows, cols = points[shore], rows[:, shore], cols[:, shore]
        dz, dx = (row - row0)[shore], (col - col0)[shore]
        weights = np.stack(((1-dz)*(1-dx), (1-dz)*dx, dz*(1-dx), dz*dx))
        weights *= corner_land[:, shore]
        total = weights.sum(axis=0)
        supported = total > 0.
        weights[:, supported] /= total[supported]
        if not supported.all():
            if self._nearest_land is None:
                land_nodes = np.argwhere(self.land40)
                if not land_nodes.size:
                    raise ValueError('No 40 km land cell is available for land water sampling')
                self._nearest_land = cKDTree(land_nodes)
            _, nearest = self._nearest_land.query(coords[:, points[~supported]].T)
            nearest_rows, nearest_cols = self._nearest_land.data[nearest].T.astype(np.intp)
            rows[:, ~supported] = nearest_rows
            cols[:, ~supported] = nearest_cols
            weights[0, ~supported] = 1.
        return points, rows, cols, weights

    def at_points(self, key, x_m, z_m, *, land=None):
        field = self.arrays[key]
        x = np.asarray(x_m, dtype=np.float64)
        z = np.asarray(z_m, dtype=np.float64)
        if x.shape != z.shape:
            raise ValueError('x_m and z_m must share a shape')
        lo_x, lo_z = self.grid['first_xz_m']
        macro = self.grid['spacing_m']
        nz, nx = field.shape[-2:]
        if not (np.isfinite(x).all() and np.isfinite(z).all()):
            raise ValueError('points must be finite')
        col = (x - lo_x) / macro
        row = (z - lo_z) / macro
        if col.min(initial=0.) < 0 or row.min(initial=0.) < 0 or col.max(initial=0.) > nx - 1 or row.max(initial=0.) > nz - 1:
            raise ValueError('points lie outside the 40 km climate grid')
        coords = np.stack([row.ravel(), col.ravel()])
        layers = field[np.newaxis] if field.ndim == 2 else field
        sampled = np.array([map_coordinates(layer, coords, order=1, mode='constant', cval=np.nan) for layer in layers])
        if land is not None and key in LAND_WATER_FIELDS:
            target_land = np.asarray(land, dtype=bool)
            if target_land.shape != x.shape:
                raise ValueError('Land mask must match climate sample points')
            points, rows, cols, weights = self._water_stencil(coords, target_land.ravel())
            for layer, output in zip(layers, sampled, strict=True):
                values = layer[rows, cols]
                # Zero weight corners can carry marine-only values such as NaN.
                output[points] = (np.where(weights > 0., values, 0.) * weights).sum(axis=0)
        return sampled.reshape(field.shape[:-2] + x.shape)

    def at_grid(self, key, first_xz_m, shape_zx, spacing_m, *, land=None):
        nz, nx = (int(v) for v in shape_zx)
        x = first_xz_m[0] + np.arange(nx, dtype=np.float64) * spacing_m
        z = first_xz_m[1] + np.arange(nz, dtype=np.float64) * spacing_m
        X, Z = np.meshgrid(x, z)
        return self.at_points(key, X, Z, land=land)
