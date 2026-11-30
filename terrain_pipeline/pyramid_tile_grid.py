"""Fixed metric windows, overlap blending, and conservative raster comparison."""
from dataclasses import dataclass
from math import ceil, isfinite
from operator import index

import numpy as np
from scipy.sparse import csr_matrix


REGION_TILE_M = 2_000_000
DETAIL_TILE_M = 500_000
TILE_HALO_M = 20_000
WORLD_SPACING_M = 24_000
TILE_SIZE_BY_SPACING_M = {
    7_680: REGION_TILE_M,
    1_920: REGION_TILE_M,
    960: DETAIL_TILE_M,
    480: DETAIL_TILE_M,
}


@dataclass(frozen=True)
class GridWindow:
    """Half-open global index bounds; arrays are in (row=z, column=x) order."""

    spacing_m: int
    col_start: int
    row_start: int
    col_stop: int
    row_stop: int

    def __post_init__(self):
        for name in ("spacing_m", "col_start", "row_start", "col_stop", "row_stop"):
            object.__setattr__(self, name, index(getattr(self, name)))
        if self.spacing_m <= 0 or self.col_stop <= self.col_start or self.row_stop <= self.row_start:
            raise ValueError("A grid window needs positive spacing and nonempty index bounds")

    @classmethod
    def from_bounds(cls, spacing_m, bounds_m):
        """Select the global centres inside metric bounds (x0, z0, x1, z1)."""
        spacing_m = index(spacing_m)
        x0, z0, x1, z1 = bounds_m
        if spacing_m <= 0 or not all(isfinite(v) for v in bounds_m) or x0 >= x1 or z0 >= z1:
            raise ValueError("A grid window needs positive spacing and finite, increasing metric bounds")

        def first(coordinate_m):
            if isinstance(coordinate_m, (int, np.integer)):
                # Integer arithmetic preserves exact half-open ownership far from zero.
                return -((spacing_m - 2 * int(coordinate_m)) // (2 * spacing_m))
            return ceil(coordinate_m / spacing_m - 0.5)

        return cls(spacing_m, first(x0), first(z0), first(x1), first(z1))

    @property
    def shape(self):
        return self.row_stop - self.row_start, self.col_stop - self.col_start

    @property
    def first_xz_m(self):
        return (self.col_start + 0.5) * self.spacing_m, (self.row_start + 0.5) * self.spacing_m

    @property
    def x_centers_m(self):
        return (np.arange(self.col_start, self.col_stop) + 0.5) * self.spacing_m

    @property
    def z_centers_m(self):
        return (np.arange(self.row_start, self.row_stop) + 0.5) * self.spacing_m

    @property
    def cell_bounds_m(self):
        """Physical cell edges, which may straddle the originating metric bounds."""
        return tuple(self.spacing_m * v for v in (self.col_start, self.row_start, self.col_stop, self.row_stop))

    def intersection(self, other):
        if self.spacing_m != other.spacing_m:
            raise ValueError("Grid intersection requires the same spacing")
        col_start = max(self.col_start, other.col_start)
        row_start = max(self.row_start, other.row_start)
        col_stop = min(self.col_stop, other.col_stop)
        row_stop = min(self.row_stop, other.row_stop)
        if col_start >= col_stop or row_start >= row_stop:
            return None
        return GridWindow(self.spacing_m, col_start, row_start, col_stop, row_stop)

    def slices_within(self, outer):
        if self.intersection(outer) != self:
            raise ValueError("Grid window is not contained in the outer window")
        return (slice(self.row_start - outer.row_start, self.row_stop - outer.row_start),
                slice(self.col_start - outer.col_start, self.col_stop - outer.col_start))


@dataclass(frozen=True)
class PyramidTile:
    """A region or detail block at a specified P4 resolution."""

    spacing_m: int
    tile_x: int
    tile_z: int

    def __post_init__(self):
        for name in ("spacing_m", "tile_x", "tile_z"):
            object.__setattr__(self, name, index(getattr(self, name)))
        if self.spacing_m not in TILE_SIZE_BY_SPACING_M:
            raise ValueError("Expected a tiled P4 spacing (7680, 1920, 960, or 480 m)")

    @property
    def core_bounds_m(self):
        size_m = TILE_SIZE_BY_SPACING_M[self.spacing_m]
        return (self.tile_x * size_m, self.tile_z * size_m,
                (self.tile_x + 1) * size_m, (self.tile_z + 1) * size_m)

    @property
    def expanded_bounds_m(self):
        x0, z0, x1, z1 = self.core_bounds_m
        return x0 - TILE_HALO_M, z0 - TILE_HALO_M, x1 + TILE_HALO_M, z1 + TILE_HALO_M

    @property
    def core(self):
        return GridWindow.from_bounds(self.spacing_m, self.core_bounds_m)

    @property
    def expanded(self):
        return GridWindow.from_bounds(self.spacing_m, self.expanded_bounds_m)


def tiles_for_window(window):
    """Return tiles whose expanded windows touch the request, in row-major order."""
    size_m = TILE_SIZE_BY_SPACING_M.get(window.spacing_m)
    if size_m is None:
        raise ValueError("Expected a tiled P4 spacing (7680, 1920, 960, or 480 m)")
    x0, z0, x1, z1 = window.cell_bounds_m
    for tile_z in range((z0 - TILE_HALO_M) // size_m, (z1 + TILE_HALO_M) // size_m + 1):
        for tile_x in range((x0 - TILE_HALO_M) // size_m, (x1 + TILE_HALO_M) // size_m + 1):
            tile = PyramidTile(window.spacing_m, tile_x, tile_z)
            if tile.expanded.intersection(window) is not None:
                yield tile


def overlap_weights(tile, window):
    """Separable linear crossfade over each 40 km shared band."""
    if tile.spacing_m != window.spacing_m:
        raise ValueError("Overlap weights require the tile spacing")
    x0, z0, x1, z1 = tile.core_bounds_m

    def ramp(centers_m, lo_m, hi_m):
        distance_m = np.minimum(centers_m - lo_m, hi_m - centers_m)
        return np.clip((distance_m + TILE_HALO_M) / (2 * TILE_HALO_M), 0.0, 1.0)

    return ramp(window.z_centers_m, z0, z1)[:, None] * ramp(window.x_centers_m, x0, x1)


def _continuous(values, window):
    values = np.asarray(values)
    if values.shape != window.shape or values.dtype.kind != "f" or not np.isfinite(values).all():
        raise ValueError("Expected a finite floating field matching its grid window")
    return values


def blend_continuous(window, tiles):
    """Blend expanded tile fields; discrete routing fields stay with their owner."""
    total = np.zeros(window.shape, dtype=np.float64)
    weight = np.zeros(window.shape, dtype=np.float64)
    seen = set()
    for tile, values in sorted(tiles, key=lambda item: (item[0].tile_z, item[0].tile_x)):
        expanded = tile.expanded
        common = expanded.intersection(window)
        if common is None:
            continue
        if tile in seen:
            raise ValueError("A tile cannot contribute twice to the same blend")
        seen.add(tile)
        values = _continuous(values, expanded)
        out = common.slices_within(window)
        weights = overlap_weights(tile, common)
        total[out] += weights * values[common.slices_within(expanded)]
        weight[out] += weights
    return np.divide(total, weight, out=np.full(window.shape, np.nan), where=weight > 0)


def _axis_overlap(source_start, source_stop, source_m, target_start, target_stop, target_m):
    """Sparse matrix of exact integer metre intersections along a single axis."""
    lo_m = np.arange(target_start, target_stop, dtype=np.int64) * target_m
    hi_m = lo_m + target_m
    first = np.clip(lo_m // source_m, source_start, source_stop)
    stop = np.clip(-(-hi_m // source_m), source_start, source_stop)
    count = stop - first
    indptr = np.concatenate(([0], np.cumsum(count)))
    rows = np.repeat(np.arange(lo_m.size), count)
    col = first[rows] + np.arange(indptr[-1]) - indptr[rows]
    overlap_m = np.minimum(hi_m[rows], (col + 1) * source_m) - np.maximum(lo_m[rows], col * source_m)
    return csr_matrix((overlap_m, col - source_start, indptr),
                      shape=(target_stop - target_start, source_stop - source_start))


def intersection_mean(values, source, target, *, return_coverage=False):
    """Area-weighted cell means; target cells without full support are NaN."""
    values = _continuous(values, source).astype(np.float64, copy=False)
    x = _axis_overlap(source.col_start, source.col_stop, source.spacing_m,
                      target.col_start, target.col_stop, target.spacing_m)
    z = _axis_overlap(source.row_start, source.row_stop, source.spacing_m,
                      target.row_start, target.row_stop, target.spacing_m)
    numerator = (x @ (z @ values).T).T
    x_coverage_m = np.asarray(x.sum(axis=1)).ravel()
    z_coverage_m = np.asarray(z.sum(axis=1)).ravel()
    complete = (z_coverage_m[:, None] == target.spacing_m) & (x_coverage_m == target.spacing_m)
    mean = np.divide(numerator, float(target.spacing_m ** 2),
                     out=np.full(target.shape, np.nan), where=complete)
    if return_coverage:
        fraction = (z_coverage_m[:, None] / target.spacing_m) * (x_coverage_m / target.spacing_m)
        return mean, fraction
    return mean
