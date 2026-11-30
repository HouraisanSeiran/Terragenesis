"""Prepare nested fixed-grid erosion tiles and read blended continuous views."""
from copy import copy
from dataclasses import asdict, fields, replace
from math import ceil

import numpy as np

from .pyramid_terrain_levels import ErosionLevel, refine_level, sample_level
from .pyramid_tile_cache import TileCache, TileRequest
from .pyramid_tile_grid import (GridWindow, PyramidTile, TILE_HALO_M, TILE_SIZE_BY_SPACING_M,
                                _axis_overlap, blend_continuous, tiles_for_window)

VERSION = "nested-pyramid-terrain-tiles-v2"
PARENT_SPACING = {7680: 24000, 1920: 7680, 960: 1920, 480: 960}
# A parent needs space beyond its public halo for its child's full cell footprint.
SOLVE_HALO = {7680: 40_000, 1920: 30_000, 960: 25_000, 480: TILE_HALO_M}
ALIGN_M = {7680: 7680, 1920: 7680, 960: 1920, 480: 960}
DETAIL = {7680: 0., 1920: 0., 960: 0.6, 480: 1.}
DIFFUSION_M = {7680: 4000., 1920: 4000., 960: 4000., 480: 100.}
ANCHOR_M = {7680: 9000., 1920: 12_000., 960: 6000., 480: 950.}
ESTIMATE_BASE = 230_000_000
ESTIMATE_PER_CELL = 530
PARTITION_BASES = ("parent", "world", "nested-world", "nested-world-diagonal")


def _metric_parent_anchor(parent, child, bed, smoothing_m):
    """Use exact area overlap even on the 25:8 grid; apply a smooth correction."""
    from scipy.ndimage import gaussian_filter

    dx = parent.spacing_m
    a, b, c, d = child.cell_bounds_m
    complete = GridWindow(dx, -(-a // dx), -(-b // dx), c // dx, d // dx)
    reference = bed[complete.slices_within(parent)]
    x = _axis_overlap(child.col_start, child.col_stop, child.spacing_m,
                      complete.col_start, complete.col_stop, dx)
    z = _axis_overlap(child.row_start, child.row_stop, child.spacing_m,
                      complete.row_start, complete.row_stop, dx)
    coordinates = (complete.first_xz_m, dx, child.first_xz_m, child.spacing_m, child.shape)

    def apply(target):
        for _ in range(3):
            mean = (x @ (z @ target).T).T / dx**2
            delta = reference - mean
            if smoothing_m:
                gaussian_filter(delta, smoothing_m / dx, output=delta, mode="nearest")
            target += sample_level(delta, *coordinates)

    return apply


class PyramidTiles:
    def __init__(self, save_root, world, window, *, world_identity, seed, erosion, age,
                 inland_base_m, progress=None, constrain_parent_catchments=False, glacial_relief=None,
                 partition_basis=None):
        self.world, self.world_window, self.anchors = world, window, inland_base_m
        self.seed, self.erosion, self.age, self.progress = seed, erosion, age, progress
        self.constrain_parent_catchments = constrain_parent_catchments
        self.partition_basis = partition_basis
        self.glacial_relief = glacial_relief
        x0, z0, x1, z1 = window.cell_bounds_m
        self.support_m = tuple((ceil(v / 7680) if i < 2 else v // 7680) * 7680
                               for i, v in enumerate((x0, z0, x1, z1)))
        config = dict(algorithm=VERSION, erosion=asdict(erosion), age=age, halo=SOLVE_HALO,
                      detail=DETAIL, diffusion=DIFFUSION_M, anchoring=ANCHOR_M)
        if constrain_parent_catchments:
            from .pyramid_catchment_flood import ID

            config["catchment_constraints"] = ID
        if partition_basis is not None:
            from .pyramid_parent_partition import ALGORITHM_ID, DIAGONAL_ALGORITHM_ID

            if partition_basis not in PARTITION_BASES:
                raise ValueError("Invalid parent partition basis")
            algorithm = DIAGONAL_ALGORITHM_ID if partition_basis == "nested-world-diagonal" else ALGORITHM_ID
            config["partition_parent"] = ALGORITHM_ID if partition_basis == "parent" else {
                "algorithm": algorithm, "basis": partition_basis,
            }
        if glacial_relief is not None:
            from .common_infra import sha256_chunks
            from .pyramid_glacial_relief import ALGORITHM_ID

            snowline = np.array(glacial_relief.modern_snowline_m, dtype="<f4", copy=True, order="C")
            if snowline.shape != window.shape or not np.isfinite(snowline).all():
                raise ValueError("Tile glacial relief requires a finite snowline on the source world grid")
            snowline.flags.writeable = False
            self.glacial_relief = replace(glacial_relief, modern_snowline_m=snowline)
            config["glacial_relief"] = dict(
                algorithm=ALGORITHM_ID, snowline_sha256=sha256_chunks(memoryview(snowline).cast("B")),
                **{f.name: getattr(glacial_relief, f.name) for f in fields(glacial_relief)
                   if f.name != "modern_snowline_m"},
            )
        self.caches = {dx: TileCache(save_root, source_identity=world_identity, world_seed=seed,
                                    level=str(dx), config=config) for dx in PARENT_SPACING}

    def solve_window(self, tile):
        dx = tile.spacing_m
        align = ALIGN_M[dx]
        halo = SOLVE_HALO[dx]
        bounds = tuple((min if i >= 2 else max)(
            (ceil((v + halo) / align) if i >= 2 else (v - halo) // align) * align, self.support_m[i])
            for i, v in enumerate(tile.core_bounds_m))
        return GridWindow.from_bounds(dx, bounds)

    @staticmethod
    def parent_tile(tile):
        dx = PARENT_SPACING[tile.spacing_m]
        if dx == 24000:
            return None
        x0, z0, _, _ = tile.core_bounds_m
        size = TILE_SIZE_BY_SPACING_M[dx]
        return PyramidTile(dx, x0 // size, z0 // size)

    def request(self, tile):
        window = self.solve_window(tile)
        return TileRequest(geometry=dict(tile=asdict(tile), core=tile.core_bounds_m,
                                         expanded=tile.expanded_bounds_m, solve=asdict(window)),
                           shape=window.shape, working_bytes=ESTIMATE_BASE +
                           ESTIMATE_PER_CELL * window.shape[0] * window.shape[1])

    def _inland(self, parent, anchors, args):
        # Carry one fixed base cell per actual terminal, by metric coordinate.
        origin, dx, shape = args
        pz, px = np.where(np.isfinite(anchors))
        x = np.floor((parent.origin_m[0] + px * parent.spacing_m - origin[0]) / dx + .5).astype(int)
        z = np.floor((parent.origin_m[1] + pz * parent.spacing_m - origin[1]) / dx + .5).astype(int)
        inside = (x >= 0) & (x < shape[1]) & (z >= 0) & (z < shape[0])
        base = np.full(shape, np.nan, dtype=np.float32)
        base[z[inside], x[inside]] = anchors[pz[inside], px[inside]]
        land = sample_level(parent.land, parent.origin_m, parent.spacing_m, *args)
        base[~land] = np.nan
        return base

    def _read_level(self, tile, arrays):
        window = self.solve_window(tile)
        fields = {k: value for k, value in arrays.items()
                  if k not in {"inland_base_m", "inland_anchor", "cap_present", "cap_base_m"}}
        fields["cap_base_m"] = np.where(arrays["cap_present"], arrays["cap_base_m"], np.nan)
        fields["order"] = fields["order"].ravel()
        return ErosionLevel(window.first_xz_m, tile.spacing_m, **fields), np.where(
            arrays["inland_anchor"], arrays["inland_base_m"], np.nan)

    def _build(self, tile):
        parent_tile = self.parent_tile(tile)
        if parent_tile is None:
            parent, parent_anchors = self.world, self.anchors
        else:
            parent, parent_anchors = self._read_level(parent_tile, self.prepare(parent_tile))
        if self.progress:
            self.progress(tile)
        window = self.solve_window(tile)
        dx = tile.spacing_m
        args = (window.first_xz_m, dx, window.shape)
        inland = self._inland(parent, parent_anchors, args)
        # Keep the same fixed rate law across levels; only numerical passes
        # and the P1 detail filter depend on spacing.
        cfg = replace(self.erosion, hillslope_diffusion_m=DIFFUSION_M[dx],
                      parent_anchor_m=ANCHOR_M[dx], iterations=6 if dx <= 1920 else 5)
        metric_anchor = None if parent_tile is not None else _metric_parent_anchor(
            self.world_window, window, parent.bed_m, cfg.parent_anchor_m)
        final_anchor = _metric_parent_anchor(self.world_window, window, self.world.bed_m, 9000.) if dx == 1920 else None
        glacial = self.glacial_relief
        if glacial is not None:
            glacial = replace(glacial, modern_snowline_m=sample_level(
                glacial.modern_snowline_m, self.world.origin_m, self.world.spacing_m, *args))
        partition = None
        if self.partition_basis is not None and dx in (7680, 1920):
            partition = parent if self.partition_basis == "parent" else self.world
        elif self.partition_basis in ("nested-world", "nested-world-diagonal"):
            partition = parent
        level, _ = refine_level(parent, *args, config=cfg, world_seed=self.seed, outer_boundary=True,
                                detail_strength=DETAIL[dx], transient_age=self.age, inland_base_m=inland,
                                talus_steps=8 if dx in (1920, 960) else 0,
                                metric_parent_anchor=metric_anchor, finish_metric_anchor=final_anchor,
                                track_main_channel=True,
                                glacial_relief=glacial,
                                partition_parent=partition,
                                connect_partition_diagonals=self.partition_basis == "nested-world-diagonal"
                                and dx in (7680, 1920),
                                constrain_parent_catchments=self.constrain_parent_catchments and dx in (7680, 1920))
        arrays = {name: value.reshape(window.shape) for name, value in vars(level).items()
                  if isinstance(value, np.ndarray) and name != "cap_base_m"}
        cap = level.cap_base_m
        arrays["cap_present"] = np.isfinite(cap)
        arrays["cap_base_m"] = np.where(arrays["cap_present"], cap, 0.)
        arrays["inland_anchor"] = np.isfinite(inland)
        arrays["inland_base_m"] = np.where(arrays["inland_anchor"], inland, 0.)
        return arrays

    def prepare(self, tile):
        request = self.request(tile)
        return self.caches[tile.spacing_m].prepare(request, self._build_request)

    def _build_request(self, request):
        return self._build(PyramidTile(**request.geometry["tile"]))

    def read(self, tile):
        return self.caches[tile.spacing_m].read(self.request(tile))

    def warm_neighbors(self, tile, *, executor, memory_budget_bytes, max_workers):
        """Schedule the neighbours at this layer from a background coordinator."""
        dx = tile.spacing_m
        neighbors = []
        for z in range(tile.tile_z - 1, tile.tile_z + 2):
            for x in range(tile.tile_x - 1, tile.tile_x + 2):
                candidate = PyramidTile(dx, x, z)
                if candidate == tile:
                    continue
                a, b, c, d = candidate.core_bounds_m
                q, r, s, t = self.support_m
                if a < s and b < t and c > q and d > r:
                    req = self.request(candidate)
                    # Supply the largest estimate of an ancestor that might be cold.
                    ancestor = candidate
                    peak = req.working_bytes
                    while (ancestor := self.parent_tile(ancestor)) is not None:
                        peak = max(peak, self.request(ancestor).working_bytes)
                    req = TileRequest(geometry=req.geometry, shape=req.shape, working_bytes=peak)
                    neighbors.append(req)
        cache = self.caches[dx]
        worker = copy(self)
        worker.progress = None
        return cache.warmup(neighbors, worker._build_request, executor=executor,
                            memory_budget_bytes=memory_budget_bytes, max_workers=max_workers)

    def read_blended_bed(self, window):
        """Read a prepared view; routing remains tile-native and is never blended."""
        def pieces():
            for tile in tiles_for_window(window):
                cached = self.read(tile)
                if cached is None:
                    raise FileNotFoundError(f"Tile not prepared: {tile}")
                solved = self.solve_window(tile)
                overlap = tile.expanded.intersection(solved)
                if overlap == tile.expanded:
                    yield tile, cached["bed_m"][overlap.slices_within(solved)].copy()
                elif overlap is not None and overlap.intersection(window) == tile.expanded.intersection(window):
                    # Outside the finite world is never read. Fill the unused
                    # part of this tile solely to give the blend its normal frame.
                    values = np.zeros(tile.expanded.shape, dtype=cached["bed_m"].dtype)
                    values[overlap.slices_within(tile.expanded)] = cached["bed_m"][overlap.slices_within(solved)]
                    yield tile, values
                else:
                    raise ValueError("Requested blend extends outside world support")
        return blend_continuous(window, pieces())
