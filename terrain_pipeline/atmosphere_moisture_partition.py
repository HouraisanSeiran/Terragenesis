"""Partitioned (tiled) steady column-water budget: block Gauss-Seidel over rectangles.

Each tile is one ordinary ``steady_moisture_budget`` solve. A tile border shared
with another tile is an open face whose inflow is the neighbour's current border
water column and whose lift uses the neighbour's bed height, so the face carries
the same directed edge as in a whole-domain solve. The whole-domain operator is a
nonsingular M-matrix (strictly positive background rain rate), hence the sweeps
converge to the same unique steady state as one solve; at convergence the water a
tile takes in equals what its neighbour books as outflow, and the interior
exchange cancels in the global identity ``sum(P*area) = sum(E*area) + in - out``.

East-west periodicity (a planet row wraps) is only another neighbour relation:
the west border of the first tile column reads the east border of the last one.
Both the shared wrap face values must therefore be identical in the input.

Units and conventions follow ``steady_moisture_budget``: X east / Z south,
flow-to face velocities (m/s), water columns kg/m2, rates kg/m2/s, ledgers kg/s.
One tile is factored at a time, with an optional bounded cache of factors
for unchanged tile operators. The tile visiting order is unchanged.
"""
from __future__ import annotations

from collections import OrderedDict
import hashlib
import math

import numpy as np

from terrain_pipeline.atmosphere_moisture import (
    DEFAULT_LIFT_SCALE_M, STEADY_BUDGET_EDGES, _row_metric, splu, steady_moisture_budget)

PARTITION_VERSION = 'partitioned-steady-moisture-budget-1'
DEFAULT_MAX_TILE_CELLS = 65536
DEFAULT_TOLERANCE = 1e-10
DEFAULT_MAX_SWEEPS = 500
MONTH_FACTOR_CACHE_BYTES = 96 * 2 ** 20


class _TileFactors:
    """One month's cache. Check CSC contents; only changing RHS can bypass LU."""
    def __init__(self, max_bytes):
        self.max_bytes = max_bytes
        self.bytes = 0
        self.entries = OrderedDict()

    def solve(self, matrix, rhs):
        digest = hashlib.blake2b(digest_size=16)
        for field in (matrix.indptr, matrix.indices, matrix.data):
            digest.update(field)
        key = matrix.shape, digest.digest()
        if key in self.entries:
            self.entries.move_to_end(key)
            return self.entries[key][0].solve(rhs)
        factor = splu(matrix)
        # Approximate L/U storage plus indices, permutations and solver overhead.
        footprint = 16 * factor.nnz + 64 * matrix.shape[0]
        if footprint <= self.max_bytes:
            while self.bytes + footprint > self.max_bytes:
                _, (_, size) = self.entries.popitem(last=False)
                self.bytes -= size
            self.entries[key] = factor, footprint
            self.bytes += footprint
        return factor.solve(rhs)


def tile_layout(rows, columns, max_tile_cells=DEFAULT_MAX_TILE_CELLS):
    """Row and column cut indices of near-square tiles with at most ``max_tile_cells`` cells each."""
    if type(max_tile_cells) is not int or max_tile_cells < 1:
        raise ValueError('max_tile_cells must be a positive integer')
    if rows < 1 or columns < 1:
        raise ValueError('Nonempty grid required')
    side = max(1, math.isqrt(max_tile_cells))
    tiles_z, tiles_x = math.ceil(rows / side), math.ceil(columns / side)
    while math.ceil(rows / tiles_z) * math.ceil(columns / tiles_x) > max_tile_cells:
        if math.ceil(rows / tiles_z) >= math.ceil(columns / tiles_x) and tiles_z < rows:
            tiles_z += 1
        elif tiles_x < columns:
            tiles_x += 1
        else:
            tiles_z += 1
    z_cuts = [round(i * rows / tiles_z) for i in range(tiles_z + 1)]
    x_cuts = [round(i * columns / tiles_x) for i in range(tiles_x + 1)]
    return z_cuts, x_cuts


def partitioned_steady_moisture_budget(bed_m, east_faces_m_s, south_faces_m_s, spacing_m,
                                       evaporation_kg_m2_s, exterior_water_kg_m2,
                                       background_rain_rate_s_inv, *,
                                       lift_scale_m=DEFAULT_LIFT_SCALE_M, open_faces=(),
                                       periodic_x=False, row_width_factor=None, face_width_factor=None,
                                       max_tile_cells=DEFAULT_MAX_TILE_CELLS,
                                       tolerance=DEFAULT_TOLERANCE, max_sweeps=DEFAULT_MAX_SWEEPS,
                                       max_orographic_rate_s_inv=None, _factors=None):
    """Same inputs and result keys as ``steady_moisture_budget`` plus ``partition``.

    ``exterior_water_kg_m2`` (scalar) feeds the *global* open sides only. K4: a mapping
    ``{side: edge-cell column}`` (exactly the open sides, full-domain lengths) is also accepted;
    each tile then takes its own slice of a global side's column.
    ``periodic_x`` joins the west and east domain edges (they must then not be
    listed in ``open_faces``). ``tolerance`` bounds the largest change of any
    cell column in a sweep relative to the largest column. Raises RuntimeError
    when ``max_sweeps`` is reached; nothing is returned half-converged.
    """
    bed = np.asarray(bed_m, dtype=np.float64)
    east = np.asarray(east_faces_m_s, dtype=np.float64)
    south = np.asarray(south_faces_m_s, dtype=np.float64)
    evaporation = np.asarray(evaporation_kg_m2_s, dtype=np.float64)
    if bed.ndim != 2 or min(bed.shape) < 1:
        raise ValueError('Two-dimensional coarse grid required')
    rows, columns = bed.shape
    if east.shape != (rows, columns + 1) or south.shape != (rows + 1, columns) or evaporation.shape != bed.shape:
        raise ValueError('Face and evaporation shapes must match the grid')
    exterior_columns = None
    if isinstance(exterior_water_kg_m2, dict):
        exterior_columns = dict(exterior_water_kg_m2)
        exterior = 0.
    else:
        exterior = float(exterior_water_kg_m2)
        if not math.isfinite(exterior) or exterior < 0:
            raise ValueError('Finite nonnegative exterior water required')
    open_sides = frozenset(open_faces)
    if open_sides - set(STEADY_BUDGET_EDGES):
        raise ValueError('Unknown open boundary sides: %s' % sorted(open_sides - set(STEADY_BUDGET_EDGES)))
    if exterior_columns is not None and set(exterior_columns) != open_sides:
        raise ValueError('Per-cell exterior water must list exactly the open sides')
    if type(periodic_x) is not bool:
        raise ValueError('periodic_x must be a boolean')
    if periodic_x:
        if open_sides & {'west', 'east'}:
            raise ValueError('A periodic x domain has no west/east exterior')
        if not np.array_equal(east[:, 0], east[:, -1]):
            raise ValueError('Periodic x requires identical shared wrap faces east[:, 0] == east[:, -1]')
    if not (isinstance(tolerance, float) and math.isfinite(tolerance) and tolerance > 0):
        raise ValueError('tolerance must be a finite positive float')
    if type(max_sweeps) is not int or max_sweeps < 1:
        raise ValueError('max_sweeps must be a positive integer')
    metric = _row_metric(row_width_factor, face_width_factor, rows)
    spacing = float(spacing_m)
    z_cuts, x_cuts = tile_layout(rows, columns, max_tile_cells)
    # A tile spanning the whole longitude solves its own wrap face implicitly.
    wraps_in_tile = periodic_x and len(x_cuts) == 2
    tiles = [(z_cuts[i], z_cuts[i + 1], x_cuts[j], x_cuts[j + 1])
             for i in range(len(z_cuts) - 1) for j in range(len(x_cuts) - 1)]

    def exterior_cells(z0, z1, x0, x1):
        """{side: index tuple of the cells just outside the tile} for borders fed by a neighbour."""
        out = {}
        if x0 > 0:
            out['west'] = (slice(z0, z1), x0 - 1)
        elif periodic_x and not wraps_in_tile:
            out['west'] = (slice(z0, z1), columns - 1)
        if x1 < columns:
            out['east'] = (slice(z0, z1), x1)
        elif periodic_x and not wraps_in_tile:
            out['east'] = (slice(z0, z1), 0)
        if z0 > 0:
            out['north'] = (z0 - 1, slice(x0, x1))
        if z1 < rows:
            out['south'] = (z1, slice(x0, x1))
        return out

    plans = []
    for z0, z1, x0, x1 in tiles:
        neighbours = exterior_cells(z0, z1, x0, x1)
        global_open = {side for side in open_sides if side not in neighbours
                       and ((side == 'west' and x0 == 0) or (side == 'east' and x1 == columns)
                            or (side == 'north' and z0 == 0) or (side == 'south' and z1 == rows))}
        lengths = dict(west=z1 - z0, east=z1 - z0, north=x1 - x0, south=x1 - x0)
        plans.append((z0, z1, x0, x1, neighbours, global_open, lengths))

    water = np.zeros(bed.shape)
    results = [None] * len(plans)
    history = []
    converged = False
    for sweep in range(max_sweeps):
        order = range(len(plans)) if sweep % 2 == 0 else range(len(plans) - 1, -1, -1)
        change = 0.
        for k in order:
            z0, z1, x0, x1, neighbours, global_open, lengths = plans[k]
            sides = set(neighbours) | global_open
            supply = {side: water[neighbours[side]].copy() for side in neighbours}
            heights = {side: bed[neighbours[side]] for side in neighbours}
            own_edge = dict(west=bed[z0:z1, x0], east=bed[z0:z1, x1 - 1], north=bed[z0, x0:x1], south=bed[z1 - 1, x0:x1])
            for side in global_open:
                if exterior_columns is None:
                    supply[side] = np.full(lengths[side], exterior)
                else:
                    segment = slice(z0, z1) if side in ('west', 'east') else slice(x0, x1)
                    supply[side] = np.array(exterior_columns[side][segment], dtype=np.float64)
                # A global exterior column carries no lift (historical boundary semantics):
                # giving it the edge cell's own height makes the windward rise exactly zero.
                heights[side] = own_edge[side]
            tile_metric = {}
            if metric is not None:
                tile_metric = dict(row_width_factor=metric[0][z0:z1], face_width_factor=metric[1][z0:z1 + 1])
            result = steady_moisture_budget(
                bed[z0:z1, x0:x1], east[z0:z1, x0:x1 + 1], south[z0:z1 + 1, x0:x1], spacing,
                evaporation[z0:z1, x0:x1], supply if sides else exterior, background_rain_rate_s_inv,
                lift_scale_m=lift_scale_m, open_faces=tuple(sorted(sides)),
                exterior_height_m=heights if sides else None,
                max_orographic_rate_s_inv=max_orographic_rate_s_inv, periodic_x=wraps_in_tile,
                _solve_linear=None if _factors is None else _factors.solve, **tile_metric)
            new = result['water_kg_m2']
            change = max(change, float(np.max(np.abs(new - water[z0:z1, x0:x1]))))
            water[z0:z1, x0:x1] = new
            results[k] = result
        relative = change / max(float(np.max(water)), 1e-30)
        history.append(relative)
        if relative <= tolerance:
            converged = True
            break
    if not converged:
        raise RuntimeError('Partitioned moisture solve did not converge in %d sweeps (last relative change %.3e)'
                           % (max_sweeps, history[-1]))
    return _assemble(bed.shape, plans, results, spacing, metric, history, len(plans) > 1,
                     z_cuts, x_cuts, periodic_x, max_tile_cells, tolerance)


def _assemble(shape, plans, results, spacing, metric, history, coupled, z_cuts, x_cuts, periodic_x,
              max_tile_cells, tolerance):
    fields = ('water_kg_m2', 'evaporation_kg_m2_s', 'background_rain_kg_m2_s', 'terrain_rain_kg_m2_s',
              'precipitation_kg_m2_s', 'column_divergence_s_inv')
    out = {name: np.zeros(shape) for name in fields}
    boundary_in = np.zeros(4)
    boundary_out = np.zeros(4)
    internal_in = internal_out = 0.
    for (z0, z1, x0, x1, neighbours, _, _), result in zip(plans, results):
        for name in fields:
            out[name][z0:z1, x0:x1] = result[name]
        for i, side in enumerate(STEADY_BUDGET_EDGES):
            if side in neighbours:
                internal_in += float(result['boundary_in_kg_s'][i])
                internal_out += float(result['boundary_out_kg_s'][i])
            else:
                boundary_in[i] += float(result['boundary_in_kg_s'][i])
                boundary_out[i] += float(result['boundary_out_kg_s'][i])
    area = spacing * spacing if metric is None else spacing * spacing * metric[0][:, None]
    evaporation = float(np.sum(out['evaporation_kg_m2_s'] * area))
    background = float(np.sum(out['background_rain_kg_m2_s'] * area))
    terrain = float(np.sum(out['terrain_rain_kg_m2_s'] * area))
    precipitation = float(np.sum(out['precipitation_kg_m2_s'] * area))
    out.update(
        cell_area_m2=area, boundary_in_kg_s=boundary_in, boundary_out_kg_s=boundary_out,
        evaporation_kg_s=evaporation, background_rain_kg_s=background, terrain_rain_kg_s=terrain,
        precipitation_kg_s=precipitation,
        residual_kg_s=precipitation + float(np.sum(boundary_out)) - evaporation - float(np.sum(boundary_in)),
        partition=dict(version=PARTITION_VERSION, tiles=len(plans), z_cuts=list(z_cuts), x_cuts=list(x_cuts),
                       periodic_x=periodic_x, max_tile_cells=max_tile_cells, tolerance=tolerance,
                       sweeps=len(history), relative_change_history=history, coupled=coupled,
                       internal_exchange_in_kg_s=internal_in, internal_exchange_out_kg_s=internal_out,
                       internal_exchange_imbalance_kg_s=internal_in - internal_out,
                       method='block Gauss-Seidel (alternating order) over tile steady_moisture_budget solves; '
                              'tile borders take the neighbour border column and bed height as per-cell exterior'))
    return out
