"""Finite region ownership, cross-boundary flow replay and anchored refinement."""

import numpy as np
from scipy.ndimage import binary_erosion

from .analytic_uplift_relief import fbm
from .drainage import accumulate_flow
from .pyramid_detail_blocks import compare_overlap
from .pyramid_terrain_levels import sample_level
from .pyramid_tile_grid import GridWindow


def split_window(window, halo):
    """Partition the interior in two, with both read windows extending across the join."""
    x0, z0, x1, z1 = window.col_start, window.row_start, window.col_stop, window.row_stop
    middle = (x0 + x1) // 2
    grid = window.spacing_m
    left = GridWindow(grid, x0 + halo, z0 + halo, middle, z1 - halo)
    right = GridWindow(grid, middle, z0 + halo, x1 - halo, z1 - halo)
    return (left, right), tuple(GridWindow(grid, core.col_start - halo, core.row_start - halo,
                                          core.col_stop + halo, core.row_stop + halo)
                               for core in (left, right))


def slope_degrees(bed, spacing):
    dz, dx = np.gradient(bed.astype(np.float64), spacing)
    return np.degrees(np.arctan(np.hypot(dx, dz)))


def sample_points(window, bed, x_m, z_m):
    """Look up many metre coordinates at once using half-open cell ownership."""
    x, z = np.broadcast_arrays(np.asarray(x_m, dtype=float), np.asarray(z_m, dtype=float))
    x0, z0, x1, z1 = window.cell_bounds_m
    valid = (x >= x0) & (x < x1) & (z >= z0) & (z < z1)
    output = np.full(x.shape, np.nan)
    cols = np.floor((x[valid] - x0) / window.spacing_m).astype(np.intp)
    rows = np.floor((z[valid] - z0) / window.spacing_m).astype(np.intp)
    output[valid] = bed[rows, cols]
    return output


def audit_tiles(window, parent, cores, reads):
    layers = {name: parent[name] for name in ('bed_m', 'land', 'lake_id')}
    layers['slope_deg'] = slope_degrees(parent['bed_m'], window.spacing_m)
    tiles = [{name: field[read.slices_within(window)].copy() for name, field in layers.items()} for read in reads]
    combined = GridWindow(window.spacing_m, cores[0].col_start, cores[0].row_start,
                          cores[1].col_stop, cores[1].row_stop)
    overlap = reads[0].intersection(reads[1])
    counts = {}
    for name, field in layers.items():
        left, right = (tile[name][overlap.slices_within(read)] for tile, read in zip(tiles, reads))
        joined = np.concatenate([tile[name][core.slices_within(read)]
                                 for tile, core, read in zip(tiles, cores, reads)], axis=1)
        counts[name] = {'overlap_different': int(np.count_nonzero(left != right)),
                        'core_different': int(np.count_nonzero(joined != field[combined.slices_within(window)]))}
    report = {'overlap_samples': int(np.prod(overlap.shape)), 'core_samples': int(np.prod(combined.shape)),
              'layers': counts, 'passed': all(not any(count.values()) for count in counts.values())}
    return tiles, report


def audit_routing(window, land, receiver, order, cores):
    """Replay each owner's subgraph with declared input from the other owners."""
    owner = np.zeros(window.shape, dtype=np.int8)
    for index, core in enumerate(cores, start=1):
        owner[core.slices_within(window)] = index
    owner = owner.ravel()
    local = land.ravel().astype(float) * window.spacing_m**2
    rank = np.empty(order.size, dtype=int)
    rank[order] = np.arange(order.size)
    source = np.flatnonzero(receiver >= 0)
    dest = receiver[source]
    if np.any(rank[dest] >= rank[source]):
        raise ValueError('Routing order must put each receiver before its donor')
    area = accumulate_flow(receiver, order, local)
    crossing = owner[source] != owner[dest]
    donors, targets = source[crossing], dest[crossing]
    supplied = np.zeros_like(local)
    np.add.at(supplied, targets, area[donors])
    interior_receiver = receiver.copy()
    interior_receiver[donors] = -1
    rebuilt = np.zeros_like(area)
    for partition in range(3):
        subset = order[owner[order] == partition]
        replay = accumulate_flow(interior_receiver, subset, local + supplied)
        rebuilt[subset] = replay[subset]
    shared = (owner[donors] > 0) & (owner[targets] > 0) & land.ravel()[donors] & land.ravel()[targets]
    rivers = donors[shared]
    main = int(rivers[np.argmax(area[rivers])]) if rivers.size else None
    path = []
    current = -1 if main is None else main
    while current >= 0:
        path.append(int(current))
        current = receiver[current]
    report = dict(shared_land_edges=int(rivers.size), boundary_edges=int(donors.size), main_donor=main,
                  main_receiver=None if main is None else int(receiver[main]),
                  main_area_m2=None if main is None else float(area[main]),
                  main_downstream_path=path,
                  maximum_area_error_m2=float(np.max(np.abs(rebuilt - area))),
                  outlet_error_m2=float(area[receiver < 0].sum() - local.sum()))
    report['passed'] = report['maximum_area_error_m2'] == report['outlet_error_m2'] == 0
    local_rows, local_cols = np.divmod(np.column_stack((donors, targets)), window.shape[1])
    return area.reshape(window.shape), report, dict(donor=donors, target=targets, area_m2=area[donors], owner=owner,
                                                    global_cols=local_cols + window.col_start,
                                                    global_rows=local_rows + window.row_start)


def refine_window(parent, bed, protect, region, seed):
    """Double resolution, preserving each 2×2 parent's mean and protected cells."""
    fine = GridWindow(parent.spacing_m // 2, region.col_start * 2, region.row_start * 2,
                      region.col_stop * 2, region.row_stop * 2)
    args = (parent.first_xz_m, parent.spacing_m, fine.first_xz_m, fine.spacing_m, fine.shape)
    surface = sample_level(bed, *args)
    x, z = np.meshgrid(fine.x_centers_m, fine.z_centers_m)
    surface += fbm(x, z, ((3840., 18.), (1440., 6.)), seed, 'region-fine-detail')
    zs, xs = region.slices_within(parent)
    blocks = surface.reshape(region.shape[0], 2, region.shape[1], 2)
    source = bed[zs, xs]
    blocks += (source - blocks.mean(axis=(1, 3)))[:, None, :, None]
    surface = np.where(np.repeat(np.repeat(protect[zs, xs], 2, axis=0), 2, axis=1),
                       source.repeat(2, axis=0).repeat(2, axis=1), surface).astype(np.float32)
    return fine, surface


def audit_refinement(window, bed, land, lakes, area, routing, seed):
    split = (window.col_start + window.col_stop) // 2
    row = window.row_start + (routing['main_donor'] // bed.shape[1] if routing['main_donor'] is not None
                              else bed.shape[0] // 2)
    row = int(np.clip(row, window.row_start + 9, window.row_stop - 9))
    grid = window.spacing_m
    block = GridWindow(grid, split - 9, row - 8, split + 9, row + 8)
    slope = slope_degrees(bed, grid)
    steep = slope >= (float(np.percentile(slope[land], 90)) if land.any() else np.inf)
    channel = land & (area >= 10 * grid**2)
    coast = ~binary_erosion(land)
    protect = coast | (lakes != 0) | channel | steep
    fine, combined = refine_window(window, bed, protect, block, seed)
    left, left_bed = refine_window(window, bed, protect,
                                   GridWindow(grid, block.col_start, block.row_start, split + 1, block.row_stop), seed)
    right, right_bed = refine_window(window, bed, protect,
                                     GridWindow(grid, split - 1, block.row_start, block.col_stop, block.row_stop), seed)
    overlap = compare_overlap(dict(bed=left_bed, origin=left.first_xz_m, spacing_m=left.spacing_m),
                              dict(bed=right_bed, origin=right.first_xz_m, spacing_m=right.spacing_m))
    reassembled = np.concatenate((left_bed[:, :-2], right_bed[:, 2:]), axis=1)
    zs, xs = block.slices_within(window)
    source = bed[zs, xs]
    constrained = protect[zs, xs].repeat(2, axis=0).repeat(2, axis=1)
    reference = source.repeat(2, axis=0).repeat(2, axis=1)
    means = combined.astype(float).reshape(block.shape[0], 2, block.shape[1], 2).mean(axis=(1, 3))
    error = float(np.max(np.abs(means - source)))
    changes = int(np.count_nonzero((combined != reference) & constrained))
    joined = int(np.count_nonzero(combined != reassembled))
    report = dict(overlap=overlap, core_different=joined, coarse_mean_max_error_m=error,
                  protected_different=changes, inherited_channel_parent_cells=int(channel[zs, xs].sum()),
                  changed_detail_cells=int(np.count_nonzero((combined != reference) & ~constrained)),
                  passed=overlap['bitwise'] and joined == changes == 0 and error <= 0.001)
    return fine, combined, report, (left, left_bed, right, right_bed)
