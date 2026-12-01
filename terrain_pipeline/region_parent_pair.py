"""Route water across two independently generated, overlapping parent windows."""

import argparse
from dataclasses import asdict
from pathlib import Path
import time

import numpy as np

from .mountain_gpu import MountainDevice
from .mountain_region import MountainRegionConfig, generate_mountain_region
from .pyramid_breach_only_repair import repair_by_breaching
from .pyramid_erosion import _build_level_mesh
from .pyramid_orogen_network import PLATE_WARP, landform, tectonic_orogen_network
from .pyramid_terrain_levels import raster_perimeter
from .pyramid_tile_grid import GridWindow
from .region_demo import write_json
from .region_export import export_maps
from .region_tiles import audit_routing
from .region_water import seasonal_water
from .regional_orogen_relief import coast_land


def combine_parent_surfaces(west, east, left, right, land):
    """Join continuous elevations over their real overlap using a shared coastline."""
    window = GridWindow(west.spacing_m, west.col_start, west.row_start, east.col_stop, west.row_stop)
    overlap = west.intersection(east)
    if (overlap is None or land.shape != window.shape or east.col_start <= west.col_start
            or west.col_stop >= east.col_stop or west.row_start != east.row_start or west.row_stop != east.row_stop):
        raise ValueError('Expected aligned west/east parent windows with an overlap')
    middle = (overlap.col_start + overlap.col_stop) // 2
    basis = (np.arange(window.col_start, window.col_stop) + 0.5 - overlap.col_start) / overlap.shape[1]
    basis = np.clip(basis, 0, 1)
    basis = basis**2 * (3 - 2 * basis)
    total = np.zeros(window.shape, dtype=np.float64)
    normal = np.zeros(window.shape, dtype=np.float64)
    for source, item, weights in ((west, left, 1 - basis), (east, right, basis)):
        rows, cols = source.slices_within(window)
        weight = weights[None, cols] * (item['land'] == land[rows, cols])
        total[rows, cols] += item['bed_m'] * weight
        normal[rows, cols] += weight
    unmatched = int(np.count_nonzero(normal == 0))
    if unmatched:
        raise ValueError(f'{unmatched} cells have no elevation matching the shared coastline')
    bed = (total / normal).astype(np.float32)
    w = overlap.slices_within(west)
    e = overlap.slices_within(east)
    agree = left['land'][w] == right['land'][e]
    raw_diff = np.abs(left['bed_m'][w].astype(float) - right['bed_m'][e])
    seam = middle - window.col_start
    raw_gap = np.abs(right['bed_m'][:, middle - east.col_start].astype(float)
                     - left['bed_m'][:, middle - west.col_start - 1])
    gap = np.abs(bed[:, seam].astype(float) - bed[:, seam - 1])
    report = dict(overlap_samples=int(agree.size), parent_land_disagreements=int((~agree).sum()),
                  unmatched_coast_cells=int((normal == 0).sum()),
                  independent_overlap_p95_difference_m=float(np.percentile(raw_diff[agree], 95)) if agree.any() else None,
                  hard_join_p95_step_m=float(np.percentile(raw_gap, 95)),
                  blended_join_p95_step_m=float(np.percentile(gap, 95)))
    return bed, window, middle, report


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--out', type=Path, required=True)
    parser.add_argument('--seed', type=int, default=20260903)
    parser.add_argument('--join-col', type=int, default=-504)
    parser.add_argument('--row', type=int, default=-6190, help='Start row of the owned 960 m cores')
    parser.add_argument('--core-cells', type=int, default=96)
    parser.add_argument('--halo', type=int, default=64)
    parser.add_argument('--device', default='cpu')
    parser.add_argument('--threads', type=int, default=2)
    args = parser.parse_args(argv)
    core, pad, x, z = args.core_cells, args.halo, args.join_col, args.row
    if core < 64 or not 2 <= pad <= core or any(v % 2 for v in (core, pad, x, z)):
        parser.error('core, halo and grid indexes must be even; core must be at least 64 and halo from 2 to core')
    if not 0 <= args.seed < 2**64:
        parser.error('seed must be an unsigned 64-bit integer')
    if args.out.exists() and (not args.out.is_dir() or any(args.out.iterdir())):
        parser.error('output directory must be new or empty')
    args.out.mkdir(parents=True, exist_ok=True)
    dx = 960
    windows = (GridWindow(dx, x - core - pad, z - pad, x + pad, z + core + pad),
               GridWindow(dx, x - pad, z - pad, x + core + pad, z + core + pad))
    try:
        device = MountainDevice(args.device, core + 2 * pad)
    except ValueError as error:
        parser.error(str(error))
    started = time.perf_counter()
    outer = GridWindow(dx, windows[0].col_start, windows[0].row_start,
                       windows[1].col_stop, windows[1].row_stop)
    extent = (*outer.first_xz_m, float(outer.x_centers_m[-1]), float(outer.z_centers_m[-1]))
    context = tectonic_orogen_network(args.seed, extent, plate_warp=PLATE_WARP)
    X, Z = np.meshgrid(outer.x_centers_m, outer.z_centers_m)
    land = coast_land(args.seed, landform(args.seed, X, Z), outer.first_xz_m, outer.shape, dx)
    sources = []
    for name, window in zip(('west', 'east'), windows):
        config = MountainRegionConfig(world_seed=args.seed, origin_x_m=window.first_xz_m[0],
                                      origin_z_m=window.first_xz_m[1], size_cells=window.shape[0], threads=args.threads)
        sources.append(generate_mountain_region(config, accelerator=device, terrain_only=True, tectonic_context=context,
                                                coast_mask=land[window.slices_within(outer)].copy()))
        np.savez_compressed(args.out / f'parent-{name}-source.npz', **sources[-1])
        print(f'{name} parent complete after {time.perf_counter() - started:.1f}s', flush=True)
    initial, window, seam, joins = combine_parent_surfaces(*windows, *sources, land)
    mesh = _build_level_mesh(window.shape, dx, window.first_xz_m, args.seed, mesh_workers=args.threads)
    perimeter = raster_perimeter(window.shape)
    hydraulic = repair_by_breaching(initial, mesh, perimeter | ~land, land, world_seed=args.seed,
                                    immutable_mask=perimeter, sea_baselevel_floor_m=0.)
    bed = hydraulic.physical_bed_m.astype(np.float32)
    partitions = (GridWindow(dx, window.col_start, window.row_start, seam, window.row_stop),
                  GridWindow(dx, seam, window.row_start, window.col_stop, window.row_stop))
    area, routing, exchange = audit_routing(window, land, hydraulic.receiver, hydraulic.order, partitions)
    water, arrays, _ = seasonal_water(window, hydraulic, land, exchange['owner'], audit_partitions=True)
    rows = arrays['cross_donor']
    downstream = arrays['cross_receiver']
    wet_edges = land.ravel()[rows] & land.ravel()[downstream]
    q = arrays['monthly_cross_discharge_m3_s'][:, wet_edges]
    positive = int(np.count_nonzero(q.max(axis=0) > 0))
    water.update(shared_land_edges_with_flow=positive, shared_land_peak_discharge_m3_s=float(q.max(initial=0)))
    arrays.update(bed_m=bed, land=land, lake_id=hydraulic.lake_id, receiver=hydraulic.receiver.reshape(window.shape),
                  order=hydraulic.order, area_m2=area, world_seed=np.uint64(args.seed), spacing_m=dx, origin_m=window.first_xz_m)
    np.savez_compressed(args.out / 'region.npz', **arrays)
    def edge_coordinates(donors, targets):
        edge_rows, cols = np.divmod(np.column_stack((donors, targets)), window.shape[1])
        return cols + window.col_start, edge_rows + window.row_start

    monthly_cols, monthly_rows = edge_coordinates(rows, downstream)
    lake_donors, lake_receivers = arrays['lake_member_donor'], arrays['lake_member_receiver']
    lake_cols, lake_rows = edge_coordinates(lake_donors, lake_receivers)
    np.savez_compressed(args.out / 'parent-exchange.npz', **exchange,
                        monthly_donor=rows, monthly_receiver=downstream,
                        monthly_discharge_m3_s=arrays['monthly_cross_discharge_m3_s'],
                        monthly_global_cols=monthly_cols, monthly_global_rows=monthly_rows,
                        lake_member_donor=lake_donors, lake_member_receiver=lake_receivers,
                        lake_member_global_cols=lake_cols, lake_member_global_rows=lake_rows,
                        monthly_lake_member_transfer_m3=arrays['monthly_lake_member_transfer_m3'])
    for label, partition in zip(('west', 'east'), partitions):
        sub = partition.slices_within(window)
        np.savez_compressed(args.out / f'parent-{label}-water.npz', bed_m=bed[sub], land=land[sub],
                            lake_id=hydraulic.lake_id[sub], area_m2=area[sub], origin_m=partition.first_xz_m, spacing_m=dx,
                            monthly_discharge_m3_s=arrays['monthly_discharge_m3_s'][(slice(None), *sub)])
    view = GridWindow(dx, x - core, z, x + core, z + core)
    exports = export_maps(args.out, window, bed, land, hydraulic.lake_id, area, hydraulic.receiver, arrays, routing,
                          node_positions=(mesh.node_x_m, mesh.node_z_m), view=view, seam_col=seam)
    report = dict(passed=routing['passed'] and positive > 0, world_seed=args.seed, grid=asdict(window),
                  sources=[asdict(w) for w in windows], partitions=[asdict(p) for p in partitions],
                  shared_tectonic_extent_m=extent,
                  joins=joins, routing=routing, water=water, exports=exports, device=device.timings(),
                  seconds=time.perf_counter() - started)
    write_json(args.out / 'acceptance.json', report)
    if not report['passed']:
        parser.exit(1, 'Cross-parent acceptance failed; see acceptance.json\n')


if __name__ == '__main__':
    main()
