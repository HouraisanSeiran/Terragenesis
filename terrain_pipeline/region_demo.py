"""Generate and verify a finite multi-tile terrain and water product."""

import argparse
from dataclasses import asdict
import json
from pathlib import Path
import time

import numpy as np

from .mountain_gpu import MountainDevice
from .mountain_region import MountainRegionConfig, generate_mountain_region
from .pyramid_tile_grid import GridWindow
from .region_tiles import audit_refinement, audit_routing, audit_tiles, split_window
from .region_water import run_delta, seasonal_water


def write_json(path, value):
    path.write_text(json.dumps(value, ensure_ascii=False, indent=2, allow_nan=False) + '\n', encoding='utf-8')


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--out', type=Path, required=True)
    parser.add_argument('--seed', type=int, default=20260903)
    parser.add_argument('--size-cells', type=int, default=128)
    parser.add_argument('--col', type=int, default=-568, help='First parent column on the 960 m global grid')
    parser.add_argument('--row', type=int, default=-6210, help='First parent row on the 960 m global grid')
    parser.add_argument('--halo', type=int, default=8, help='Read buffer in 960 m cells')
    parser.add_argument('--device', default='cpu')
    parser.add_argument('--threads', type=int, default=2)
    parser.add_argument('--legacy-coast', action='store_true')
    parser.add_argument('--require-coastal', action='store_true', help='Fail acceptance without a shared river and a coastal event')
    args = parser.parse_args(argv)
    size = args.size_cells
    if size < 64 or any(v % 2 for v in (size, args.col, args.row)):
        parser.error('size must be at least 64 and size, row and col must be even for monthly downscaling')
    if not 0 <= args.seed < 2**64:
        parser.error('seed must be an unsigned 64-bit integer')
    if not 1 <= args.halo < size // 2:
        parser.error('halo must be positive and leave two nonempty cores')
    if args.out.exists() and (not args.out.is_dir() or any(args.out.iterdir())):
        parser.error('output directory must be new or empty')
    args.out.mkdir(parents=True, exist_ok=True)
    window = GridWindow(960, args.col, args.row, args.col + size, args.row + size)
    cores, reads = split_window(window, args.halo)
    config = MountainRegionConfig(world_seed=args.seed, origin_x_m=window.first_xz_m[0],
                                  origin_z_m=window.first_xz_m[1], size_cells=size, threads=args.threads,
                                  natural_coast=not args.legacy_coast)
    try:
        accelerator = MountainDevice(args.device, size)
    except ValueError as error:
        parser.error(str(error))
    started = time.perf_counter()

    def stage(name):
        print(f'{time.perf_counter() - started:6.1f}s  {name}', flush=True)

    parent = generate_mountain_region(config, lambda label, _: stage(label),
                                      accelerator=accelerator, include_hydrology=True)
    bed, land, lakes = (parent[key] for key in ('bed_m', 'land', 'lake_id'))
    hydraulic = parent['hydrology']
    tiles, seams = audit_tiles(window, parent, cores, reads)
    area, routing, edges = audit_routing(window, land, hydraulic.receiver, hydraulic.order, cores)
    fine, fine_bed, refinement, fine_parts = audit_refinement(window, bed, land, lakes, area, routing, args.seed)
    stage('tiles and refinement')
    water, water_arrays, donors = seasonal_water(window, hydraulic, land, edges['owner'])
    cross_donor = water_arrays['cross_donor']
    cross_receiver = water_arrays['cross_receiver']
    actual = (edges['owner'][cross_donor] > 0) & (edges['owner'][cross_receiver] > 0)
    actual &= land.ravel()[cross_donor] & land.ravel()[cross_receiver]
    q = water_arrays['monthly_cross_discharge_m3_s'][:, actual]
    water['shared_land_edges_with_flow'] = int(np.count_nonzero(q.max(axis=0) > 0))
    water['shared_land_peak_discharge_m3_s'] = float(q.max(initial=0))
    stage('monthly water')
    delta = run_delta(window, bed, land, water_arrays['monthly_discharge_m3_s'], donors, args.seed, args.out)
    stage('coastal event')

    for index, (tile, read) in enumerate(zip(tiles, reads), start=1):
        sub = read.slices_within(window)
        np.savez_compressed(args.out / f'tile-{index}.npz', **tile, area_m2=area[sub],
                            parent_receiver=hydraulic.receiver.reshape(window.shape)[sub],
                            spacing_m=read.spacing_m, origin_m=read.first_xz_m,
                            core_bounds_m=cores[index - 1].cell_bounds_m)
    np.savez_compressed(args.out / 'region.npz', bed_m=bed, land=land, lake_id=lakes, area_m2=area,
                        spacing_m=window.spacing_m, origin_m=window.first_xz_m, world_seed=np.uint64(args.seed),
                        receiver=hydraulic.receiver.reshape(window.shape), order=hydraulic.order,
                        **water_arrays)
    np.savez_compressed(args.out / 'boundary-edges.npz', **edges)
    left, left_bed, right, right_bed = fine_parts
    np.savez_compressed(args.out / 'refinement.npz', bed_m=fine_bed, origin_m=fine.first_xz_m,
                        spacing_m=fine.spacing_m, left_bed_m=left_bed, left_origin_m=left.first_xz_m,
                        right_bed_m=right_bed, right_origin_m=right.first_xz_m)
    write_json(args.out / 'lake-basins.json', list(hydraulic.basins))
    from .region_export import export_maps
    view = GridWindow(window.spacing_m, cores[0].col_start, cores[0].row_start, cores[1].col_stop, cores[1].row_stop)
    exports = export_maps(args.out, window, bed, land, lakes, area, hydraulic.receiver, water_arrays, routing,
                          node_positions=parent['node_positions'], view=view, seam_col=cores[1].col_start)
    stage('exports and offline map')
    passed = all(record['passed'] for record in (seams, routing, refinement, water))
    if args.require_coastal:
        passed &= (routing['main_donor'] is not None and delta['status'] == 'passed'
                   and water['shared_land_edges_with_flow'] > 0
                   and refinement['changed_detail_cells'] > 0 and refinement['inherited_channel_parent_cells'] > 0)
    report = dict(schema=1, passed=bool(passed), config=asdict(config), grid=asdict(window),
                  halo_cells=args.halo, core_windows=[asdict(core) for core in cores],
                  read_windows=[asdict(read) for read in reads], terrain=parent['stats'],
                  seams=seams, routing=routing, refinement=refinement, water=water, delta=delta,
                  exports=exports, device=accelerator.timings(), seconds=time.perf_counter() - started)
    write_json(args.out / 'acceptance.json', report)
    if not passed:
        raise SystemExit('Region acceptance failed; see acceptance.json')


if __name__ == '__main__':
    main()
