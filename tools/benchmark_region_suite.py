"""Compare fixed coastal, mountain and inland scenarios in separate processes."""

import argparse
import json
from pathlib import Path
import subprocess
import sys
import time

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))

from terrain_pipeline.pyramid_tile_grid import GridWindow
from terrain_pipeline.region_tiles import sample_points
from compare_mountain import compare, within_tolerances


SCENES = {'coast': (20260916, 168000, -5460000),
          'mountain': (20260903, -464640, -5712000),
          'inland': (20260903, 140160, -5376000)}


def terrain_metrics(path):
    with np.load(path, allow_pickle=False) as arrays:
        land = arrays['land']
        values = arrays['bed_m'][land]
    return dict(land_fraction=float(land.mean()),
                land_p90_p10_m=float(np.diff(np.percentile(values, [10, 90]))[0]) if values.size else 0.)


def scene_matches(name, metrics):
    land, relief = metrics['land_fraction'], metrics['land_p90_p10_m']
    return {'coast': 0.1 <= land <= 0.9, 'mountain': land >= 0.9 and relief >= 800,
            'inland': land >= 0.95 and relief <= 300}[name]


def query_times(path):
    started = time.perf_counter()
    with np.load(path, allow_pickle=False) as product:
        bed, origin, step = product['bed_m'], product['origin_m'], int(product['spacing_m'])
    load_s = time.perf_counter() - started
    nx, nz = bed.shape[::-1]
    col, row = np.rint(np.asarray(origin) / step - 0.5).astype(int)
    window = GridWindow(step, col, row, col + nx, row + nz)
    if not np.array_equal(origin, window.first_xz_m):
        raise ValueError('Query product needs the absolute cell-centred grid')
    rng = np.random.default_rng(8729)
    columns, rows = rng.integers(nx, size=10_000), rng.integers(nz, size=10_000)
    args = window, bed, window.x_centers_m[columns], window.z_centers_m[rows]
    started = time.perf_counter()
    result = sample_points(*args)
    first_s = time.perf_counter() - started
    np.testing.assert_array_equal(result, bed[rows, columns])
    started = time.perf_counter()
    for _ in range(20):
        sample_points(*args)
    return dict(product_load_s=load_s, samples_per_batch=10_000, first_batch_s=first_s,
                warm_batch_mean_s=(time.perf_counter() - started) / 20)


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--out', required=True, type=Path)
    parser.add_argument('--device', action='append', help='Repeat to compare multiple devices with the CPU output')
    parser.add_argument('--query-product', type=Path, help='Optional region.npz for point-query measurements')
    args = parser.parse_args(argv)
    out = args.out.resolve()
    devices = list(dict.fromkeys(['cpu', *(args.device or [])]))
    if out.exists() and (not out.is_dir() or any(out.iterdir())):
        parser.error('output directory must be new or empty')
    args.out.mkdir(parents=True, exist_ok=True)
    summary = {'query': query_times(args.query_product) if args.query_product else None, 'scenes': {}}
    for scene, (seed, x, z) in SCENES.items():
        record = {'seed': seed, 'origin_m': [x, z], 'size_km': 120, 'runs': {}}
        summary['scenes'][scene] = record
        for device in devices:
            # Device selectors are recorded verbatim; ordinal syntax contains no path separators.
            if device not in ('cpu', 'auto', 'cuda') and not (device.startswith('cuda:') and device[5:].isascii()
                                                               and device[5:].isdecimal()):
                parser.error('device must be cpu, auto, cuda, or cuda:N')
            destination = out / scene / device.replace(':', '-')
            command = [sys.executable, str(ROOT / 'tools/benchmark_mountain.py'), '--out', str(destination),
                       '--size-km', '120', '--seed', str(seed), '--origin-x-m', str(x), '--origin-z-m', str(z),
                       '--device', device]
            subprocess.run(command, cwd=ROOT, check=True)
            fields = terrain_metrics(destination / 'mountain-region.npz')
            timings = json.loads((destination / 'device-timings.json').read_text(encoding='utf-8'))
            timing = json.loads((destination / 'benchmark.json').read_text(encoding='utf-8'))
            differences = compare(out / scene / 'cpu', destination) if device != 'cpu' else None
            active = not device.startswith('cuda') or timings['active_device'] == (device if ':' in device else 'cuda:0')
            record['runs'][device] = dict(timing, device=timings, terrain=fields,
                                          covers_scene=scene_matches(scene, fields), differences=differences,
                                          requested_cuda_executed=active if device.startswith('cuda') else None)
    summary['passed'] = all(run['covers_scene'] and run['requested_cuda_executed'] is not False
                            and (run['differences'] is None or within_tolerances(run['differences']))
                            for scene in summary['scenes'].values() for run in scene['runs'].values())
    (out / 'suite.json').write_text(json.dumps(summary, indent=2, allow_nan=False) + '\n', encoding='utf-8')
    if not summary['passed']:
        raise SystemExit('Scene coverage or output comparison failed; see suite.json')


if __name__ == '__main__':
    main()
