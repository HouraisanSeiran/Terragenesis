"""Benchmark one mountain CLI run in a fresh process, including PNG and file I/O."""

import argparse
import cProfile
import functools
import json
import platform
from pathlib import Path
import sys
import threading
import time

import psutil


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--repo', type=Path, default=Path(__file__).resolve().parents[1])
    parser.add_argument('--out', type=Path, required=True)
    parser.add_argument('--size-km', type=float, required=True)
    parser.add_argument('--seed', type=int)
    parser.add_argument('--origin-x-m', type=float)
    parser.add_argument('--origin-z-m', type=float)
    parser.add_argument('--device', help='Omit to benchmark the original CPU CLI')
    parser.add_argument('--profile', action='store_true', help='Save a separate profiling run')
    args = parser.parse_args()
    args.out.mkdir(parents=True, exist_ok=True)
    sys.path.insert(0, str(args.repo.resolve()))

    phases, stages = {}, {}
    process = psutil.Process()
    peak = [process.memory_info().rss]
    tree_peak = peak.copy()
    sample_interval = 0.5
    samples = 0
    stop = threading.Event()

    def sample_rss():
        nonlocal samples
        while not stop.wait(sample_interval):
            own_rss = process.memory_info().rss
            peak[0] = max(peak[0], own_rss)
            tree_rss = own_rss
            for child in process.children(recursive=True):
                try:
                    tree_rss += child.memory_info().rss
                except (psutil.NoSuchProcess, psutil.AccessDenied):
                    continue
            tree_peak[0] = max(tree_peak[0], tree_rss)
            samples += 1

    sampler = threading.Thread(target=sample_rss, daemon=True)
    sampler.start()
    started = time.perf_counter()
    from terrain_pipeline import mountain_region
    phases['module_import_s'] = time.perf_counter() - started

    generate = mountain_region.generate_mountain_region

    @functools.wraps(generate)
    def timed_generate(config, progress=None, **kwargs):
        def report(label, seconds):
            stages[label] = seconds
            if progress:
                progress(label, seconds)

        before = time.perf_counter()
        try:
            return generate(config, report, **kwargs)
        finally:
            phases['generation_s'] = time.perf_counter() - before

    render = mountain_region.save_hillshade

    @functools.wraps(render)
    def timed_render(*values, **kwargs):
        before = time.perf_counter()
        try:
            return render(*values, **kwargs)
        finally:
            phases['render_png_s'] = time.perf_counter() - before

    mountain_region.generate_mountain_region = timed_generate
    mountain_region.save_hillshade = timed_render
    cli = ['--out', str(args.out), '--size-km', str(args.size_km), '--png']
    for flag, value in (('--seed', args.seed), ('--origin-x-m', args.origin_x_m), ('--origin-z-m', args.origin_z_m)):
        if value is not None:
            cli += [flag, str(value)]
    if args.device is not None:
        cli += ['--device', args.device, '--timings', str(args.out / 'device-timings.json')]
    try:
        if args.profile:
            with cProfile.Profile() as profile:
                mountain_region.main(cli)
            profile.dump_stats(args.out / 'profile.pstats')
        else:
            mountain_region.main(cli)
        total = time.perf_counter() - started
    finally:
        stop.set()
        sampler.join()
    memory = process.memory_info()
    summary = {
        'python': platform.python_version(), 'platform': platform.platform(),
        'size_km': args.size_km, 'requested_device': args.device or 'legacy-cpu',
        'total_s': total, **phases,
        'cli_overhead_and_data_write_s': total - sum(phases.values()),
        'peak_rss_mib': max(peak[0], getattr(memory, 'peak_wset', memory.rss)) / 2**20,
        'peak_tree_rss_mib': tree_peak[0] / 2**20,
        'memory_sample_interval_s': sample_interval, 'memory_samples': samples,
        'stages_cumulative_s': stages,
    }
    (args.out / 'benchmark.json').write_text(json.dumps(summary, indent=2) + '\n', encoding='utf-8')


if __name__ == '__main__':
    main()
