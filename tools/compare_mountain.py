"""Compare two mountain outputs, with tolerances in metres and 8-bit PNG levels."""

import argparse
import json
from pathlib import Path

import numpy as np
from PIL import Image


def compare(reference, candidate):
    def config(folder):
        return json.loads((folder / 'mountain-region.json').read_text(encoding='utf-8'))['config']

    if config(reference) != config(candidate):
        raise ValueError('Mountain region parameters differ')
    with (np.load(reference / 'mountain-region.npz') as cpu,
          np.load(candidate / 'mountain-region.npz') as gpu):
        for field in ('bed_m', 'land', 'lake_id', 'spacing_m', 'origin_m'):
            if cpu[field].shape != gpu[field].shape or cpu[field].dtype != gpu[field].dtype:
                raise ValueError(f'Shape or dtype differs for {field}')
        for field in ('spacing_m', 'origin_m'):
            np.testing.assert_array_equal(cpu[field], gpu[field])
        error = np.abs(cpu['bed_m'].astype(np.float64) - gpu['bed_m'])
        if not np.isfinite(error).all():
            raise ValueError('Elevation difference contains non-finite values')
        result = dict(
            elevation_max_m=float(error.max()), elevation_rmse_m=float(np.sqrt(np.mean(error**2))),
            elevation_p99_m=float(np.percentile(error, 99)),
            land_cells_different=int(np.count_nonzero(cpu['land'] != gpu['land'])),
            lake_cells_different=int(np.count_nonzero(cpu['lake_id'] != gpu['lake_id'])),
        )

    with (Image.open(reference / 'mountain-region.png') as cpu_png,
          Image.open(candidate / 'mountain-region.png') as gpu_png):
        if cpu_png.size != gpu_png.size:
            raise ValueError('PNG canvas dimensions differ')
        pixels = np.abs(np.asarray(cpu_png.convert('RGB'), dtype=np.int16)
                        - np.asarray(gpu_png.convert('RGB'), dtype=np.int16))
    result.update(png_max_level=int(pixels.max()), png_mean_level=float(pixels.mean()),
                  png_pixels_different=int(np.count_nonzero(pixels.any(axis=2))))
    return result


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('reference', type=Path)
    parser.add_argument('candidate', type=Path)
    args = parser.parse_args()
    result = compare(args.reference, args.candidate)
    print(json.dumps(result, indent=2))
    if not within_tolerances(result):
        raise SystemExit('Output differences exceed tolerances')


def within_tolerances(result):
    return (result['elevation_max_m'] <= 0.001 and result['elevation_rmse_m'] <= 0.0001
            and result['land_cells_different'] == result['lake_cells_different'] == 0
            and result['png_max_level'] <= 2 and result['png_mean_level'] <= 0.02)


if __name__ == '__main__':
    main()
