"""Explicit P3a calibration statistic on full, aligned 100 km blocks."""
import numpy as np

ALGORITHM_ID = "plateau-interior-block-relief-v1"


def interior_block_relief(bed, land, interior, spacing_m):
    """Select blocks with >=50% interior land; measure land p95-p05 relief.

    Alignment starts at the source grid origin. The 100 km side is rounded to
    the nearest cell; incomplete edge blocks are omitted on every source.
    """
    side = round(100000 / spacing_m)
    blocks = []
    for z in range(0, bed.shape[0] - side + 1, side):
        for x in range(0, bed.shape[1] - side + 1, side):
            section = np.s_[z:z + side, x:x + side]
            fraction = float(np.mean(interior[section] & land[section]))
            if fraction < .5:
                continue
            values = bed[section][land[section]]
            low, high = np.percentile(values, [5, 95])
            blocks.append(dict(start_zx=[z, x], interior_land_fraction=fraction,
                               land_cells=int(values.size), relief_m=float(high-low)))
    return dict(algorithm=ALGORITHM_ID, side_cells=side,
                side_km=side*spacing_m/1000, block_count=len(blocks),
                relief_median_m=float(np.median([b['relief_m'] for b in blocks])) if blocks else None,
                blocks=blocks)
