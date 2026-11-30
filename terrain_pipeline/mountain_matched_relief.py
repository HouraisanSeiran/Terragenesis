"""P3a fixed LP100 block selection, shared by DEM and model calibration."""
import numpy as np

ALGORITHM_ID = 'lp100-matched-block-relief-v1'


def block_relief(bed, land, low, *, unreached=None, spacing_m=960):
    """Full blocks, grid-origin aligned, with native rounded 100 km sides.

    Fractions use all block cells as denominator. Highland requires >=80%
    land with LP100>=3000m. Optional model process eligibility additionally
    requires >=50% unreached support land, without changing the class.
    Edge means a majority of land cells in [1000,3000)m; other blocks are
    reported as lowland/residual rather than discarded.
    """
    side = round(100000/spacing_m)
    rows = []
    for z in range(0, bed.shape[0]-side+1, side):
        for x in range(0, bed.shape[1]-side+1, side):
            section = np.s_[z:z+side, x:x+side]
            valid = land[section]
            if not valid.any():
                continue
            high = float(np.mean(valid & (low[section]>=3000)))
            edge = float(np.mean(valid & (low[section]>=1000) & (low[section]<3000)))
            category = 'plateau' if high>=.8 else ('edge' if edge>.5 else 'lowland')
            unreach = float(np.mean(valid & unreached[section])) if unreached is not None else None
            lo,hi = np.percentile(bed[section][valid],[5,95])
            rows.append(dict(start_zx=[z,x],kind=category,high_fraction=high,edge_fraction=edge,
                             unreached_fraction=unreach,relief_m=float(hi-lo),
                             calibration_eligible=category=='plateau' and (unreach is None or unreach>=.5)))
    eligible=[r['relief_m'] for r in rows if r['calibration_eligible']]
    return dict(algorithm=ALGORITHM_ID,side_cells=side,side_km=side*spacing_m/1000,
                block_count=len(eligible),relief_median_m=float(np.median(eligible)) if eligible else None,
                by_class={kind:dict(count=len(v:=[r['relief_m'] for r in rows if r['kind']==kind]),median_m=float(np.median(v)) if v else None) for kind in ('plateau','edge','lowland')},blocks=rows)
