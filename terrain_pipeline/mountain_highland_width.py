"""Highland share and equivalent width metrics on regular metric grids (P2 polish)."""
import numpy as np
from scipy import ndimage


def measure_highland_width(bed_m, land_mask, spacing_m, *, sigma_km=8.0, window_km=200.0, relief_threshold_m=1000.0):
    """Measure highland area share and area-weighted equivalent width inside mountain zones.

    Matches the P2 polish reference definition:
    1. Gaussian smooth land elevation with sigma = 8 km, normalized by land weight.
    2. In a 200 km sliding window, cells with (max - min) > 1000 m form the mountain zone.
    3. Mountain cells above the window midpoint (min + 0.5 * (max - min)) form the highland mask.
    4. highland_share = highland_cells / mountain_zone_cells.
    5. highland_equiv_width_km = median(4 * EDT(highland)) in km over highland cells.
    """
    land = np.asarray(land_mask, dtype=bool)
    bed = np.asarray(bed_m, dtype=np.float64)
    cell_km = float(spacing_m) / 1000.0
    sigma_cells = float(sigma_km) / cell_km

    weighted_bed = np.where(land, bed, 0.0)
    weight = ndimage.gaussian_filter(land.astype(np.float64), sigma_cells)
    smooth = ndimage.gaussian_filter(weighted_bed, sigma_cells) / np.maximum(weight, 1e-6)

    win_cells = int(float(window_km) / cell_km) | 1
    local_max = ndimage.maximum_filter(np.where(land, smooth, -1e4), size=win_cells)
    local_min = ndimage.minimum_filter(np.where(land, smooth, 1e5), size=win_cells)
    relief = local_max - local_min
    mtn_zone = land & (relief > float(relief_threshold_m))
    highland = mtn_zone & (smooth > (local_min + 0.5 * relief))

    mtn_count = int(mtn_zone.sum())
    hi_count = int(highland.sum())
    share = float(hi_count / max(mtn_count, 1)) if mtn_count > 0 else 0.0
    if hi_count > 0:
        edt_km = ndimage.distance_transform_edt(highland) * cell_km
        equiv_width_km = float(np.median(4.0 * edt_km[highland]))
    else:
        equiv_width_km = 0.0
    return dict(
        highland_share_200km=share,
        highland_equiv_width_km_200km=equiv_width_km,
        highland_cells_200km=hi_count,
        mountain_zone_cells_200km=mtn_count,
    )
