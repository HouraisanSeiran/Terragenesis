"""Coastal transition on the physical surface, before drainage is rebuilt."""

import numpy as np
from scipy.ndimage import distance_transform_edt, gaussian_filter


def _smoothstep(x):
    t = np.clip(x, 0, 1)
    return t * t * (3 - 2 * t)


def restore_coast(bed, land, seabed, spacing_m):
    """Join the terrestrial relief to the original seabed over a narrow coastal band."""
    result = np.array(bed, dtype=np.float32, copy=True)
    ocean = ~land
    result[ocean] = np.minimum(seabed[ocean], -1.)
    if not ocean.any() or not land.any():
        return result

    # Distances are measured from the approximate shoreline halfway between cells.
    inland = np.maximum(distance_transform_edt(land) - 0.5, 0.)
    offshore = np.maximum(distance_transform_edt(ocean) - 0.5, 0.)
    coastal_weight = 1. - _smoothstep((inland - 1.5) / 9.)
    # Estimate exposure away from the original coastline step. Low-relief
    # shores get a gentler ramp while locally rugged coasts retain more relief.
    interior = inland >= 2.5
    elevation = result.astype(float)
    dz, dx = (np.gradient(elevation, spacing_m, axis=axis) if size > 1 else 0.
              for axis, size in enumerate(elevation.shape))
    slope = np.hypot(dz, dx)
    support = gaussian_filter(interior.astype(float), 3., mode='nearest')
    local_slope = np.divide(gaussian_filter(slope * interior, 3., mode='nearest'), support,
                            out=np.zeros_like(slope), where=support > 1e-6)
    exposure = _smoothstep((local_slope - 0.14) / 0.55)
    cliff = _smoothstep((local_slope - 0.70) / 0.48)
    coastal_limit = 4. + (0.016 + 0.11 * exposure + 0.18 * cliff) * inland * spacing_m
    excess = np.maximum(0., result - coastal_limit)
    retained_relief = ((0.004 + 0.012 * exposure + 0.025 * cliff) * excess
                       + 0.16 * coastal_limit * -np.expm1(-excess / coastal_limit))
    result[land] -= (coastal_weight * (excess - retained_relief))[land]

    shelf_weight = 1. - _smoothstep((offshore - 0.5) / 10.)
    shelf_floor = -12. - 0.045 * offshore * spacing_m
    result[ocean] += (shelf_weight * np.maximum(0., shelf_floor - result))[ocean]
    return result
