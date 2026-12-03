"""Initial lowland relief: R25/R26 b2 and R28 t8 (adopted as base b3).

The registered R25 field has a power spectrum proportional to k**-2 between
2 and 50 km and sigma 12.527742668766516 m. R26 applied it before transient
integration, tapering from zero at 150 km to full strength at 300 km from
mountains. The R28 t8 mode instead uses a smoothstep from zero to full
strength within 0–10 km of mountains. Both modes taper to zero within 10 km
of the coast. Mountains and fixed cells are unchanged. The caller supplies the reference mountain mask; distances
are computed here, with no dependency on experiment files.

This is a finite-window FFT realization: shape is part of its identity, so
independently generated windows do not share the same overlapping field.
For a subwindow of a registered region, generate once on that region and slice.
"""
from __future__ import annotations

import hashlib

import numpy as np
from scipy.fft import fftfreq, irfft2, rfft2, rfftfreq
from scipy.ndimage import distance_transform_edt

SIGMA_M = 12.527742668766516
SEED_PURPOSE = "terrain-r25-shortwave-r"


def generate_roughness(shape, spacing_m, world_seed=20260903):
    """Return the registered, zero-mean, unit-sigma float64 field R."""
    if len(shape) != 2 or min(shape) < 2 or not np.isfinite(spacing_m) or spacing_m <= 0:
        raise ValueError("Roughness needs a 2-D grid and positive finite spacing")
    seed = int.from_bytes(hashlib.sha256(f"{int(world_seed)}:{SEED_PURPOSE}".encode()).digest()[:8], "little")
    white = np.random.Generator(np.random.PCG64(seed)).standard_normal(shape)
    k = np.hypot(fftfreq(shape[0], d=spacing_m / 1000)[:, None],
                 rfftfreq(shape[1], d=spacing_m / 1000)[None, :])
    taper = np.divide(1., k, out=np.zeros_like(k), where=(k >= 1 / 50) & (k <= 1 / 2))
    raw = irfft2(rfft2(white, workers=2) * taper, s=shape, workers=2)
    raw -= raw.mean()
    sigma = raw.std()
    if sigma == 0:
        raise ValueError("Grid has no frequencies in the 2–50 km band")
    raw /= sigma
    return raw


def roughness_weight(land, mountain_mask, fixed, spacing_m, mode="b2"):
    """Return R26 b2 or R28 t8 weights with float32 distance rounding.

    Mountain-free windows use full inland weight: outside-window mountains
    are absent. Coast distance retains R26's EDT convention at grid edges.
    """
    if mode not in ("b2", "t8"):
        raise ValueError("Roughness mode must be b2 or t8")
    land = np.asarray(land, dtype=bool)
    mountain = np.asarray(mountain_mask, dtype=bool)
    fixed = np.asarray(fixed, dtype=bool)
    if land.ndim != 2 or mountain.shape != land.shape or fixed.shape != land.shape:
        raise ValueError("Land, mountain and fixed masks must share a 2-D shape")
    if not np.isfinite(spacing_m) or spacing_m <= 0:
        raise ValueError("Spacing must be positive and finite")
    mountain = mountain & land
    if mountain.any():
        distance = (distance_transform_edt(~mountain) * spacing_m).astype('f4')
        if mode == "b2":
            inland = np.clip((distance - 150000.) / 150000., 0, 1)
        else:
            t = np.clip(distance / 10000., 0, 1)
            inland = t * t * (3 - 2 * t)
    else:
        inland = np.ones(land.shape, dtype='f4')
    coast = np.clip(distance_transform_edt(land) * spacing_m / 10000., 0, 1)
    weight = inland * (coast * coast * (3 - 2 * coast))
    weight[fixed | mountain | ~land] = 0.
    return weight


def initial_roughness_m(land, mountain_mask, fixed, spacing_m=960., world_seed=20260903, mode="b2"):
    """Return sigma times the weighted R field, in the registered order."""
    weight = roughness_weight(land, mountain_mask, fixed, spacing_m, mode)
    effective = generate_roughness(weight.shape, spacing_m, world_seed) * weight
    return SIGMA_M * effective
