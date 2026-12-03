"""World-coordinate mid-scale relief, independent of raster extent or spacing."""

from dataclasses import dataclass
from functools import lru_cache

import numpy as np
from numba import njit, prange
from scipy.ndimage import distance_transform_edt

from .common_infra import seed_pipe_v1

CATEGORY = "F"
MIN_WAVELENGTH_M = 24_000.
MAX_WAVELENGTH_M = 500_000.
POWER_SLOPE = -3.2
COAST_TAPER_M = 50_000.
RADIAL_BANDS = 16
AZIMUTH_SECTORS = 24


@dataclass(frozen=True)
class LowlandRoughness:
    sigma_m: float = 0.

    def __post_init__(self):
        if not np.isfinite(self.sigma_m) or self.sigma_m < 0.:
            raise ValueError("Lowland relief sigma must be finite and nonnegative")


def _fraction(seed, band, sector, field):
    return (seed_pipe_v1(seed, "lowland-roughness-v1", band, sector, field) >> 11) / 2.**53


@lru_cache(maxsize=4)
def _modes(seed):
    """Hash one mode per log-frequency/azimuth bin; match 2D power density."""
    frequencies = np.geomspace(1. / MAX_WAVELENGTH_M, 1. / MIN_WAVELENGTH_M, RADIAL_BANDS + 1)
    modes = []
    for band in range(RADIAL_BANDS):
        lower, upper = frequencies[band:band + 2]
        # Integrate 2πk P(k) across a ring; the common factor cancels below.
        exponent = 2. + POWER_SLOPE
        weight = np.sqrt((upper**exponent - lower**exponent) / exponent)
        for sector in range(AZIMUTH_SECTORS):
            radial = _fraction(seed, band, sector, "radius")
            frequency = lower * (upper / lower)**radial
            angle = np.pi * (sector + _fraction(seed, band, sector, "angle")) / AZIMUTH_SECTORS
            phase = 2 * np.pi * _fraction(seed, band, sector, "phase")
            wavenumber = 2 * np.pi * frequency
            modes.append((wavenumber * np.cos(angle), wavenumber * np.sin(angle), phase, weight))
    coefficients = np.asarray(modes)
    coefficients[:, 3] /= np.sqrt(.5 * np.square(coefficients[:, 3]).sum())
    return coefficients


@njit(cache=True, parallel=True)
def _sample(x_m, z_m, coefficients):
    unit = np.empty(x_m.size)
    for cell in prange(x_m.size):
        total = 0.
        for wave_x, wave_z, phase, amplitude in coefficients:
            total += amplitude * np.cos(wave_x * x_m[cell] + wave_z * z_m[cell] + phase)
        unit[cell] = total
    return unit


def world_roughness(x_m, z_m, world_seed, options):
    """Evaluate the untapered field at any world point; sigma is pre-taper RMS."""
    x_m, z_m = np.broadcast_arrays(np.asarray(x_m, dtype=float), np.asarray(z_m, dtype=float))
    if options.sigma_m == 0.:
        return np.zeros(x_m.shape)
    unit = _sample(x_m.ravel(), z_m.ravel(), _modes(world_seed))
    return options.sigma_m * unit.reshape(x_m.shape)


def coastal_taper(land, spacing_m):
    """Linear inland distance from the coastal land cells in the world mask."""
    if land.all():
        return np.ones(land.shape)
    distance = distance_transform_edt(land, sampling=spacing_m)
    return np.clip((distance - spacing_m) / COAST_TAPER_M, 0., 1.)
