"""Conservative monthly runoff redistribution using Smith–Barstad precipitation."""
from dataclasses import dataclass
from math import isfinite, pi
from operator import index

import numpy as np
from scipy.fft import fftfreq, irfft2, rfft2, rfftfreq

from .pyramid_tile_grid import _axis_overlap


@dataclass(frozen=True)
class SmithBarstadParameters:
    """Scenario parameters, held uniform over one FFT window and one month."""

    uplift_sensitivity_kg_m3: float
    moist_layer_height_m: float
    moist_buoyancy_frequency_s: float
    conversion_time_s: float
    fallout_time_s: float

    def __post_init__(self):
        for value in vars(self).values():
            if not isfinite(value) or value < 0.0:
                raise ValueError("Smith–Barstad parameters must be finite and nonnegative")
        if self.moist_buoyancy_frequency_s == 0.0:
            raise ValueError("Moist buoyancy frequency must be positive")


def orographic_anomaly_mm_h(height_m, spacing_m, *, wind_u_m_s, wind_v_m_s,
                            parameters, boundary="periodic", halo_cells=0):
    """Steady, nonrotating linear transfer of topography into precipitation.

    Smith and Barstad (2004), doi:10.1175/1520-0469(2004)061<1377:ALTOOP>2.0.CO;2.
    Wind is signed along increasing x/east and z/south. A periodic window is
    transformed directly, or a caller-declared reflected halo is added and
    discarded after the FFT. Reflection reduces wrap; it does not make the
    solution independent of the chosen window.
    """
    height = np.asarray(height_m, dtype=np.float64)
    if height.ndim != 2 or not height.size or not np.isfinite(height).all():
        raise ValueError("Height must be a nonempty finite (z, x) field")
    if not all(isfinite(value) for value in (spacing_m, wind_u_m_s, wind_v_m_s)) or spacing_m <= 0:
        raise ValueError("Finite wind and positive metric spacing are required")
    halo = index(halo_cells)
    if (boundary == "periodic" and halo != 0 or
            boundary == "reflect" and halo <= 0 or boundary not in ("periodic", "reflect")):
        raise ValueError("Use periodic without a halo or reflect with a positive halo")
    if (wind_u_m_s == wind_v_m_s == 0.0 or
            parameters.uplift_sensitivity_kg_m3 == 0.0 or np.max(height) == np.min(height)):
        return np.zeros_like(height)
    if halo:
        height = np.pad(height, halo, mode="reflect")

    nz, nx = height.shape
    k = (2.0 * pi) * rfftfreq(nx, d=spacing_m)
    ell = ((2.0 * pi) * fftfreq(nz, d=spacing_m))[:, None]
    sigma = wind_u_m_s * k + wind_v_m_s * ell
    horizontal = np.hypot(k, ell)
    active = sigma != 0.0
    # Remove Nyquist modes, whose sign along the sampled axis is ambiguous.
    if nx % 2 == 0:
        active[:, -1] = False
    if nz % 2 == 0:
        active[nz // 2] = False
    intrinsic = sigma[active]
    buoyancy = parameters.moist_buoyancy_frequency_s
    vertical_squared = (buoyancy / intrinsic) ** 2 - 1.0
    vertical = horizontal[active] * np.sqrt(np.abs(vertical_squared))
    # Upward radiation for propagating modes; upward decay for evanescent modes.
    m = np.where(vertical_squared >= 0, np.copysign(vertical, intrinsic), 1j * vertical)
    transfer = (
        (3600.0j * parameters.uplift_sensitivity_kg_m3 * intrinsic)
        / (1.0 - 1j * parameters.moist_layer_height_m * m)
        / (1.0 + 1j * intrinsic * parameters.conversion_time_s)
        / (1.0 + 1j * intrinsic * parameters.fallout_time_s)
    )
    spectrum = rfft2(height)
    spectrum[~active] = 0.0
    spectrum[active] *= transfer
    anomaly = irfft2(spectrum, s=height.shape)
    return anomaly[halo:-halo, halo:-halo].copy() if halo else anomaly


def downscale_month(parent_volume_m3, parent, height_m, child, land_mask, *,
                    wind_u_m_s, wind_v_m_s, background_mm_h, parameters,
                    boundary="periodic", halo_cells=0, minimum_background_fraction=0.):
    """Return one fine-grid month in m³ per cell; parent inputs use the same units.

    Both windows must cover the same physical rectangle of complete cells.
    Fine cells may straddle parent boundaries. Each parent's distribution is
    normalized over its own exact overlaps before summing contributions into
    fine cells. The resulting fine-cell totals therefore must not be treated
    as spatially uniform within straddling cells when reconstructing parents.
    Positive parent totals with no positive precipitation weight on known land
    are rejected. A declared floor fraction gives some support to known
    runoff from storage even when the linear precipitation anomaly makes all
    of a cell's simulated month dry. This does not create water volume.
    Zero parent totals and fine water cells contribute no runoff.
    """
    volume = np.asarray(parent_volume_m3, dtype=np.float64)
    height = np.asarray(height_m)
    land = np.asarray(land_mask)
    if (volume.shape != parent.shape or not np.isfinite(volume).all() or
            np.any(volume < 0.0)):
        raise ValueError("Parent volumes must be finite, nonnegative and match the parent window")
    if height.shape != child.shape or land.shape != child.shape or land.dtype.kind != "b":
        raise ValueError("Height and explicit boolean land mask must match the child window")
    if child.spacing_m >= parent.spacing_m or child.cell_bounds_m != parent.cell_bounds_m:
        raise ValueError("Downscaling requires finer cells and matching complete parent and child bounds")
    if not isfinite(background_mm_h) or background_mm_h < 0.0:
        raise ValueError("Background precipitation must be finite and nonnegative")
    if not isfinite(minimum_background_fraction) or not 0. <= minimum_background_fraction <= 1.:
        raise ValueError("A background weight fraction must be in [0, 1]")

    weight = orographic_anomaly_mm_h(
        height, child.spacing_m, wind_u_m_s=wind_u_m_s, wind_v_m_s=wind_v_m_s,
        parameters=parameters, boundary=boundary, halo_cells=halo_cells,
    )
    weight += background_mm_h
    np.maximum(weight, background_mm_h * minimum_background_fraction, out=weight)
    weight[~land] = 0.0
    x = _axis_overlap(child.col_start, child.col_stop, child.spacing_m,
                      parent.col_start, parent.col_stop, parent.spacing_m)
    z = _axis_overlap(child.row_start, child.row_stop, child.spacing_m,
                      parent.row_start, parent.row_stop, parent.spacing_m)
    support = (x @ (z @ weight).T).T
    if not np.isfinite(support).all() or np.any((volume > 0.0) & (support <= 0.0)):
        raise ValueError("Positive runoff requires finite positive precipitation weight on overlapping land")
    scale = np.divide(volume, support, out=np.zeros_like(volume), where=support > 0.0)
    result = weight * (x.T @ (z.T @ scale).T).T
    if not np.isfinite(result).all():
        raise ValueError("Redistributed runoff is not finite")
    return result
