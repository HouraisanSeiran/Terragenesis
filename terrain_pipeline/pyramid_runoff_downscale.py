"""Conservative monthly runoff redistribution using Smith–Barstad precipitation.

K5: ``orographic_precipitation_correction`` is the single orographic correction of monthly precipitation
(game scenario, not observationally calibrated). Every consumer that needs an orographically refined
precipitation field (P5 runoff weights, the weather adapter's monthly P) calls it instead of carrying its own.
"""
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


# The one precipitation parameter set (K5). Smith and Barstad (2004) leave these scenario constants to the
# application; the values are the ones the 960 m regional replay already used (mid-latitude moist layer,
# 240 s cloud-water conversion, 420 s hydrometeor fall-out), not fitted to observations.
PRECIPITATION_PARAMETERS = SmithBarstadParameters(0.003, 2000.0, 0.006, 240.0, 420.0)
PRECIPITATION_HALO_CELLS = 24
PRECIPITATION_FLOOR_FRACTION = 0.01


def parent_sample_groups(shape, spacing_m, origin_xz_m, parent_origin_xz_m, parent_spacing_m):
    """Flat group index of the nearest parent sample for every cell of a (z, x) grid, plus the group count."""
    z = np.floor((origin_xz_m[1] + np.arange(shape[0]) * spacing_m - parent_origin_xz_m[1]) / parent_spacing_m + 0.5).astype(int)
    x = np.floor((origin_xz_m[0] + np.arange(shape[1]) * spacing_m - parent_origin_xz_m[0]) / parent_spacing_m + 0.5).astype(int)
    groups = ((z - z.min())[:, None] * (x.max() - x.min() + 1) + (x - x.min())[None, :]).ravel()
    return groups, int((z.max() - z.min() + 1) * (x.max() - x.min() + 1))


def orographic_precipitation_correction(bed_m, precipitation_mm, land, spacing_m, groups, *, wind_u_m_s, wind_v_m_s,
                                        month_hours, parameters=PRECIPITATION_PARAMETERS,
                                        halo_cells=PRECIPITATION_HALO_CELLS, floor_fraction=PRECIPITATION_FLOOR_FRACTION):
    """The single orographic correction of one month of precipitation [mm] on a fine grid.

    Weight = max(P + SB anomaly x month hours, floor x P) on land (Smith and Barstad 2004, the anomaly from
    ``orographic_anomaly_mm_h`` with a reflected halo), then rescaled inside every parent sample group so each
    group keeps its own land precipitation sum. The background is the cell's own parent P, so the correction is
    local: it moves water only within a parent group and never between distant ranges. Wind is the monthly
    domain land mean, not a spatial wind field. Game scenario, not observationally calibrated.
    ``groups`` is the flat group index per cell (see ``parent_sample_groups``); ocean cells return 0.
    """
    bed = np.asarray(bed_m, dtype=np.float64)
    p = np.asarray(precipitation_mm, dtype=np.float64)
    land = np.asarray(land)
    if p.shape != bed.shape or land.shape != bed.shape or land.dtype.kind != "b" or np.any(p < 0.0) or not np.isfinite(p).all():
        raise ValueError("Finite nonnegative precipitation and an explicit boolean land mask on the terrain grid are required")
    groups = np.asarray(groups)
    if groups.size != bed.size:
        raise ValueError("One parent group index per cell is required")
    if not isfinite(month_hours) or month_hours <= 0.0 or not isfinite(floor_fraction) or not 0.0 <= floor_fraction <= 1.0:
        raise ValueError("Positive month length and a floor fraction in [0, 1] are required")
    anomaly = orographic_anomaly_mm_h(bed, spacing_m, wind_u_m_s=float(wind_u_m_s), wind_v_m_s=float(wind_v_m_s),
                                      parameters=parameters, boundary="reflect", halo_cells=halo_cells)
    weight = np.maximum(p + anomaly * month_hours, p * floor_fraction)
    weight[~land] = 0.0
    wanted = np.bincount(groups, weights=np.where(land, p, 0).ravel())
    support = np.bincount(groups, weights=weight.ravel(), minlength=wanted.size)
    if np.any((wanted > 0) & (support <= 0)):
        raise ValueError("Positive parent group precipitation lacks support")
    scale = np.divide(wanted, support, out=np.zeros_like(wanted), where=support > 0)
    result = weight * scale[groups].reshape(bed.shape)
    after = np.bincount(groups, weights=result.ravel(), minlength=wanted.size)
    return result, dict(wind_x_m_s=float(wind_u_m_s), wind_z_m_s=float(wind_v_m_s),
                        maximum_group_residual_mm=float(np.max(abs(after - wanted))), total_precip_mm=float(wanted.sum()),
                        method="SB FFT, nearest parent sample group conservation; clipped groups explicit",
                        halo_cells=int(halo_cells), floor_fraction=float(floor_fraction))


def downscale_month(parent_volume_m3, parent, height_m, child, land_mask, *,
                    wind_u_m_s, wind_v_m_s, background_mm_h, parameters,
                    boundary="periodic", halo_cells=0, minimum_background_fraction=0.,
                    precipitation_weight_mm=None):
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
    ``precipitation_weight_mm`` (K5, default None): the child-grid precipitation from the single correction
    ``orographic_precipitation_correction``; it replaces the anomaly-plus-background weight, so the runoff follows
    the same precipitation field every other consumer reads, and the wind/background/parameter arguments are
    then unused.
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

    if precipitation_weight_mm is None:
        weight = orographic_anomaly_mm_h(
            height, child.spacing_m, wind_u_m_s=wind_u_m_s, wind_v_m_s=wind_v_m_s,
            parameters=parameters, boundary=boundary, halo_cells=halo_cells,
        )
        weight += background_mm_h
        np.maximum(weight, background_mm_h * minimum_background_fraction, out=weight)
    else:
        weight = np.array(precipitation_weight_mm, dtype=np.float64)
        if weight.shape != child.shape or not np.isfinite(weight).all() or np.any(weight < 0.0):
            raise ValueError("Precipitation weights must be finite, nonnegative and match the child window")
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
