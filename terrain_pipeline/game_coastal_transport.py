"""Opt-in game diagnostic: capped transport towards seasonally warm land."""

import numpy as np
from scipy.ndimage import gaussian_filter


COASTAL_TRANSPORT_VERSION = 'seasonal-coastal-transport-2'
SMOOTHING_M = 750_000.
REFERENCE_ANOMALY_C = 4.
FULL_TRANSPORT_ROW_COS = np.cos(np.deg2rad(45.))
ZERO_TRANSPORT_ROW_COS = np.cos(np.deg2rad(65.))


def warm_land_transport(warming_c, ocean_mask, spacing_m, max_speed_m_s, *, periodic_x=False, row_cos=None):
    """Return east/south flow-to anomalies without changing bulk evaporation.

    The prescribed seasonal warming is relative to the no-land-season
    reference temperature, before elevation lapse. Cold-season land does not
    add an offshore branch. The gradient of the smoothed anomaly is a game
    proxy for warm-season low-level inflow, not a pressure or monsoon solver.
    On a planet the anomaly tapers from 45 to 65 degrees in both hemispheres;
    convergence from this proxy is not valid on the narrow polar cells.
    """
    scale = SMOOTHING_M / spacing_m
    gradient_scale = np.sqrt(2. * np.pi) * scale * max_speed_m_s / REFERENCE_ANOMALY_C
    modes = ('nearest', 'wrap' if periodic_x else 'nearest')
    warm_land = np.where(ocean_mask, 0., np.maximum(warming_c, 0.))
    east = gaussian_filter(warm_land, scale, order=(0, 1), mode=modes) * gradient_scale
    south = gaussian_filter(warm_land, scale, order=(1, 0), mode=modes) * gradient_scale
    if row_cos is not None:
        south *= row_cos[:, None]
    scale_down = max_speed_m_s / np.maximum(max_speed_m_s, np.hypot(east, south))
    if row_cos is not None:
        blend = np.clip((row_cos - ZERO_TRANSPORT_ROW_COS) / (FULL_TRANSPORT_ROW_COS - ZERO_TRANSPORT_ROW_COS), 0., 1.)
        scale_down *= (blend**2 * (3. - 2. * blend))[:, None]
    return east * scale_down, south * scale_down
