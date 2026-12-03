"""Long-term flow on the planning layer's receiver-first hash graph."""
import numpy as np

from .drainage import accumulate_flow

CATEGORY = "A"
VERSION = "planning-long-term-flow-1"
SECONDS_PER_YEAR = 31_536_000.
REFERENCE_RUNOFF_MM = 300.


def runoff_factor(mean_runoff_mm, reference_mm=REFERENCE_RUNOFF_MM):
    """Erodibility multiplier from upstream mean annual runoff depth."""
    return np.clip((np.asarray(mean_runoff_mm) / reference_mm) ** .22, .45, 1.6)


def upstream_runoff_factor(area, weighted_area, reference_mm):
    """Apply the nonlinear factor after summing runoff and area downstream."""
    normalized = np.divide(weighted_area, area, out=np.zeros_like(weighted_area), where=area > 0.)
    return runoff_factor(normalized * reference_mm, reference_mm)


def annual_discharge(receiver, order, annual_runoff_mm, land, cell_area_m2, *, sinks=None):
    """Accumulate m³/s from annual runoff and terminate flow at optional pit nodes.

    The order remains valid when sink edges are removed. Pass the original
    geometric receiver (and no sinks) only to reproduce legacy diagnostics.
    Neither branch applies along-path losses.
    """
    land = np.asarray(land, dtype=bool)
    annual = np.asarray(annual_runoff_mm)
    area = np.asarray(cell_area_m2)
    if annual.shape != land.shape or (area.ndim and area.shape != land.shape):
        raise ValueError("Runoff, land and area must describe the same grid")
    if (not np.isfinite(annual).all() or np.any(annual < 0) or
            not np.isfinite(area).all() or np.any(area <= 0)):
        raise ValueError("Annual runoff must be nonnegative and cell area positive")
    if np.shape(receiver) != (land.size,) or np.shape(order) != (land.size,):
        raise ValueError("Runoff graph dimensions differ from the land grid")
    edges = np.asarray(receiver)
    if sinks is not None:
        mask = np.asarray(sinks, dtype=bool)
        if mask.shape != land.shape or np.any(mask & ~land):
            raise ValueError("Inland sink nodes must lie on the land grid")
        edges = edges.copy()
        edges[mask.ravel()] = -1
    # Keep the source dtype and operation order for the R34 diagnostic replay.
    area = area.item() if area.ndim == 0 else area
    local = np.where(land, annual * area * .001 / SECONDS_PER_YEAR, 0.)
    result = accumulate_flow(edges, order, local.ravel()).reshape(land.shape)
    return result


def equivalent_local_area(annual_runoff_mm, land, cell_area_m2, reference_mm, external_area_m2=None):
    """Linear A*R/R_ref to accumulate before evaluating the runoff factor.

    Returns None (the exact area-only limit) for reference runoff without imports.
    ``external_area_m2`` must already be runoff-weighted (upstream Q_eff area).
    """
    values = np.asarray(annual_runoff_mm, dtype=np.float64)
    if (not np.isfinite(reference_mm) or reference_mm <= 0 or values.shape != land.shape
            or not np.isfinite(values).all() or np.any(values < 0)):
        raise ValueError("Reference and annual runoff are invalid")
    land_values = values[land]
    if external_area_m2 is None and np.all(land_values == reference_mm):
        return None
    weights = np.where(land, (values / reference_mm) * cell_area_m2, 0.)
    if external_area_m2 is not None:
        weights += external_area_m2
    return weights.ravel()

