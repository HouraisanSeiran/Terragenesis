"""Exposed caprock and underlying material for the P3 talus process."""

from dataclasses import dataclass

import numpy as np


@dataclass(frozen=True)
class ErosionStrata:
    """Per-cell elevation of the bottom of the resistant cap in metres."""

    cap_base_m: np.ndarray
    cap_slope_deg: float = 34.0
    substrate_slope_deg: float = 15.0
    passes: int = 4

    def relax(self, height, fixed, floor_m, spacing_m, *, log=None):
        from .world_terrain import talus_relax

        cap_base = np.asarray(self.cap_base_m)
        if cap_base.shape != height.shape or not np.issubdtype(cap_base.dtype, np.floating):
            raise ValueError("Cap boundary must be a matching elevation grid")
        if not 0 < self.substrate_slope_deg < self.cap_slope_deg < 90 or self.passes < 1:
            raise ValueError("Strata need ordered slope angles and at least one pass")
        hard, soft = np.tan(np.deg2rad([self.cap_slope_deg, self.substrate_slope_deg])) * spacing_m
        # Only cells with a declared cap are mapped to the two materials.
        # No exposed-material modifier outside their tectonic support.
        active = np.isfinite(cap_base)
        result = height
        for _ in range(self.passes):
            drop = np.where(result >= cap_base, hard, soft)
            result = talus_relax(result, fixed | ~active, drop, 0.88)
            if floor_m is not None:
                np.maximum(result, floor_m, out=result, where=~fixed)
        if log is not None:
            log(dict(strata_passes=self.passes, exposed_cap_cells=int(np.sum(active & (result >= cap_base)))))
        return result
