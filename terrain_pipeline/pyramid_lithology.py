"""Deterministic P7b lithology and convergence-age inputs."""
from dataclasses import dataclass

import numpy as np
from scipy.spatial import cKDTree

from terrain_pipeline.analytic_uplift_relief import value_noise
from terrain_pipeline.pyramid_erosion_strata import ErosionStrata
from terrain_pipeline.pyramid_tectonics import COMPRESSION_STEPS

ALGORITHM_ID = "pyramid-lithology-v1"


@dataclass(frozen=True)
class Lithology:
    erodibility: np.ndarray
    strata: ErosionStrata
    active_mountain: np.ndarray
    age_model_time: np.ndarray


def convergence_age_steps(compression_support):
    """Represent the single duration available in the P2 frozen-kinematics model."""
    support = np.asarray(compression_support)
    if support.dtype != bool:
        raise ValueError("Compression support must be a boolean mask")
    return np.where(support, COMPRESSION_STEPS, 0.0)


def build_lithology(
    *, first_xz_m, spacing_m, land, initial_bed_m, rock_cap, belt_id, belt_footprint,
    network, world_seed, convergence_steps, model_time_per_step, stripe_period_m=40_000.0,
):
    """Return K, P3 cap geometry, and model-time age on the caller's native grid.

    Stripe phase is the signed distance to the nearest P2 belt-spine station
    measured along its local normal. Belt vertices and noise are world fixed.
    The caller supplies explicit P2 duration and its positive conversion into
    the time units of its P3 travel-time law.
    """
    land, bed, cap, belts, footprint, steps = map(
        np.asarray, (land, initial_bed_m, rock_cap, belt_id, belt_footprint, convergence_steps),
    )
    if land.ndim != 2 or land.dtype != bool or not all(land.shape):
        raise ValueError("Lithology requires a nonempty boolean land raster")
    if any(array.shape != land.shape for array in (bed, cap, belts, footprint, steps)):
        raise ValueError("Lithology inputs must share the native raster shape")
    if (not np.isfinite([*first_xz_m, spacing_m, model_time_per_step, stripe_period_m]).all()
            or min(spacing_m, model_time_per_step, stripe_period_m) <= 0):
        raise ValueError("Sampling and model time parameters must be finite and positive")
    if (not all(np.isfinite(a).all() for a in (bed, cap, footprint, steps)) or (steps < 0).any()
            or any((a < 0).any() or (a > 1).any() for a in (cap, footprint)) or belts.dtype.kind != "i"):
        raise ValueError("Invalid bed, capped fraction, footprint, belt label, or convergence duration")

    nz, nx = land.shape
    x = first_xz_m[0] + np.arange(nx) * spacing_m
    z = first_xz_m[1] + np.arange(nz) * spacing_m
    offsets = np.asarray(network["belt_offsets"])
    vertices = np.asarray(network["belt_xz_m"])
    if (belts < -1).any() or (belts >= len(offsets) - 1).any():
        raise ValueError("Belt labels must index P2 spines or equal -1")
    # Index spines once. Row strips limit temporary noise and query arrays.
    spines = {}
    for belt in np.unique(belts[belts >= 0]):
        spine = vertices[offsets[belt]:offsets[belt + 1]]
        if len(spine) < 2:
            raise ValueError("A stripe-bearing belt needs at least two spine points")
        tangent = np.gradient(spine.astype(np.float64), axis=0)
        length = np.linalg.norm(tangent, axis=1)
        if (length == 0).any():
            raise ValueError("P2 spine tangent must be nonzero")
        spines[belt] = cKDTree(spine), tangent / length[:, None]

    rock = np.empty(land.shape, np.float32)
    for first in range(0, nz, 64):
        last = min(first + 64, nz)
        xx, zz = np.broadcast_arrays(x[None, :], z[first:last, None])
        patches = value_noise(xx, zz, 85_000., world_seed, "p7b/lithology-patches")
        patch_detail = value_noise(xx, zz, 24_000., world_seed, "p7b/lithology-patch-detail")
        mixed = 0.75 * patches + 0.25 * patch_detail
        stripe = np.zeros(mixed.shape)
        local_belts = belts[first:last]
        for belt in np.unique(local_belts[local_belts >= 0]):
            use = local_belts == belt
            tree, tangent = spines[belt]
            positions = np.column_stack((xx[use], zz[use]))
            _, nearest = tree.query(positions)
            shift = positions - tree.data[nearest]
            axis = tangent[nearest]
            signed_m = axis[:, 0] * shift[:, 1] - axis[:, 1] * shift[:, 0]
            stripe[use] = np.cos(2 * np.pi * signed_m / stripe_period_m)
        stripe_weight = 0.60 * footprint[first:last]
        texture = (1 - stripe_weight) * mixed + stripe_weight * stripe
        # Map [-1, 1] logarithmically to [0.3, 3]. Resistant caps have lower K.
        log_k = np.log(0.3) + 0.5 * np.log(10.0) * (texture + 1.0)
        cap_fraction = np.where(cap[first:last] > 0.05, cap[first:last], 0.0)
        log_k = (1 - cap_fraction) * log_k + cap_fraction * np.log(0.3)
        rock[first:last] = np.where(land[first:last], np.exp(log_k), 1.0)
    cap_base = np.where(land & (cap > 0.05), bed - cap * 220.0, np.nan).astype(np.float32)
    active = land & (belts >= 0) & (footprint > 0) & (steps > 0)
    return Lithology(rock, ErosionStrata(cap_base), active, np.where(active, steps * model_time_per_step, 0.0))
