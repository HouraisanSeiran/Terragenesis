"""Pyramid network entry points copied unchanged from the frozen regional module.

The original mountain_ridges network builder remains an explicit frozen dependency.
"""
from __future__ import annotations
import numpy as np
CATEGORY = "A"

SPAN_M = 2_400_000.0                 # same macro-site span as world_skeleton.regional_surface


PLATE_SPEED_M_PER_STEP = 1000.0


CONTINENTAL_CRUST_M = 35_000.0


OCEANIC_CRUST_M = 7_000.0


DEFAULT_PARAMS = dict(orogen_style='adaptive-orogens-v4')


NETWORK_PARAMS = dict(gap_mean_km=1.0e9)


def landform(world_seed, x_m, z_m):
    from terrain_pipeline.world_water_layout import landform_field
    # 35% land on the 12,288 km reference square, held to 25-50% inside the planning core
    # unless a land policy is set (world map page: its own frame and band).
    return landform_field(world_seed, x_m, z_m)


def macro_plates(world_seed, first_xz_m, shape, cell_m, plate_warp=None):
    """Plate id grid, per-plate velocity (x, z), land mask and declared crust thickness.

    ``plate_warp``: ((wavelength_m, amplitude_m), ...) domain warp applied before the
    nearest-site test, so plate boundaries curve and kink instead of being Voronoi segments.
    """
    from terrain_pipeline.hydrology_planning import _hash01, nearest_macro_site_candidates
    from terrain_pipeline.analytic_uplift_relief import value_noise
    nz, nx = shape
    X, Z = np.meshgrid(first_xz_m[0] + np.arange(nx) * cell_m, first_xz_m[1] + np.arange(nz) * cell_m)
    Xw, Zw = X, Z
    if plate_warp:
        Xw, Zw = X.astype(np.float64).copy(), Z.astype(np.float64).copy()
        for i, (wavelength, amplitude) in enumerate(plate_warp):
            Xw += amplitude * value_noise(X, Z, wavelength, world_seed, f'plate-warp-x-{i}')
            Zw += amplitude * value_noise(X, Z, wavelength, world_seed, f'plate-warp-z-{i}')
    _, sx, sz = nearest_macro_site_candidates(int(world_seed), Xw, Zw, SPAN_M, k=2)
    keys = np.stack([sx[0].ravel(), sz[0].ravel()], 1)
    sites, plate = np.unique(keys, axis=0, return_inverse=True)
    angle = np.array([2.0 * np.pi * _hash01(int(world_seed), int(ax), int(az), 731) for ax, az in sites])
    velocities = PLATE_SPEED_M_PER_STEP * np.stack([np.cos(angle), np.sin(angle)], 1)
    land = landform(world_seed, X, Z) > 0.0
    thickness = np.where(land, CONTINENTAL_CRUST_M, OCEANIC_CRUST_M)
    return plate.reshape(shape).astype(np.int32), velocities, land, thickness


def tectonic_orogen_network(world_seed, extent_m, *, params=None, plate_warp=None):
    """Build one fixed 24 km kinematic field and the candidate ridge network."""
    from terrain_pipeline.mountain_ridges import build_orogen_network
    from terrain_pipeline.pyramid_tectonics import ALGORITHM_ID as TECTONIC_FIELD_ID, build_tectonic_field

    cell_m = 24_000.0
    pad_m = 1_500_000.0
    minimum = np.floor((np.asarray(extent_m[:2]) - pad_m) / cell_m) * cell_m
    maximum = np.ceil((np.asarray(extent_m[2:]) + pad_m) / cell_m) * cell_m
    first = tuple(minimum)
    shape = tuple((np.rint((maximum - minimum) / cell_m).astype(int) + 1)[::-1])
    plate, velocities, land, declared_thickness = macro_plates(world_seed, first, shape, cell_m, plate_warp)
    field = build_tectonic_field(world_seed, first, plate, velocities, land, declared_thickness / 1000,
                                 cell_m=cell_m)
    crust = field.sample(first, shape, cell_m)
    p = dict(DEFAULT_PARAMS, **NETWORK_PARAMS, **(params or {}))
    corner = tuple(minimum - cell_m / 2)
    net, meta = build_orogen_network(
        plate, velocities, land, crust.thickness_km * 1000, cell_m=cell_m, origin_xz_m=corner,
        world_seed=int(world_seed), params=p, fast_subduction_prior=crust.fast_subduction,
    )
    meta = dict(meta, algorithm="pyramid-tectonic-orogen-candidate", world_seed=int(world_seed),
                tectonic_field_algorithm=TECTONIC_FIELD_ID,
                plate_grid=dict(first_xz_m=first, shape_zx=shape, cell_m=cell_m, plates=int(len(velocities))))
    return net, meta, field


PLATE_WARP = ((600_000., 300_000.), (200_000., 100_000.), (70_000., 35_000.))

