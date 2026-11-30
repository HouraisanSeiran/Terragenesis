"""Conservative quasi-steady carbonate transport on one local ceiling patch.

The working grid is surface finite volumes in XZ, independent of the frozen
XYZ octree used for geometry. Negative field values are rock. Y points up.
"""
from dataclasses import dataclass

import numpy as np
from numba import njit

from terrain_pipeline.adaptive_volume import freeze_sampled_volume
from terrain_pipeline.common_infra import identity
from terrain_pipeline.volume_reactive_transport import MaterialConfig


CATEGORY = "C"
ALGORITHM_VERSION = "ceiling-film-carbonate-1"
# Dilute freshwater, ideal activities at approximately 25 C. Concentrations in
# the API are mol/m3; the two carbonate dissociation constants use mol/L.
_K1 = 10.0**-6.35
_K2 = 10.0**-10.33
_KW = 1e-14
_KSP_MOL2_M6 = 10.0**-8.48 * 1e6
_HENRY_MOL_M3_ATM = 33.4
_CALCITE_VOLUME = MaterialConfig().molar_volume_m3_mol
_WATER_NU_M2_S = 1e-6
_GRAVITY_M_S2 = 9.81


@dataclass(frozen=True)
class RockSurface:
    """Properties of a voxel material exposed at the original rock-water wall."""

    lithology: str
    calcite_active_fraction: float
    reactive_area_ratio: float = 1.0
    film_mobility: float = 1.0

    def __post_init__(self):
        if (not self.lithology or not 0 <= self.calcite_active_fraction <= 1
                or not np.isfinite(self.reactive_area_ratio) or self.reactive_area_ratio <= 0
                or not np.isfinite(self.film_mobility) or self.film_mobility <= 0):
            raise ValueError("invalid rock surface parameters")


@dataclass(frozen=True)
class FilmConfig:
    """Coefficients and feed chemistry for the ideal dilute carbonate model."""

    inlet_calcium_mol_m3: float = 2.0
    inlet_dic_mol_m3: float = 4.8
    inlet_alk_mol_eq_m3: float = 4.0
    cave_co2_atm: float = 0.0006
    co2_transfer_m_s: float = 8e-5
    precipitation_rate_mol_m2_s: float = 7e-8
    coating_scale_m: float = 0.0002

    def __post_init__(self):
        values = (self.inlet_calcium_mol_m3, self.inlet_dic_mol_m3,
                  self.inlet_alk_mol_eq_m3, self.cave_co2_atm,
                  self.co2_transfer_m_s, self.precipitation_rate_mol_m2_s)
        if (not np.isfinite(values).all() or min(values) < 0
                or not np.isfinite(self.coating_scale_m) or self.coating_scale_m <= 0):
            raise ValueError("invalid film chemistry parameters")


@njit(cache=True)
def _carbonate(dic, alk, beta=0.0, gas_eq=0.0):
    """Speciation and implicit gas exchange at fixed alkalinity.

    DIC_new + beta*(CO2_new - gas_eq) = DIC_old. Speciate this equation
    for each H+, and use carbonate plus water alkalinity to find its root.
    """
    lo, hi = -14.0, 0.0
    total = dic + beta*gas_eq
    for _ in range(43):
        mid = (lo+hi)*0.5
        hydrogen = 10.0**mid
        a = _K1/hydrogen
        b = a*_K2/hydrogen
        co2 = total/(1+a+b+beta)
        trial = co2*(a+2*b) + 1000*(_KW/hydrogen-hydrogen)
        if trial > alk:
            lo = mid
        else:
            hi = mid
    ph = -(lo+hi)*0.5
    hydrogen = 10.0**(-ph)
    a = _K1/hydrogen
    b = a*_K2/hydrogen
    co2 = total/(1+a+b+beta)
    return co2*(1+a+b), co2*b, ph


@njit(cache=True)
def _precipitate(ca, dic, alk, rate_per_flow):
    """Solve local implicit one-way precipitation, consuming Ca, DIC and 2 Alk."""
    if rate_per_flow <= 0:
        return 0.0
    _, carbonate, _ = _carbonate(dic, alk)
    if ca*carbonate <= _KSP_MOL2_M6:
        return 0.0
    lower, upper = 0.0, min(ca, dic, alk/2)
    for _ in range(32):
        middle = (lower+upper)*0.5
        _, carbonate, _ = _carbonate(dic-middle, alk-2*middle)
        omega = (ca-middle)*carbonate/_KSP_MOL2_M6
        if middle < rate_per_flow*max(0.0, omega-1.0):
            lower = middle
        else:
            upper = middle
    return (lower+upper)*0.5


@njit(cache=True)
def _route(depth, mobility, area_ratio, active, feed, spacing, feed_c, gas_eq, gas_k, precip_k):
    shape = feed.shape
    nx, nz = shape
    q = feed.copy()
    stocks = feed.reshape(nx, nz, 1)*feed_c.reshape(1, 1, 3)
    mineral = np.zeros(shape)
    gas = np.zeros(shape)
    ph = np.zeros(shape)
    film = np.zeros(shape)
    qx = np.zeros(shape)
    qz = np.zeros(shape)
    outlet = np.zeros(4)
    trapped = 0.0
    # A strictly downhill edge always points to a later cell. Recompute this
    # ordering each morphology step; the finite volume sums need no iteration.
    for index in np.argsort(depth.flatten()):
        x, z = index//nz, index % nz
        if q[x, z] <= 0:
            continue
        neighbors_x = (x-1, x+1, x, x)
        neighbors_z = (z, z, z-1, z+1)
        weight = np.zeros(4)
        for side in range(4):
            i, j = neighbors_x[side], neighbors_z[side]
            # Only the downstream X face is open, with zero-gradient outflow
            # slope extrapolated from its last interior neighbor.
            if i >= nx:
                slope = (depth[x, z]-depth[x-1, z])/spacing
                face_mobility = mobility[x, z]
            elif 0 <= i < nx and 0 <= j < nz:
                slope = (depth[i, j]-depth[x, z])/spacing
                a, b = mobility[x, z], mobility[i, j]
                face_mobility = 2*a*b/(a+b)
            else:
                continue
            weight[side] = max(0.0, slope)*face_mobility
        total = weight.sum()
        if total <= 0:
            trapped += q[x, z]
            continue

        flow = q[x, z]
        area = spacing**2*area_ratio[x, z]
        film[x, z] = (3*_WATER_NU_M2_S*flow/(_GRAVITY_M_S2*spacing*total))**(1/3)
        ca, dic, alk = stocks[x, z]/flow
        exchanged, _, _ = _carbonate(dic, alk, gas_k*area/flow, gas_eq)
        growth = _precipitate(ca, exchanged, alk, precip_k*active[x, z]*area/flow)
        out = np.array((ca-growth, exchanged-growth, alk-2*growth))*flow
        mineral[x, z] = growth*flow
        gas[x, z] = (dic-exchanged)*flow
        _, _, ph[x, z] = _carbonate(exchanged-growth, alk-2*growth)
        for side in range(4):
            if weight[side] == 0:
                continue
            share = weight[side]/total
            i, j = neighbors_x[side], neighbors_z[side]
            if side <= 1:
                qx[x, z] += (1 if side == 1 else -1)*flow*share
            else:
                qz[x, z] += (1 if side == 3 else -1)*flow*share
            if i >= nx:
                outlet[0] += flow*share
                outlet[1:] += out*share
            else:
                q[i, j] += flow*share
                stocks[i, j] += out*share
    return mineral, gas, ph, film, outlet, trapped, qx, qz


def film_step(depth_m, coating_m, rock_id_xz, materials, feed_m3_s, spacing_m, dt_s, config=FilmConfig()):
    """Mix incoming fluxes, run wall/gas chemistry, then advance the ceiling.

    Depth is positive down. Coating is the accumulated vertical displacement;
    it is added to depth and compared with the coating scale after correction
    for slope. All four balances use the same transported water flux.
    """
    depth, coating, feed = (np.asarray(value, dtype=float)
                            for value in (depth_m, coating_m, feed_m3_s))
    ids = np.asarray(rock_id_xz)
    if (depth.ndim != 2 or min(depth.shape) < 2 or depth.size > 16_384
            or coating.shape != depth.shape or feed.shape != depth.shape or ids.shape != depth.shape
            or not np.isfinite(depth).all() or not np.isfinite(coating).all()
            or not np.isfinite(feed).all() or np.any(coating < 0) or np.any(feed < 0)
            or not np.issubdtype(ids.dtype, np.integer) or np.any(ids < 1)
            or np.any(ids > len(materials))
            or not np.isfinite([spacing_m, dt_s]).all() or min(spacing_m, dt_s) <= 0):
        raise ValueError("invalid wall film grid, material IDs, or step")
    table = np.array([(p.calcite_active_fraction, p.reactive_area_ratio, p.film_mobility) for p in materials])
    seed, rough_area, mobility = table[ids-1].transpose(2, 0, 1)
    surface = depth+coating
    sx, sz = np.gradient(surface, spacing_m)
    area_ratio = np.sqrt(1+sx**2+sz**2)
    # The growing calcite coating gradually replaces the exposed substrate
    # reaction coefficient. Surface mobility remains the assigned rock proxy.
    normal_coating = coating/area_ratio
    active = (1-(1-seed)*np.exp(-normal_coating/config.coating_scale_m))*rough_area
    inlet_c = np.array((config.inlet_calcium_mol_m3, config.inlet_dic_mol_m3, config.inlet_alk_mol_eq_m3))
    mineral, gas, ph, film, out, trapped, qx, qz = _route(
        surface, mobility, area_ratio, active, feed, spacing_m, inlet_c,
        _HENRY_MOL_M3_ATM*config.cave_co2_atm, config.co2_transfer_m_s,
        config.precipitation_rate_mol_m2_s)
    if trapped > feed.sum()*1e-12:
        raise ValueError("wet local sink: quasi-steady attached film does not model ponding or dripping")

    mineral_mol = mineral*dt_s
    co2_mol = float(gas.sum()*dt_s)
    precip_mol = float(mineral_mol.sum())
    inflow = np.r_[1., inlet_c]*feed.sum()*dt_s
    outflow = out*dt_s
    transferred = np.array((0., precip_mol, precip_mol+co2_mol, 2*precip_mol))
    residual = inflow-outflow-transferred
    # This vertical increment is the graph representation of the normal
    # displacement, conserving added calcite volume per projected cell.
    increment = mineral_mol*_CALCITE_VOLUME/spacing_m**2
    return dict(coating_m=coating+increment, precipitated_mol=mineral_mol, ph=ph,
        film_thickness_m=film, flux_x_m3_s=qx, flux_z_m3_s=qz,
        ledger=dict(inflow=inflow, outflow=outflow, residual=residual,
                    precipitated_mol=precip_mol, gas_carbon_to_air_mol=co2_mol))


def _wall_cells(depth_m, size_m):
    depth = np.asarray(depth_m, dtype=np.float64)
    if (depth.ndim != 2 or len(set(depth.shape)) != 1 or not 2 <= len(depth) <= 128
            or not np.isfinite(size_m) or size_m <= 0 or not np.isfinite(depth).all()
            or np.any(np.abs(depth) >= size_m/2)):
        raise ValueError("wall must stay inside a cubic local lattice")
    spacing = size_m/len(depth)
    return depth, spacing


def exposed_rock_ids(depth_m, rock_id_xyz, *, size_m, n_materials):
    """Read the substrate of each XZ wall cell from the solid side of the XYZ lattice.

    Rock IDs are 1..K; zero may be used below the original wall. The wall
    contacts the voxel containing its face on the Y-up side, even if only a
    fraction of that voxel is rock. IDs describe the original substrate.
    """
    depth, _ = _wall_cells(depth_m, size_m)
    ids = np.asarray(rock_id_xyz)
    n = len(depth)
    edges = np.linspace(-size_m/2, size_m/2, n+1)
    contact = np.searchsorted(edges, -depth, side="right")-1
    if (ids.shape != (n, n, n) or not np.issubdtype(ids.dtype, np.integer)
            or not 1 <= n_materials <= 65535 or np.any(ids < 0) or np.any(ids > n_materials)
            or np.any((ids == 0) & (np.arange(n)[None, :, None] >= contact[:, None, :]))):
        raise ValueError("every original rock voxel needs a valid material ID")
    return np.take_along_axis(ids, contact[:, None, :], axis=1)[:, 0, :]


def calcite_voxel_fraction(depth_m, coating_m, *, size_m):
    """Return XYZ volume fractions on the finite volume grid, including subvoxel growth."""
    depth, spacing = _wall_cells(depth_m, size_m)
    coating = np.asarray(coating_m, dtype=float)
    if (coating.shape != depth.shape or not np.isfinite(coating).all()
            or np.any(coating < 0) or np.any(depth+coating >= size_m/2)):
        raise ValueError("coating must stay inside the local geometry cube")
    edges = np.linspace(-size_m/2, size_m/2, len(depth)+1)
    top = np.minimum(edges[None, 1:, None], -depth[:, None, :])
    bottom = np.maximum(edges[None, :-1, None], -(depth+coating)[:, None, :])
    return np.maximum(0., top-bottom)/spacing


def freeze_wall(depth_m, coating_m, *, size_m, world_seed, parent_id=None):
    """Publish the advanced zero surface on the existing local XYZ octree."""
    depth_m, _ = _wall_cells(depth_m, size_m)
    n = len(depth_m)
    coating_m = np.asarray(coating_m, dtype=float)
    if (coating_m.shape != depth_m.shape or not np.isfinite(coating_m).all()
            or np.any(coating_m < 0) or np.any(depth_m+coating_m >= size_m/2)):
        raise ValueError("coating must stay inside the local geometry cube")
    surface = depth_m+coating_m
    padded_x = np.pad(surface, ((1, 1), (0, 0)), mode="edge")
    vertices_x = (padded_x[:-1]+padded_x[1:])*0.5
    padded_z = np.pad(vertices_x, ((0, 0), (1, 1)), mode="edge")
    vertices = (padded_z[:, :-1]+padded_z[:, 1:])*0.5
    axis = np.linspace(-size_m/2, size_m/2, n+1)
    if np.any(np.abs(vertices) >= size_m/2):
        raise ValueError("ceiling boundary left the geometry cube")
    phi = -axis[None, :, None]-vertices[:, None, :]
    if parent_id is None:
        parent_id = identity({"depth_m": depth_m}, {"algorithm": ALGORITHM_VERSION, "size_m": size_m})
    return freeze_sampled_volume(phi, origin_xyz_m=(-size_m/2,)*3, size_m=size_m,
        world_seed=world_seed, parent_identity_sha256=parent_id, max_nodes=500_000,
        operation={"algorithm_version": ALGORITHM_VERSION, "boundary": "ceiling zero surface"})
