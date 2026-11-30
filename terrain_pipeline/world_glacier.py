"""Finite, explicit-area SIA flowlines with liquid/rock stores and live bed feedback.

The original short native-account glacier remains unchanged. This implementation
uses its dimensional Glen law on a bounded metric flowline, never its 900 m2
account constant. Inputs are immutable; a failed advance commits nothing.
"""

import itertools
from copy import deepcopy

import numpy as np

from terrain_pipeline.common_infra import identity
from terrain_pipeline.environment_processes import GlacierParameters

ALGORITHM = "world-explicit-area-live-bed-sia-v1"
WATER_DENSITY = 1000.0
GRAVITY = 9.80665
LATENT_J_M3 = 334000000.0
SUBLIMATION_J_M3 = 2834000000.0


def _field(value, n, name, *, signed=False):
    result = np.broadcast_to(np.asarray(value, np.float64), (n,)).copy()
    if not np.isfinite(result).all() or (not signed and np.any(result < 0)):
        raise ValueError(
            "finite " + ("signed " if signed else "nonnegative ") + name + " required"
        )
    return result


def _geometry(geometry):
    bed = np.asarray(geometry["bed_m"], np.float64)
    if bed.ndim != 1 or not 32 <= bed.size <= 512 or not np.isfinite(bed).all():
        raise ValueError("finite 32..512 cell metric flowline required")
    n = bed.size
    dx = float(geometry["spacing_m"])
    width = float(geometry["width_m"])
    if not np.isfinite([dx, width]).all() or min(dx, width) <= 0:
        raise ValueError("explicit positive spacing and width required")
    area = _field(geometry["cell_area_m2"], n, "cell_area_m2")
    if not np.allclose(area, dx * width, rtol=1e-12, atol=1e-9):
        raise ValueError("flowline area must equal actual spacing times width")
    xz = np.asarray(geometry["xz_m"], np.float64)
    if xz.shape != (n, 2) or not np.isfinite(xz).all():
        raise ValueError("explicit absolute [cell,2] xz coordinates required")
    if not np.allclose(
        np.linalg.norm(np.diff(xz, axis=0), axis=1), dx, rtol=1e-8, atol=1e-7
    ):
        raise ValueError(
            "flowline centres must follow the declared uniform metric spacing"
        )
    if np.unique(xz, axis=0).shape[0] != n:
        raise ValueError("flowline cannot own the same support twice")
    metadata = {
        key: geometry[key]
        for key in (
            "source_identity",
            "terrain_identity",
            "support_id",
            "parent_terrain_revision",
        )
    }
    gid = identity(
        {"bed_m": bed, "xz_m": xz, "area_m2": area},
        dict(metadata, spacing_m=dx, width_m=width),
    )
    return bed, area, dx, width, gid


def advance_flowline(geometry, state, forcing, *, time_edges_s, config=None):
    """Advance actual water-equivalent rates on absolute canonical time edges.

    forcing accumulation_mm/ablation_mm/sublimation_mm are finite interval
    totals [interval,cell]. Accumulation is a separately debited snow transfer;
    ablation/sublimation are demands, limited by actual ice. Melt and eroded
    solid remain in output stores until an explicit parent packet consumes them.
    """
    cfg = {
        "time_quantum_s": 3600.0,
        "max_substeps_per_quantum": 4096,
        "max_substeps": 1_000_000,
        "cfl": 0.25,
        "erosion": True,
    }
    cfg.update(config or {})
    quantum = float(cfg["time_quantum_s"])
    if not np.isfinite(quantum) or quantum <= 0 or not 0 < cfg["cfl"] <= 0.25:
        raise ValueError("positive canonical time quantum and CFL <=.25 required")
    for key in ("max_substeps_per_quantum", "max_substeps"):
        if type(cfg[key]) is not int or cfg[key] < 1:
            raise ValueError("positive integer " + key + " required")
    initial_bed, area, dx, width, gid = _geometry(geometry)
    n = initial_bed.size
    parameters = GlacierParameters(**cfg.get("parameters", {}))
    edges = np.asarray(time_edges_s, np.float64)
    if (
        edges.ndim != 1
        or not 2 <= edges.size <= 513
        or not np.isfinite(edges).all()
        or np.any(np.diff(edges) <= 0)
    ):
        raise ValueError("bounded strictly increasing physical time edges required")
    if not np.allclose(edges / quantum, np.rint(edges / quantum), rtol=0, atol=1e-8):
        raise ValueError(
            "time edges must lie on the declared absolute canonical quantum"
        )
    previous = deepcopy(state or {})
    if previous and (
        previous.get("geometry_identity") != gid
        or previous["physical_time_s"] != edges[0]
    ):
        raise ValueError("glacier geometry identity or physical time differs")
    bed = _field(previous.get("bed_m", initial_bed), n, "bed_m", signed=True)
    thickness = _field(
        previous.get("ice_thickness_m", geometry.get("ice_thickness_m", 0.0)),
        n,
        "ice_thickness_m",
    )
    rock = _field(
        previous.get("remaining_bedrock_m3", geometry["bedrock_erodible_m3"]),
        n,
        "remaining_bedrock_m3",
    )
    liquid = _field(
        previous.get("pending_melt_water_m3", 0.0), n, "pending_melt_water_m3"
    )
    sediment = _field(
        previous.get("pending_sediment_solid_m3", 0.0), n, "pending_sediment_solid_m3"
    )
    if np.any(thickness > parameters.max_thickness_m):
        raise ValueError("initial ice exceeds declared maximum thickness")
    count = edges.size - 1
    demands = {}
    for name in ("accumulation_mm", "ablation_mm", "sublimation_mm"):
        value = np.asarray(forcing.get(name, np.zeros((count, n))), np.float64)
        if (
            value.shape != (count, n)
            or not np.isfinite(value).all()
            or np.any(value < 0)
        ):
            raise ValueError("finite nonnegative [interval,cell] " + name + " required")
        demands[name] = value
    start_ice = thickness * area
    start_rock, start_liquid, start_sediment, start_bed = (
        rock.copy(),
        liquid.copy(),
        sediment.copy(),
        bed.copy(),
    )
    rho = parameters.ice_density_kg_m3
    factor = WATER_DENSITY / rho
    acc = np.zeros((count, n))
    melt = np.zeros_like(acc)
    sublimation = np.zeros_like(acc)
    removed = np.zeros_like(acc)
    transport = np.zeros((count, n + 1))
    snapshots = [thickness.copy()]
    steps = 0
    prefactor = (
        2
        * parameters.creep_parameter_pa_n_s
        / (parameters.glen_exponent + 2)
        * (rho * GRAVITY) ** parameters.glen_exponent
    )
    for interval, (begin, end) in enumerate(itertools.pairwise(edges)):
        rates = {
            key: value[interval] / 1000.0 * area / (end - begin)
            for key, value in demands.items()
        }
        current = begin
        while current < end:
            stop = min(end, (round(current / quantum) + 1) * quantum)
            local_steps = 0
            while current < stop:
                surface = bed + thickness
                slope = np.diff(surface) / dx
                h = 0.5 * (thickness[:-1] + thickness[1:])
                diffusivity = (
                    prefactor
                    * h ** (parameters.glen_exponent + 2)
                    * abs(slope) ** (parameters.glen_exponent - 1)
                )
                limit = (
                    np.inf
                    if not np.any(diffusivity > 0)
                    else cfg["cfl"] * dx * dx / float(diffusivity.max())
                )
                dt = min(stop - current, limit)
                if dt <= np.finfo(float).eps * max(abs(current), 1.0):
                    raise ValueError(
                        "ice stability requires a smaller supported time scale"
                    )
                steps += 1
                local_steps += 1
                if (
                    steps > cfg["max_substeps"]
                    or local_steps > cfg["max_substeps_per_quantum"]
                ):
                    raise ValueError(
                        "glacier fixed work budget exhausted; original state unchanged"
                    )
                # Test the forced surface before committing mass. Accumulation
                # can tighten the old-surface CFL, so refine this same step.
                for _ in range(64):
                    added = rates["accumulation_mm"] * dt
                    volume = thickness * area + added * factor
                    melted = np.minimum(rates["ablation_mm"] * dt, volume / factor)
                    volume -= melted * factor
                    vapor = np.minimum(rates["sublimation_mm"] * dt, volume / factor)
                    volume -= vapor * factor
                    trial_thickness = volume / area
                    slope = np.diff(bed + trial_thickness) / dx
                    h = 0.5 * (trial_thickness[:-1] + trial_thickness[1:])
                    diffusion = (
                        prefactor
                        * h ** (parameters.glen_exponent + 2)
                        * abs(slope) ** (parameters.glen_exponent - 1)
                    )
                    if np.all(diffusion * dt <= cfg["cfl"] * dx * dx * (1 + 1e-12)):
                        break
                    dt *= 0.5
                else:
                    raise ValueError(
                        "mass forcing exceeds bounded glacier CFL refinement"
                    )
                face = np.zeros(n + 1)
                face[1:-1] = -width * diffusion * slope * dt
                outgoing = np.maximum(face[1:], 0.0) + np.maximum(-face[:-1], 0.0)
                scale = np.minimum(
                    1.0, np.divide(volume, outgoing, out=np.ones(n), where=outgoing > 0)
                )
                donor = np.where(face[1:-1] >= 0, scale[:-1], scale[1:])
                face[1:-1] *= donor
                volume += face[:-1] - face[1:]
                if np.any(volume < -1e-8):
                    raise RuntimeError("negative ice after bounded transfer")
                thickness = np.maximum(volume, 0.0) / area
                if np.any(thickness > parameters.max_thickness_m):
                    raise ValueError(
                        "ice exceeds declared maximum thickness; no silent clipping"
                    )
                erosion = np.zeros(n)
                if cfg["erosion"]:
                    work = 0.5 * (abs(face[:-1]) + abs(face[1:]))
                    erosion = np.minimum(
                        rock, parameters.erosion_proxy_coefficient * work
                    )
                    rock -= erosion
                    bed -= erosion / area
                    sediment += erosion
                liquid += melted
                acc[interval] += added
                melt[interval] += melted
                sublimation[interval] += vapor
                removed[interval] += erosion
                transport[interval] += face
                current += dt
            current = stop
        snapshots.append(thickness.copy())
    ice_end = thickness * area
    divergence = transport[:, :-1].sum(axis=0) - transport[:, 1:].sum(axis=0)
    ice_residual = (
        ice_end
        - start_ice
        - factor * (acc - melt - sublimation).sum(axis=0)
        - divergence
    )
    water_residual = (
        start_ice.sum() / factor
        + start_liquid.sum()
        + acc.sum()
        - ice_end.sum() / factor
        - liquid.sum()
        - sublimation.sum()
    )
    solid_residual = (
        start_rock.sum() + start_sediment.sum() - rock.sum() - sediment.sum()
    )
    state_out = {
        "geometry_identity": gid,
        "physical_time_s": float(edges[-1]),
        "bed_m": bed,
        "ice_thickness_m": thickness,
        "remaining_bedrock_m3": rock,
        "pending_melt_water_m3": liquid,
        "pending_sediment_solid_m3": sediment,
    }
    arrays = {
        "ice_thickness_m": np.asarray(snapshots),
        "ice_surface_m": bed + thickness,
        "bed_m": bed,
        "bed_change_m": bed - start_bed,
        "cell_area_m2": area,
        "ice_initial_volume_m3": start_ice,
        "ice_final_volume_m3": ice_end,
        "initial_bedrock_m3": start_rock,
        "final_bedrock_m3": rock,
        "initial_liquid_m3": start_liquid,
        "final_liquid_m3": liquid,
        "initial_sediment_m3": start_sediment,
        "final_sediment_m3": sediment,
        "accumulation_water_m3": acc,
        "melt_water_m3": melt,
        "sublimation_water_m3": sublimation,
        "eroded_rock_m3": removed,
        "face_ice_transfer_m3": transport,
        "cell_ice_residual_m3": ice_residual,
    }
    ledger = {
        "water_residual_m3": float(water_residual),
        "solid_residual_m3": float(solid_residual),
        "ice_max_cell_residual_m3": float(abs(ice_residual).max()),
        "accumulation_water_m3": float(acc.sum()),
        "melt_water_m3": float(melt.sum()),
        "sublimation_water_m3": float(sublimation.sum()),
        "rock_removed_m3": float(removed.sum()),
        "latent_melt_demand_j": float(melt.sum() * LATENT_J_M3),
        "latent_sublimation_demand_j": float(sublimation.sum() * SUBLIMATION_J_M3),
    }
    return {
        "state": state_out,
        "arrays": arrays,
        "ledger": ledger,
        "metadata": {
            "algorithm": ALGORITHM,
            "geometry_identity": gid,
            "parameters": parameters.identity(),
            "time_quantum_s": quantum,
            "substeps": steps,
            "physical_time_s": float(edges[-1]),
            "erosion": "finite transport-related proxy using actual donor-limited ice transfer; live bed feedback",
            "ends": "closed ice faces; liquid and sediment retained until parent packet handoff",
            "energy": "degree-day/declared ablation demand; latent demand recorded, not a solved ice enthalpy model",
            "limits": [
                "deformation only; no sliding, calving, ice thermodynamics or lateral branching"
            ],
        },
    }


# Independent opt-in two-dimensional model; the flowline implementation above
# and its identity intentionally remain byte-for-byte unchanged.
VALLEY_2D_ALGORITHM = "world-valley-2d-shared-face-sia-v1"
SECONDS_PER_YEAR = 365.25 * 86400.0
# Effective sliding is an opt-in extension of the same shared-face kernel. The
# deformation-only law and its identity above stay untouched; enabling sliding
# switches to this separate algorithm identity and binds U0 to the entry's year.
VALLEY_2D_SLIDING_ALGORITHM = "world-valley-2d-shared-face-sia-effective-sliding-v1"


def _valley_field(value, shape, name, *, signed=False):
    array = np.broadcast_to(np.asarray(value, np.float64), shape).copy()
    if not np.isfinite(array).all() or (not signed and np.any(array < 0)):
        raise ValueError("finite " + ("signed " if signed else "nonnegative ") + name + " required")
    return array


def _valley_faces(bed, thickness, dx, dz, prefactor, exponent):
    """SIA q=-Gamma H^(n+2)|grad(b+H)|^(n-1)grad(b+H), m2/s.

    Each internal face is evaluated once. Cross-face transverse gradients are
    averaged cell gradients, not independent one-dimensional flowline solves.
    The external faces are closed. No sliding or bed modification is included.
    """
    surface = bed + thickness
    gradient_z, gradient_x = np.gradient(surface, dz, dx)
    slope_x = np.diff(surface, axis=1) / dx
    slope_z = np.diff(surface, axis=0) / dz
    cross_z = 0.5 * (gradient_z[:, :-1] + gradient_z[:, 1:])
    cross_x = 0.5 * (gradient_x[:-1, :] + gradient_x[1:, :])
    h_x = 0.5 * (thickness[:, :-1] + thickness[:, 1:])
    h_z = 0.5 * (thickness[:-1, :] + thickness[1:, :])
    d_x = prefactor * h_x ** (exponent + 2) * (slope_x**2 + cross_z**2) ** ((exponent - 1) / 2)
    d_z = prefactor * h_z ** (exponent + 2) * (slope_z**2 + cross_x**2) ** ((exponent - 1) / 2)
    return -d_x * slope_x, -d_z * slope_z, d_x, d_z


def _outflow_sides(value):
    """Canonical opt-in sides; [] retains the exact historical closed path."""
    order = ("west", "east", "north", "south")
    if not isinstance(value, (list, tuple)) or any(side not in order for side in value):
        raise ValueError("outflow_sides must be a list of west/east/north/south")
    if len(set(value)) != len(value):
        raise ValueError("duplicate outflow side")
    return tuple(side for side in order if side in value)


def _boundary_export(face_x, face_z):
    """Signed outward ICE volume from full face arrays (no internal transfer)."""
    return float(-face_x[:, 0].sum() + face_x[:, -1].sum()
                 - face_z[0, :].sum() + face_z[-1, :].sum())


def _valley_outflow_faces(bed, h, dx, dz, prefactor, exponent, speed, sides):
    """Finite-window approximation: extrapolate the real one-sided surface slope.

    No fictitious zero-H exterior and no incoming ice. Boundary H is the actual
    edge donor H. Tangential slope is the edge cell gradient. Returns signed full
    SIA/slide faces and directional diffusion maxima for the same explicit CFL.
    This is not a globally continuous exterior solution or a calving model.
    """
    gz, gx = np.gradient(bed + h, dz, dx)
    qx = np.zeros((h.shape[0], h.shape[1] + 1))
    qz = np.zeros((h.shape[0] + 1, h.shape[1]))
    sx, sz = np.zeros_like(qx), np.zeros_like(qz)
    dmax = [0.0, 0.0]
    for side in sides:
        if side in ("west", "east"):
            col, face, outward = (0, 0, -1) if side == "west" else (-1, -1, 1)
            normal, cross, donor = gx[:, col], gz[:, col], h[:, col]
            target, slide, axis = qx[:, face], sx[:, face], 0
        else:
            row, face, outward = (0, 0, -1) if side == "north" else (-1, -1, 1)
            normal, cross, donor = gz[row, :], gx[row, :], h[row, :]
            target, slide, axis = qz[face, :], sz[face, :], 1
        active = (-normal * outward) > 0
        diffusion = prefactor * donor ** (exponent + 2) * (normal**2 + cross**2) ** ((exponent - 1) / 2)
        target[:] = np.where(active, -diffusion * normal, 0)
        slide[:] = np.where(active, -speed * donor * normal / np.sqrt(1 + normal**2 + cross**2), 0)
        dmax[axis] = max(dmax[axis], float(np.max(np.where(active, diffusion, 0))))
    return qx, qz, sx, sz, dmax


def _valley_transfer(volume, q_x, q_z, dt, dx, dz, split=None, boundary=None, boundary_split=None):
    """Single shared-face donor-limited volume transfer, without clipping H.

    The donor limit is applied once to the TOTAL face flux, so q_SIA+q_slide
    combined can never exceed the donor's own ice. ``split`` optionally names a
    component of that same total as (q_split_x, q_split_z); its faces are scaled
    by the donor's identical factor and returned, so the components sum to the
    real limited transfer instead of the unlimited raw request.
    """
    nz, nx = volume.shape
    face_x = np.zeros((nz, nx + 1))
    face_z = np.zeros((nz + 1, nx))
    face_x[:, 1:-1] = q_x * dz * dt
    face_z[1:-1, :] = q_z * dx * dt
    if boundary is not None:
        face_x[:, 0] = boundary[0][:, 0] * dz * dt
        face_x[:, -1] = boundary[0][:, -1] * dz * dt
        face_z[0, :] = boundary[1][0, :] * dx * dt
        face_z[-1, :] = boundary[1][-1, :] * dx * dt
        if (np.any(face_x[:, 0] > 0) or np.any(face_x[:, -1] < 0)
                or np.any(face_z[0, :] > 0) or np.any(face_z[-1, :] < 0)):
            raise ValueError("outflow-only faces cannot supply ice")
    outgoing = (np.maximum(face_x[:, 1:], 0) + np.maximum(-face_x[:, :-1], 0)
                + np.maximum(face_z[1:, :], 0) + np.maximum(-face_z[:-1, :], 0))
    scale = np.ones_like(volume)
    limited = outgoing > volume
    # Round toward zero only on limited donors, so subtracting their outgoing
    # inventory cannot leave a negative roundoff remainder. No mass is added.
    scale[limited] = np.nextafter(volume[limited] / outgoing[limited], 0.0)
    face_x[:, 1:-1] *= np.where(face_x[:, 1:-1] >= 0, scale[:, :-1], scale[:, 1:])
    face_z[1:-1, :] *= np.where(face_z[1:-1, :] >= 0, scale[:-1, :], scale[1:, :])
    if boundary is not None:
        face_x[:, 0] *= scale[:, 0]
        face_x[:, -1] *= scale[:, -1]
        face_z[0, :] *= scale[0, :]
        face_z[-1, :] *= scale[-1, :]
    outgoing = (np.maximum(face_x[:, 1:], 0) + np.maximum(-face_x[:, :-1], 0)
                + np.maximum(face_z[1:, :], 0) + np.maximum(-face_z[:-1, :], 0))
    if boundary is not None:
        # Four separately rounded products and their sum can still exceed V by
        # an ulp after nextafter(V / requested, 0). Tighten only the affected
        # donor's ONE scale, then regenerate ALL its faces from raw requests.
        # The split below uses this same final scale; no H/mass is clipped or
        # added, and the historical closed arithmetic is left untouched.
        overspent = outgoing > volume
        while np.any(overspent):
            scale[overspent] = np.nextafter(scale[overspent], 0.0)
            face_x[:, 1:-1] = (q_x * dz * dt
                * np.where(q_x >= 0, scale[:, :-1], scale[:, 1:]))
            face_z[1:-1, :] = (q_z * dx * dt
                * np.where(q_z >= 0, scale[:-1, :], scale[1:, :]))
            face_x[:, 0] = boundary[0][:, 0] * dz * dt * scale[:, 0]
            face_x[:, -1] = boundary[0][:, -1] * dz * dt * scale[:, -1]
            face_z[0, :] = boundary[1][0, :] * dx * dt * scale[0, :]
            face_z[-1, :] = boundary[1][-1, :] * dx * dt * scale[-1, :]
            outgoing = (np.maximum(face_x[:, 1:], 0) + np.maximum(-face_x[:, :-1], 0)
                        + np.maximum(face_z[1:, :], 0) + np.maximum(-face_z[:-1, :], 0))
            overspent = outgoing > volume
    incoming = (np.maximum(-face_x[:, 1:], 0) + np.maximum(face_x[:, :-1], 0)
                + np.maximum(-face_z[1:, :], 0) + np.maximum(face_z[:-1, :], 0))
    result = (volume - outgoing) + incoming
    if np.any(result < 0) or not np.isfinite(result).all():
        raise RuntimeError("negative or nonfinite ice after shared-face transfer")
    if split is not None:
        split_x = np.zeros((nz, nx + 1))
        split_z = np.zeros((nz + 1, nx))
        split_x[:, 1:-1] = split[0] * dz * dt
        split_z[1:-1, :] = split[1] * dx * dt
        split_x[:, 1:-1] *= np.where(split_x[:, 1:-1] >= 0, scale[:, :-1], scale[:, 1:])
        split_z[1:-1, :] *= np.where(split_z[1:-1, :] >= 0, scale[:-1, :], scale[1:, :])
        if boundary_split is not None:
            split_x[:, 0] = boundary_split[0][:, 0] * dz * dt * scale[:, 0]
            split_x[:, -1] = boundary_split[0][:, -1] * dz * dt * scale[:, -1]
            split_z[0, :] = boundary_split[1][0, :] * dx * dt * scale[0, :]
            split_z[-1, :] = boundary_split[1][-1, :] * dx * dt * scale[-1, :]
        return result, face_x, face_z, int(np.count_nonzero(limited)), (split_x, split_z)
    return result, face_x, face_z, int(np.count_nonzero(limited))


def _valley_slide_flux(bed, thickness, dx, dz, speed_m_s):
    """Effective sliding q_slide=H_donor*u on the same shared faces as the SIA.

    u_i = -U0 * grad_i(b+H) / sqrt(1 + |grad(b+H)|^2), U0 in m/s. This is a
    declared GAME-level effective-sliding approximation of thin-ice acceleration:
    it is not basal-water pressure, Coulomb friction or a calibrated sliding law,
    and there is no distance decay or remote ice abstraction. The donor cell
    supplies its own thickness, so a dry donor and a flat ice surface move nothing.
    """
    surface = bed + thickness
    gradient_z, gradient_x = np.gradient(surface, dz, dx)
    slope_x = np.diff(surface, axis=1) / dx
    slope_z = np.diff(surface, axis=0) / dz
    cross_z = 0.5 * (gradient_z[:, :-1] + gradient_z[:, 1:])
    cross_x = 0.5 * (gradient_x[:-1, :] + gradient_x[1:, :])
    u_x = -speed_m_s * slope_x / np.sqrt(1 + slope_x**2 + cross_z**2)
    u_z = -speed_m_s * slope_z / np.sqrt(1 + slope_z**2 + cross_x**2)
    h_x = np.where(u_x >= 0, thickness[:, :-1], thickness[:, 1:])
    h_z = np.where(u_z >= 0, thickness[:-1, :], thickness[1:, :])
    return h_x * u_x, h_z * u_z


def _valley_stability(d_x, d_z, dx, dz, speed_m_s, h_max):
    """Explicit stability bound that also covers sliding transport.

    The deformation part is the nonlinear diffusion bound (d/dx^2 + d/dz^2).
    Sliding adds two terms: an advection bound (|u| <= U0) and the nonlinear
    diffusion created by u depending on grad(b+H) (|du/dgrad| <= U0, scaled by
    the current maximum donor thickness). dt is therefore estimated from the
    total transport, never rescued afterwards by donor limiting or clipping.
    With speed 0 the result is bit-identical to the old deformation-only bound.
    """
    stability = float(d_x.max() / dx**2 + d_z.max() / dz**2)
    if speed_m_s > 0:
        stability += speed_m_s * (1.0 / dx + 1.0 / dz)
        stability += h_max * speed_m_s * (1.0 / dx**2 + 1.0 / dz**2)
    return stability


def advance_valley_2d(geometry, state, forcing, *, time_edges_s, config=None):
    """Advance bounded rectangular ice H[z,x] with metric shared-face SIA.

    geometry: bed_m [z,x], dx_m, dz_m, origin_xz_m (first cell centre),
      source_identity, terrain_identity; optional initial ice_thickness_m.
    forcing: accumulation_water_m / ablation_water_m, nonnegative finite
      interval totals [interval,z,x], in metres WATER equivalent. Accumulation
      is an explicitly supplied/debited external snow budget, not inferred or
      recycled melt. Ablation is a demand limited by ice after accumulation.
    state: returned dictionary, also directly saveable with numpy.savez.
    time_edges_s: absolute seconds on time_quantum_s boundaries. Callers must
      split forcing proportionally when splitting an interval for restart.

    Outputs include cumulative signed face transfers (m3 ice), cell source/melt
    water (m3), final face q (m2/s), and q/H velocity (m/s). The bed is immutable,
    boundaries closed by default; pending melt is retained, NOT routed to rivers.
    config["outflow_sides"] optionally lists west/east/north/south. On selected
    sides the true b+H one-sided slope is extrapolated, with edge donor H, only
    outwards. This finite-window approximation supplies no external ice and is
    NOT global continuity. Boundary/internal requests share one donor cap.
    Signed outer faces enter cell divergence; boundary_export_ice_m3 and
    boundary_export_water_m3 are interval cell exports, NOT liquid melt. State
    boundary_ice_out_m3 / boundary_water_out_m3 accumulate across restart. Empty
    sides retain the old keys/identity. Both generation wrappers accept the same
    option, save cumulative export fields and include export WE in all water sums.
    This is an independent first-order shallow-ice approximation, not Stokes.

    config["effective_sliding_speed_m_per_year"] (default 0) adds a declared
    effective sliding speed scale converted to m/s with config["seconds_per_year"]
    (the entry's own year length). It is NOT basal physics: u=-U0*grad(b+H)/
    sqrt(1+|grad(b+H)|^2), q_slide=H_donor*u on the same shared faces, added to
    the SIA total before the single donor limit. Default/explicit 0 keeps the old
    algorithm identity and every old number bit-identical; a positive value is a
    separate algorithm identity bound to U0 and the year length.
    """
    cfg = {"time_quantum_s": SECONDS_PER_YEAR / 12, "cfl": 0.20,
           "max_substeps": 200000, "max_wall_s": 300.0, "parameters": {},
           "effective_sliding_speed_m_per_year": 0.0, "seconds_per_year": SECONDS_PER_YEAR,
           "outflow_sides": []}
    cfg.update(config or {})
    sides = _outflow_sides(cfg["outflow_sides"])
    quantum = float(cfg["time_quantum_s"])
    cfl = float(cfg["cfl"])
    wall = float(cfg["max_wall_s"])
    if not np.isfinite([quantum, cfl, wall]).all() or quantum <= 0 or wall <= 0 or not 0 < cfl <= 0.24:
        raise ValueError("positive quantum/wall budget and CFL in (0,.24] required")
    sliding_m_per_year = float(cfg["effective_sliding_speed_m_per_year"])
    year_s = float(cfg["seconds_per_year"])
    if (not np.isfinite([sliding_m_per_year, year_s]).all() or sliding_m_per_year < 0
            or year_s <= 0):
        raise ValueError("nonnegative effective sliding speed and positive year seconds required")
    sliding_m_s = sliding_m_per_year / year_s
    if type(cfg["max_substeps"]) is not int or cfg["max_substeps"] < 1:
        raise ValueError("positive integer max_substeps required")
    bed = np.asarray(geometry["bed_m"], np.float64).copy()
    if bed.ndim != 2 or min(bed.shape) < 3 or max(bed.shape) > 513 or not np.isfinite(bed).all():
        raise ValueError("finite rectangular 3..513 cell axes bed_m required")
    shape = bed.shape
    dx, dz = float(geometry["dx_m"]), float(geometry["dz_m"])
    origin = np.asarray(geometry["origin_xz_m"], np.float64)
    if not np.isfinite([dx, dz]).all() or min(dx, dz) <= 0 or origin.shape != (2,) or not np.isfinite(origin).all():
        raise ValueError("positive metric dx/dz and finite first-centre origin required")
    area = dx * dz
    parameters = GlacierParameters(**cfg["parameters"])
    parameter_identity = parameters.identity()
    gid = identity({"bed_m": bed}, {"dx_m": dx, "dz_m": dz, "origin_xz_m": origin.tolist(),
                                  "source_identity": geometry["source_identity"],
                                  "terrain_identity": geometry["terrain_identity"]})
    if sliding_m_s > 0:
        model_id = identity({}, {"algorithm": VALLEY_2D_SLIDING_ALGORITHM, "geometry": gid,
                                "parameters": parameter_identity, "quantum_s": quantum, "cfl": cfl,
                                "effective_sliding_speed_m_per_year": sliding_m_per_year,
                                "seconds_per_year": year_s,
                                "sliding_law": "u=-U0*grad(b+H)/sqrt(1+|grad(b+H)|^2); q=H_donor*u"})
    else:
        model_id = identity({}, {"algorithm": VALLEY_2D_ALGORITHM, "geometry": gid,
                                "parameters": parameter_identity, "quantum_s": quantum, "cfl": cfl})
    if sides:
        model_id = identity({}, {"base_model": model_id, "outflow_sides": sides,
                                 "boundary_algorithm": "one-sided-surface-outflow-only-v1"})
    edges = np.asarray(time_edges_s, np.float64)
    if (edges.ndim != 1 or not 2 <= edges.size <= 513 or not np.isfinite(edges).all()
            or np.any(np.diff(edges) <= 0)
            or not np.allclose(edges / quantum, np.rint(edges / quantum), rtol=0, atol=1e-8)):
        raise ValueError("strictly increasing physical time edges on canonical quantum required")
    previous = state or {}
    if previous and (previous.get("model_identity") != model_id or previous.get("physical_time_s") != edges[0]):
        raise ValueError("2D state model identity or physical time differs")
    thickness = _valley_field(previous.get("ice_thickness_m", geometry.get("ice_thickness_m", 0)), shape, "ice_thickness_m")
    if np.any(thickness > parameters.max_thickness_m):
        raise ValueError("initial ice exceeds declared maximum thickness")
    liquid = _valley_field(previous.get("pending_melt_water_m3", 0), shape, "pending_melt_water_m3")
    initial_liquid = liquid.copy()
    initial_ice = thickness * area
    initial_thickness = thickness.copy()
    count = edges.size - 1
    demands = {}
    for name in ("accumulation_water_m", "ablation_water_m"):
        value = np.asarray(forcing.get(name, np.zeros((count,) + shape)), np.float64)
        if value.shape != (count,) + shape or not np.isfinite(value).all() or np.any(value < 0):
            raise ValueError("finite nonnegative [interval,z,x] " + name + " required")
        demands[name] = value
    accumulated = np.zeros(shape)
    melted = np.zeros(shape)
    transport_x = np.zeros((shape[0], shape[1] + 1))
    transport_z = np.zeros((shape[0] + 1, shape[1]))
    # Sliding/deformation sub-accounts of the same limited faces; the two always
    # sum to the actual donor-limited transfer, never to an unlimited raw request.
    slide_transport_x = np.zeros((shape[0], shape[1] + 1))
    slide_transport_z = np.zeros((shape[0] + 1, shape[1]))
    sia_transport_x = np.zeros((shape[0], shape[1] + 1))
    sia_transport_z = np.zeros((shape[0] + 1, shape[1]))
    sliding = sliding_m_s > 0
    rho = parameters.ice_density_kg_m3
    factor = WATER_DENSITY / rho
    exponent = parameters.glen_exponent
    prefactor = 2 * parameters.creep_parameter_pa_n_s * (rho * GRAVITY)**exponent / (exponent + 2)
    import time
    start_clock = time.perf_counter()
    steps = limited_count = 0
    for interval, (begin, end) in enumerate(itertools.pairwise(edges)):
        acc_rate = demands["accumulation_water_m"][interval] * area / (end - begin)
        melt_rate = demands["ablation_water_m"][interval] * area / (end - begin)
        current = float(begin)
        while current < end:
            stop = min(end, (round(current / quantum) + 1) * quantum)
            while current < stop:
                if steps >= cfg["max_substeps"] or time.perf_counter() - start_clock > wall:
                    raise ValueError("2D glacier work budget exhausted; input state unchanged; save at interval boundaries")
                _, _, d_x, d_z = _valley_faces(bed, thickness, dx, dz, prefactor, exponent)
                if sides:
                    boundary_data = _valley_outflow_faces(bed, thickness, dx, dz, prefactor, exponent, sliding_m_s, sides)
                    d_x = np.maximum(d_x, boundary_data[4][0])
                    d_z = np.maximum(d_z, boundary_data[4][1])
                stability = _valley_stability(d_x, d_z, dx, dz, sliding_m_s, float(thickness.max()))
                dt = min(stop - current, cfl / stability if stability > 0 else quantum)
                for _ in range(64):
                    added = acc_rate * dt
                    volume = thickness * area + added * factor
                    melt = np.minimum(melt_rate * dt, volume / factor)
                    # Subtract in ice units, keeping full exhaustion exactly zero.
                    ice_removed = np.minimum(volume, melt * factor)
                    melt = ice_removed / factor
                    volume = volume - ice_removed
                    trial = volume / area
                    q_x, q_z, d_x, d_z = _valley_faces(bed, trial, dx, dz, prefactor, exponent)
                    if sides:
                        boundary_data = _valley_outflow_faces(bed, trial, dx, dz, prefactor, exponent, sliding_m_s, sides)
                        d_x = np.maximum(d_x, boundary_data[4][0])
                        d_z = np.maximum(d_z, boundary_data[4][1])
                    stability = _valley_stability(d_x, d_z, dx, dz, sliding_m_s, float(trial.max()))
                    if stability * dt <= cfl * (1 + 1e-12):
                        break
                    dt *= 0.5
                else:
                    raise ValueError("2D forcing exceeds bounded CFL refinement")
                if dt <= np.finfo(float).eps * max(abs(current), 1):
                    raise ValueError("2D stability requires a smaller supported time scale")
                boundary = boundary_sia = None
                if sides:
                    bx, bz, bsx, bsz, _ = boundary_data
                    boundary, boundary_sia = (bx + bsx, bz + bsz), (bx, bz)
                if sliding:
                    slide_x, slide_z = _valley_slide_flux(bed, trial, dx, dz, sliding_m_s)
                    total_x, total_z = q_x + slide_x, q_z + slide_z
                    volume, face_x, face_z, limited, (sia_x, sia_z) = _valley_transfer(
                        volume, total_x, total_z, dt, dx, dz, split=(q_x, q_z),
                        boundary=boundary, boundary_split=boundary_sia)
                    # Sub-accounts live in face-transfer space: slide = total
                    # limited face minus the deformation part of the SAME faces.
                    # A negative slide is a legitimate signed west/north face flow,
                    # so it is kept as is; the two components sum exactly to total.
                    slide_x, slide_z = face_x - sia_x, face_z - sia_z
                    sia_transport_x += sia_x
                    sia_transport_z += sia_z
                    slide_transport_x += slide_x
                    slide_transport_z += slide_z
                else:
                    volume, face_x, face_z, limited = _valley_transfer(volume, q_x, q_z, dt, dx, dz, boundary=boundary)
                thickness = volume / area
                if np.any(thickness > parameters.max_thickness_m):
                    raise ValueError("ice exceeds declared maximum thickness; no silent clipping")
                accumulated += added
                melted += melt
                liquid += melt
                transport_x += face_x
                transport_z += face_z
                steps += 1
                limited_count += limited
                current += dt
            current = stop
    final_ice = thickness * area
    divergence = transport_x[:, :-1] - transport_x[:, 1:] + transport_z[:-1, :] - transport_z[1:, :]
    residual = final_ice - initial_ice - factor * (accumulated - melted) - divergence
    q_x, q_z, _, _ = _valley_faces(bed, thickness, dx, dz, prefactor, exponent)
    # Instantaneous donor feasibility at dry cells; diagnostic q matches the
    # effective shared-face law instead of reporting flow from an empty donor.
    q_x = np.where(np.where(q_x >= 0, thickness[:, :-1], thickness[:, 1:]) > 0, q_x, 0)
    q_z = np.where(np.where(q_z >= 0, thickness[:-1, :], thickness[1:, :]) > 0, q_z, 0)
    # Sliding diagnostics are a separate surface law, kept out of q_x/q_z so a
    # zero-speed call still returns the pre-existing deformation-only arrays.
    if sliding:
        raw_slide_x, raw_slide_z = _valley_slide_flux(bed, thickness, dx, dz, sliding_m_s)
        # Same face convention as the deformation diagnostics: internal faces plus
        # closed outer faces (exactly zero, no transfer outside the window).
        slide_q_x = np.zeros((shape[0], shape[1] + 1))
        slide_q_z = np.zeros((shape[0] + 1, shape[1]))
        slide_q_x[:, 1:-1] = np.where(
            np.where(raw_slide_x >= 0, thickness[:, :-1], thickness[:, 1:]) > 0, raw_slide_x, 0)
        slide_q_z[1:-1, :] = np.where(
            np.where(raw_slide_z >= 0, thickness[:-1, :], thickness[1:, :]) > 0, raw_slide_z, 0)
    else:
        slide_q_x = np.zeros((shape[0], shape[1] + 1))
        slide_q_z = np.zeros((shape[0] + 1, shape[1]))
    if sides and sliding:
        _, _, edge_slide_x, edge_slide_z, _ = _valley_outflow_faces(
            bed, thickness, dx, dz, prefactor, exponent, sliding_m_s, sides)
        slide_q_x += edge_slide_x
        slide_q_z += edge_slide_z
    h_x = 0.5 * (thickness[:, :-1] + thickness[:, 1:])
    h_z = 0.5 * (thickness[:-1, :] + thickness[1:, :])
    velocity_x = np.divide(q_x, h_x, out=np.zeros_like(q_x), where=h_x > 0)
    velocity_z = np.divide(q_z, h_z, out=np.zeros_like(q_z), where=h_z > 0)
    export_cells = np.zeros(shape)
    if sides:
        export_cells[:, 0] -= transport_x[:, 0]
        export_cells[:, -1] += transport_x[:, -1]
        export_cells[0, :] -= transport_z[0, :]
        export_cells[-1, :] += transport_z[-1, :]
    export = float(export_cells.sum())
    water_residual = initial_ice.sum() / factor + initial_liquid.sum() + accumulated.sum() - final_ice.sum() / factor - liquid.sum() - export / factor
    arrays = {"bed_m": bed, "ice_initial_thickness_m": initial_thickness,
              "ice_thickness_m": thickness, "ice_surface_m": bed + thickness,
              "ice_coverage": thickness > 0, "accumulation_water_m3": accumulated,
              "melt_water_m3": melted, "face_x_ice_transfer_m3": transport_x,
              "face_z_ice_transfer_m3": transport_z, "face_x_flux_m2_s": q_x,
              "face_z_flux_m2_s": q_z, "face_x_velocity_m_s": velocity_x,
              "face_z_velocity_m_s": velocity_z, "cell_ice_residual_m3": residual}
    if sliding:
        arrays.update(face_x_slide_ice_transfer_m3=slide_transport_x,
                      face_z_slide_ice_transfer_m3=slide_transport_z,
                      face_x_sia_ice_transfer_m3=sia_transport_x,
                      face_z_sia_ice_transfer_m3=sia_transport_z,
                      face_x_slide_flux_m2_s=slide_q_x, face_z_slide_flux_m2_s=slide_q_z)
    if sides:
        arrays.update(boundary_export_ice_m3=export_cells, boundary_export_water_m3=export_cells / factor)
    ledger = {"initial_ice_m3": float(initial_ice.sum()), "final_ice_m3": float(final_ice.sum()),
              "accumulation_water_m3": float(accumulated.sum()), "melt_water_m3": float(melted.sum()),
              "initial_liquid_m3": float(initial_liquid.sum()), "final_liquid_m3": float(liquid.sum()),
              "water_residual_m3": float(water_residual),
              "ice_max_cell_residual_m3": float(abs(residual).max()), "boundary_ice_out_m3": export}
    if sliding:
        ledger.update(slide_ice_transfer_m3=float(np.abs(slide_transport_x).sum() + np.abs(slide_transport_z).sum()),
                      sia_ice_transfer_m3=float(np.abs(sia_transport_x).sum() + np.abs(sia_transport_z).sum()))
    result = {"state": {"model_identity": model_id, "geometry_identity": gid,
                      "physical_time_s": float(edges[-1]), "ice_thickness_m": thickness.copy(),
                      "pending_melt_water_m3": liquid},
            "arrays": arrays,
            "ledger": ledger,
            "metadata": {"algorithm": VALLEY_2D_SLIDING_ALGORITHM if sliding else VALLEY_2D_ALGORITHM,
                         "geometry_identity": gid,
                         "model_identity": model_id, "parameters": parameter_identity,
                         "physical_start_s": float(edges[0]), "physical_time_s": float(edges[-1]),
                         "time_quantum_s": quantum, "substeps": steps, "donor_limited_cells": limited_count,
                         "wall_s": time.perf_counter() - start_clock, "dx_m": dx, "dz_m": dz,
                         "cell_area_m2": area, "origin_xz_m": origin.tolist(), "axes": "[z,x]; X east, Z south",
                         "source_identity": geometry["source_identity"], "terrain_identity": geometry["terrain_identity"],
                         "boundaries": "closed shared ice faces; melt retained in pending water store",
                         "units": "SI seconds, metres; A Pa^-n s^-1; q m2/s; transfer m3 ice; sources m3 water",
                         "limits": (["first-order isothermal deformation-only SIA, no higher-order stresses",
                                    "DECLARED effective sliding speed scale, not a basal friction/water law",
                                    "no sliding physics calibration, ice thermodynamics, firn aging, calving, erosion or melt routing",
                                    "finite prescribed snow supply and potential degree-day/ELA ablation, not energy balance"]
                                   if sliding else
                                   ["first-order isothermal deformation-only SIA, no higher-order stresses",
                                    "no sliding, ice thermodynamics, firn aging, calving, erosion or melt routing",
                                    "finite prescribed snow supply and potential degree-day/ELA ablation, not energy balance"])}}
    if sides:
        cumulative_export = float(previous.get("boundary_ice_out_m3", 0)) + export
        result["state"].update(boundary_ice_out_m3=cumulative_export,
                               boundary_water_out_m3=cumulative_export / factor)
        ledger["boundary_water_out_m3"] = export / factor
        result["metadata"].update(outflow_sides=list(sides),
            boundary_algorithm="one-sided-surface-outflow-only-v1",
            boundaries="selected outflow-only finite-window extrapolation; no external supply; melt retained")
    return result


# Opt-in mountain source policy. Neither existing algorithm identity is changed.
MOUNTAIN_ALGORITHM = "world-mountain-height-source-2d-sia-v1"


def build_elevation_forcing(bed_m, *, config, source_mask=None,
                            annual_snow_cap_water_m=None):
    """Build stationary annual WATER-equivalent sources on bed elevation [z,x].

    generation_height_m is an engineering ELA, not a climate calibration. Gradients
    have units m water/year/metre, caps m water/year (365.25-day years). All land
    above the line supplies snow by default. An optional boolean source_mask and
    finite annual snow cap restrict ONLY accumulation, never ice motion/coverage.
    Snow is an explicit external annual supply, NOT a debit of a native snow store.
    The cap is replenished each physical year; it is not a finite lifetime reservoir.
    """
    cfg = {"accumulation_gradient_mwe_per_year_per_m": 0.004,
           "max_accumulation_mwe_per_year": 2.0,
           "ablation_gradient_mwe_per_year_per_m": 0.006,
           "max_ablation_mwe_per_year": 6.0, "sea_level_m": 0.0}
    allowed = set(cfg) | {"generation_height_m"}
    if set(config) - allowed or "generation_height_m" not in config:
        raise ValueError("explicit generation_height_m and known elevation forcing keys required")
    cfg.update(config)
    cfg = {key: float(value) for key, value in cfg.items()}
    if not np.isfinite(list(cfg.values())).all():
        raise ValueError("finite elevation forcing parameters required")
    for key in allowed - {"generation_height_m", "sea_level_m"}:
        if cfg[key] < 0:
            raise ValueError("nonnegative elevation gradients and annual caps required")
    bed = np.asarray(bed_m, np.float64)
    if bed.ndim != 2 or min(bed.shape) < 3 or max(bed.shape) > 513 or not np.isfinite(bed).all():
        raise ValueError("finite rectangular 3..513 cell axes bed_m required")
    mask = np.ones(bed.shape, dtype=bool)
    if source_mask is not None:
        supplied = np.asarray(source_mask)
        if supplied.shape != bed.shape or supplied.dtype != np.dtype(bool):
            raise ValueError("boolean source_mask matching bed required; affects source only")
        mask &= supplied
    mask &= bed > cfg["sea_level_m"]
    height = cfg["generation_height_m"]
    acc = np.minimum(cfg["max_accumulation_mwe_per_year"],
                     np.maximum(bed - height, 0) * cfg["accumulation_gradient_mwe_per_year_per_m"])
    acc = np.where(mask, acc, 0.0)
    caps = {}
    if annual_snow_cap_water_m is not None:
        snow = _valley_field(annual_snow_cap_water_m, bed.shape, "annual_snow_cap_water_m")
        acc = np.minimum(acc, snow)
        caps["annual_snow_cap_water_m"] = snow
    abl = np.minimum(cfg["max_ablation_mwe_per_year"],
                     np.maximum(height - bed, 0) * cfg["ablation_gradient_mwe_per_year_per_m"])
    fid = identity({"bed_m": bed, "source_mask": mask, **caps},
                   {"algorithm": MOUNTAIN_ALGORITHM, "parameters": cfg, "year_s": SECONDS_PER_YEAR})
    return {"annual_accumulation_water_m": acc, "annual_ablation_water_m": abl,
            "source_mask": mask, "forcing_identity": fid, "parameters": cfg}


def generate_mountain_glacier(geometry, state=None, *, target_years, elevation_config,
                              source_mask=None, annual_snow_cap_water_m=None, config=None):
    """Generate/continue regional ice from explicit height-driven annual snow.

    target_years is an absolute integer year since this zero-time experiment began.
    Default initial H is zero; optional geometry ice_thickness_m is explicitly
    inventoried. Closed 2D SIA runs on bed+H, with no final-ice elevation/mask filter.
    A completed annual transaction is the smallest saved state. Work exhaustion
    returns the last completed year (possibly zero), never labels a partial year
    complete. NPZ-saveable flat state retains cumulative faces, sources and melt.
    Fixed forcing, source/terrain, initial condition and physical kernel settings
    bind the restart identity; changing the height line requires a new experiment.

    max_total_wall_s and max_total_substeps apply cumulatively over annual calls
    AND saved continuation. Budgets are operational, not physical identity. No
    melt routing, climate coupling or default-world publication occurs here.
    """
    import time
    cfg = {"time_quantum_s": SECONDS_PER_YEAR / 12, "cfl": 0.20, "parameters": {},
           "max_total_wall_s": 120.0, "max_total_substeps": 200000,
           "max_memory_bytes": 512 * 1024**2,
           "effective_sliding_speed_m_per_year": 0.0, "outflow_sides": []}
    if set(config or {}) - set(cfg):
        raise ValueError("unknown mountain glacier configuration key")
    cfg.update(config or {})
    sides = _outflow_sides(cfg["outflow_sides"])
    sliding_m_per_year = float(cfg["effective_sliding_speed_m_per_year"])
    if not np.isfinite(sliding_m_per_year) or sliding_m_per_year < 0:
        raise ValueError("nonnegative finite effective sliding speed required")
    if type(target_years) is not int or not 0 <= target_years <= 10000:
        raise ValueError("integer absolute target_years in 0..10000 required")
    for key in ("max_total_substeps", "max_memory_bytes"):
        if type(cfg[key]) is not int or cfg[key] < 1:
            raise ValueError("positive integer work/memory budget required")
    if (not np.isfinite([cfg["max_total_wall_s"], cfg["time_quantum_s"], cfg["cfl"]]).all()
            or cfg["max_total_wall_s"] <= 0 or cfg["time_quantum_s"] <= 0
            or not 0 < cfg["cfl"] <= 0.24
            or not np.isclose(SECONDS_PER_YEAR / cfg["time_quantum_s"],
                              round(SECONDS_PER_YEAR / cfg["time_quantum_s"]), rtol=0, atol=1e-8)):
        raise ValueError("positive total wall, valid CFL and year-dividing quantum required")
    bed = np.asarray(geometry["bed_m"], np.float64)
    # Conservative live-array bound for wrapper plus the existing SIA kernel;
    # no per-substep/year full-field history is retained.
    memory_estimate = int(bed.size * 8 * 110)
    if memory_estimate > cfg["max_memory_bytes"]:
        raise ValueError("mountain glacier estimated live arrays exceed memory budget")
    forcing = build_elevation_forcing(bed, config=elevation_config, source_mask=source_mask,
                                      annual_snow_cap_water_m=annual_snow_cap_water_m)
    shape = bed.shape
    dx, dz = float(geometry["dx_m"]), float(geometry["dz_m"])
    origin = np.asarray(geometry["origin_xz_m"], np.float64)
    if not np.isfinite([dx, dz]).all() or min(dx, dz) <= 0 or origin.shape != (2,) or not np.isfinite(origin).all():
        raise ValueError("positive metric dx/dz and finite origin required")
    area = dx * dz
    parameters = GlacierParameters(**cfg["parameters"])
    factor = WATER_DENSITY / parameters.ice_density_kg_m3
    initial_h = _valley_field(geometry.get("ice_thickness_m", 0), shape, "ice_thickness_m")
    if np.any(initial_h > parameters.max_thickness_m):
        raise ValueError("initial ice exceeds declared maximum thickness")
    gid = identity({"bed_m": bed}, {"dx_m": dx, "dz_m": dz, "origin_xz_m": origin.tolist(),
                    "source_identity": geometry["source_identity"], "terrain_identity": geometry["terrain_identity"]})
    binding = {"algorithm": MOUNTAIN_ALGORITHM, "geometry": gid,
               "forcing": forcing["forcing_identity"], "parameters": parameters.identity(),
               "time_quantum_s": cfg["time_quantum_s"], "cfl": cfg["cfl"]}
    if sliding_m_per_year > 0:
        # A positive sliding scale is a new identity bound to U0 and the year length.
        binding.update(effective_sliding_speed_m_per_year=sliding_m_per_year,
                       seconds_per_year=SECONDS_PER_YEAR)
    if sides:
        binding.update(outflow_sides=sides, boundary_algorithm="one-sided-surface-outflow-only-v1")
    model_id = identity({"initial_ice_thickness_m": initial_h}, binding)
    kernel_config = {"time_quantum_s": cfg["time_quantum_s"], "cfl": cfg["cfl"],
                     "parameters": cfg["parameters"],
                     "effective_sliding_speed_m_per_year": sliding_m_per_year,
                     "seconds_per_year": SECONDS_PER_YEAR, "outflow_sides": sides}
    previous = state or {}
    if previous and previous.get("model_identity") != model_id:
        raise ValueError("mountain state identity differs: fixed terrain/forcing/parameters required")
    year = int(previous.get("completed_years", 0))
    if year < 0 or year > target_years or previous.get("physical_time_s", year * SECONDS_PER_YEAR) != year * SECONDS_PER_YEAR:
        raise ValueError("mountain state year/time or target differs")
    h = _valley_field(previous.get("ice_thickness_m", initial_h), shape, "ice_thickness_m")
    liquid = _valley_field(previous.get("pending_melt_water_m3", 0), shape, "pending_melt_water_m3")
    fields = {"accumulation_water_m3": shape, "melt_water_m3": shape,
              "face_x_ice_transfer_m3": (shape[0], shape[1] + 1),
              "face_z_ice_transfer_m3": (shape[0] + 1, shape[1])}
    if sides:
        fields.update(boundary_export_ice_m3=shape, boundary_export_water_m3=shape)
    cumulative = {key: _valley_field(previous.get(key, 0), dims, key, signed=key.startswith("face"))
                  for key, dims in fields.items()}
    # Component diagnostics of the same limited faces (only when sliding is on).
    slide_fields = {"face_x_slide_ice_transfer_m3": (shape[0], shape[1] + 1),
                    "face_z_slide_ice_transfer_m3": (shape[0] + 1, shape[1]),
                    "face_x_sia_ice_transfer_m3": (shape[0], shape[1] + 1),
                    "face_z_sia_ice_transfer_m3": (shape[0] + 1, shape[1])}
    slide_cumulative = ({key: _valley_field(previous.get(key, 0), dims, key, signed=True)
                         for key, dims in slide_fields.items()} if sliding_m_per_year > 0 else {})
    steps = int(previous.get("total_substeps", 0))
    spent = float(previous.get("total_wall_s", 0))
    if steps < 0 or not np.isfinite(spent) or spent < 0:
        raise ValueError("invalid cumulative work counters")
    kernel_state = None
    if year:
        kernel_state = {"model_identity": previous["kernel_model_identity"],
                        "physical_time_s": year * SECONDS_PER_YEAR,
                        "ice_thickness_m": h, "pending_melt_water_m3": liquid}
        if sides:
            kernel_state["boundary_ice_out_m3"] = float(cumulative["boundary_export_ice_m3"].sum())
    annual = {"accumulation_water_m": forcing["annual_accumulation_water_m"][None],
              "ablation_water_m": forcing["annual_ablation_water_m"][None]}
    start = time.perf_counter()
    stop_reason = None
    while year < target_years:
        remaining_wall = cfg["max_total_wall_s"] - spent - (time.perf_counter() - start)
        remaining_steps = cfg["max_total_substeps"] - steps
        if remaining_wall <= 0 or remaining_steps < 1:
            stop_reason = "cumulative work budget exhausted; last completed year retained"
            break
        try:
            result = advance_valley_2d(geometry, kernel_state, annual,
                        time_edges_s=[year * SECONDS_PER_YEAR, (year + 1) * SECONDS_PER_YEAR],
                        config=dict(kernel_config, max_wall_s=remaining_wall,
                                    max_substeps=remaining_steps))
        except ValueError as exc:
            if "work budget exhausted" not in str(exc):
                raise
            # Failed annual work is not committed. Charge the attempted step
            # allowance conservatively so saved continuation cannot recycle it.
            steps = cfg["max_total_substeps"]
            stop_reason = str(exc)
            break
        kernel_state = result["state"]
        h, liquid = kernel_state["ice_thickness_m"], kernel_state["pending_melt_water_m3"]
        for key in fields:
            cumulative[key] += result["arrays"][key]
        if sliding_m_per_year > 0:
            for key in slide_fields:
                slide_cumulative[key] += result["arrays"][key]
        steps += result["metadata"]["substeps"]
        year += 1
    total_wall = spent + time.perf_counter() - start
    tx, tz = cumulative["face_x_ice_transfer_m3"], cumulative["face_z_ice_transfer_m3"]
    divergence = tx[:, :-1] - tx[:, 1:] + tz[:-1, :] - tz[1:, :]
    acc, melt = cumulative["accumulation_water_m3"], cumulative["melt_water_m3"]
    residual = (h - initial_h) * area - factor * (acc - melt) - divergence
    lower = (bed < forcing["parameters"]["generation_height_m"]) & (annual["accumulation_water_m"][0] == 0)
    lower_ice = float(h[lower].sum() * area)
    lower_initial = float(initial_h[lower].sum() * area)
    lower_melt = float(melt[lower].sum())
    lower_input = float(divergence[lower].sum())
    arrays = {"bed_m": bed.copy(), "ice_thickness_m": h.copy(), "ice_coverage": h > 0,
              "ice_surface_m": bed + h, "ice_initial_thickness_m": initial_h,
              "pending_melt_water_m3": liquid.copy(), "cell_ice_residual_m3": residual,
              "net_face_ice_input_m3": divergence, "below_line_no_source": lower,
              "annual_accumulation_water_m": annual["accumulation_water_m"][0],
              "annual_ablation_water_m": annual["ablation_water_m"][0], **cumulative}
    if slide_cumulative:
        arrays.update({key: value.copy() for key, value in slide_cumulative.items()})
    saved = {"model_identity": model_id, "geometry_identity": gid,
             "kernel_model_identity": kernel_state["model_identity"] if kernel_state else "",
             "forcing_identity": forcing["forcing_identity"], "completed_years": year,
             "physical_time_s": year * SECONDS_PER_YEAR, "ice_thickness_m": h.copy(),
             "pending_melt_water_m3": liquid.copy(), "total_substeps": steps,
             "total_wall_s": total_wall, **{key: value.copy() for key, value in cumulative.items()},
             **{key: value.copy() for key, value in slide_cumulative.items()}}
    metadata = {"algorithm": MOUNTAIN_ALGORITHM,
                "kernel_algorithm": VALLEY_2D_SLIDING_ALGORITHM if sliding_m_per_year > 0 else VALLEY_2D_ALGORITHM,
                "model_identity": model_id, "forcing_identity": forcing["forcing_identity"],
                "geometry_identity": gid, "source_identity": geometry["source_identity"],
                "terrain_identity": geometry["terrain_identity"], "origin_xz_m": origin.tolist(),
                "dx_m": dx, "dz_m": dz, "year_s": SECONDS_PER_YEAR,
                "target_years": target_years, "completed_years": year,
                "completed": year == target_years, "stop_reason": stop_reason,
                "elevation_parameters": forcing["parameters"], "parameters": parameters.identity(),
                "total_substeps": steps, "total_wall_s": total_wall,
                "estimated_live_array_bytes": memory_estimate,
                "source_policy": "explicit external annual snow; all eligible land by default; optional mask/cap limits source ONLY",
                "limits": (["stationary bed-height ELA engineering forcing, not calibrated climate or debited native snow",
                           "closed finite window; deformation SIA plus a DECLARED effective sliding speed scale",
                           "effective sliding is a game-level thin-ice acceleration, not basal friction/water physics",
                           "budgets cover cumulative annual solver work; Python/runtime/plot overhead is separate"]
                          if sliding_m_per_year > 0 else
                          ["stationary bed-height ELA engineering forcing, not calibrated climate or debited native snow",
                           "closed finite window; first-order deformation-only 2D SIA on bed+H; no D8 transport",
                           "no sliding, firn aging, calving, erosion, melt routing or default-world integration",
                           "budgets cover cumulative annual solver work; Python/runtime/plot overhead is separate"])}
    if sliding_m_per_year > 0:
        metadata.update(effective_sliding_speed_m_per_year=sliding_m_per_year,
                        effective_sliding_seconds_per_year=SECONDS_PER_YEAR)
    result = {"state": saved, "arrays": arrays,
            "ledger": {"initial_ice_m3": float(initial_h.sum() * area), "final_ice_m3": float(h.sum() * area),
                       "accumulation_water_m3": float(acc.sum()), "melt_water_m3": float(melt.sum()),
                       "pending_melt_water_m3": float(liquid.sum()),
                       "water_residual_m3": float(initial_h.sum() * area / factor + acc.sum() - h.sum() * area / factor - liquid.sum()),
                       "ice_max_cell_residual_m3": float(abs(residual).max()), "boundary_ice_out_m3": 0.0,
                       "below_line_no_source": {"initial_ice_m3": lower_initial, "final_ice_m3": lower_ice,
                           "accumulation_water_m3": float(acc[lower].sum()), "melt_water_m3": lower_melt,
                           "net_face_ice_input_m3": lower_input,
                           "ice_residual_m3": lower_ice - lower_initial + factor * lower_melt - lower_input,
                           "coverage_H_ge_1m_m2": float(np.count_nonzero(lower & (h >= 1)) * area)}},
            "metadata": metadata}
    if sides:
        export = float(cumulative["boundary_export_ice_m3"].sum())
        saved.update(boundary_ice_out_m3=export, boundary_water_out_m3=export / factor)
        result["ledger"].update(boundary_ice_out_m3=export, boundary_water_out_m3=export / factor)
        result["ledger"]["water_residual_m3"] -= export / factor
        metadata.update(outflow_sides=list(sides), boundary_algorithm="one-sided-surface-outflow-only-v1")
        metadata["limits"] = [v.replace("closed finite window", "outflow-only finite-window approximation") for v in metadata["limits"]]
    return result


# Independent monthly climate entry. The three older algorithms above are frozen.
CLIMATE_SLOPE_ALGORITHM = "world-monthly-climate-aged-snow-slope-sia-v1"
CLIMATE_MONTH_DAYS = (31, 28, 31, 30, 31, 30, 31, 31, 30, 31, 30, 31)
CLIMATE_YEAR_S = 365 * 86400.0


def build_climate_slope_forcing(geometry, temperature_c, precipitation_mm, *, snow_config=None):
    """Validate fixed [12,z,x] monthly T/P and compute BED-slope source eligibility.

    T is already local near-surface Celsius: NO additional elevation correction.
    P is mm water/month, finite/nonnegative. Both repeat on a noleap365 calendar.
    Slope affects old-snow-to-ice generation ONLY, never existing/transiting H.
    Thresholds, densities and degree-day factors are declared game approximations,
    not observationally calibrated firn thermodynamics or an energy balance.
    """
    rules = {"snow_temperature_c": -1.0, "rain_temperature_c": 1.0,
             "flat_slope_deg": 10.0, "steep_slope_deg": 35.0,
             "old_snow_conversion_per_year": 0.60,
             "snow_degree_day_m_per_c_day": 0.003,
             "ice_degree_day_m_per_c_day": 0.006,
             "fresh_snow_density_kg_m3": 300.0, "old_snow_density_kg_m3": 550.0}
    if set(snow_config or {}) - set(rules):
        raise ValueError("unknown climate snow configuration key")
    rules.update(snow_config or {})
    if not np.isfinite(list(rules.values())).all():
        raise ValueError("finite climate snow parameters required")
    if (rules["snow_temperature_c"] >= rules["rain_temperature_c"]
            or not 0 <= rules["flat_slope_deg"] < rules["steep_slope_deg"] < 90
            or not 0 <= rules["old_snow_conversion_per_year"] <= 1
            or min(rules["snow_degree_day_m_per_c_day"], rules["ice_degree_day_m_per_c_day"]) <= 0
            or not 0 < rules["fresh_snow_density_kg_m3"] <= WATER_DENSITY
            or not 0 < rules["old_snow_density_kg_m3"] <= WATER_DENSITY):
        raise ValueError("invalid phase/slope/conversion/degree-day/density rules")
    bed = np.asarray(geometry["bed_m"], np.float64)
    if bed.ndim != 2 or min(bed.shape) < 3 or max(bed.shape) > 513 or not np.isfinite(bed).all():
        raise ValueError("finite rectangular 3..513 cell axes bed_m required")
    dx, dz = float(geometry["dx_m"]), float(geometry["dz_m"])
    if not np.isfinite([dx, dz]).all() or min(dx, dz) <= 0:
        raise ValueError("positive finite metric spacing required")
    temperature = np.asarray(temperature_c, np.float64).copy()
    precip = np.asarray(precipitation_mm, np.float64).copy()
    if (temperature.shape != (12,) + bed.shape or precip.shape != temperature.shape
            or not np.isfinite(temperature).all() or not np.isfinite(precip).all() or np.any(precip < 0)):
        raise ValueError("finite [12,z,x] temperature C and nonnegative precipitation mm/month required")
    gradient_z, gradient_x = np.gradient(bed, dz, dx)
    slope = np.rad2deg(np.arctan(np.hypot(gradient_z, gradient_x)))
    eligibility = np.clip((rules["steep_slope_deg"] - slope) /
                          (rules["steep_slope_deg"] - rules["flat_slope_deg"]), 0, 1)
    snow_fraction = np.clip((rules["rain_temperature_c"] - temperature) /
                            (rules["rain_temperature_c"] - rules["snow_temperature_c"]), 0, 1)
    forcing_id = identity({"temperature_c": temperature, "precipitation_mm": precip,
                           "bed_slope_deg": slope, "conversion_eligibility": eligibility},
                          {"algorithm": CLIMATE_SLOPE_ALGORITHM, "rules": rules,
                           "calendar": "noleap365", "month_days": CLIMATE_MONTH_DAYS})
    return {"temperature_c": temperature, "precipitation_water_m": precip / 1000,
            "snow_fraction": snow_fraction, "bed_slope_deg": slope,
            "conversion_eligibility": eligibility, "rules": rules, "forcing_identity": forcing_id}


def _climate_inventory_identity(saved):
    """Bind persisted inventories/age/cumulative accounts to their saved phase."""
    arrays = {key: value for key, value in saved.items()
              if isinstance(value, np.ndarray) and value.ndim > 0}
    return identity(arrays, {"model": str(saved["model_identity"]),
                            "completed_years": int(saved["completed_years"]),
                            "physical_time_s": float(saved["physical_time_s"])})


def generate_climate_slope_glacier(geometry, temperature_c, precipitation_mm, state=None, *,
                                   target_years, snow_config=None, config=None, export_monthly=False):
    """Fixed monthly climate + >=365-day snow aging + source-only slope + 08 SIA.

    Absolute target_years; smallest published transaction is a COMPLETE year.
    Twelve fresh monthly cohorts wait one whole noleap year before entering the
    old-snow bucket. Melting consumes newest snow first, then older cohorts/old
    snow. A single positive-degree-day budget melts snow before existing ice.
    Old snow remaining after melt converts gradually (fraction/year, slope-scaled)
    with equal WATER-equivalent debit/credit. Snow has no arbitrary depth cap.
    All liquid rain + snow/ice melt remains in pending_liquid_water_m3; no routing.
    Input and failed annual state are immutable. Work counters survive NPZ restart.

    export_monthly=True adds a separate monthly_export, never state/binding fields:
    [month,z,x] rain/snow_melt/ice_melt_water_m3, month-end snow_water_m (mWE)
    and ice_thickness_m (m). Only this call's complete successful years are exported;
    start_month_index:stop_month_index is absolute, zero-based and half-open, with
    one-based year/month labels. Restart history is not reconstructed. The sole
    soil-bucket input in mm is (rain + snow_melt + ice_melt) * 1000 / cell_area_m2;
    precipitation and pending liquid must NOT be added again.

    config["effective_sliding_speed_m_per_year"] (default 0) opts into the same
    declared effective sliding scale as the 2D kernel, converted with this entry's
    noleap365 year (CLIMATE_YEAR_S), NOT the 365.25-day mountain year. Zero keeps
    this entry's algorithm identity and all previous numbers unchanged; a positive
    value is a separate identity bound to U0 and CLIMATE_YEAR_S.
    """
    import time
    cfg = {"time_quantum_s": 86400.0, "cfl": 0.20, "parameters": {},
           "max_total_wall_s": 90.0, "max_total_substeps": 200000,
           "max_memory_bytes": 512 * 1024**2,
           "effective_sliding_speed_m_per_year": 0.0, "outflow_sides": []}
    if set(config or {}) - set(cfg):
        raise ValueError("unknown climate glacier configuration key")
    cfg.update(config or {})
    sides = _outflow_sides(cfg["outflow_sides"])
    sliding_m_per_year = float(cfg["effective_sliding_speed_m_per_year"])
    if not np.isfinite(sliding_m_per_year) or sliding_m_per_year < 0:
        raise ValueError("nonnegative finite effective sliding speed required")
    if type(target_years) is not int or not 0 <= target_years <= 10000:
        raise ValueError("integer absolute target_years in 0..10000 required")
    for key in ("max_total_substeps", "max_memory_bytes"):
        if type(cfg[key]) is not int or cfg[key] <= 0:
            raise ValueError("positive integer work/memory budget required")
    quantum = float(cfg["time_quantum_s"])
    if (not np.isfinite([quantum, cfg["max_total_wall_s"], cfg["cfl"]]).all()
            or quantum <= 0 or cfg["max_total_wall_s"] <= 0 or not 0 < cfg["cfl"] <= .24
            or not np.allclose(np.asarray(CLIMATE_MONTH_DAYS) * 86400 / quantum,
                               np.rint(np.asarray(CLIMATE_MONTH_DAYS) * 86400 / quantum), rtol=0, atol=1e-8)):
        raise ValueError("positive wall/CFL and a quantum dividing every calendar month required")
    forcing = build_climate_slope_forcing(geometry, temperature_c, precipitation_mm, snow_config=snow_config)
    bed = np.asarray(geometry["bed_m"], np.float64)
    shape = bed.shape
    memory_estimate = int(bed.size * 8 * 180 + target_years * 12 * 12 * 8)
    if type(export_monthly) is not bool:
        raise ValueError("export_monthly must be boolean")
    export_start_year = int((state or {}).get("completed_years", 0)) if export_monthly else 0
    export_months = max(0, target_years - export_start_year) * 12
    if export_monthly:
        # Output capacity + annual staging turnover + final compact copies/labels.
        memory_estimate += (2 * export_months + 24) * bed.size * 8 * 5 + export_months * 32
    if memory_estimate > cfg["max_memory_bytes"]:
        raise ValueError("climate glacier estimated live arrays exceed memory budget")
    area = float(geometry["dx_m"]) * float(geometry["dz_m"])
    origin = np.asarray(geometry["origin_xz_m"], float)
    if origin.shape != (2,) or not np.isfinite(origin).all():
        raise ValueError("finite first-centre origin required")
    parameters = GlacierParameters(**cfg["parameters"])
    factor = WATER_DENSITY / parameters.ice_density_kg_m3
    initial_h = _valley_field(geometry.get("ice_thickness_m", 0), shape, "initial ice")
    if np.any(initial_h > parameters.max_thickness_m):
        raise ValueError("initial ice exceeds declared maximum thickness")
    gid = identity({"bed_m": bed}, {"dx_m": float(geometry["dx_m"]), "dz_m": float(geometry["dz_m"]),
                   "origin_xz_m": origin.tolist(), "source_identity": geometry["source_identity"],
                   "terrain_identity": geometry["terrain_identity"]})
    binding = {"algorithm": CLIMATE_SLOPE_ALGORITHM, "geometry": gid,
               "forcing": forcing["forcing_identity"], "parameters": parameters.identity(),
               "quantum_s": quantum, "cfl": cfg["cfl"],
               "initial_snow_and_liquid": "zero", "fresh_age_gate_days": 365}
    if sliding_m_per_year > 0:
        # Bound to U0 AND this entry's noleap365 year, so a wrong year length or
        # speed cannot silently restore a saved state.
        binding.update(effective_sliding_speed_m_per_year=sliding_m_per_year,
                       effective_sliding_seconds_per_year=CLIMATE_YEAR_S)
    if sides:
        binding.update(outflow_sides=sides, boundary_algorithm="one-sided-surface-outflow-only-v1")
    model_id = identity({"initial_ice_thickness_m": initial_h}, binding)
    kernel_config = {"time_quantum_s": quantum, "cfl": cfg["cfl"], "parameters": cfg["parameters"],
                     "effective_sliding_speed_m_per_year": sliding_m_per_year,
                     "seconds_per_year": CLIMATE_YEAR_S, "outflow_sides": sides}
    previous = state or {}
    if previous and (str(previous.get("model_identity")) != model_id
                     or str(previous.get("inventory_identity")) != _climate_inventory_identity(previous)):
        raise ValueError("climate state identity/inventory differs")
    year = int(previous.get("completed_years", 0))
    if year < 0 or year > target_years or float(previous.get("physical_time_s", year * CLIMATE_YEAR_S)) != year * CLIMATE_YEAR_S:
        raise ValueError("climate state year/time or target differs")
    h = _valley_field(previous.get("ice_thickness_m", initial_h), shape, "ice_thickness_m")
    fresh = _valley_field(previous.get("fresh_cohort_water_m", 0), (12,) + shape, "fresh_cohort_water_m")
    old = _valley_field(previous.get("old_snow_water_m", 0), shape, "old_snow_water_m")
    liquid = _valley_field(previous.get("pending_liquid_water_m3", 0), shape, "pending_liquid_water_m3")
    field_shapes = {key: shape for key in ("precipitation_water_m3", "rain_water_m3", "snowfall_water_m3",
                    "snow_melt_water_m3", "ice_melt_water_m3", "local_transfer_water_m3")}
    field_shapes.update(face_x_ice_transfer_m3=(shape[0], shape[1] + 1),
                        face_z_ice_transfer_m3=(shape[0] + 1, shape[1]))
    if sliding_m_per_year > 0:
        # Per-face slide vs deformation split of the same limited faces; annual
        # and monthly sums only (never per-substep archives).
        field_shapes.update(face_x_slide_ice_transfer_m3=(shape[0], shape[1] + 1),
                            face_z_slide_ice_transfer_m3=(shape[0] + 1, shape[1]),
                            face_x_sia_ice_transfer_m3=(shape[0], shape[1] + 1),
                            face_z_sia_ice_transfer_m3=(shape[0] + 1, shape[1]))
    if sides:
        field_shapes.update(boundary_export_ice_m3=shape, boundary_export_water_m3=shape)
    cumulative = {key: _valley_field(previous.get(key, 0), dims, key, signed=key.startswith("face"))
                  for key, dims in field_shapes.items()}
    columns = 13 if sides else 12
    history = np.asarray(previous.get("monthly_budget", np.empty((0, columns))), float).copy()
    if history.shape != (year * 12, columns) or not np.isfinite(history).all():
        raise ValueError("monthly account phase differs")
    steps, spent = int(previous.get("total_substeps", 0)), float(previous.get("total_wall_s", 0))
    if steps < 0 or not np.isfinite(spent) or spent < 0:
        raise ValueError("invalid cumulative work counters")
    rules = forcing["rules"]
    monthly_keys = ("rain_water_m3", "snow_melt_water_m3", "ice_melt_water_m3",
                    "snow_water_m", "ice_thickness_m")
    monthly_fields = ({key: np.empty((export_months,) + shape) for key in monthly_keys}
                      if export_monthly else None)
    exported_months = 0
    start = time.perf_counter()
    stop_reason = None
    while year < target_years:
        # Annual staging: failed partial-year inventories/accounts never escape.
        trial_h, trial_fresh, trial_old, trial_liquid = h.copy(), fresh.copy(), old.copy(), liquid.copy()
        trial_accounts = {key: value.copy() for key, value in cumulative.items()}
        rows = []
        trial_monthly = ({key: np.empty((12,) + shape) for key in monthly_keys}
                         if export_monthly else None)
        day_offset = 0
        try:
            for month, days in enumerate(CLIMATE_MONTH_DAYS):
                remaining_wall = cfg["max_total_wall_s"] - spent - (time.perf_counter() - start)
                remaining_steps = cfg["max_total_substeps"] - steps
                if remaining_wall <= 0 or remaining_steps < 1:
                    raise ValueError("climate glacier work budget exhausted")
                # Same calendar month from last year has survived >=365 days.
                trial_old += trial_fresh[month]
                trial_fresh[month] = 0
                p = forcing["precipitation_water_m"][month]
                snowfall = p * forcing["snow_fraction"][month]
                rain = p - snowfall
                trial_fresh[month] += snowfall
                pdd = np.maximum(forcing["temperature_c"][month], 0) * days
                snow_melt = np.zeros(shape)
                for age in range(12):
                    index = (month - age) % 12
                    melted = np.minimum(trial_fresh[index], pdd * rules["snow_degree_day_m_per_c_day"])
                    trial_fresh[index] -= melted
                    pdd = np.maximum(0, pdd - melted / rules["snow_degree_day_m_per_c_day"])
                    snow_melt += melted
                melted = np.minimum(trial_old, pdd * rules["snow_degree_day_m_per_c_day"])
                trial_old -= melted
                pdd = np.maximum(0, pdd - melted / rules["snow_degree_day_m_per_c_day"])
                snow_melt += melted
                fraction = 1 - (1 - rules["old_snow_conversion_per_year"]) ** (days / 365)
                transfer = trial_old * fraction * forcing["conversion_eligibility"]
                trial_old -= transfer
                begin = year * CLIMATE_YEAR_S + day_offset * 86400
                local_geometry = dict(geometry, ice_thickness_m=trial_h)
                result = advance_valley_2d(local_geometry, None,
                            {"accumulation_water_m": transfer[None],
                             "ablation_water_m": (pdd * rules["ice_degree_day_m_per_c_day"])[None]},
                            time_edges_s=[begin, begin + days * 86400],
                            config=dict(kernel_config, max_substeps=remaining_steps,
                                        max_wall_s=remaining_wall))
                steps += result["metadata"]["substeps"]
                trial_h = result["arrays"]["ice_thickness_m"]
                ice_melt = result["arrays"]["melt_water_m3"]
                trial_liquid += (rain + snow_melt) * area + ice_melt
                updates = {"precipitation_water_m3": p * area, "rain_water_m3": rain * area,
                           "snowfall_water_m3": snowfall * area, "snow_melt_water_m3": snow_melt * area,
                           "ice_melt_water_m3": ice_melt, "local_transfer_water_m3": transfer * area,
                           "face_x_ice_transfer_m3": result["arrays"]["face_x_ice_transfer_m3"],
                           "face_z_ice_transfer_m3": result["arrays"]["face_z_ice_transfer_m3"]}
                if sliding_m_per_year > 0:
                    for key in ("face_x_slide_ice_transfer_m3", "face_z_slide_ice_transfer_m3",
                                "face_x_sia_ice_transfer_m3", "face_z_sia_ice_transfer_m3"):
                        updates[key] = result["arrays"][key]
                if sides:
                    for key in ("boundary_export_ice_m3", "boundary_export_water_m3"):
                        updates[key] = result["arrays"][key]
                for key in trial_accounts:
                    trial_accounts[key] += updates[key]
                if export_monthly:
                    for key in monthly_keys[:3]:
                        trial_monthly[key][month] = updates[key]
                    trial_monthly["snow_water_m"][month] = trial_fresh.sum(axis=0) + trial_old
                    trial_monthly["ice_thickness_m"][month] = trial_h
                snow_we = float((trial_fresh.sum() + trial_old.sum()) * area)
                ice_we = float(trial_h.sum() * area / factor)
                water_residual = initial_h.sum() * area / factor + trial_accounts["precipitation_water_m3"].sum() - snow_we - ice_we - trial_liquid.sum()
                if sides:
                    water_residual -= float(trial_accounts["boundary_export_water_m3"].sum())
                rows.append([year + 1, month + 1, float(p.sum() * area), float(rain.sum() * area),
                             float(snow_melt.sum() * area), float(ice_melt.sum()), float(transfer.sum() * area),
                             snow_we, ice_we, float(trial_liquid.sum()), float(water_residual),
                             float((transfer * area)[forcing["conversion_eligibility"] == 0].sum())])
                if sides:
                    rows[-1].append(float(trial_accounts["boundary_export_water_m3"].sum()))
                day_offset += days
            # Commit a full year only, including snow age and all independent accounts.
            h, fresh, old, liquid = trial_h, trial_fresh, trial_old, trial_liquid
            cumulative = trial_accounts
            history = np.concatenate((history, np.asarray(rows)), axis=0)
            if export_monthly:
                for key in monthly_keys:
                    monthly_fields[key][exported_months:exported_months + 12] = trial_monthly[key]
                exported_months += 12
            year += 1
        except ValueError as exc:
            if "work budget exhausted" not in str(exc):
                raise
            steps = cfg["max_total_substeps"]  # charge aborted work conservatively
            stop_reason = str(exc) + "; last complete year retained"
            break
    total_wall = spent + time.perf_counter() - start
    tx, tz = cumulative["face_x_ice_transfer_m3"], cumulative["face_z_ice_transfer_m3"]
    divergence = tx[:, :-1] - tx[:, 1:] + tz[:-1, :] - tz[1:, :]
    transfer, ice_melt = cumulative["local_transfer_water_m3"], cumulative["ice_melt_water_m3"]
    cell_ice_residual = (h - initial_h) * area - factor * (transfer - ice_melt) - divergence
    snow_we = (fresh.sum(axis=0) + old) * area
    cell_water_residual = initial_h * area / factor + cumulative["precipitation_water_m3"] - snow_we - h * area / factor - liquid + divergence / factor
    steep = forcing["conversion_eligibility"] == 0
    no_local = transfer == 0
    def region(mask):
        return {"cells": int(mask.sum()), "initial_ice_m3": float(initial_h[mask].sum() * area),
                "final_ice_m3": float(h[mask].sum() * area),
                "local_transfer_water_m3": float(transfer[mask].sum()),
                "ice_melt_water_m3": float(ice_melt[mask].sum()),
                "net_face_ice_input_m3": float(divergence[mask].sum()),
                "ice_residual_m3": float(cell_ice_residual[mask].sum()),
                "snow_water_m3": float(snow_we[mask].sum()),
                "coverage_H_ge_1m_m2": float(np.count_nonzero(mask & (h >= 1)) * area)}
    arrays = {"bed_m": bed.copy(), "ice_thickness_m": h.copy(), "ice_surface_m": bed + h,
              "fresh_snow_water_m": fresh.sum(axis=0), "old_snow_water_m": old.copy(),
              "snow_depth_m": fresh.sum(axis=0) * WATER_DENSITY / rules["fresh_snow_density_kg_m3"]
                              + old * WATER_DENSITY / rules["old_snow_density_kg_m3"],
              "pending_liquid_water_m3": liquid.copy(), "bed_slope_deg": forcing["bed_slope_deg"],
              "conversion_eligibility": forcing["conversion_eligibility"],
              "net_face_ice_input_m3": divergence, "cell_ice_residual_m3": cell_ice_residual,
              "cell_water_residual_m3": cell_water_residual, **cumulative}
    saved = {"model_identity": model_id, "forcing_identity": forcing["forcing_identity"],
             "geometry_identity": gid, "completed_years": year, "physical_time_s": year * CLIMATE_YEAR_S,
             "ice_thickness_m": h.copy(), "fresh_cohort_water_m": fresh.copy(), "old_snow_water_m": old.copy(),
             "pending_liquid_water_m3": liquid.copy(), "total_substeps": steps, "total_wall_s": total_wall,
             "monthly_budget": history, **{key: value.copy() for key, value in cumulative.items()}}
    if sides:
        export = float(cumulative["boundary_export_ice_m3"].sum())
        saved.update(boundary_ice_out_m3=export, boundary_water_out_m3=export / factor)
    saved["inventory_identity"] = _climate_inventory_identity(saved)
    ledger = {key: float(value.sum()) for key, value in cumulative.items() if not key.startswith("face")}
    ledger.update(initial_ice_water_m3=float(initial_h.sum() * area / factor),
                  final_ice_m3=float(h.sum() * area), final_ice_water_m3=float(h.sum() * area / factor),
                  final_snow_water_m3=float(snow_we.sum()), pending_liquid_water_m3=float(liquid.sum()),
                  water_residual_m3=float(initial_h.sum() * area / factor + cumulative["precipitation_water_m3"].sum()
                                          - snow_we.sum() - h.sum() * area / factor - liquid.sum()),
                  max_cell_water_residual_m3=float(abs(cell_water_residual).max()),
                  max_cell_ice_residual_m3=float(abs(cell_ice_residual).max()),
                  boundary_ice_out_m3=0.0, sublimation_water_m3=0.0,
                  steep=region(steep), no_local_transfer=region(no_local))
    metadata = {"algorithm": CLIMATE_SLOPE_ALGORITHM,
                "kernel_algorithm": (VALLEY_2D_SLIDING_ALGORITHM if sliding_m_per_year > 0
                                     else VALLEY_2D_ALGORITHM),
                "model_identity": model_id, "forcing_identity": forcing["forcing_identity"],
                         "geometry_identity": gid, "calendar": "noleap365", "month_days": list(CLIMATE_MONTH_DAYS),
                         "year_s": CLIMATE_YEAR_S, "time_quantum_s": quantum,
                         "completed_years": year, "target_years": target_years, "completed": year == target_years,
                         "stop_reason": stop_reason, "total_wall_s": total_wall, "total_substeps": steps,
                         "estimated_live_array_bytes": memory_estimate, "snow_rules": rules,
                         "parameters": parameters.identity(), "fresh_age_gate_days": 365,
                         "monthly_budget_columns": ["year", "month", "P_m3", "rain_m3", "snow_melt_m3",
                             "ice_melt_m3", "transfer_m3WE", "snow_storage_m3WE", "ice_storage_m3WE",
                             "liquid_storage_m3", "water_residual_m3", "steep_local_transfer_m3WE"],
                         "limits": (["declared fixed monthly climate; monthly-mean positive degree days, no daily variance",
                             "365-day cohort aging plus empirical slope-scaled old-snow conversion, not calibrated firn physics",
                             "no avalanche/sublimation/snow depth cap: steep snow may persist without local ice generation",
                             "source slope does not clear H; incoming ice may transit steep/flat bed via bed+H SIA",
                             "DECLARED effective sliding speed scale on the same faces, not a basal friction/water law",
                             "closed finite window; melt routing, calving and default-world integration still absent",
                             "cumulative annual-transaction work budget; process/plot overhead separate"]
                            if sliding_m_per_year > 0 else
                            ["declared fixed monthly climate; monthly-mean positive degree days, no daily variance",
                             "365-day cohort aging plus empirical slope-scaled old-snow conversion, not calibrated firn physics",
                             "no avalanche/sublimation/snow depth cap: steep snow may persist without local ice generation",
                             "source slope does not clear H; incoming ice may transit steep/flat bed via bed+H SIA",
                             "closed finite window; no sliding, higher-order stresses, calving, erosion, melt routing or default integration",
                             "cumulative annual-transaction work budget; process/plot overhead separate"])}
    if sliding_m_per_year > 0:
        metadata.update(effective_sliding_speed_m_per_year=sliding_m_per_year,
                        effective_sliding_seconds_per_year=CLIMATE_YEAR_S)
    if sides:
        ledger.update(boundary_ice_out_m3=export, boundary_water_out_m3=export / factor)
        ledger["water_residual_m3"] -= export / factor
        metadata.update(outflow_sides=list(sides), boundary_algorithm="one-sided-surface-outflow-only-v1")
        metadata["monthly_budget_columns"].append("cumulative_boundary_export_m3WE")
        metadata["limits"] = [v.replace("closed finite window", "outflow-only finite-window approximation") for v in metadata["limits"]]
    output = {"state": saved, "arrays": arrays, "ledger": ledger, "metadata": metadata}
    if export_monthly:
        indices = np.arange(export_start_year * 12, year * 12, dtype=np.int64)
        output["monthly_export"] = {
            **{key: value[:exported_months].copy() for key, value in monthly_fields.items()},
            "year": indices // 12 + 1, "month": indices % 12 + 1,
            "start_month_index": export_start_year * 12, "stop_month_index": year * 12,
        }
    return output


# Explicit saved-region computation and restart binding.
import hashlib
import json
from pathlib import Path

def _producer():
    files = ("world_glacier.py", "environment_processes.py", "common_infra.py")
    return {name: hashlib.sha256((Path(__file__).resolve().parents[1] / "terrain_pipeline" / name).read_bytes()).hexdigest()
            for name in files}


def _identity(value):
    return hashlib.sha256(json.dumps(value, sort_keys=True, separators=(",", ":"),
                                     allow_nan=False).encode()).hexdigest()


def _spacing(value):
    values = np.asarray(value, dtype=float).reshape(-1)
    if values.size not in (1, 2) or not np.isfinite(values).all() or np.any(values <= 0):
        raise ValueError("positive spacing scalar or [dx,dz] required")
    return float(values[0]), float(values[-1])


def _finite_fields(fields):
    for name, value in fields.items():
        a = np.asarray(value)
        if a.dtype.kind in "biufc" and not np.isfinite(a).all():
            raise ValueError("nonfinite field: " + name)


def glacier_from_arrays(bed_m, *, spacing_m, first_xz_m, source_identity,
                        terrain_identity, source_kind, boundary, target_years,
                        elevation_config, state=None, source_mask=None,
                        annual_snow_cap_water_m=None, ocean_mask=None,
                        outflow_sides=(), config=None, provenance=None,
                        edge_ice_threshold_m=1.0):
    """Advance ONE bounded land region using TG, preserving its native schema.

    first_xz_m is the first cell CENTRE. boundary must be explicit 'closed' or
    'outflow'; outflow_sides must name chosen edges. Independent/overlapping
    region outputs are NOT seamless and must not be summed as world inventory.
    The geometry bed is copied, never modified or reconstructed from state.
    """
    threshold = float(edge_ice_threshold_m)
    if not np.isfinite(threshold) or threshold < 0:
        raise ValueError("finite nonnegative edge ice diagnostic threshold required")
    for value in (source_identity, terrain_identity, source_kind):
        if not isinstance(value, str) or not value.strip():
            raise ValueError("explicit nonempty source/terrain identity and source_kind required")
    bed = np.array(bed_m, dtype=np.float64, copy=True)
    if bed.ndim != 2 or min(bed.shape) < 3 or max(bed.shape) > 513 or not np.isfinite(bed).all():
        raise ValueError("finite bed [z,x] with each axis 3..513 required")
    sea = float(elevation_config.get("sea_level_m", 0.0))
    if not np.isfinite(sea) or np.any(bed <= sea):
        raise ValueError("choose a land-only region above sea level; no post-hoc ice masking")
    if ocean_mask is not None:
        ocean = np.asarray(ocean_mask)
        if ocean.shape != bed.shape or ocean.dtype != np.dtype(bool) or ocean.any():
            raise ValueError("choose an ocean-free region with a matching boolean mask")
    dx, dz = _spacing(spacing_m)
    origin = np.asarray(first_xz_m, dtype=float)
    if origin.shape != (2,) or not np.isfinite(origin).all():
        raise ValueError("finite first cell centre [X,Z] required")
    sides = list(outflow_sides)
    if boundary not in ("closed", "outflow") or (boundary == "closed" and sides) or (boundary == "outflow" and not sides):
        raise ValueError("explicit closed boundary or outflow with selected sides required")
    cfg = dict(config or {})
    if "outflow_sides" in cfg:
        raise ValueError("set boundary/outflow_sides explicitly, not through config")
    cfg["outflow_sides"] = sides
    cfg.setdefault("effective_sliding_speed_m_per_year", 0.0)
    cfg.setdefault("max_total_wall_s", 30.0)
    cfg.setdefault("max_memory_bytes", 256 * 1024**2)
    producer = _producer()
    binding = _identity(dict(schema='dream-tg-glacier-region-1', producer=producer, source_kind=source_kind))
    if state is not None:
        _finite_fields(state)
        required = {"model_identity", "geometry_identity", "kernel_model_identity", "forcing_identity",
                    "completed_years", "physical_time_s", "ice_thickness_m", "pending_melt_water_m3",
                    "total_substeps", "total_wall_s", "accumulation_water_m3", "melt_water_m3",
                    "face_x_ice_transfer_m3", "face_z_ice_transfer_m3", "dream_adapter_identity"}
        if sides:
            required.update(("boundary_export_ice_m3", "boundary_export_water_m3"))
        if cfg["effective_sliding_speed_m_per_year"] > 0:
            required.update("face_" + axis + "_" + part + "_ice_transfer_m3"
                            for axis in "xz" for part in ("sia", "slide"))
        if not required.issubset(state) or state["dream_adapter_identity"] != binding:
            raise ValueError("restart adapter/producer identity or required state fields differ")
        for name in ("completed_years", "total_substeps"):
            if type(state[name]) is not int or state[name] < 0:
                raise ValueError("nonnegative integer restart counter required: " + name)
    geometry = dict(bed_m=bed, dx_m=dx, dz_m=dz, origin_xz_m=origin.tolist(),
                    source_identity=source_identity, terrain_identity=terrain_identity)
    result = generate_mountain_glacier(
        geometry, state, target_years=target_years, elevation_config=elevation_config,
        source_mask=source_mask, annual_snow_cap_water_m=annual_snow_cap_water_m, config=cfg)
    _finite_fields(result["state"])
    _finite_fields(result["arrays"])
    result["state"]["dream_adapter_identity"] = binding
    # Native melt_water_m3 is already cumulative since experiment time zero.
    # This alias is the generated melt component for a downstream explicit
    # handoff. Pending is the retained inventory of that SAME water, not an
    # additional source. No consumer/debit protocol is implemented here.
    arrays, ledger = result["arrays"], result["ledger"]
    arrays["cumulative_melt_water_m3"] = arrays["melt_water_m3"]
    elapsed = float(result["state"]["physical_time_s"])
    ledger.update(elapsed_physical_seconds=elapsed,
                  completed_years=result["metadata"]["completed_years"], target_years=target_years,
                  cumulative_melt_water_m3=ledger["melt_water_m3"])
    h = arrays["ice_thickness_m"]
    edge = np.zeros(h.shape, dtype=bool)
    edge[[0, -1], :] = True
    edge[:, [0, -1]] = True
    closed_edge_zero = boundary == "closed" and not np.any(h[edge] > 0)
    edge_status = dict(
        threshold_m=threshold, max_thickness_m=float(h[edge].max()),
        positive_cells=int(np.count_nonzero(h[edge] > 0)),
        above_threshold_cells=int(np.count_nonzero(h[edge] > threshold)),
        side_max_thickness_m=dict(west=float(h[:, 0].max()), east=float(h[:, -1].max()),
                                  north=float(h[0, :].max()), south=float(h[-1, :].max())),
        exported_ice_m3=ledger["boundary_ice_out_m3"],
        exported_ice_water_equivalent_m3=ledger.get("boundary_water_out_m3", 0.0),
        closed_edge_zero=closed_edge_zero,
        composition_status=("closed-edge-zero" if closed_edge_zero else
                            "finite-boundary-only; enlarge region or explicitly retain its boundary limitation"))
    result["metadata"].update(
        elapsed_physical_seconds=elapsed, physical_start_s=0.0,
        physical_end_s=elapsed, edge_ice=edge_status,
        melt_handoff_contract={
            "component_array": "cumulative_melt_water_m3", "units": "m3 water per cell",
            "time_window": "experiment physical_start_s=0 to physical_end_s; includes saved continuation",
            "pending_array": "pending_melt_water_m3",
            "accounting": "cumulative generated melt and retained pending stock are the same water; NEVER add both; no handoff/debit yet",
            "interpretation": "cumulative melt only, not total runoff; dividing by elapsed seconds gives only this window mean melt component; zero elapsed has no rate"},
        domain_semantics="all local cells simulated; outside this region is unmodelled, NOT verified ice-free",
    )
    result["metadata"].update(
        adapter_schema='dream-tg-glacier-region-1', adapter_identity=binding, tg_producer_sha256=producer,
        source_kind=source_kind, shape_zx=list(bed.shape), first_xz_m=origin.tolist(),
        grid_semantics="first cell centre; arrays[z,x]; X east/Z south; metres",
        boundary=boundary, selected_outflow_sides=sides, bed_evolution="immutable; no erosion",
        units="bed/H/surface: m; annual forcing: m water/year; water sums/residual: m3 water; faces/cell residual: m3 ice; physical_time_s: SI seconds",
        memory_budget_semantics="TG conservative live-array estimate, not an OS RSS hard cap; runtime overhead separate",
        hydrology_coupled=False, default_world_published=False,
        region_continuity="independent finite window, NOT seamless; overlapping inventories must not be summed",
        provenance=provenance or {}, operational_config=cfg,
        arrays_schema={k: dict(shape=list(v.shape), dtype=str(v.dtype)) for k, v in result["arrays"].items()})
    return result
