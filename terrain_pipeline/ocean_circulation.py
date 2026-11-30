"""Bounded rotating upper-ocean flow and conservative seasonal heat transport.

This is an idealized regional climate forcing, not a second owner of the native
coastal water/heat inventory. Coordinates are X east, Z south, metres/seconds.
The steady momentum equations are r*u + f*v = tau_x/(rho*H)-g*eta_x,
r*v - f*u = tau_z/(rho*H)-g*eta_z, with div(H*u,H*v)=0. A staggered
finite-volume discretization uses a skew-symmetric Coriolis operator and a
pressure Lagrange multiplier. Half-cell momentum equations implement prescribed
sea-level open edges. Closed coast faces do not enter the unknown vector.

For partial cells alpha is wet area/grid area and w is wet face width/grid
width. The unknown F=w*H*u is transport per nominal grid width. Its positive
drag metric is r*d/(H*w**2), with d=(alpha_left+alpha_right)/2 (one half-cell
at an open edge). The local skew rotation coefficient between x/z faces is
f*alpha/(4*H_cell*w_x*w_z), and wind forcing is d*tau/(rho*H*w).
Pressure and continuity use the same incidence matrix. This discrete kinetic
metric retains pressure work cancellation and positive friction; alpha=w=1
recovers the full-cell equations. It is a partial-cell macro approximation,
not a reconstruction of unresolved bends or subcell velocity structure.

Temperature obeys d(V*T)/dt = -div(Q*T_upwind) + div(K*H*grad(T)) +
A*(Q_net + lambda*(T_reference-T))/(rho*cp). Explicit positive finite-volume
steps are limited by the combined advective/diffusive/restoring CFL. The
365-day cycle is repeated until successive monthly trajectories converge or
the configured finite cycle budget is exhausted; exhaustion is never convergence.
"""

from __future__ import annotations

import hashlib
import json
import time
from collections.abc import Mapping

import numpy as np
from scipy import sparse
from scipy.sparse.csgraph import connected_components
from scipy.sparse.linalg import splu

VERSION = "regional-rotating-ocean-2"
MONTH_DAYS = np.array([31, 28, 31, 30, 31, 30, 31, 31, 30, 31, 30, 31])
_DEFAULTS = {
    "mixed_layer_depth_m": 40.0,
    "water_density_kg_m3": 1025.0,
    "heat_capacity_j_kg_k": 3990.0,
    "air_density_kg_m3": 1.225,
    "wind_drag_coefficient": 0.0013,
    "linear_drag_s_inv": 2.0e-5,
    "rotation_rate_s_inv": 7.292e-5,
    "gravity_m_s2": 9.81,
    "horizontal_diffusivity_m2_s": 100.0,
    "surface_heat_exchange_w_m2_k": 20.0,
    "net_heat_flux_w_m2": 0.0,
    "heat_advection": True,
    "max_step_seconds": 259200.0,
    "cfl": 0.8,
    "max_substeps_per_month": 10000,
    "max_cycles": 12,
    "convergence_tolerance_c": 0.05,
    "stop_on_convergence": True,
    "max_cells": 65536,
}
_RUN_CONTROLS = {
    "max_cycles", "stop_on_convergence", "convergence_tolerance_c", "max_cells",
    "max_substeps_per_month",
}


def _monthly(value, shape, name):
    array = np.asarray(value, dtype=np.float64)
    try:
        result = np.broadcast_to(array, shape).copy()
    except ValueError as error:
        raise ValueError(f"{name} must broadcast to {shape}") from error
    if not np.isfinite(result).all():
        raise ValueError(f"{name} must be finite")
    return result


def _fraction(value, shape, name):
    result = np.asarray(value, dtype=np.float64)
    if result.shape != shape or not np.isfinite(result).all() or np.any((result < 0) | (result > 1)):
        raise ValueError(f"{name} must have shape {shape} with finite fractions in [0,1]")
    return result.copy()


def _configuration(config):
    result = dict(_DEFAULTS)
    if config is not None:
        unknown = set(config) - set(result)
        if unknown:
            raise ValueError(f"unknown ocean config keys: {sorted(unknown)}")
        result.update(config)
    positive = [
        "mixed_layer_depth_m", "water_density_kg_m3", "heat_capacity_j_kg_k",
        "air_density_kg_m3", "linear_drag_s_inv", "gravity_m_s2",
        "max_step_seconds", "cfl", "convergence_tolerance_c",
    ]
    nonnegative = [
        "wind_drag_coefficient", "rotation_rate_s_inv",
        "horizontal_diffusivity_m2_s", "surface_heat_exchange_w_m2_k",
    ]
    for name in positive + nonnegative:
        value = result[name]
        if not np.isscalar(value) or not np.isfinite(value):
            raise ValueError(f"{name} must be a finite scalar")
        if value < 0 or (name in positive and value == 0):
            raise ValueError(f"invalid {name}")
    for name in ["max_substeps_per_month", "max_cycles", "max_cells"]:
        if type(result[name]) is not int or result[name] < 1:
            raise ValueError(f"{name} must be a positive integer")
    if result["cfl"] > 1:
        raise ValueError("cfl must be <= 1")
    return result


def _boundary_context(boundary, wet):
    if not isinstance(boundary, Mapping):
        raise ValueError("explicit four-edge ocean boundary required")
    nz, nx = wet.shape
    if "valid_mask" in boundary:
        valid = np.asarray(boundary["valid_mask"])
        if valid.shape != wet.shape or valid.dtype != np.bool_ or not valid.all():
            raise ValueError("unknown domain support: ocean mask must be fully known")
    contexts = {}
    for edge, edge_wet in [
        ("west", wet[:, 0]), ("east", wet[:, -1]),
        ("north", wet[0, :]), ("south", wet[-1, :]),
    ]:
        raw = boundary.get(edge)
        if not isinstance(raw, Mapping):
            raise ValueError(f"missing explicit {edge} boundary")
        length = len(edge_wet)
        kinds = np.asarray(raw.get("kind", "unknown"))
        try:
            kinds = np.broadcast_to(kinds, (length,)).copy()
        except ValueError as error:
            raise ValueError(f"{edge}.kind must have length {length}") from error
        if not np.isin(kinds, ["open", "closed", "unknown"]).all():
            raise ValueError(f"invalid {edge} boundary kind")
        if np.any((kinds == "unknown") & edge_wet):
            raise ValueError(f"pending-context: unknown {edge} ocean boundary")
        if np.any((kinds == "open") & ~edge_wet):
            raise ValueError(f"{edge}: open boundary must contact ocean")
        source = raw.get("source")
        if not isinstance(source, str) or not source.strip():
            raise ValueError(f"{edge} boundary requires source provenance")
        mode = raw.get("mode", "transport")
        if mode not in ("pressure", "transport"):
            raise ValueError(f"invalid {edge} open mode")
        open_wet = (kinds == "open") & edge_wet
        width = np.where(open_wet, 1.0, 0.0)
        if "open_width_fraction" in raw:
            width = _fraction(raw["open_width_fraction"], (length,), f"{edge}.open_width_fraction")
            if np.any(width[~open_wet] != 0):
                raise ValueError(f"{edge} non-open segments require zero open_width_fraction")
        temperatures = np.zeros((12, length))
        levels = np.zeros((12, length))
        transports = np.zeros((12, length))
        if open_wet.any():
            if "temperature_c" not in raw:
                raise ValueError(f"{edge} open boundary requires monthly temperature_c")
            temperatures = _monthly(raw["temperature_c"], (12, length), f"{edge}.temperature_c")
            key = "sea_level_m" if mode == "pressure" else "normal_transport_m2_s"
            forbidden = "normal_transport_m2_s" if mode == "pressure" else "sea_level_m"
            if key not in raw or forbidden in raw:
                raise ValueError(f"{edge} {mode} boundary requires only {key}")
            values = _monthly(raw[key], (12, length), f"{edge}.{key}")
            if np.any(values[:, ~open_wet] != 0):
                raise ValueError(f"{edge} closed/land segments require zero {key}")
            if mode == "pressure":
                levels = values
            else:
                transports = values
        elif "normal_transport_m2_s" in raw:
            values = _monthly(raw["normal_transport_m2_s"], (12, length), edge)
            if np.any(values != 0):
                raise ValueError(f"{edge} closed boundary cannot carry transport")
        contexts[edge] = dict(kind=kinds, mode=mode, temperature_c=temperatures,
                              sea_level_m=levels, normal_transport_m2_s=transports,
                              open_width_fraction=width,
                              source=source)
    return contexts


def _identity(arrays, context, config, spacing):
    digest = hashlib.sha256()
    scalar_config = {}
    for key, value in sorted(config.items()):
        if key in _RUN_CONTROLS:
            continue
        if isinstance(value, np.ndarray):
            arrays = arrays + [value]
        else:
            scalar_config[key] = value
    digest.update(json.dumps(dict(version=VERSION, spacing_m=spacing,
                                  config=scalar_config), sort_keys=True).encode())
    for array in arrays:
        normalized = np.ascontiguousarray(array)
        digest.update(str(normalized.shape).encode())
        digest.update(normalized.dtype.str.encode())
        digest.update(normalized.tobytes())
    for edge, item in sorted(context.items()):
        digest.update(json.dumps(dict(edge=edge, mode=item["mode"], source=item["source"]),
                                 sort_keys=True).encode())
        for key in ["kind", "temperature_c", "sea_level_m", "normal_transport_m2_s", "open_width_fraction"]:
            digest.update(np.ascontiguousarray(item[key]).tobytes())
    return digest.hexdigest()


def _flow(depth, wet, latitude, wind_x, wind_z, spacing, context, config,
          face_open_x, face_open_z, wet_fraction, width_x, width_z):
    nz, nx = wet.shape
    cell = np.full(wet.shape, -1, dtype=np.int64)
    cell[wet] = np.arange(wet.sum())
    left = cell[:, :-1][face_open_x]
    right = cell[:, 1:][face_open_x]
    upper = cell[:-1, :][face_open_z]
    lower = cell[1:, :][face_open_z]
    connection_start = np.r_[left, upper]
    connection_end = np.r_[right, lower]
    graph = sparse.coo_matrix((np.ones(connection_start.size),
                               (connection_start, connection_end)), shape=(wet.sum(), wet.sum())).tocsr()
    basin_count, labels = connected_components(graph, directed=False)
    basin = np.zeros(wet.shape, dtype=np.int32)
    basin[wet] = labels + 1
    x_ids = np.full((nz, nx + 1), -1, dtype=np.int64)
    z_ids = np.full((nz + 1, nx), -1, dtype=np.int64)
    qx = np.zeros((12, nz, nx + 1))
    qz = np.zeros((12, nz + 1, nx))
    wx = np.zeros((nz, nx + 1))
    wz = np.zeros((nz + 1, nx))
    wx[:, 1:nx] = width_x
    wz[1:nz, :] = width_z
    tx = np.zeros_like(qx)
    tz = np.zeros_like(qz)
    hx = np.zeros((nz, nx + 1))
    hz = np.zeros((nz + 1, nx))
    hx[:, 1:nx] = np.minimum(depth[:, :-1], depth[:, 1:]) * face_open_x
    hz[1:nz, :] = np.minimum(depth[:-1, :], depth[1:, :]) * face_open_z
    hx[:, 0], hx[:, -1] = depth[:, 0], depth[:, -1]
    hz[0, :], hz[-1, :] = depth[0, :], depth[-1, :]
    unknowns = []
    external = []
    for z, x in np.argwhere(face_open_x):
        x_ids[z, x + 1] = len(unknowns)
        unknowns.append((0, z, x + 1, int(cell[z, x]), int(cell[z, x + 1]), 1.0))
    for z, x in np.argwhere(face_open_z):
        z_ids[z + 1, x] = len(unknowns)
        unknowns.append((1, z + 1, x, int(cell[z, x]), int(cell[z + 1, x]), 1.0))
    pressure_basins = set()
    for edge, item in context.items():
        for k in np.flatnonzero((item["kind"] == "open") & (item["open_width_fraction"] > 0)):
            if edge == "west":
                axis, z, x, cz, cx, sign = 0, k, 0, k, 0, -1
            elif edge == "east":
                axis, z, x, cz, cx, sign = 0, k, nx, k, nx - 1, 1
            elif edge == "north":
                axis, z, x, cz, cx, sign = 1, 0, k, 0, k, -1
            else:
                axis, z, x, cz, cx, sign = 1, nz, k, nz - 1, k, 1
            field, ids, temp = (qx, x_ids, tx) if axis == 0 else (qz, z_ids, tz)
            widths = wx if axis == 0 else wz
            widths[z, x] = item["open_width_fraction"][k]
            temp[:, z, x] = item["temperature_c"][:, k]
            if item["mode"] == "pressure":
                ids[z, x] = len(unknowns)
                left, right = (int(cell[cz, cx]), -1) if sign == 1 else (-1, int(cell[cz, cx]))
                unknowns.append((axis, z, x, left, right, 0.5))
                external.append((len(unknowns) - 1, -sign, item["sea_level_m"][:, k]))
                pressure_basins.add(int(basin[cz, cx]))
            else:
                field[:, z, x] = sign * item["normal_transport_m2_s"][:, k] * widths[z, x]
    faces = len(unknowns)
    wet_count = int(wet.sum())
    reference_depth = config["mixed_layer_depth_m"]
    drag = config["linear_drag_s_inv"]
    density = config["water_density_kg_m3"]
    coriolis = 2 * config["rotation_rate_s_inv"] * np.sin(np.deg2rad(latitude))
    wind_speed = np.hypot(wind_x, wind_z)
    stress_x = config["air_density_kg_m3"] * config["wind_drag_coefficient"] * wind_speed * wind_x
    stress_z = config["air_density_kg_m3"] * config["wind_drag_coefficient"] * wind_speed * wind_z
    rhs = np.zeros((faces, 12))
    a_rows, a_cols, a_values = [], [], []
    b_rows, b_cols, b_values = [], [], []
    cell_fraction = wet_fraction[wet]
    for index, (axis, z, x, left, right, weight) in enumerate(unknowns):
        h = hx[z, x] if axis == 0 else hz[z, x]
        width = wx[z, x] if axis == 0 else wz[z, x]
        dual_fraction = 0.5 * sum(cell_fraction[target] for target in (left, right) if target >= 0)
        a_rows.append(index)
        a_cols.append(index)
        a_values.append(dual_fraction * reference_depth / (h * width**2))
        if axis == 0:
            stress = (stress_x[:, z, max(0, x - 1)] + stress_x[:, z, min(nx - 1, x)]) * 0.5
        else:
            stress = (stress_z[:, max(0, z - 1), x] + stress_z[:, min(nz - 1, z), x]) * 0.5
        rhs[index] = dual_fraction * stress * reference_depth / (density * h * drag * width)
        for target, sign in [(left, -1), (right, 1)]:
            if target >= 0:
                b_rows.append(target)
                b_cols.append(index)
                b_values.append(sign)
    for z, x in np.argwhere(wet):
        base = coriolis[z, x] * reference_depth * wet_fraction[z, x] / (4 * depth[z, x] * drag)
        xfaces = [(x_ids[z, x], qx[:, z, x], wx[z, x]),
                  (x_ids[z, x + 1], qx[:, z, x + 1], wx[z, x + 1])]
        zfaces = [(z_ids[z, x], qz[:, z, x], wz[z, x]),
                  (z_ids[z + 1, x], qz[:, z + 1, x], wz[z + 1, x])]
        for ix, known_x, width_x_local in xfaces:
            for iz, known_z, width_z_local in zfaces:
                if width_x_local == 0 or width_z_local == 0:
                    continue
                coefficient = base / (width_x_local * width_z_local)
                if ix >= 0 and iz >= 0:
                    a_rows.extend([int(ix), int(iz)])
                    a_cols.extend([int(iz), int(ix)])
                    a_values.extend([coefficient, -coefficient])
                elif ix >= 0:
                    rhs[ix] -= coefficient * known_z
                elif iz >= 0:
                    rhs[iz] += coefficient * known_x
    for index, sign, level in external:
        rhs[index] += sign * config["gravity_m_s2"] * level * reference_depth / (drag * spacing)
    known_inflow = (qx[:, :, :-1] - qx[:, :, 1:] + qz[:, :-1, :] - qz[:, 1:, :])[:, wet].T
    retained = np.ones(wet_count, dtype=bool)
    for basin_index in range(1, basin_count + 1):
        members = basin[wet] == basin_index
        if basin_index not in pressure_basins:
            imbalance = known_inflow[members].sum(axis=0)
            scale = np.maximum(1, np.abs(known_inflow[members]).sum(axis=0))
            if np.any(np.abs(imbalance) > 1e-10 * scale):
                raise ValueError(f"unbalanced prescribed volume transport in basin {basin_index}")
            retained[np.flatnonzero(members)[0]] = False
    incidence = sparse.coo_matrix((b_values, (b_rows, b_cols)), shape=(wet_count, faces)).tocsc()
    reduced = incidence[retained]
    momentum = sparse.coo_matrix((a_values, (a_rows, a_cols)), shape=(faces, faces)).tocsc()
    pressure = np.zeros((wet_count, 12))
    if faces:
        system = sparse.bmat([[momentum, reduced.T], [reduced, None]], format="csc")
        right_hand_side = np.vstack([rhs, -known_inflow[retained]])
        solution = splu(system).solve(right_hand_side)
        residual = system @ solution - right_hand_side
        relative_residual = float(np.max(np.abs(residual)) / max(1, np.max(np.abs(right_hand_side))))
        if relative_residual > 1e-8:
            raise RuntimeError(f"ocean momentum solver residual {relative_residual:g}")
        pressure[retained] = solution[faces:] * drag * spacing / reference_depth / config["gravity_m_s2"]
        for index, (axis, z, x, _, _, _) in enumerate(unknowns):
            (qx if axis == 0 else qz)[:, z, x] = solution[index]
    else:
        relative_residual = 0.0
    sea_level = np.full((12, nz, nx), np.nan)
    sea_level[:, wet] = pressure.T
    ux = np.divide(qx, (hx * wx)[None], out=np.zeros_like(qx), where=(hx * wx)[None] > 0)
    uz = np.divide(qz, (hz * wz)[None], out=np.zeros_like(qz), where=(hz * wz)[None] > 0)
    current_x = 0.5 * (ux[:, :, :-1] + ux[:, :, 1:])
    current_z = 0.5 * (uz[:, :-1, :] + uz[:, 1:, :])
    current_x[:, ~wet] = np.nan
    current_z[:, ~wet] = np.nan
    divergence = np.divide(qx[:, :, 1:] - qx[:, :, :-1] + qz[:, 1:, :] - qz[:, :-1, :],
                           spacing * wet_fraction[None], out=np.zeros((12, nz, nx)), where=wet[None])
    return dict(qx=qx, qz=qz, hx=hx, hz=hz, wx=wx, wz=wz, ux=ux, uz=uz,
                tx=tx, tz=tz, basin=basin,
                current_x=current_x, current_z=current_z, sea_level=sea_level,
                divergence=divergence, relative_residual=relative_residual,
                stress_x=stress_x, stress_z=stress_z, coriolis=coriolis)


def _heat_cycle(temperature, reference, depth, wet, flow, spacing, config, wet_fraction):
    nz, nx = wet.shape
    area = spacing * spacing * wet_fraction
    rho_cp = config["water_density_kg_m3"] * config["heat_capacity_j_kg_k"]
    volume = depth * area
    capacity = volume * rho_cp
    cooling = config["surface_heat_exchange_w_m2_k"]
    diffusion = config["horizontal_diffusivity_m2_s"]
    extra_heat = _monthly(config["net_heat_flux_w_m2"], reference.shape, "net_heat_flux_w_m2")
    x_conductance = diffusion * flow["hx"] * flow["wx"]
    z_conductance = diffusion * flow["hz"] * flow["wz"]
    x_conductance[:, 0] = x_conductance[:, -1] = 0
    z_conductance[0, :] = z_conductance[-1, :] = 0
    x_conductance[:, 1:nx] *= wet[:, :-1] & wet[:, 1:]
    z_conductance[1:nz, :] *= wet[:-1, :] & wet[1:, :]
    output = {key: np.zeros_like(reference) for key in [
        "monthly_initial_temperature_c", "monthly_final_temperature_c",
        "monthly_sea_temperature_c", "monthly_surface_heat_j",
        "monthly_boundary_heat_j", "monthly_internal_advection_heat_j",
        "monthly_mixing_heat_j",
    ]}
    substeps = []
    for month, days in enumerate(MONTH_DAYS):
        qx = flow["qx"][month] * spacing if config["heat_advection"] else np.zeros((nz, nx + 1))
        qz = flow["qz"][month] * spacing if config["heat_advection"] else np.zeros((nz + 1, nx))
        outflow = (np.maximum(0, qx[:, 1:]) + np.maximum(0, -qx[:, :-1])
                   + np.maximum(0, qz[1:, :]) + np.maximum(0, -qz[:-1, :]))
        loss = (outflow + x_conductance[:, :-1] + x_conductance[:, 1:]
                + z_conductance[:-1, :] + z_conductance[1:, :]
                + cooling * area / rho_cp)
        stable = np.min(np.divide(volume[wet], loss[wet], out=np.full(wet.sum(), np.inf),
                                  where=loss[wet] > 0)) * config["cfl"]
        month_seconds = float(days * 86400)
        steps = int(np.ceil(month_seconds / min(stable, config["max_step_seconds"])))
        if steps > config["max_substeps_per_month"]:
            raise ValueError(f"thermal CFL requires {steps} steps in month {month + 1}; exceeds budget")
        substeps.append(steps)
        dt = month_seconds / steps
        output["monthly_initial_temperature_c"][month] = temperature
        for _ in range(steps):
            adv_x = np.zeros((nz, nx + 1))
            adv_z = np.zeros((nz + 1, nx))
            adv_x[:, 1:nx] = qx[:, 1:nx] * np.where(qx[:, 1:nx] >= 0, temperature[:, :-1], temperature[:, 1:])
            adv_z[1:nz, :] = qz[1:nz, :] * np.where(qz[1:nz, :] >= 0, temperature[:-1, :], temperature[1:, :])
            adv_x[:, 0] = qx[:, 0] * np.where(qx[:, 0] >= 0, flow["tx"][month, :, 0], temperature[:, 0])
            adv_x[:, -1] = qx[:, -1] * np.where(qx[:, -1] <= 0, flow["tx"][month, :, -1], temperature[:, -1])
            adv_z[0, :] = qz[0, :] * np.where(qz[0, :] >= 0, flow["tz"][month, 0, :], temperature[0, :])
            adv_z[-1, :] = qz[-1, :] * np.where(qz[-1, :] <= 0, flow["tz"][month, -1, :], temperature[-1, :])
            mixing_x = np.zeros_like(adv_x)
            mixing_z = np.zeros_like(adv_z)
            mixing_x[:, 1:nx] = x_conductance[:, 1:nx] * (temperature[:, :-1] - temperature[:, 1:])
            mixing_z[1:nz, :] = z_conductance[1:nz, :] * (temperature[:-1, :] - temperature[1:, :])
            boundary = np.zeros(wet.shape)
            boundary[:, 0] += adv_x[:, 0]
            boundary[:, -1] -= adv_x[:, -1]
            boundary[0, :] += adv_z[0, :]
            boundary[-1, :] -= adv_z[-1, :]
            adv_x[:, 0] = adv_x[:, -1] = 0
            adv_z[0, :] = adv_z[-1, :] = 0
            internal = adv_x[:, :-1] - adv_x[:, 1:] + adv_z[:-1, :] - adv_z[1:, :]
            mixing = mixing_x[:, :-1] - mixing_x[:, 1:] + mixing_z[:-1, :] - mixing_z[1:, :]
            surface = area * (extra_heat[month] + cooling * (reference[month] - temperature))
            surface[~wet] = 0
            heat_change = dt * (rho_cp * (internal + boundary + mixing) + surface)
            old = temperature.copy()
            temperature += np.divide(heat_change, capacity, out=np.zeros_like(temperature), where=wet)
            output["monthly_sea_temperature_c"][month] += (old + temperature) * (0.5 / steps)
            output["monthly_surface_heat_j"][month] += dt * surface
            output["monthly_boundary_heat_j"][month] += dt * rho_cp * boundary
            output["monthly_internal_advection_heat_j"][month] += dt * rho_cp * internal
            output["monthly_mixing_heat_j"][month] += dt * rho_cp * mixing
        output["monthly_final_temperature_c"][month] = temperature
    if not np.isfinite(temperature[wet]).all():
        raise RuntimeError("nonfinite ocean temperature")
    output["monthly_initial_heat_j"] = output["monthly_initial_temperature_c"] * capacity
    output["monthly_final_heat_j"] = output["monthly_final_temperature_c"] * capacity
    output["mixed_layer_heat_j"] = output["monthly_sea_temperature_c"] * capacity
    for key in ["monthly_initial_temperature_c", "monthly_final_temperature_c", "monthly_sea_temperature_c"]:
        output[key][:, ~wet] = np.nan
    return temperature, output, substeps


def solve_ocean(bed_m, ocean_mask, monthly_wind_x_m_s, monthly_wind_z_m_s,
                latitude_deg, spacing_m, *, monthly_reference_sst_c, boundary,
                config=None, initial_state=None):
    """Prepare one finite idealized 12-month upper-ocean scenario.

    Each boundary edge has kind ('open'/'closed'/'unknown', scalar or edge array)
    and a nonempty source. Open edges additionally require temperature_c and
    either mode='pressure', sea_level_m, or mode='transport',
    normal_transport_m2_s (positive outward). Monthly edge values broadcast to
    [12,edge_length]. All grid monthly inputs have shape [12,z,x]. Unknown wet
    boundaries/support are refused. Depth is min(-bed_m,mixed_layer_depth_m).
    Optional boundary face_open_x [z,x-1] and face_open_z [z-1,x] preserve
    finer-scale blocked connections; both momentum and heat honor these masks.
    Optional wet_area_fraction [z,x], face_width_fraction_x [z,x-1],
    face_width_fraction_z [z-1,x], and each edge's open_width_fraction [length]
    preserve wet area and effective opening width (fractions in [0,1]).
    Prescribed normal_transport_m2_s is per actual wet width. Published face
    transport is per nominal grid width, so multiplying it by spacing_m yields
    the actual m3/s, including the wet-width fraction. Published face velocities
    divide transport by actual wet cross-section rather than the nominal one.

    initial_state is a saved result['state']; forcing identity must match. A
    dict with temperature_c only supplies a new scenario's initial temperature,
    resets iteration history, and is explicitly not a resumed prior scenario.
    max_cycles is an additional per-call budget. State is at January's start.
    """
    start = time.perf_counter()
    config = _configuration(config)
    bed = np.asarray(bed_m, dtype=np.float64)
    wet = np.asarray(ocean_mask)
    if bed.ndim != 2 or min(bed.shape) < 1 or wet.shape != bed.shape or wet.dtype != np.bool_:
        raise ValueError("bed_m must be 2D and ocean_mask must be matching boolean known support")
    if bed.size > config["max_cells"]:
        raise ValueError("ocean grid exceeds configured max_cells")
    if not np.isfinite(bed).all() or np.any(bed[wet] >= 0):
        raise ValueError("finite bed and strictly positive actual ocean depth required")
    if not np.isscalar(spacing_m) or not np.isfinite(spacing_m) or spacing_m <= 0:
        raise ValueError("spacing_m must be a positive finite scalar")
    if not wet.any():
        return dict(arrays={"ocean_mask": wet.copy(), "wet_area_fraction": np.zeros_like(bed),
                            "effective_layer_depth_m": np.zeros_like(bed),
                            "monthly_current_x_m_s": np.full((12,) + bed.shape, np.nan),
                            "monthly_current_z_m_s": np.full((12,) + bed.shape, np.nan),
                            "monthly_sea_temperature_c": np.full((12,) + bed.shape, np.nan)},
                    metadata={"version": VERSION, "status": "not-triggered", "reason": "no-ocean"},
                    state=None, budgets={})
    latitude = np.asarray(latitude_deg, dtype=np.float64)
    if latitude.shape != bed.shape or not np.isfinite(latitude).all() or np.any(np.abs(latitude) > 90):
        raise ValueError("latitude_deg must match grid and lie in [-90,90]")
    expected = (12,) + bed.shape
    values = []
    for raw, name in [(monthly_wind_x_m_s, "monthly_wind_x_m_s"),
                      (monthly_wind_z_m_s, "monthly_wind_z_m_s"),
                      (monthly_reference_sst_c, "monthly_reference_sst_c")]:
        value = np.asarray(raw, dtype=np.float64)
        if value.shape != expected or not np.isfinite(value[:, wet]).all():
            raise ValueError(f"{name} requires {expected} finite ocean samples")
        values.append(np.where(wet[None], value, 0))
    wind_x, wind_z, reference = values
    context = _boundary_context(boundary, wet)
    wet_fraction = wet.astype(np.float64)
    if "wet_area_fraction" in boundary:
        wet_fraction = _fraction(boundary["wet_area_fraction"], wet.shape, "wet_area_fraction")
        if np.any((wet_fraction > 0) != wet):
            raise ValueError("wet_area_fraction positive support must equal ocean_mask")
    face_open = []
    face_width = []
    for key, width_key, allowed in [
        ("face_open_x", "face_width_fraction_x", wet[:, :-1] & wet[:, 1:]),
        ("face_open_z", "face_width_fraction_z", wet[:-1, :] & wet[1:, :]),
    ]:
        if key in boundary:
            supplied = np.asarray(boundary[key])
            if supplied.shape != allowed.shape or supplied.dtype != np.bool_:
                raise ValueError(f"{key} must be boolean with shape {allowed.shape}")
            allowed = allowed & supplied
        widths = allowed.astype(np.float64)
        if width_key in boundary:
            widths *= _fraction(boundary[width_key], allowed.shape, width_key)
            allowed = allowed & (widths > 0)
        face_open.append(allowed)
        face_width.append(widths)
    depth = np.where(wet, np.minimum(-bed, config["mixed_layer_depth_m"]), 0)
    # Normalize additive heat before identity hashing; lists and arrays are equivalent.
    config["net_heat_flux_w_m2"] = _monthly(config["net_heat_flux_w_m2"], expected, "net_heat_flux_w_m2")
    identity = _identity([bed, wet, latitude, wind_x, wind_z, reference, *face_open,
                          wet_fraction, *face_width], context, config, float(spacing_m))
    temperature = reference[0].copy()
    completed = 0
    previous = None
    resumed = False
    if initial_state is not None:
        if initial_state.get("phase_month", 0) != 0:
            raise ValueError("ocean checkpoint must be at January cycle boundary")
        temperature = np.asarray(initial_state.get("temperature_c"), dtype=np.float64).copy()
        if temperature.shape != bed.shape or not np.isfinite(temperature[wet]).all():
            raise ValueError("invalid ocean initial temperature state")
        temperature[~wet] = 0
        if "forcing_identity" in initial_state:
            if initial_state.get("version") != VERSION or initial_state["forcing_identity"] != identity:
                raise ValueError("ocean resume forcing/version identity mismatch")
            completed = int(initial_state["completed_cycles"])
            previous = np.asarray(initial_state["previous_monthly_temperature_c"], dtype=np.float64)
            if previous.shape != expected or not np.isfinite(previous[:, wet]).all():
                raise ValueError("invalid previous seasonal trajectory")
            resumed = True
    flow = _flow(depth, wet, latitude, wind_x, wind_z, float(spacing_m), context, config,
                 *face_open, wet_fraction, *face_width)
    convergence_history = []
    converged = False
    for cycle in range(config["max_cycles"]):
        temperature, heat, substeps = _heat_cycle(temperature, reference, depth, wet, flow,
                                                 float(spacing_m), config, wet_fraction)
        trajectory = heat["monthly_sea_temperature_c"]
        if previous is None:
            diagnostic = dict(cycle=completed + cycle + 1, p95_difference_c=None,
                              max_difference_c=None, unconverged_samples=int(wet.sum() * 12))
        else:
            difference = np.abs(trajectory[:, wet] - previous[:, wet])
            p95, maximum = np.percentile(difference, 95), np.max(difference)
            diagnostic = dict(cycle=completed + cycle + 1, p95_difference_c=float(p95),
                              max_difference_c=float(maximum),
                              unconverged_samples=int(np.count_nonzero(difference > config["convergence_tolerance_c"])))
            converged = bool(p95 <= config["convergence_tolerance_c"])
        convergence_history.append(diagnostic)
        previous = trajectory.copy()
        if converged and config["stop_on_convergence"]:
            break
    completed += len(convergence_history)
    arrays = dict(heat)
    arrays.update(ocean_mask=wet.copy(), basin_id=flow["basin"],
                  face_open_x=face_open[0], face_open_z=face_open[1],
                  wet_area_fraction=wet_fraction,
                  face_width_fraction_x=face_width[0], face_width_fraction_z=face_width[1],
                  effective_face_width_x_m=flow["wx"] * spacing_m,
                  effective_face_width_z_m=flow["wz"] * spacing_m,
                  effective_layer_depth_m=depth, actual_water_depth_m=np.where(wet, -bed, 0),
                  monthly_current_x_m_s=flow["current_x"], monthly_current_z_m_s=flow["current_z"],
                  monthly_sea_level_m=flow["sea_level"],
                  monthly_face_transport_x_m2_s=flow["qx"], monthly_face_transport_z_m2_s=flow["qz"],
                  monthly_face_velocity_x_m_s=flow["ux"], monthly_face_velocity_z_m_s=flow["uz"],
                  monthly_boundary_temperature_x_c=flow["tx"], monthly_boundary_temperature_z_c=flow["tz"],
                  monthly_additional_net_heat_flux_w_m2=config["net_heat_flux_w_m2"].copy(),
                  monthly_reference_sst_c=np.where(wet[None], reference, np.nan),
                  monthly_sst_anomaly_c=trajectory - reference,
                  monthly_wind_stress_x_pa=np.where(wet[None], flow["stress_x"], np.nan),
                  monthly_wind_stress_z_pa=np.where(wet[None], flow["stress_z"], np.nan),
                  coriolis_s_inv=np.where(wet, flow["coriolis"], np.nan),
                  monthly_volume_divergence_m_s=flow["divergence"],
                  monthly_initial_water_volume_m3=np.broadcast_to(depth * wet_fraction * spacing_m**2, expected).copy(),
                  monthly_final_water_volume_m3=np.broadcast_to(depth * wet_fraction * spacing_m**2, expected).copy())
    boundary_in = (flow["qx"][:, :, 0].sum(axis=1) - flow["qx"][:, :, -1].sum(axis=1)
                   + flow["qz"][:, 0, :].sum(axis=1) - flow["qz"][:, -1, :].sum(axis=1)) * spacing_m
    arrays["monthly_boundary_water_net_m3"] = boundary_in * MONTH_DAYS * 86400
    boundary_outward = np.concatenate([-flow["qx"][:, :, 0], flow["qx"][:, :, -1],
                                       -flow["qz"][:, 0, :], flow["qz"][:, -1, :]], axis=1) * spacing_m
    arrays["monthly_boundary_water_in_m3"] = np.maximum(0, -boundary_outward).sum(axis=1) * MONTH_DAYS * 86400
    arrays["monthly_boundary_water_out_m3"] = np.maximum(0, boundary_outward).sum(axis=1) * MONTH_DAYS * 86400
    edge_basins = np.concatenate([flow["basin"][:, 0], flow["basin"][:, -1],
                                  flow["basin"][0, :], flow["basin"][-1, :]])
    pressure_segments = np.concatenate([
        (context[edge]["kind"] == "open") & (context[edge]["mode"] == "pressure")
        & (context[edge]["open_width_fraction"] > 0)
        for edge in ["west", "east", "north", "south"]])
    transport_segments = np.concatenate([
        (context[edge]["kind"] == "open") & (context[edge]["mode"] == "transport")
        & (context[edge]["open_width_fraction"] > 0)
        for edge in ["west", "east", "north", "south"]])
    basin_diagnostics = []
    for basin_index in range(1, int(flow["basin"].max()) + 1):
        selected = edge_basins == basin_index
        modes = []
        if np.any(pressure_segments & selected):
            modes.append("pressure")
        if np.any(transport_segments & selected):
            modes.append("transport")
        basin_diagnostics.append(dict(basin_id=basin_index,
                                      wet_cells=int(np.count_nonzero(flow["basin"] == basin_index)),
                                      boundary_modes=modes or ["closed"],
                                      monthly_net_outward_m3_s=boundary_outward[:, selected].sum(axis=1).tolist()))
    residual_cells = (heat["monthly_final_heat_j"] - heat["monthly_initial_heat_j"]
                      - heat["monthly_surface_heat_j"] - heat["monthly_boundary_heat_j"]
                      - heat["monthly_internal_advection_heat_j"] - heat["monthly_mixing_heat_j"])
    stock_change = (heat["monthly_final_heat_j"] - heat["monthly_initial_heat_j"]).sum(axis=(1, 2))
    external_heat = (heat["monthly_surface_heat_j"] + heat["monthly_boundary_heat_j"]).sum(axis=(1, 2))
    denominator = np.maximum(1, np.abs(heat["monthly_initial_heat_j"]).sum(axis=(1, 2))
                             + np.abs(heat["monthly_surface_heat_j"]).sum(axis=(1, 2))
                             + np.abs(heat["monthly_boundary_heat_j"]).sum(axis=(1, 2)))
    speed = np.hypot(flow["current_x"][:, wet], flow["current_z"][:, wet])
    blocked_flux = (np.abs(flow["qx"][:, :, 1:-1][:, ~face_open[0]]).sum(axis=1)
                    + np.abs(flow["qz"][:, 1:-1, :][:, ~face_open[1]]).sum(axis=1)) * spacing_m
    budgets = dict(monthly_heat_stock_change_j=stock_change.tolist(),
                   monthly_external_heat_j=external_heat.tolist(),
                   monthly_heat_residual_j=(stock_change - external_heat).tolist(),
                   monthly_relative_heat_residual=((stock_change - external_heat) / denominator).tolist(),
                   max_cell_heat_residual_j=float(np.max(np.abs(residual_cells))),
                   monthly_boundary_water_net_m3=arrays["monthly_boundary_water_net_m3"].tolist(),
                   monthly_boundary_water_in_m3=arrays["monthly_boundary_water_in_m3"].tolist(),
                   monthly_boundary_water_out_m3=arrays["monthly_boundary_water_out_m3"].tolist(),
                   max_volume_divergence_m_s=float(np.max(np.abs(flow["divergence"]))),
                   coastal_normal_leakage_m3_s=float(np.max(blocked_flux)),
                   momentum_relative_residual=flow["relative_residual"])
    metadata = dict(version=VERSION, forcing_identity=identity,
                    status="converged" if converged else "candidate-unconverged",
                    converged=converged, completed_cycles=completed, resumed=resumed,
                    convergence_history=convergence_history, thermal_substeps_per_month=substeps,
                    calendar="365_day", month_days=MONTH_DAYS.tolist(),
                    temporal_semantics="idealized_monthly_climatology; monthly mean SST; quasi-steady monthly mean velocity",
                    coordinate_system="X east, Z south; arrays [month,z,x]", spacing_m=float(spacing_m),
                    heat_reference="0 degC sensible heat, fixed liquid upper layer; no latent/ice physics",
                    stock_ownership="independent equilibrium forcing scenario; native coast owns actual inventory",
                    stress_semantics="rho_air*Cd*abs(monthly_mean_wind)*monthly_mean_wind; not monthly mean of high-frequency stress",
                    boundary_provenance={edge: dict(source=item["source"], mode=item["mode"],
                                                   kind=item["kind"].tolist(),
                                                   open_width_fraction=item["open_width_fraction"].tolist())
                                         for edge, item in context.items()},
                    fractional_geometry="cell volume and surface heat use actual wet area; face transport uses actual wet width; pressure and skew Coriolis use a positive dual-wet-area kinetic metric on the macro grid; unresolved within-cell channel shapes are not reconstructed",
                    basin_diagnostics=basin_diagnostics, uncovered_ocean_cells=0,
                    capability_flags=dict(wind_driven=True, coriolis=True, pressure=True,
                                          conservative_heat_advection=True, shallow_effective_layer=True,
                                          upwelling=False, salinity_buoyancy=False, deep_ocean=False,
                                          sea_ice=False, tides=False, observationally_calibrated=False),
                    current_speed_percentiles_m_s=dict(zip(["p05", "p50", "p95", "max"],
                                                          np.percentile(speed, [5, 50, 95, 100]).tolist())),
                    parameters={key: value for key, value in config.items() if key != "net_heat_flux_w_m2"},
                    wall_seconds=time.perf_counter() - start)
    state = dict(version=VERSION, forcing_identity=identity, phase_month=0,
                 completed_cycles=completed, temperature_c=temperature.copy(),
                 previous_monthly_temperature_c=trajectory.copy())
    return dict(arrays=arrays, metadata=metadata, state=state, budgets=budgets)


def prepare_saved_context(source, climate_metadata, monthly_winds, *, references=None):
    """Restore physical wet geometry, then conservatively remove split blocks."""
    from copy import deepcopy
    from terrain_pipeline import world_climate as climate
    cfg = deepcopy(climate_metadata['config'])
    # Only context preparation: avoid the diagnostic majority mask/mixed bed.
    for key in ('atmosphere_backend', 'diagnostic', 'snow_ice', 'layered_atmosphere'):
        cfg.pop(key, None)
    cfg['atmosphere'] = {}
    cfg['ocean'] = {}
    context = climate.prepare_context(source, cfg, references)
    if context['reference_identity'] != climate_metadata['reference_identity']:
        raise ValueError('Reference SST bundle differs from saved climate')
    grid = climate_metadata['macro_grid']
    if (grid['shape_zx'] != list(context['ocean_mask'].shape)
            or grid['spacing_m'] != context['spacing_m'] or grid['first_xz_m'] != context['first_xz_m']):
        raise ValueError('Saved macro wind grid differs from physical ocean context')
    winds = tuple(np.asarray(value, float) for value in monthly_winds)
    if any(value.shape != (12,)+context['ocean_mask'].shape or not np.isfinite(value).all() for value in winds):
        raise ValueError('Twelve finite saved macro winds required')
    if len(winds) != 2:
        raise ValueError('Saved zonal and meridional monthly winds required')
    context['monthly_winds'] = winds
    context['native_latitude_deg'] = climate.spatial_fields(source['ocean_mask'].shape,
        source['first_xz_m'], source['spacing_m'], cfg)[0]
    wet, boundary = context['ocean_mask'], context['ocean_boundary']
    if not wet.any():
        raise ValueError('Source has no ocean')
    original_fraction = context['ocean_fraction'].copy()
    for row, col, _ in context['unresolved_split_ocean_blocks']:
        wet[row, col] = False
    if not wet.any():
        raise ValueError('No representable ocean remains after split-block exclusion')
    boundary['wet_area_fraction'] = np.where(wet, original_fraction, 0.)
    for key, width, allowed in (
        ('face_open_x', 'face_width_fraction_x', wet[:, :-1] & wet[:, 1:]),
        ('face_open_z', 'face_width_fraction_z', wet[:-1] & wet[1:]),
    ):
        boundary[key] &= allowed
        boundary[width] = np.where(boundary[key], boundary[width], 0.)
    for edge, selection in dict(west=(slice(None), 0), east=(slice(None), -1),
                                north=(0, slice(None)), south=(-1, slice(None))).items():
        entry = boundary[edge]
        opened = wet[selection] & (np.asarray(entry['kind']) == 'open')
        entry['kind'] = np.where(opened, 'open', 'closed')
        entry['open_width_fraction'] = np.where(opened, entry['open_width_fraction'], 0.)
    lost = float(original_fraction[~wet].sum()*context['spacing_m']**2)
    context['topology'] = dict(split_blocks=context['unresolved_split_ocean_blocks'],
        excluded_wet_area_m2=lost, excluded_native_wet_cells=int(round(lost/source['spacing_m']**2)),
        excluded_ocean_fraction=lost/(np.count_nonzero(source['ocean_mask'])*source['spacing_m']**2),
        method='TG native wet-mean bed/area/face support; split blocks and all incident ports closed')
    return context



def plan_saved_context(source, climate_metadata, monthly_winds, *, references=None):
    context = prepare_saved_context(source, climate_metadata, monthly_winds, references=references)
    wet = context['ocean_mask']
    return dict(schema='dream-ocean-current-overlay-1', producer='Terragenesis', device='cpu',
        macro_shape_zx=list(wet.shape), macro_spacing_m=context['spacing_m'], wet_cells=int(wet.sum()),
        macro_cells=int(wet.size), first_xz_m=context['first_xz_m'], topology=context['topology'],
        solver_config=dict(max_cycles=1, max_substeps_per_month=128, heat_advection=True),
        boundary='actual native sea edges: pressure 0m and reference SST; land closed; unlike closed moisture climate',
        limits=dict(wall_seconds=120, rss_bytes=2*1024**3),
        memory_note='Arrays roughly 150-250 MiB at 50k cells; sparse LU fill is topology dependent and NOT linearly predictable.',
        limitations=['One finite initially reference-SST year, not a converged ocean climatology; no climate feedback.', '40 km partial-cell upper layer; unresolved split cells and their ports excluded, so some water/straits are lost.', 'Paths stop at original native ocean mask/closed macro faces; no smoothing across land.', 'Warm/cold means SST anomaly relative to same-latitude monthly reference, not absolute temperature.', 'No western-boundary intensification, upwelling, deep ocean, sea ice, tides or calibrated navigation speed claim.'])



def solve_saved_context(context, *, max_substeps_per_month=128):
    """Caller must run this CPU-only native sparse LU in a bounded subprocess."""
    import sys
    ocean = sys.modules[__name__]
    u, v = context['monthly_winds']
    return ocean.solve_ocean(context['bed_m'], context['ocean_mask'], u, v,
        context['latitude_deg'], context['spacing_m'],
        monthly_reference_sst_c=context['monthly_reference_sst_c'], boundary=context['ocean_boundary'],
        config=dict(max_cycles=1, stop_on_convergence=False, max_substeps_per_month=max_substeps_per_month))

