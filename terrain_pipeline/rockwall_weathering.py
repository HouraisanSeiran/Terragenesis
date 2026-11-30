"""Face forces, shared rock inventory and geometry feedback in a local XYZ grid."""

from dataclasses import dataclass
import math

import numpy as np

from terrain_pipeline.common_infra import readonly
from terrain_pipeline.rockwall_failure import unsupported_blocks
from terrain_pipeline.rockwall_geology import ROCK_ORDER, RockSection, response_table, wall_cells
from terrain_pipeline.rockwall_runoff import trace_runoff

CATEGORY = "C"
ALGORITHM_VERSION = "rockwall-weathering-1"
_GRAVITY = 9.81
_WATER_DENSITY = 1000.


@dataclass(frozen=True)
class SandWind:
    """World XYZ wind velocity and airborne sand mass flux normal to the wind."""

    velocity_xyz_m_s: tuple[float, float, float]
    sand_kg_m2_s: float

    def __post_init__(self):
        velocity = np.asarray(self.velocity_xyz_m_s, dtype=float)
        if (velocity.shape != (3,) or not np.isfinite(velocity).all()
                or not math.isfinite(self.sand_kg_m2_s) or self.sand_kg_m2_s < 0):
            raise ValueError("finite wind velocity and nonnegative sand flux required")
        object.__setattr__(self, "velocity_xyz_m_s", tuple(velocity.tolist()))


def _visible_from_wind(solid, faces, axis, side, upwind):
    """Trace open upwind rays from face centres to the explicit domain boundary."""
    # Every origin is a face centre of a unit cell, so all rays visit
    # the same relative cell offsets; evaluate each offset in one batch.
    offsets = np.zeros(3, dtype=int)
    offsets[axis] = side
    start = np.full(3, .5)
    start[axis] -= side * .5
    sign = np.sign(upwind).astype(int)
    active = sign != 0
    speed = np.abs(upwind[active])
    step = np.full(3, np.inf)
    step[active] = 1. / speed
    time = np.full(3, np.inf)
    time[active] = np.where(sign[active] > 0, 1 - start[active], start[active]) / speed
    shape = np.asarray(solid.shape)
    remaining = np.arange(len(faces))
    visible = np.zeros(len(faces), dtype=bool)
    while len(remaining):
        coords = faces[remaining] + offsets
        inside = ((coords >= 0) & (coords < shape)).all(axis=1)
        visible[remaining[~inside]] = True
        coords = coords[inside]
        remaining = remaining[inside][~solid[tuple(coords.T)]]
        cross = time <= time.min() + 1e-12
        offsets[cross] += sign[cross]
        time[cross] += step[cross]
    return visible


def _wind_loss(solid, cells, coefficients, wind, area):
    loss = np.zeros(len(cells))
    if wind is None or not wind.sand_kg_m2_s:
        return loss
    velocity = np.asarray(wind.velocity_xyz_m_s)
    speed = np.linalg.norm(velocity)
    if not speed:
        return loss
    direction = velocity / speed
    for axis in range(3):
        if direction[axis] == 0:
            continue
        side = -int(np.sign(direction[axis]))
        # A face outside the grid is protected rather than exposed.
        air = cells.copy()
        air[:, axis] += side
        inside = (air[:, axis] >= 0) & (air[:, axis] < solid.shape[axis])
        candidate = np.flatnonzero(inside)
        candidate = candidate[~solid[tuple(air[candidate].T)]]
        exposed = candidate[_visible_from_wind(solid, cells[candidate], axis, side, -direction)]
        energy_w = .5 * wind.sand_kg_m2_s * speed**2 * abs(direction[axis]) * area
        loss[exposed] += coefficients[exposed] * energy_w
    return loss


def _water_loss(runoff, shape, indices, thresholds, erodibility, weakening, fabric, spacing, manning_n):
    """Estimate film shear and impact stress on each wetted face, in Pa."""
    area = spacing**2
    # Each face can receive several branches. Combine their stresses before
    # applying the material's detachment threshold.
    flux = np.zeros((len(indices), 6))
    slope_flux = np.zeros_like(flux)
    fabric_flux = np.zeros_like(flux)
    impact_stress = np.zeros_like(flux)
    for contact in runoff["contacts"]:
        index = np.ravel_multi_index(contact.rock_index, shape)
        row = np.searchsorted(indices, index)
        if row >= len(indices) or indices[row] != index:
            continue
        face = 2 * contact.normal_axis + int(contact.normal_sign > 0)
        flow = contact.discharge_m3_s
        direction = np.asarray(contact.direction_xyz)
        direction[contact.normal_axis] = 0.
        length = np.linalg.norm(direction)
        if length:
            direction /= length
            slope = max(-direction[1], 0.)
            alignment = 1. - np.clip(np.dot(direction, fabric), -1, 1)**2
            flux[row, face] += flow
            slope_flux[row, face] += flow * slope
            fabric_flux[row, face] += flow * slope * alignment
        if contact.fall_height_flux_m4_s and flow:
            height = contact.fall_height_flux_m4_s / flow
            speed = math.sqrt(2 * _GRAVITY * height)
            impact_stress[row, face] += _WATER_DENSITY * flow * speed / area
    slope = np.divide(slope_flux, flux, out=np.zeros_like(flux), where=flux > 0.)
    fabric_slope = np.divide(fabric_flux, flux, out=np.zeros_like(flux), where=flux > 0.)
    # Wide, shallow Manning film: q = h^(5/3) sqrt(S) / n.
    lift = np.divide(manning_n * flux / spacing, np.sqrt(slope),
                     out=np.zeros_like(flux), where=slope > 0.)
    shear = _WATER_DENSITY * _GRAVITY * lift**.6 * (slope + weakening[:, None] * fabric_slope)
    stress = shear + impact_stress
    return np.maximum(stress - thresholds[:, None], 0.).sum(axis=1) * erodibility * area


def evolve_wall(solid_xyz, section, *, origin_xyz_m, spacing_m, shell_m, damage_width_m,
                dt_s, steps, feeds=(), open_faces=(), wind=None, responses=None,
                protection_cells=1, manning_n=.04, joint_acceleration=.65):
    """Advance a bounded rock wall; wet and dry demand share a single rock stock.

    Geometry supplies the next step's water routes, wind shadow and exposed
    labels. Partial wear stays in a sparse inventory until a full cell is lost.
    Detached solid is recorded by lithology, without assuming all of it exits
    with either water or wind. The input occupancy is never changed.
    """
    solid = np.array(solid_xyz, copy=True, order="C")
    origin = np.asarray(origin_xyz_m, dtype=float)
    if (solid.ndim != 3 or solid.dtype != np.bool_ or not min(solid.shape)
            or not isinstance(section, RockSection) or origin.shape != (3,)
            or not np.isfinite(origin).all()):
        raise ValueError("an XYZ rock mask, world origin and declared RockSection are required")
    if (not all(math.isfinite(v) and v > 0 for v in (spacing_m, shell_m, damage_width_m, dt_s, manning_n))
            or shell_m < spacing_m or type(steps) is not int or steps < 1
            or type(protection_cells) is not int or protection_cells < 1
            or 2 * protection_cells >= min(solid.shape)):
        raise ValueError("invalid wall spacing, time or boundary protection")
    if wind is not None and not isinstance(wind, SandWind):
        raise ValueError("wind must be SandWind")
    if not math.isfinite(joint_acceleration) or joint_acceleration < 0:
        raise ValueError("joint acceleration must be finite and nonnegative")
    feeds, open_faces = tuple(feeds), tuple(open_faces)
    table = response_table(responses)
    thresholds = np.array([rock.water_threshold_pa for rock in table])
    erodibility = np.array([rock.water_erodibility_m_pa_s for rock in table])
    abrasion = np.array([rock.wind_abrasion_m3_j for rock in table])
    weakening = np.array([rock.parallel_weakening for rock in table])
    density = np.array([rock.density_kg_m3 for rock in table])
    cohesion = np.array([rock.joint_cohesion_pa for rock in table])
    fabric = section.fabric_normal
    area = spacing_m**2
    capacity = spacing_m**3
    stock = {}
    records = []
    shape = np.asarray(solid.shape)
    loading = None
    for _ in range(steps):
        if loading is None:
            shell = wall_cells(solid, section, origin_xyz_m=origin, spacing_m=spacing_m,
                               shell_m=shell_m, damage_width_m=damage_width_m)
            coords = np.column_stack(np.unravel_index(shell["cell_index"], solid.shape))
            inside = ((coords >= protection_cells) & (coords < shape - protection_cells)).all(axis=1)
            indices = shell["cell_index"][inside]
            rock = shell["rock_index"][inside]
            runoff = trace_runoff(solid, origin_xyz_m=origin, spacing_m=spacing_m,
                                 feeds=feeds, open_faces=open_faces)
            wet = _water_loss(runoff, solid.shape, indices, thresholds[rock], erodibility[rock],
                              weakening[rock], fabric, spacing_m, manning_n) * dt_s
            dry = _wind_loss(solid, coords[inside], abrasion[rock], wind, area) * dt_s
            damage = 1. + joint_acceleration * shell["joint_weakness"][inside]
            wet *= damage
            dry *= damage
            loading = wet + dry
            if not np.isfinite(loading).all():
                raise ValueError("erosion demand exceeds numerical range")
        losses = np.zeros((3, len(ROCK_ORDER)))
        opened = []
        for row in np.flatnonzero(loading):
            index = int(indices[row])
            remaining = stock.get(index, capacity)
            demand = loading[row]
            removed = min(remaining, demand)
            water = removed * (wet[row] / demand)
            losses[:2, rock[row]] += water, removed - water
            if removed == remaining:
                solid.flat[index] = False
                stock.pop(index, None)
                opened.append(index)
            else:
                stock[index] = remaining - removed
        detachments = unsupported_blocks(solid, shell, opened, stock, spacing_m=spacing_m,
                                         protection_cells=protection_cells, density=density,
                                         cohesion=cohesion)
        events = []
        for key, cells, materials, remaining in detachments:
            np.add.at(losses[2], materials, remaining)
            solid.ravel()[cells] = False
            for index in cells:
                stock.pop(int(index), None)
            events.append({"block_key": key, "cells": readonly(cells),
                           "rock_m3": float(remaining.sum()),
                           "material_rock_m3": {ROCK_ORDER[i]: float(remaining[materials == i].sum())
                                                for i in np.unique(materials)}})
        records.append({"water_rock_m3": readonly(losses[0]), "wind_rock_m3": readonly(losses[1]),
                        "failed_rock_m3": readonly(losses[2]), "failed_blocks": tuple(events),
                        "opened_cells": len(opened), "runoff": runoff})
        if opened:
            loading = None
    return {"solid_xyz": readonly(solid), "partial_rock_m3": stock, "steps": tuple(records),
            "rock_ids": ROCK_ORDER}
