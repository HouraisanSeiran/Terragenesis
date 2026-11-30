"""Local 3-D sediment, calcite and staircase moving-wall experiment.

Geometry remains a frozen octree. A bounded MAC lattice carries fluid and
material inventories. Partial-cell weathering/deposition is stored explicitly;
the fluid wall moves only on complete cell opening/filling. This is a dilute,
one-way sediment model, not a granular two-fluid or porewater solver.
"""

from collections import deque
from dataclasses import asdict, dataclass

import numpy as np
from scipy.ndimage import distance_transform_edt, map_coordinates

from terrain_pipeline.adaptive_volume import freeze_sampled_volume, sample_volume, validate_volume
from terrain_pipeline.common_infra import WORLD_SEED, identity, load_bundle, save_bundle
from terrain_pipeline.volume_fluid import (
    FluidConfig, cell_velocity, domain_from_mask, initial_state, make_domain,
    project_velocity, stable_dt, step_fluid,
)

CATEGORY = "C"
ALGORITHM_VERSION = "volume-reactive-mac-1"
MOLAR_MASS_KG_MOL = .1000869


@dataclass(frozen=True)
class MaterialConfig:
    mineral_density_kg_m3: float = 2710.
    deposit_porosity: float = .4
    settling_speed_m_s: float = .002
    critical_shear_pa: float = .1
    rock_erodibility_m_pa_s: float = 1e-7
    deposit_erodibility_m_pa_s: float = 1e-5
    max_suspended_solid_fraction: float = .05
    temperature_k: float = 298.15
    hydrogen_activity: float = 1e-7
    co2_activity: float = 1e-5
    effective_saturation_mol_m3: float = 1.
    reactive_area_multiplier: float = 1.

    def __post_init__(self):
        values = asdict(self)
        if not all(np.isfinite(v) and v >= 0 for v in values.values()):
            raise ValueError("finite nonnegative material parameters required")
        if (self.mineral_density_kg_m3 <= 0 or not 0 <= self.deposit_porosity < 1
                or not 0 < self.max_suspended_solid_fraction <= .2
                or not 273.15 <= self.temperature_k <= 373.15
                or self.effective_saturation_mol_m3 <= 0):
            raise ValueError("invalid density, porosity, dilute capacity, temperature or saturation")

    @property
    def molar_volume_m3_mol(self):
        return MOLAR_MASS_KG_MOL/self.mineral_density_kg_m3


def calcite_forward_flux_mol_m2_s(config):
    """PHREEQC RATES Calcite forward rf; mmol/cm2/s -> mol/m2/s is x10.

    Fixed H+, CO2 and water activities (water=1). Saturation is handled by the
    caller using an explicit effective concentration model, not speciation.
    """
    temperature = config.temperature_k
    k1 = 10**(.198-444/temperature)
    k2 = 10**(2.84-2177/temperature)
    k3 = 10**((-5.86-317/temperature) if temperature <= 298.15 else (-1.1-1737/temperature))
    return 10*(k1*config.hydrogen_activity+k2*config.co2_activity+k3)


def initial_experiment(volume, *, depth=4, open_faces=(), fluid_config=FluidConfig(),
                       material_config=MaterialConfig(), water_fraction=0.,
                       sediment_solid_m3=0., dissolved_mol=0., velocity_m_s=None,
                       rock_solid_m3=None, deposited_solid_m3=0.):
    domain = make_domain(volume, depth=depth, open_faces=open_faces, config=fluid_config)
    cell_volume = domain["spacing_m"]**3
    void = domain["void"]
    rock = np.where(void, 0., cell_volume) if rock_solid_m3 is None else np.asarray(rock_solid_m3, float).copy()
    deposit = np.broadcast_to(np.asarray(deposited_solid_m3, float), void.shape).copy()
    capacity = cell_volume*(1-material_config.deposit_porosity)
    if (rock.shape != void.shape or not np.isfinite(rock).all() or np.any(rock < 0)
            or np.any(rock > cell_volume) or not np.array_equal(rock > 0, ~void)
            or not np.isfinite(deposit).all() or np.any(deposit < 0)
            or np.any(deposit >= capacity) or np.any(deposit[~void] != 0)):
        raise ValueError("initial rock/deposit inventories must match sampled geometry")
    state = initial_state(domain, water_fraction=water_fraction,
        sediment_solid_m3=sediment_solid_m3, dissolved_mol=dissolved_mol,
        velocity_m_s=velocity_m_s)
    return {"volume": volume, "domain": domain, "fluid": state,
            "rock_solid_m3": rock, "deposited_solid_m3": deposit,
            "fluid_config": fluid_config, "material_config": material_config,
            "world_seed": volume["metadata"].get("world_seed", WORLD_SEED)}


def inventories(experiment):
    volume = experiment["domain"]["spacing_m"]**3
    fluid, material = experiment["fluid"], experiment["material_config"]
    rock = float(experiment["rock_solid_m3"].sum())
    deposit = float(experiment["deposited_solid_m3"].sum())
    suspended = float(fluid["sediment_solid_m3"].sum())
    dissolved = float(fluid["dissolved_mol"].sum())
    return {"water_m3": float(fluid["water_fraction"].sum()*volume),
            "rock_solid_m3": rock, "deposited_solid_m3": deposit,
            "deposit_bulk_m3": deposit/(1-material.deposit_porosity),
            "suspended_solid_m3": suspended, "dissolved_mol": dissolved,
            "mineral_equivalent_m3": rock+deposit+suspended+dissolved*material.molar_volume_m3_mol}


def _neighbour(index, axis, side, shape):
    target = list(index)
    target[axis] += side
    return tuple(target) if 0 <= target[axis] < shape[axis] else None


def settle_sediment(domain, fluid, deposit, dt_s, material, gravity):
    """Conservative, unsplit donor settling along all gravity components.

    The prescribed terminal speed is a material input. Transfer into air is
    stopped; a closed downward wall deposits into the water cell above it.
    """
    h, void = domain["spacing_m"], domain["void"]
    direction = np.asarray(gravity, float)
    norm = float(np.linalg.norm(direction))
    if norm == 0 or material.settling_speed_m_s == 0:
        return fluid["sediment_solid_m3"].copy(), deposit.copy(), 0., 0.
    drift = material.settling_speed_m_s*direction/norm
    if dt_s*np.abs(drift).sum()/h > 1+1e-12:
        raise ValueError("settling donor CFL exceeds one")
    old = fluid["sediment_solid_m3"]
    sediment, bed = old.copy(), deposit.copy()
    capacity = h**3*(1-material.deposit_porosity)
    deposited, exported = 0., 0.
    for axis, speed in enumerate(drift):
        if speed == 0:
            continue
        side = 1 if speed > 0 else -1
        fraction = abs(speed)*dt_s/h
        for raw in np.argwhere((old > 0) & void):
            source = tuple(raw)
            target = _neighbour(source, axis, side, void.shape)
            transfer = old[source]*fraction
            if target is None and (axis, side) in domain["open_faces"]:
                exported += transfer
            elif target is not None and void[target]:
                if fluid["water_fraction"][target] <= 0:
                    continue
                sediment[target] += transfer
            else:
                transfer = min(transfer, max(0., capacity-bed[source]))
                bed[source] += transfer
                deposited += transfer
            sediment[source] -= transfer
    return sediment, bed, deposited, exported


def react_walls(domain, fluid, rock, deposit, dt_s, config, material):
    """Wet-face erosion/resuspension and finite-inventory calcite dissolution.

    Laminar shear proxy mu*|u_t|/(h/2); no turbulent wall law. Face area uses
    donor water fraction. Effective Omega=C/Csat replaces chemical speciation.
    All rates are physical seconds; no hidden geological-time multiplier.
    """
    h, void = domain["spacing_m"], domain["void"]
    solid, bed = rock.copy(), deposit.copy()
    sediment, solute = fluid["sediment_solid_m3"].copy(), fluid["dissolved_mol"].copy()
    velocity = cell_velocity(fluid["velocity_m_s"])
    wet = fluid["water_fraction"]
    forward = calcite_forward_flux_mol_m2_s(material)*material.reactive_area_multiplier
    molar_volume = material.molar_volume_m3_mol
    erosion = dissolution = resuspended = 0.
    max_shear = 0.
    # Surface-adjacent cells only; sequential sharing prevents overdrawing a
    # mineral cell or one water cell's saturation/suspension capacity.
    for raw in np.argwhere(void & (wet > 0)):
        cell = tuple(raw)
        water_volume = wet[cell]*h**3
        contacts = []
        for axis in range(3):
            for side in (-1, 1):
                target = _neighbour(cell, axis, side, void.shape)
                if target is not None and not void[target]:
                    contacts.append((axis, target))
                elif target is None and (axis, side) not in domain["open_faces"]:
                    contacts.append((axis, None))
        for axis, target in contacts:
            tangent = velocity[cell].copy()
            tangent[axis] = 0
            shear = config.water_density_kg_m3*config.kinematic_viscosity_m2_s*np.linalg.norm(tangent)/(.5*h)
            max_shear = max(max_shear, float(shear))
            excess = max(0., shear-material.critical_shear_pa)
            area = h*h*wet[cell]
            # Subcell deposited material in the wet cell is accessible first.
            resuspend = min(bed[cell], material.deposit_erodibility_m_pa_s*excess*area*dt_s,
                max(0., material.max_suspended_solid_fraction*water_volume-sediment[cell]))
            bed[cell] -= resuspend
            sediment[cell] += resuspend
            resuspended += resuspend
            if target is None:
                continue  # root wall is an immutable boundary, not mineral
            for stock, erodibility, is_rock in ((bed, material.deposit_erodibility_m_pa_s, False),
                                               (solid, material.rock_erodibility_m_pa_s, True)):
                amount = min(stock[target], erodibility*excess*area*dt_s,
                    max(0., material.max_suspended_solid_fraction*water_volume-sediment[cell]))
                stock[target] -= amount
                sediment[cell] += amount
                if is_rock:
                    erosion += amount
                else:
                    resuspended += amount
                omega = solute[cell]/(water_volume*material.effective_saturation_mol_m3)
                capacity = max(0., water_volume*material.effective_saturation_mol_m3-solute[cell])
                reacted = min(stock[target]/molar_volume, capacity,
                    forward*area*max(0., 1-omega**(2/3))*dt_s)
                stock[target] = max(0., stock[target]-reacted*molar_volume)
                solute[cell] += reacted
                dissolution += reacted
            # Incomplete deposits are also exposed, even though not yet walls.
        if bed[cell] > 0:
            omega = solute[cell]/(water_volume*material.effective_saturation_mol_m3)
            reacted = min(bed[cell]/molar_volume,
                max(0., water_volume*material.effective_saturation_mol_m3-solute[cell]),
                forward*h*h*wet[cell]*max(0., 1-omega**(2/3))*dt_s)
            bed[cell] = max(0., bed[cell]-reacted*molar_volume)
            solute[cell] += reacted
            dissolution += reacted
    return solid, bed, sediment, solute, {"eroded_rock_m3": erosion,
        "resuspended_solid_m3": resuspended, "dissolved_from_mineral_mol": dissolution,
        "max_laminar_wall_shear_pa": max_shear}


def _displace_blocked_water(old_domain, fluid, new_void):
    """Move blocked cell parcels to reachable capacity, or reject atomically.

    Six-neighbour BFS visits the previous cavity plus newly opened cells;
    it cannot transfer through a pre-existing rock barrier. No water is deleted
    and no unmeasured reservoir export is invented. Full sealed pockets reject.
    """
    h = old_domain["spacing_m"]
    alpha = fluid["water_fraction"].copy()
    sediment, solute = fluid["sediment_solid_m3"].copy(), fluid["dissolved_mol"].copy()
    moved = 0.
    for raw in np.argwhere(old_domain["void"] & ~new_void):
        source = tuple(raw)
        water = alpha[source]*h**3
        if water <= 0:
            continue
        sediment_c, solute_c = sediment[source]/water, solute[source]/water
        queue, seen = deque([source]), {source}
        remaining = water
        while queue and remaining > 1e-14*h**3:
            cell = queue.popleft()
            if new_void[cell]:
                amount = min(remaining, max(0., (1-alpha[cell])*h**3))
                alpha[cell] += amount/h**3
                sediment[cell] += amount*sediment_c
                solute[cell] += amount*solute_c
                remaining -= amount
            for axis in range(3):
                for side in (-1, 1):
                    target = _neighbour(cell, axis, side, new_void.shape)
                    if target is not None and target not in seen and (new_void[target] or old_domain["void"][target]):
                        seen.add(target)
                        queue.append(target)
        if remaining > 1e-12*h**3:
            raise ValueError("deposition cannot displace water: no reachable free capacity")
        # Remove only the amount actually moved (roundoff remainder is zeroed
        # at the same relative tolerance used by the water budget check).
        alpha[source], sediment[source], solute[source] = 0., 0., 0.
        moved += water
    result = dict(fluid, water_fraction=alpha, sediment_solid_m3=sediment, dissolved_mol=solute)
    return result, moved


def freeze_mask_geometry(old_volume, domain, void, *, world_seed, time_s):
    """Freeze a half-cell nodal distance reconstruction; preserve MAC signs.

    Cell centres are explicit lattice nodes. Interface-cell interiors remain
    refined, so cold tree queries must reproduce every work-cell centre sign.
    Ledger volumes describe occupancy, not the smooth display isosurface.
    """
    if len(set(void.shape)) != 1:
        raise ValueError("octree feedback requires a cubic work domain")
    h = domain["spacing_m"]
    padded = np.pad(void, 1, mode="edge")
    distance = (distance_transform_edt(padded)-distance_transform_edt(~padded))*h
    n = void.shape[0]
    coordinates = np.indices((2*n+1,)*3, dtype=float)/2+.5
    phi = map_coordinates(distance, coordinates, order=1, mode="nearest", prefilter=False)
    volume = freeze_sampled_volume(phi, origin_xyz_m=domain["origin_xyz_m"], size_m=n*h,
        parent_identity_sha256=old_volume["identity_sha256"], world_seed=world_seed,
        max_nodes=500_000, operation={"algorithm_version": ALGORITHM_VERSION,
            "time_s": float(time_s), "geometry": "staircase occupancy; half-cell distance reconstruction"})
    points = (np.indices(void.shape).transpose(1, 2, 3, 0)+.5)*h+domain["origin_xyz_m"]
    sampled = sample_volume(volume, points.reshape(-1, 3))["phi_m"].reshape(void.shape) > 0
    if not np.array_equal(sampled, void):
        raise ValueError("octree reconstruction lost a work-cell geometry sign")
    return volume


def step_experiment(experiment, dt_s, *, boundary_water_fraction=0.,
                    boundary_sediment_concentration=0., boundary_dissolved_mol_m3=0.):
    """Atomic flow -> wall chemistry/erosion -> settling -> geometry -> projection."""
    domain = experiment["domain"]
    config, material = experiment["fluid_config"], experiment["material_config"]
    before = inventories(experiment)
    fluid, ledger, _ = step_fluid(domain, experiment["fluid"], dt_s, config,
        boundary_water_fraction=boundary_water_fraction,
        boundary_sediment_concentration=boundary_sediment_concentration,
        boundary_dissolved_mol_m3=boundary_dissolved_mol_m3)
    rock, deposit, sediment, solute, reaction = react_walls(domain, fluid,
        experiment["rock_solid_m3"], experiment["deposited_solid_m3"], dt_s, config, material)
    fluid.update(sediment_solid_m3=sediment, dissolved_mol=solute)
    sediment, deposit, settled, settling_export = settle_sediment(domain, fluid, deposit, dt_s, material, config.gravity_m_s2)
    fluid["sediment_solid_m3"] = sediment
    capacity = domain["spacing_m"]**3*(1-material.deposit_porosity)
    # A filled bed remains a wall until exhausted, like an eroding rock cell.
    # Reopening on tiny weathering would repeatedly move an entire cell's
    # water around the filling threshold.
    deposit_open = np.where(domain["void"], deposit < capacity, deposit <= 0)
    new_void = (rock <= 0) & deposit_open
    changed = not np.array_equal(new_void, domain["void"])
    volume, moved = experiment["volume"], 0.
    if changed:
        fluid, moved = _displace_blocked_water(domain, fluid, new_void)
        volume = freeze_mask_geometry(volume, domain, new_void, world_seed=experiment["world_seed"], time_s=fluid["time_s"])
        domain = domain_from_mask(new_void, spacing_m=domain["spacing_m"],
            origin_xyz_m=domain["origin_xyz_m"], open_faces=domain["open_faces"],
            source_identity_sha256=volume["identity_sha256"], config=config)
        density = config.air_density_kg_m3+(config.water_density_kg_m3-config.air_density_kg_m3)*fluid["water_fraction"]
        velocities, pressure, residual = project_velocity(domain, fluid["velocity_m_s"], density,
            dt_s, tolerance_s_inv=config.divergence_tolerance_s_inv)
        fluid.update(velocity_m_s=velocities, pressure_pa=pressure)
        ledger["max_divergence_s_inv"] = max(ledger["max_divergence_s_inv"], residual)
    result = dict(experiment, volume=volume, domain=domain, fluid=fluid,
                  rock_solid_m3=rock, deposited_solid_m3=deposit)
    after = inventories(result)
    ledger["sediment_out_m3"] += settling_export
    water_error = after["water_m3"]-before["water_m3"]-ledger["water_in_m3"]+ledger["water_out_m3"]
    mineral_error = (after["mineral_equivalent_m3"]-before["mineral_equivalent_m3"]
        -ledger["sediment_in_m3"]+ledger["sediment_out_m3"]
        +material.molar_volume_m3_mol*(ledger["dissolved_out_mol"]-ledger["dissolved_in_mol"]))
    solute_error = (after["dissolved_mol"]-before["dissolved_mol"]
        -ledger["dissolved_in_mol"]+ledger["dissolved_out_mol"]-reaction["dissolved_from_mineral_mol"])
    solid_keys = ("rock_solid_m3", "deposited_solid_m3", "suspended_solid_m3")
    solid_error = (sum(after[key]-before[key] for key in solid_keys)
        -ledger["sediment_in_m3"]+ledger["sediment_out_m3"]
        +reaction["dissolved_from_mineral_mol"]*material.molar_volume_m3_mol)
    if abs(water_error) > 1e-10*max(1., before["water_m3"]) or abs(mineral_error) > 1e-10*max(1., before["mineral_equivalent_m3"]):
        raise ValueError("coupled water/mineral conservation failed")
    if (abs(solute_error) > 1e-10*max(1., before["dissolved_mol"], reaction["dissolved_from_mineral_mol"])
            or abs(solid_error) > 1e-10*max(1., before["rock_solid_m3"])):
        raise ValueError("coupled solid/solute conservation failed")
    for stock in (rock, deposit, fluid["sediment_solid_m3"], fluid["dissolved_mol"]):
        if not np.isfinite(stock).all() or np.any(stock < -1e-14):
            raise ValueError("negative/nonfinite reactive inventory")
    ledger.update(reaction, settled_solid_m3=settled, settling_out_m3=settling_export,
        geometry_changed=changed, water_displaced_m3=moved,
        opened_cells=int(np.count_nonzero(~experiment["domain"]["void"] & new_void)),
        filled_cells=int(np.count_nonzero(experiment["domain"]["void"] & ~new_void)),
        coupled_water_residual_m3=water_error, coupled_mineral_residual_m3=mineral_error,
        coupled_solid_residual_m3=solid_error, coupled_solute_residual_mol=solute_error,
        **after)
    return result, ledger


def run_experiment(experiment, duration_s, *, max_steps=100_000, **boundary):
    if not np.isfinite(duration_s) or duration_s <= 0:
        raise ValueError("positive finite duration required")
    end = experiment["fluid"]["time_s"]+duration_s
    records = []
    while experiment["fluid"]["time_s"] < end-1e-12:
        if len(records) >= max_steps:
            raise ValueError("local fluid step budget exceeded")
        dt = stable_dt(experiment["domain"], experiment["fluid"]["velocity_m_s"],
            experiment["fluid_config"], end-experiment["fluid"]["time_s"])
        speed = experiment["material_config"].settling_speed_m_s
        if speed > 0:
            dt = min(dt, .5*experiment["domain"]["spacing_m"]/(np.sqrt(3)*speed))
        experiment, ledger = step_experiment(experiment, dt, **boundary)
        records.append(ledger)
    return experiment, records


def _checkpoint_bundle(experiment):
    arrays = {"rock_solid_m3": experiment["rock_solid_m3"],
              "deposited_solid_m3": experiment["deposited_solid_m3"],
              "void": experiment["domain"]["void"]}
    for key in ("water_fraction", "sediment_solid_m3", "dissolved_mol", "pressure_pa"):
        arrays[key] = experiment["fluid"][key]
    for axis, velocity in enumerate(experiment["fluid"]["velocity_m_s"]):
        arrays[f"velocity_{axis}_m_s"] = velocity
    for key, value in experiment["volume"]["arrays"].items():
        arrays["tree_"+key] = value
    metadata = {"algorithm_version": ALGORITHM_VERSION, "format_version": "volume-reactive-npz-1",
        "fluid_config": asdict(experiment["fluid_config"]), "material_config": asdict(experiment["material_config"]),
        "spacing_m": experiment["domain"]["spacing_m"], "origin_xyz_m": experiment["domain"]["origin_xyz_m"].tolist(),
        "open_faces": experiment["domain"]["open_faces"], "time_s": experiment["fluid"]["time_s"],
        "world_seed": experiment["world_seed"], "volume_metadata": experiment["volume"]["metadata"],
        "volume_identity_sha256": experiment["volume"]["identity_sha256"]}
    return {"arrays": arrays, "metadata": metadata, "identity_sha256": identity(arrays, metadata)}


def _unpack_checkpoint(bundle):
    arrays, meta = bundle['arrays'], bundle['metadata']
    if (meta['format_version'] != 'volume-reactive-npz-1' or meta['algorithm_version'] != ALGORITHM_VERSION
            or identity(arrays, meta) != bundle['identity_sha256']):
        raise ValueError('invalid reactive checkpoint format or identity')
    config = FluidConfig(**meta['fluid_config'])
    material = MaterialConfig(**meta['material_config'])
    tree = {'arrays': {k[5:]: v for k, v in arrays.items() if k.startswith('tree_')},
        'metadata': meta['volume_metadata'], 'identity_sha256': meta['volume_identity_sha256']}
    validate_volume(tree)
    domain = domain_from_mask(arrays['void'], spacing_m=meta['spacing_m'],
        origin_xyz_m=meta['origin_xyz_m'], open_faces=meta['open_faces'],
        source_identity_sha256=tree['identity_sha256'], config=config)
    state = initial_state(domain, water_fraction=arrays['water_fraction'],
        sediment_solid_m3=arrays['sediment_solid_m3'], dissolved_mol=arrays['dissolved_mol'],
        velocity_m_s=tuple(arrays[f'velocity_{axis}_m_s'] for axis in range(3)))
    pressure = arrays['pressure_pa']
    rock, deposit = arrays['rock_solid_m3'], arrays['deposited_solid_m3']
    void = domain['void']
    capacity = domain['spacing_m']**3*(1-material.deposit_porosity)
    if (pressure.shape != void.shape or not np.isfinite(pressure).all()
            or not np.isfinite(meta['time_s']) or meta['time_s'] < 0
            or any(v.shape != void.shape or not np.isfinite(v).all() or np.any(v < 0) for v in (rock, deposit))
            or np.any(rock > domain['spacing_m']**3*(1+1e-12))
            or np.any(deposit > capacity*(1+1e-12))
            or np.any(void & ((rock > 0) | (deposit >= capacity)))
            or np.any(~void & (rock == 0) & (deposit == 0))):
        raise ValueError('checkpoint geometry/material state is inconsistent')
    h = domain['spacing_m']
    points = (np.indices(void.shape).transpose(1, 2, 3, 0)+.5)*h+domain['origin_xyz_m']
    sampled = sample_volume(tree, points.reshape(-1, 3))['phi_m'].reshape(void.shape) > 0
    if not np.array_equal(sampled, void):
        raise ValueError('checkpoint fluid domain differs from frozen octree')
    state.update(pressure_pa=pressure.copy(), time_s=float(meta['time_s']))
    return {'volume': tree, 'domain': domain, 'fluid': state,
        'rock_solid_m3': rock.copy(), 'deposited_solid_m3': deposit.copy(),
        'fluid_config': config, 'material_config': material, 'world_seed': meta['world_seed']}


def save_experiment(path, experiment):
    """Publish all fluid, mineral and octree state together; refuse overwrite."""
    save_bundle(path, _checkpoint_bundle(experiment), validator=_unpack_checkpoint)


def load_experiment(path, *, expected_sha256):
    """Checked cold restart without original cutters, noise or source terrain."""
    return _unpack_checkpoint(load_bundle(path, expected_sha256=expected_sha256, validator=_unpack_checkpoint))
