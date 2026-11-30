"""Bounded CPU three-dimensional variable-density MAC Navier--Stokes solver.

Water and air are incompressible phases. A conservative donor-cell volume
fraction locates their diffuse interface. All three face velocity components
are advanced through advection, viscosity, body force and pressure projection.
Rock geometry comes exclusively from a frozen octree; this solver samples a
local uniform MAC work lattice and uses staircase solid walls. It is not an
adaptive-fluid or subcell cut-face solver, nor a turbulence closure.

Methods: Bridson/Mueller-Fischer SIGGRAPH 2007 fluid notes (MAC/projection);
OpenFOAM interFoam governing-equation structure. No external solver code copied.
"""

from dataclasses import dataclass
import warnings

import numpy as np
from scipy.ndimage import label, map_coordinates
from scipy.sparse import coo_matrix, csr_matrix
from scipy.sparse.linalg import MatrixRankWarning, spsolve

from terrain_pipeline.adaptive_volume import sample_volume, validate_volume

CATEGORY = "C"
ALGORITHM_VERSION = "volume-mac-two-phase-1"


@dataclass(frozen=True)
class FluidConfig:
    water_density_kg_m3: float = 1000.0
    air_density_kg_m3: float = 1.2
    kinematic_viscosity_m2_s: float = 1e-6
    gravity_m_s2: tuple = (0.0, -9.81, 0.0)
    max_dt_s: float = 0.02
    cfl: float = 0.4
    divergence_tolerance_s_inv: float = 1e-7
    max_cells: int = 65_536

    def __post_init__(self):
        for name in ("water_density_kg_m3", "air_density_kg_m3", "max_dt_s",
                     "cfl", "divergence_tolerance_s_inv"):
            value = getattr(self, name)
            if isinstance(value, (bool, np.bool_)) or not np.isfinite(value) or value <= 0:
                raise ValueError("positive finite fluid parameter required: " + name)
        if (not np.isfinite(self.kinematic_viscosity_m2_s) or self.kinematic_viscosity_m2_s < 0
                or not 0 < self.cfl <= .5
                or type(self.max_cells) is not int or not 8 <= self.max_cells <= 262_144):
            raise ValueError("invalid fluid viscosity, CFL or cell budget")
        gravity = np.asarray(self.gravity_m_s2, dtype=float)
        if gravity.shape != (3,) or not np.isfinite(gravity).all():
            raise ValueError("finite gravity XYZ required")
        object.__setattr__(self, "gravity_m_s2", tuple(float(v) for v in gravity))


def make_domain(volume, *, depth=4, open_faces=(), config=FluidConfig()):
    """Sample a frozen octree into an explicitly bounded local MAC work domain.

    open_faces contains (axis, side) pairs, side -1 or +1. Open faces are fixed
    atmospheric-pressure ports, allowing both phases in/out. Other root faces
    and faces touching rock have zero normal velocity. Rock tangential no-slip
    is approximated by zero velocity in the viscous stencil's blocked faces.
    """
    validate_volume(volume)
    if type(depth) is not int or not 1 <= depth <= 6:
        raise ValueError("fluid work depth must be from 1 through 6")
    n = 2**depth
    if n**3 > config.max_cells:
        raise ValueError("fluid cell budget exceeded")
    spacing = float(volume["metadata"]["size_m"])/n
    origin = np.asarray(volume["metadata"]["origin_xyz_m"], dtype=float)
    grid = np.stack(np.meshgrid(*([np.arange(n)+.5]*3), indexing="ij"), axis=-1)
    phi = sample_volume(volume, (origin+grid*spacing).reshape(-1, 3))["phi_m"].reshape((n,)*3)
    return domain_from_mask(phi > 0, spacing_m=spacing, origin_xyz_m=origin,
                            open_faces=open_faces, source_identity_sha256=volume["identity_sha256"],
                            config=config)


def domain_from_mask(void_xyz, *, spacing_m, origin_xyz_m=(0, 0, 0),
                     open_faces=(), source_identity_sha256=None, config=FluidConfig()):
    """Construct a fixed MAC domain; changes to void cells or ports require a new domain."""
    void = np.asarray(void_xyz)
    origin = np.asarray(origin_xyz_m, dtype=float)
    if void.size > config.max_cells:
        raise ValueError("fluid cell budget exceeded")
    if (void.dtype != np.bool_ or void.ndim != 3 or min(void.shape) < 2
            or not void.any()
            or not np.isfinite(spacing_m) or spacing_m <= 0
            or origin.shape != (3,) or not np.isfinite(origin).all()):
        raise ValueError("bounded boolean 3D void domain and finite metric coordinates required")
    ports = tuple(tuple(pair) for pair in open_faces)
    if len(set(ports)) != len(ports) or any(pair not in tuple((a, s) for a in range(3) for s in (-1, 1)) for pair in ports):
        raise ValueError("unique axis/side open boundary pairs required")
    masks, boundary = [], []
    for axis in range(3):
        shape = list(void.shape)
        shape[axis] += 1
        mask = np.zeros(shape, dtype=bool)
        ends = np.zeros(shape, dtype=bool)
        interior = [slice(None)]*3
        left, right = interior.copy(), interior.copy()
        interior[axis], left[axis], right[axis] = slice(1, -1), slice(None, -1), slice(1, None)
        mask[tuple(interior)] = void[tuple(left)] & void[tuple(right)]
        for side in (-1, 1):
            if (axis, side) in ports:
                face = [slice(None)]*3
                cell = face.copy()
                face[axis] = 0 if side == -1 else -1
                cell[axis] = 0 if side == -1 else -1
                mask[tuple(face)] = void[tuple(cell)]
                ends[tuple(face)] = void[tuple(cell)]
        masks.append(mask)
        boundary.append(ends)
    void = void.copy()
    for mask in (void, *masks, *boundary):
        mask.setflags(write=False)
    return {"void": void, "spacing_m": float(spacing_m), "origin_xyz_m": origin.copy(),
            "face_open": tuple(masks), "pressure_ports": tuple(boundary),
            "open_faces": ports, "source_identity_sha256": source_identity_sha256,
            "_pressure_topology": _pressure_topology(void, masks, boundary)}


def initial_state(domain, *, water_fraction=0.0, sediment_solid_m3=0.0,
                  dissolved_mol=0.0, velocity_m_s=None):
    """New finite local state. Material inventories are per cell, not concentration."""
    shape = domain["void"].shape
    state = {}
    for key, value in (("water_fraction", water_fraction), ("sediment_solid_m3", sediment_solid_m3),
                       ("dissolved_mol", dissolved_mol)):
        array = np.broadcast_to(np.asarray(value, dtype=float), shape).copy()
        if not np.isfinite(array).all() or np.any(array < 0) or (key == "water_fraction" and np.any(array > 1)):
            raise ValueError("finite nonnegative fluid inventory required: " + key)
        if np.any(array[~domain["void"]] != 0):
            raise ValueError("initial inventory occupies rock")
        state[key] = array
    if np.any((state["water_fraction"] == 0) & ((state["sediment_solid_m3"] > 0) | (state["dissolved_mol"] > 0))):
        raise ValueError("mobile material requires water")
    if velocity_m_s is None:
        velocities = [np.zeros(mask.shape) for mask in domain["face_open"]]
    else:
        velocities = [np.asarray(value, dtype=float).copy() for value in velocity_m_s]
        if len(velocities) != 3 or any(v.shape != m.shape or not np.isfinite(v).all()
                                       for v, m in zip(velocities, domain["face_open"])):
            raise ValueError("finite MAC velocity arrays required")
        for velocity, mask in zip(velocities, domain["face_open"]):
            velocity[~mask] = 0
    state.update(velocity_m_s=tuple(velocities), pressure_pa=np.zeros(shape), time_s=0.)
    return state


def divergence(domain, velocities):
    return sum(np.diff(velocity, axis=axis) for axis, velocity in enumerate(velocities))/domain["spacing_m"]


def cell_velocity(velocities):
    values = []
    for axis, face in enumerate(velocities):
        low, high = [slice(None)]*3, [slice(None)]*3
        low[axis], high[axis] = slice(None, -1), slice(1, None)
        values.append((face[tuple(low)]+face[tuple(high)])/2)
    return np.stack(values, axis=-1)


@dataclass(frozen=True)
class _PressureTopology:
    axes: tuple
    labels: np.ndarray
    gauges: np.ndarray
    sealed: np.ndarray
    csr_value_order: np.ndarray
    csr_indices: np.ndarray
    csr_indptr: np.ndarray


def _pressure_topology(void, face_open, pressure_ports):
    """Build fixed MAC adjacency, gauges, and sparse storage for this domain."""
    count = int(void.sum())
    index = np.full(void.shape, -1, dtype=np.int64)
    index[void] = np.arange(count)
    port_cells = np.zeros(void.shape, dtype=bool)
    axes, rows, cols = [], [], []
    for axis in range(3):
        interior, left, right = [slice(None)]*3, [slice(None)]*3, [slice(None)]*3
        interior[axis], left[axis], right[axis] = slice(1, -1), slice(None, -1), slice(1, None)
        f, l, r = tuple(interior), tuple(left), tuple(right)
        active = face_open[axis][f]
        a, b = index[l][active], index[r][active]
        rows.extend((a, b))
        cols.extend((b, a))
        ends = []
        for end in (0, -1):
            side = [slice(None)]*3
            side[axis] = end
            side = tuple(side)
            opened = pressure_ports[axis][side]
            ends.append((side, opened, index[side][opened]))
            port_cells[side] |= opened
        axes.append((f, l, r, active, a, b, ends))

    components, n = label(void)
    labels = components[void]
    opened = np.zeros(n + 1, dtype=bool)
    opened[components[port_cells]] = True
    sealed = np.flatnonzero(~opened[1:]) + 1
    first_cell = np.full(n + 1, count, dtype=np.int64)
    np.minimum.at(first_cell, labels, np.arange(count))
    gauges = first_cell[sealed]
    pinned = np.zeros(count, dtype=bool)
    pinned[gauges] = True

    off_rows, off_cols = np.concatenate(rows), np.concatenate(cols)
    keep = ~(pinned[off_rows] | pinned[off_cols])
    diagonal = np.arange(count)
    # Each face contributes a unique off-diagonal position. Store its assembly
    # index in the CSR so later solves only update the numerical coefficients.
    positions = np.r_[np.flatnonzero(keep), off_rows.size + diagonal]
    pattern = coo_matrix((positions, (np.r_[off_rows[keep], diagonal],
                         np.r_[off_cols[keep], diagonal])), shape=(count, count)).tocsr()
    return _PressureTopology(tuple(axes), labels, gauges, sealed, pattern.data,
                             pattern.indices, pattern.indptr)


def project_velocity(domain, velocities, density_kg_m3, dt_s, *, tolerance_s_inv=1e-7):
    """Variable-density pressure projection with one gauge per sealed component."""
    void, h = domain["void"], domain["spacing_m"]
    rho = np.asarray(density_kg_m3, dtype=float)
    if (rho.shape != void.shape or not np.isfinite(rho).all() or np.any(rho <= 0)
            or not np.isfinite(dt_s) or dt_s <= 0):
        raise ValueError("positive cell density and physical projection dt required")
    velocity = tuple(np.where(mask, v, 0.) for v, mask in zip(velocities, domain["face_open"]))
    topology = domain.get("_pressure_topology")
    if topology is None:
        topology = _pressure_topology(void, domain["face_open"], domain["pressure_ports"])
    count = topology.labels.size
    diagonal = np.zeros(count)
    values, inverse_rho = [], []
    for axis, (f, l, r, active, a, b, ends) in enumerate(topology.axes):
        coeff = np.zeros(domain["face_open"][axis].shape)
        # Harmonic inverse density equals 2/(rho_left+rho_right).
        beta = 2/(rho[l]+rho[r])
        coeff[f] = np.where(active, beta, 0)
        weight = beta[active]/h**2
        np.add.at(diagonal, a, weight)
        np.add.at(diagonal, b, weight)
        negative = -weight
        values.extend((negative, negative))
        for side, opened, ids in ends:
            beta_end = np.where(opened, 1/rho[side], 0.)
            coeff[side] = beta_end
            # Pressure zero at domain boundary, half-cell from its centre.
            np.add.at(diagonal, ids, 2*beta_end[opened]/h**2)
        inverse_rho.append(coeff)
    rhs = -divergence(domain, velocity)[void]/dt_s
    if topology.gauges.size:
        # Reject incompatible flux rather than removing its mean. Each cell
        # contributes once, regardless of how many sealed components exist.
        net = np.bincount(topology.labels, weights=rhs)[topology.sealed]
        magnitude = np.bincount(topology.labels, weights=np.abs(rhs))[topology.sealed]
        if np.any(np.abs(net) > np.maximum(1e-9, magnitude*1e-10)):
            raise ValueError("sealed pressure component has incompatible net flux")
        diagonal[topology.gauges] = 1.
        rhs[topology.gauges] = 0.
    values.append(diagonal)
    coefficients = np.concatenate(values)[topology.csr_value_order]
    matrix = csr_matrix((coefficients, topology.csr_indices, topology.csr_indptr), shape=(count, count))
    with warnings.catch_warnings():
        warnings.simplefilter("error", MatrixRankWarning)
        pressure = spsolve(matrix, rhs)
    if not np.isfinite(pressure).all():
        raise ValueError("nonfinite pressure solution")
    p = np.zeros(void.shape)
    p[void] = pressure
    corrected = []
    for axis, (old, beta) in enumerate(zip(velocity, inverse_rho)):
        value = old.copy()
        interior, left, right = [slice(None)]*3, [slice(None)]*3, [slice(None)]*3
        interior[axis], left[axis], right[axis] = slice(1, -1), slice(None, -1), slice(1, None)
        value[tuple(interior)] -= dt_s*beta[tuple(interior)]*(p[tuple(right)]-p[tuple(left)])/h
        for side in (-1, 1):
            face, cell = [slice(None)]*3, [slice(None)]*3
            face[axis] = cell[axis] = 0 if side == -1 else -1
            face, cell = tuple(face), tuple(cell)
            gradient = (p[cell]*2/h) if side == -1 else (-p[cell]*2/h)
            value[face] -= dt_s*beta[face]*gradient
        corrected.append(value)
    residual = float(np.max(np.abs(divergence(domain, corrected)[void])))
    if residual > tolerance_s_inv:
        raise ValueError(f"pressure projection divergence {residual:g} exceeds {tolerance_s_inv:g}")
    return tuple(corrected), p, residual


def advance_momentum(domain, velocities, dt_s, config):
    """All three staggered components: SL advection, explicit viscosity, gravity.

    Velocity advection is first-order semi-Lagrangian and dissipative, not a
    conservative momentum flux scheme. Phase/material transport below is FV.
    """
    h = domain["spacing_m"]
    centers = cell_velocity(velocities)
    result = []
    for axis, old in enumerate(velocities):
        coordinates = np.indices(old.shape, dtype=float)
        # Convert each MAC face position to cell-centred interpolation coords.
        sample_at = coordinates.copy()
        sample_at[axis] -= .5
        local_u = np.stack([map_coordinates(centers[..., component], sample_at, order=1,
                                            mode="nearest", prefilter=False) for component in range(3)])
        backtrace = coordinates-local_u*dt_s/h
        advected = map_coordinates(old, backtrace, order=1, mode="nearest", prefilter=False)
        # Face-lattice masked neighbours approximate stationary tangential walls.
        laplace = np.zeros_like(old)
        padded = np.pad(old, 1, mode="edge")
        for dimension in range(3):
            lower, upper = [slice(1, -1)]*3, [slice(1, -1)]*3
            lower[dimension], upper[dimension] = slice(None, -2), slice(2, None)
            laplace += padded[tuple(lower)]+padded[tuple(upper)]-2*old
        value = advected + config.kinematic_viscosity_m2_s*dt_s*laplace/h**2 + config.gravity_m_s2[axis]*dt_s
        result.append(np.where(domain["face_open"][axis], value, 0.))
    return tuple(result)


def stable_dt(domain, velocities, config, remaining_s):
    h = domain["spacing_m"]
    speed_sum = sum(float(np.max(np.abs(v))) for v in velocities)
    # Bound acceleration before projection, with the same sum-of-directions CFL.
    acceleration = sum(abs(v) for v in config.gravity_m_s2)
    maximum = min(config.max_dt_s, remaining_s)
    while maximum*(speed_sum+maximum*acceleration)/h > config.cfl:
        maximum /= 2
    if config.kinematic_viscosity_m2_s > 0:
        maximum = min(maximum, .15*h*h/config.kinematic_viscosity_m2_s)
    return maximum


def transport_phases(domain, state, velocities, dt_s, *, boundary_water_fraction=0.,
                     boundary_sediment_concentration=0., boundary_dissolved_mol_m3=0.):
    """One unsplit conservative upwind water/air and material transport step.

    All material advective transfers use the exact SAME water face volumes.
    boundary concentrations are solid m3 / water m3 and mol / water m3.
    Boundary inflow/outflow is counted with its actual sign; no instant export.
    """
    h, void = domain["spacing_m"], domain["void"]
    cell_volume = h**3
    alpha = state["water_fraction"]
    boundary_values = (boundary_water_fraction, boundary_sediment_concentration, boundary_dissolved_mol_m3)
    if (not np.isfinite(boundary_values).all() or not 0 <= boundary_water_fraction <= 1
            or min(boundary_sediment_concentration, boundary_dissolved_mol_m3) < 0):
        raise ValueError("invalid boundary phase/material concentrations")
    volume_fluxes, water_fluxes = [], []
    water_volume = alpha*cell_volume
    totals = {"water_in_m3": 0., "water_out_m3": 0., "sediment_in_m3": 0.,
              "sediment_out_m3": 0., "dissolved_in_mol": 0., "dissolved_out_mol": 0.}
    material = (state["sediment_solid_m3"], state["dissolved_mol"])
    next_material = [item.copy() for item in material]
    next_alpha = alpha.copy()
    for axis, velocity in enumerate(velocities):
        volume = velocity*dt_s*h*h
        # Pad only to read upstream donor values on both root boundaries.
        pad = [(0, 0)]*3
        pad[axis] = (1, 1)
        padded = np.pad(alpha, pad, mode="constant", constant_values=boundary_water_fraction)
        low, high = [slice(None)]*3, [slice(None)]*3
        low[axis], high[axis] = slice(None, -1), slice(1, None)
        water = volume*np.where(volume >= 0, padded[tuple(low)], padded[tuple(high)])
        volume_fluxes.append(volume)
        water_fluxes.append(water)
        next_alpha -= np.diff(water, axis=axis)/cell_volume
        for k, (stock, boundary_c, prefix) in enumerate(zip(material,
                (boundary_sediment_concentration, boundary_dissolved_mol_m3), ("sediment", "dissolved"))):
            concentration = np.divide(stock, water_volume, out=np.zeros_like(stock), where=water_volume > 0)
            padded_c = np.pad(concentration, pad, mode="constant", constant_values=boundary_c)
            transfer = water*np.where(water >= 0, padded_c[tuple(low)], padded_c[tuple(high)])
            next_material[k] -= np.diff(transfer, axis=axis)
            for side in (-1, 1):
                face = [slice(None)]*3
                face[axis] = 0 if side == -1 else -1
                outward = side*transfer[tuple(face)]
                unit = "m3" if k == 0 else "mol"
                totals[prefix+"_in_"+unit] += float(-np.minimum(outward, 0).sum())
                totals[prefix+"_out_"+unit] += float(np.maximum(outward, 0).sum())
        for side in (-1, 1):
            face = [slice(None)]*3
            face[axis] = 0 if side == -1 else -1
            outward = side*water[tuple(face)]
            totals["water_in_m3"] += float(-np.minimum(outward, 0).sum())
            totals["water_out_m3"] += float(np.maximum(outward, 0).sum())
    outgoing = np.zeros_like(alpha)
    for axis, volume in enumerate(volume_fluxes):
        low, high = [slice(None)]*3, [slice(None)]*3
        low[axis], high[axis] = slice(None, -1), slice(1, None)
        outgoing += np.maximum(volume[tuple(high)], 0)-np.minimum(volume[tuple(low)], 0)
    cfl = float(outgoing[void].max()/cell_volume)
    if cfl > 1+1e-12:
        raise ValueError("fluid advective donor CFL exceeds one")
    # A divergence-free two-phase field and donor CFL give analytical bounds.
    # Only remove roundoff at 1e-12; never clip a failed physical update.
    if np.any(next_alpha < -1e-12) or np.any(next_alpha > 1+1e-12):
        raise ValueError("volume fraction out of bounds; reduce dt or projection error")
    for stock in next_material:
        if np.any(stock < -1e-12) or not np.isfinite(stock).all():
            raise ValueError("negative/nonfinite advected material stock")
    next_alpha = np.clip(next_alpha, 0, 1)
    totals["water_balance_residual_m3"] = float((next_alpha-alpha).sum()*cell_volume-totals["water_in_m3"]+totals["water_out_m3"])
    for old, new, prefix, unit in zip(material, next_material, ("sediment", "dissolved"), ("m3", "mol")):
        totals[prefix+"_balance_residual_"+unit] = float(new.sum()-old.sum()-totals[prefix+"_in_"+unit]+totals[prefix+"_out_"+unit])
    totals["advective_cfl"] = cfl
    return {"water_fraction": next_alpha, "sediment_solid_m3": next_material[0],
            "dissolved_mol": next_material[1]}, totals, tuple(water_fluxes)


def step_fluid(domain, state, dt_s, config=FluidConfig(), *, boundary_water_fraction=0.,
               boundary_sediment_concentration=0., boundary_dissolved_mol_m3=0.):
    """Atomic local Navier--Stokes step, followed by shared-flux FV transport."""
    if not np.isfinite(dt_s) or dt_s <= 0 or dt_s > stable_dt(domain, state["velocity_m_s"], config, dt_s)*(1+1e-12):
        raise ValueError("fluid time step exceeds advective/viscous/body-force stability bound")
    predicted = advance_momentum(domain, state["velocity_m_s"], dt_s, config)
    density = config.air_density_kg_m3+(config.water_density_kg_m3-config.air_density_kg_m3)*state["water_fraction"]
    velocities, pressure, residual = project_velocity(domain, predicted, density, dt_s,
        tolerance_s_inv=config.divergence_tolerance_s_inv)
    arrays, ledger, water_flux = transport_phases(domain, state, velocities, dt_s,
        boundary_water_fraction=boundary_water_fraction,
        boundary_sediment_concentration=boundary_sediment_concentration,
        boundary_dissolved_mol_m3=boundary_dissolved_mol_m3)
    arrays.update(velocity_m_s=velocities, pressure_pa=pressure, time_s=state["time_s"]+dt_s)
    ledger.update(time_s=arrays["time_s"], dt_s=dt_s, max_divergence_s_inv=residual)
    return arrays, ledger, water_flux
