"""Candidate steady-state erosion on one level of a metric terrain pyramid."""
from __future__ import annotations

from dataclasses import asdict, dataclass, replace

import numpy as np
from numba import njit

from terrain_pipeline.drainage import (
    accumulate_flow,
    build_mesh,
    flood_order,
    route_graph,
)

ALGORITHM_ID = "pyramid-hack-equilibrium-candidate-v1"
TRANSIENT_ALGORITHM_ID = "pyramid-hack-transient-front-candidate-v1"
DEFAULT_HILLSLOPE_COEFFICIENT = 1920.0 ** 2


@dataclass(frozen=True)
class ErosionConfig:
    """Coefficient for relative uplift, with A expressed in square metres.

    The default hillslope coefficient puts the two denominator terms at
    parity at one 1920 m cell for unit K. Its units depend on m and h.
    """

    slope_scale: float
    area_exponent: float = 0.45
    hillslope_coefficient: float = DEFAULT_HILLSLOPE_COEFFICIENT
    hack_exponent: float = 0.55
    max_slope: float = 0.75
    iterations: int = 6
    # Geographic hillslope transport damps the discontinuity of adjacent
    # channels' independent longitudinal solutions on each level.
    hillslope_diffusion_m: float = 0.0
    parent_anchor_m: float = 0.0

    def __post_init__(self):
        values = (self.slope_scale, self.area_exponent, self.hack_exponent)
        if not np.isfinite(values).all() or min(values) <= 0:
            raise ValueError("Slope coefficients must be finite and positive")
        # The planning layer uses the plain 960 m stream-power formula: no
        # hillslope term (coefficient 0) and no slope cap (max_slope inf).
        if not np.isfinite(self.hillslope_coefficient) or self.hillslope_coefficient < 0:
            raise ValueError("Hillslope coefficient must be finite and nonnegative")
        if not (0 < self.max_slope <= 0.75 or self.max_slope == np.inf):
            raise ValueError("max_slope must be in (0, 0.75] or infinite (no cap)")
        if not isinstance(self.iterations, (int, np.integer)) or self.iterations not in (5, 6):
            raise ValueError("The candidate requires five or six iterations")
        if not np.isfinite(self.hillslope_diffusion_m) or self.hillslope_diffusion_m < 0:
            raise ValueError("Hillslope diffusion length must be finite and nonnegative")
        if not np.isfinite(self.parent_anchor_m) or self.parent_anchor_m < 0:
            raise ValueError("Parent anchoring length must be finite and nonnegative")


def calibrate_slope_scale(
    uplift, erodibility, area_m2, observed_slope, *,
    area_exponent=0.45, hillslope_coefficient=DEFAULT_HILLSLOPE_COEFFICIENT,
    hack_exponent=0.55, max_slope=0.75,
):
    """Fit a shared multiplier from matched samples on the full 1920 m grid.

    Observation is downslope rise/run (dimensionless); A is in m². Nonpositive
    observed slopes, slopes at or above the cap, zero uplift and missing
    observations carry no information for fitting the uncapped equation.
    The median of the implied multipliers limits the influence of outliers.
    """
    config = ErosionConfig(1.0, area_exponent, hillslope_coefficient, hack_exponent, max_slope)
    u, k, area, slope = (np.asarray(values, dtype=np.float64)
                         for values in (uplift, erodibility, area_m2, observed_slope))
    if any(values.shape != area.shape for values in (u, k, slope)):
        raise ValueError("Calibration inputs must represent the same samples")
    if (not all(np.isfinite(values).all() for values in (u, k, area))
            or np.any(u < 0) or np.any(k <= 0) or np.any(area <= 0)):
        raise ValueError("Calibration requires finite nonnegative uplift, positive K and positive area")
    matched = (u > 0) & np.isfinite(slope) & (slope > 0) & (slope < config.max_slope)
    if not matched.any():
        raise ValueError("Calibration requires at least one uncapped, positive observed slope")
    a = area[matched]
    denominator = k[matched] * a ** config.area_exponent + config.hillslope_coefficient * a ** -config.hack_exponent
    scale = float(np.median(slope[matched] * denominator / u[matched]))
    if not np.isfinite(scale) or scale <= 0:
        raise ValueError("Calibrated scale must be finite and positive")
    return scale


def _build_level_mesh(shape, spacing_m, first_xz_m, world_seed, *, mesh_workers=1):
    x0_m, z0_m = first_xz_m
    if not np.isfinite((x0_m, z0_m, spacing_m)).all() or spacing_m <= 0:
        raise ValueError("Level requires a finite metric origin and positive spacing")
    origin_x = int(np.floor(x0_m / spacing_m + 1e-9))
    origin_z = int(np.floor(z0_m / spacing_m + 1e-9))
    mesh = build_mesh(shape, (origin_x, origin_z), spacing_m, world_seed, adjacency_workers=mesh_workers)
    offset_x = x0_m - origin_x * spacing_m
    offset_z = z0_m - origin_z * spacing_m
    if offset_x or offset_z:
        # The regular frame's origin can be between native lattice points.
        # A common translation does not change mesh connectivity or lengths.
        x = mesh.node_x_m + offset_x
        z = mesh.node_z_m + offset_z
        x.flags.writeable = False
        z.flags.writeable = False
        mesh = replace(mesh, node_x_m=x, node_z_m=z)
    return mesh


@njit(cache=True)
def _locked_receivers(outlets, indptr, indices, lengths, forced, filled, order, rank):
    receiver = np.full(order.size, -1, dtype=np.int32)
    for cell in order:
        if outlets[cell]:
            continue
        if forced[cell] >= 0:
            receiver[cell] = forced[cell]
            continue
        best_slope = -1.0
        best_rank = order.size
        for edge in range(indptr[cell], indptr[cell + 1]):
            downstream = indices[edge]
            if rank[downstream] >= rank[cell] or filled[downstream] > filled[cell]:
                continue
            slope = (filled[cell] - filled[downstream]) / lengths[edge]
            if slope > best_slope or (slope == best_slope and rank[downstream] < best_rank):
                best_slope = slope
                best_rank = rank[downstream]
                receiver[cell] = downstream
        if receiver[cell] < 0:
            raise ValueError("Non-outlet node has no downstream neighbor")
    return receiver


class _LevelRouting:
    """Build reusable routing geometry and prepare optional directed edges."""

    def __init__(self, mesh, fixed, constrain_receivers):
        self.mesh = mesh
        self.fixed = fixed
        self.forced = None
        if constrain_receivers is None:
            return
        forced = np.asarray(constrain_receivers(mesh))
        if forced.shape not in (fixed.shape, (fixed.size,)) or not np.issubdtype(forced.dtype, np.signedinteger):
            raise ValueError("Receiver constraints must be a signed integer array matching the level")
        forced = np.ascontiguousarray(forced).ravel()
        outlets = fixed.ravel()
        if (np.any(forced < -2) or np.any(forced >= fixed.size)
                or np.any((forced == -1) & ~outlets) or np.any((forced >= 0) & outlets)):
            raise ValueError("Receiver constraints must use existing cells and fixed outlets")
        pinned = np.flatnonzero(forced >= 0)
        if pinned.size == 0:
            return
        for cell in pinned:
            if forced[cell] not in mesh.indices[mesh.indptr[cell]:mesh.indptr[cell + 1]]:
                raise ValueError("Pinned receiver must be connected by a mesh edge")
        self.forced = forced
        count = fixed.size
        self.valid = np.ones(count, dtype=np.bool_)
        self.filled = np.empty(count)
        self.rank = np.empty(count, dtype=np.int32)
        self.discovered = np.empty(count, dtype=np.bool_)
        self.heap_level = np.empty(count)
        self.heap_node = np.empty(count, dtype=np.int32)

    def route(self, bed, *, retain_surface=False):
        if self.forced is None:
            graph = route_graph(bed, self.fixed, self.mesh)
            if retain_surface:
                self.filled = graph.filled.ravel()
                self.rank = graph.rank
            return graph.receiver, graph.order
        fixed = self.fixed.ravel()
        order = np.empty(fixed.size, dtype=np.int32)
        flood_order(bed.ravel(), fixed, self.valid, self.mesh.indptr, self.mesh.indices,
                    self.filled, order, self.rank, self.discovered, self.heap_level, self.heap_node,
                    self.forced)
        receiver = _locked_receivers(fixed, self.mesh.indptr, self.mesh.indices,
                                     self.mesh.edge_length_m, self.forced, self.filled, order, self.rank)
        return receiver, order


@njit(cache=True)
def _integrate(order, receiver, node_x, node_z, uplift, erodibility, area, floor, outlet_base,
               scale, m, c, h, max_slope, ice_area, ice_source,
               ice_m, ice_n, ice_scale, ice_area_min, ice_share):
    target = np.empty(order.size)
    capped = 0
    for cell in order:
        downstream = receiver[cell]
        if downstream < 0:
            target[cell] = outlet_base[cell]
            continue
        a = area[cell]
        forcing = scale * uplift[cell]
        denominator = erodibility[cell] * a ** m + c * a ** (-h)
        slope = forcing / denominator
        if ice_area.size and ice_source[cell] and ice_area[cell] >= ice_area_min:
            # Equilibrium of U = K_i A_i^m S^n.  K_i is scaled to
            # the fluvial transport coefficient at 100 km².
            ice_k = ice_scale * erodibility[cell] * (1e8) ** m
            ice_slope = (forcing / (ice_k * (ice_area[cell] / 1e8) ** ice_m)) ** (1. / ice_n)
            ice_fraction = ice_share * min(1., (ice_area[cell] - ice_area_min) / ice_area_min)
            slope -= ice_fraction * max(0., slope - ice_slope)
        capped += slope > max_slope
        length_m = np.hypot(node_x[cell] - node_x[downstream], node_z[cell] - node_z[downstream])
        height = target[downstream] + min(max_slope, slope) * length_m
        if floor.size:
            height = max(floor[cell], height)
        target[cell] = height
    return target, capped


@njit(cache=True)
def _front_travel_time(order, receiver, node_x, node_z, erodibility, area,
                       exponent, outlet_time, travel_time):
    for cell in order:
        downstream = receiver[cell]
        if downstream < 0:
            travel_time[cell] = outlet_time[cell] if outlet_time.size else 0.0
            continue
        length_m = np.hypot(node_x[cell] - node_x[downstream], node_z[cell] - node_z[downstream])
        speed = erodibility[cell] * area[cell] ** exponent
        travel_time[cell] = travel_time[downstream] + length_m / speed


@njit(cache=True)
def _restore_unreached(bed, initial, plateau, travel_time, age):
    changed = False
    for cell in range(bed.size):
        age_index = cell if age.size > 1 else 0
        if plateau[cell] and travel_time[cell] > age[age_index] and bed[cell] != initial[cell]:
            bed[cell] = initial[cell]
            changed = True
    return changed


def _grid(name, values, shape, *, finite=True):
    array = np.asarray(values)
    if array.dtype not in (np.float32, np.float64):
        array = array.astype(np.float64)
    if array.shape != shape or (finite and not np.isfinite(array).all()):
        raise ValueError(f"{name} must match the level shape and contain finite data")
    return array


def _parent_consistent_target(target, reference, ratio, sigma_cells):
    """Remove long-wave drift without injecting uniform steps at parent edges."""
    from scipy.ndimage import gaussian_filter, zoom

    rows, cols = reference.shape
    correction = reference - target.reshape(rows, ratio, cols, ratio).mean(axis=(1, 3))
    if sigma_cells:
        gaussian_filter(correction, sigma_cells, mode="nearest", output=correction)
    target += zoom(correction, ratio, order=1, mode="nearest", grid_mode=True)


def solve_erosion_level(
    initial_bed_m, uplift, erodibility, fixed_mask, outlet_base_m, spacing_m, first_xz_m, *,
    world_seed, config, external_area_m2=None, constrain_receivers=None, floor_m=None,
    finish=None, log=None, parent_cell_mean_m=None, parent_ratio=2, metric_parent_anchor=None,
    transient_age=None, plateau_mask=None, outlet_travel_time=None, plateau_initial_bed_m=None,
    retain_mesh=False, mesh_workers=1, profile=None, glacial_relief=None, glacial_protected=None,
    routing_iterations=None, continental_base_m=None, hillslope_coupling=None,
    coupling_observer=None, coupling_resume=None, coupling_raw_observer=None,
    multiflow=None, multiflow_resume=None,
    time_steady=None, time_steady_land=None, time_steady_observer=None, time_steady_resume=None,
):
    """Solve one finite level; input arrays use [z, x] and metres or m².

    ``fixed_mask`` marks open outlets and ``outlet_base_m`` gives their fixed
    heights (values elsewhere are unused). ``external_area_m2`` adds upstream
    area once at each inflow cell. ``floor_m``, when present, is a lower bound
    for non-outlet elevations; terrain raised by the floor can exceed the
    equilibrium slope cap. The optional ``continental_base_m`` instead solves
    relief relative to a spatial foundation and adds it back before physical
    routing and finishing. It is disabled by default.
    ``constrain_receivers(mesh)`` optionally returns
    forced flat receiver IDs (-2 unconstrained, -1 fixed outlet).

    With a nonnegative ``transient_age``, ``plateau_mask`` identifies non-outlet
    cells preserving their initial elevation until the incision front reaches
    them. ``plateau_initial_bed_m`` can provide that original surface separately
    when routing starts on a previously eroded bed. Front age is in model units
    (not years). Optional inherited
    ``outlet_travel_time`` seeds the front at fixed outlets; the default is zero.
    The returned ``travel_time`` grid uses the final routing.

    Optional ``finish(height_m, receiver, order, area_m2, mesh)`` edits the
    final mixed bed before a final route. Returns (height_m, info); info uses
    flat receiver IDs, receiver-first order and a 2D contributing-area grid,
    all routed on the returned bed rather than the last iteration's input.
    Optional ``glacial_relief`` uses the same receiver graph for coarse ice
    incision and applies transverse cuts and talus after the ordinary finish.
    ``hillslope_coupling`` optionally couples adjacent longitudinal targets
    before mixing. It is disabled by default; its own iteration limit and
    convergence rule replace the ordinary fixed count only when enabled.
    ``coupling_observer(iteration, target, mixed_height, entry)`` can save
    complete experiment checkpoints after each mix without changing them.
    ``coupling_resume`` restores completed iteration and convergence-repeat
    counts when initial_bed_m is a saved coupled mixed bed.
    ``coupling_raw_observer(iteration, target)`` observes the physical target
    after restoring its foundation and before transverse coupling.
    ``multiflow`` optionally averages the longitudinal target over Freeman
    downstream weights. Its optional split areas also feed the P2 finish and
    returned area; the receiver/order graph remains ordinary single flow.
    ``multiflow_resume`` restores a completed-iteration count from a saved
    mixed bed; no finish has yet been applied to that checkpoint.
    ``time_steady`` opts into the separate backward-Euler P2 candidate. It
    requires ``time_steady_land`` and supports a pre-finish step observer and
    saved float64 state. It is disabled by default and is incompatible with
    front restoration, ice, parent anchors, receiver constraints and coupling.
    """
    if time_steady is not None:
        from .pyramid_time_steady import solve_time_steady

        incompatible = (constrain_receivers, parent_cell_mean_m, metric_parent_anchor,
                        transient_age, plateau_mask, outlet_travel_time, plateau_initial_bed_m,
                        glacial_relief, glacial_protected, routing_iterations, hillslope_coupling,
                        coupling_observer, coupling_resume, coupling_raw_observer,
                        multiflow, multiflow_resume)
        if any(value is not None for value in incompatible):
            raise ValueError("Time-steady P2 is a separate candidate; receiver constraints, front/parent, ice, coupling and MFD options are unsupported")
        if time_steady_land is None:
            raise ValueError("Time-steady P2 requires an explicit land mask")
        return solve_time_steady(
            initial_bed_m, uplift, erodibility, fixed_mask, outlet_base_m, spacing_m, first_xz_m,
            world_seed=world_seed, config=config, time_config=time_steady, land_mask=time_steady_land,
            external_area_m2=external_area_m2, floor_m=floor_m, continental_base_m=continental_base_m,
            finish=finish, observer=time_steady_observer, resume=time_steady_resume,
            retain_mesh=retain_mesh, mesh_workers=mesh_workers, log=log, profile=profile)
    if time_steady_land is not None or time_steady_observer is not None or time_steady_resume is not None:
        raise ValueError("Time-steady data requires the enabled time-steady candidate")
    # An explicit experiment can allow drainage divides more routing updates.
    # The omitted path preserves the historical five/six-iteration behavior.
    count = config.iterations if routing_iterations is None else routing_iterations
    if not isinstance(count, (int, np.integer)) or not 1 <= count <= 64:
        raise ValueError("routing_iterations must be an integer between 1 and 64")
    iteration_start = 0
    if multiflow is not None:
        from .pyramid_multiflow import (
            ALGORITHM_ID as MULTIFLOW_ID,
            MultiflowConfig,
            accumulate_multiflow,
            freeman_weights,
            integrate_multiflow,
        )

        if not isinstance(multiflow, MultiflowConfig):
            raise ValueError("multiflow must be a MultiflowConfig")
        if hillslope_coupling is not None:
            raise ValueError("Multiflow and transverse coupling are separate experiments")
    if multiflow_resume is not None:
        if multiflow is None or not isinstance(multiflow_resume, (int, np.integer)) \
                or not 0 <= multiflow_resume <= count:
            raise ValueError("Multiflow resume requires enabled flow and a valid completed count")
        iteration_start = multiflow_resume
    if coupling_resume is not None and hillslope_coupling is None:
        raise ValueError("Coupling resume counts require enabled hillslope coupling")
    if hillslope_coupling is not None:
        from .pyramid_hillslope_coupling import HillslopeCouplingConfig, couple_target

        if not isinstance(hillslope_coupling, HillslopeCouplingConfig):
            raise ValueError("hillslope_coupling must be a HillslopeCouplingConfig")
        if routing_iterations is not None:
            raise ValueError("Coupling owns its iteration limit; omit routing_iterations")
        count = hillslope_coupling.max_iterations
        convergence_repeats = 0
        if coupling_resume is not None:
            iteration_start = coupling_resume["completed_iterations"]
            convergence_repeats = coupling_resume["convergence_repeats"]
            if (not isinstance(iteration_start, (int, np.integer)) or not 0 <= iteration_start <= count
                    or not isinstance(convergence_repeats, (int, np.integer))
                    or not 0 <= convergence_repeats <= hillslope_coupling.convergence_repeats):
                raise ValueError("Invalid completed coupling iteration or convergence counts")
            if convergence_repeats >= hillslope_coupling.convergence_repeats:
                count = iteration_start
    height = np.array(initial_bed_m, dtype=np.float64, order="C", copy=True)
    if height.ndim != 2 or min(height.shape) < 1 or not np.isfinite(height).all():
        raise ValueError("initial_bed_m must be a finite, nonempty 2D grid")
    shape = height.shape
    fixed = np.asarray(fixed_mask, dtype=np.bool_)
    if fixed.shape != shape or not fixed.any():
        raise ValueError("fixed_mask must match the level and specify at least one outlet")
    if transient_age is None:
        if any(arg is not None for arg in (plateau_mask, outlet_travel_time, plateau_initial_bed_m)):
            raise ValueError("Plateau data and outlet travel time require a transient age")
    else:
        age_input = np.asarray(transient_age, dtype=np.float64)
        if age_input.ndim != 0 and age_input.shape != shape:
            raise ValueError("Transient age grid must match the level shape")
        if not np.isfinite(age_input).all() or (age_input < 0).any():
            raise ValueError("Transient age must be finite and nonnegative")
        transient_age = age_input.ravel()
        age_summary = float(age_input) if age_input.ndim == 0 else {
            "shape_zx": list(shape), "min": float(age_input.min()), "max": float(age_input.max()),
        }
        plateau = np.asarray(plateau_mask, dtype=np.bool_)
        if plateau.shape != shape:
            raise ValueError("plateau_mask must match the level shape")
        plateau = (plateau & ~fixed).ravel()
        if plateau_initial_bed_m is None:
            plateau_initial_bed_m = initial_bed_m
        initial = _grid("plateau_initial_bed_m", plateau_initial_bed_m, shape).ravel()
        travel_time = np.empty(height.size)
        if outlet_travel_time is None:
            outlet_time = np.empty(0)
        else:
            outlet_time = _grid("outlet_travel_time", outlet_travel_time, shape, finite=False)
            known_time = outlet_time[fixed]
            if not np.isfinite(known_time).all() or np.any(known_time < 0):
                raise ValueError("Fixed outlet travel times must be finite and nonnegative")
            outlet_time = outlet_time.ravel()
    outlets = _grid("outlet_base_m", outlet_base_m, shape, finite=False)
    if not np.isfinite(outlets[fixed]).all():
        raise ValueError("Fixed outlet elevations must be finite")
    u = _grid("uplift", uplift, shape)
    k = _grid("erodibility", erodibility, shape)
    if np.any(u < 0) or np.any(k <= 0):
        raise ValueError("Uplift must be nonnegative and erodibility must be positive")
    spacing_m = float(spacing_m)
    if not np.isfinite(spacing_m) or spacing_m <= 0:
        raise ValueError("Level spacing must be positive and finite")
    local = np.full(height.size, spacing_m ** 2)
    if external_area_m2 is not None:
        extra = _grid("external_area_m2", external_area_m2, shape)
        if np.any(extra < 0):
            raise ValueError("Inherited contributing area must be nonnegative")
        local += extra.ravel()
    if floor_m is not None:
        floor = _grid("floor_m", floor_m, shape).ravel()
        np.maximum(height.ravel(), floor, out=height.ravel())
    else:
        floor = np.empty(0)
    if parent_cell_mean_m is not None:
        reference = np.asarray(parent_cell_mean_m)
        if parent_ratio < 2 or reference.shape != (shape[0] // parent_ratio, shape[1] // parent_ratio) \
                or any(n % parent_ratio for n in shape):
            raise ValueError("Parent block targets must cover the aligned fine grid")
    if parent_cell_mean_m is not None and metric_parent_anchor is not None:
        raise ValueError("Only one parent anchoring method may be used")
    has_parent = parent_cell_mean_m is not None or metric_parent_anchor is not None

    def anchor(target):
        if metric_parent_anchor is not None:
            metric_parent_anchor(target.reshape(shape))
        else:
            _parent_consistent_target(target.reshape(shape), reference, parent_ratio,
                                      config.parent_anchor_m / (parent_ratio * spacing_m))
    if config.hillslope_diffusion_m:
        from scipy.ndimage import gaussian_filter

    height[fixed] = outlets[fixed]
    ice_arguments = (np.empty(0), np.empty(0, dtype=bool), 1., 1., 1., 1., 0.)
    if glacial_relief is not None:
        from .pyramid_glacial_relief import ALGORITHM_ID as GLACIAL_ID, finish_glacial_relief, ice_catchment

        protected = fixed.copy()
        if glacial_protected is not None:
            mask = np.asarray(glacial_protected, dtype=bool)
            if mask.shape != shape:
                raise ValueError("Glacial protection must match the level")
            protected |= mask
        reference_bed = height.ravel().copy()
        palaeo_ela = glacial_relief.snowline(shape, spacing_m)
        ice_source = (reference_bed >= palaeo_ela) & ~protected.ravel()
        ice_parameters = (glacial_relief.incision_area_exponent, glacial_relief.incision_slope_exponent,
                          glacial_relief.incision_scale, glacial_relief.minimum_ice_area_m2,
                          glacial_relief.longitudinal_share)

        def glacial_area(receiver, order):
            return ice_catchment(receiver, order, reference_bed, palaeo_ela, spacing_m**2,
                                 fixed.ravel(), glacial_relief.ablation_ratio)

    from time import perf_counter
    profile_start = perf_counter()
    mesh = _build_level_mesh(shape, spacing_m, first_xz_m, world_seed, mesh_workers=mesh_workers)
    if profile is not None:
        profile["mesh"] = perf_counter() - profile_start
    profile_start = perf_counter()
    routing = _LevelRouting(mesh, fixed, constrain_receivers)
    if profile is not None:
        profile["receiver_constraints"] = perf_counter() - profile_start
    history = []

    def route_level(*, target_step=False):
        started = perf_counter()
        use_weights = multiflow is not None and (target_step or multiflow.split_area)
        if use_weights:
            receiver, order = routing.route(height, retain_surface=True)
        else:
            receiver, order = routing.route(height)
        area = accumulate_flow(receiver, order, local)
        if use_weights:
            forced = routing.forced if routing.forced is not None else np.empty(0, dtype=np.int32)
            if hasattr(routing, "multiflow_weights"):
                del routing.multiflow_weights
            routing.multiflow_weights = freeman_weights(
                mesh.indptr, mesh.indices, mesh.edge_length_m, routing.filled,
                routing.rank, receiver, forced, multiflow.exponent)
            if multiflow.split_area:
                area = accumulate_multiflow(order, mesh.indptr, mesh.indices,
                                           routing.multiflow_weights, local)
        if transient_age is not None:
            _front_travel_time(order, receiver, mesh.node_x_m, mesh.node_z_m, k.ravel(), area,
                               config.area_exponent, outlet_time, travel_time)
        if profile is not None:
            profile["flow_routing"] = profile.get("flow_routing", 0.) + perf_counter() - started
        return receiver, order, area

    def restore_unreached(bed):
        return _restore_unreached(bed.ravel(), initial, plateau, travel_time, transient_age)

    # Candidate only: integrate relief above the spatial foundation, while
    # routing and finishing operate on physical elevations.
    relief_outlets = outlets
    continental_base = None
    if continental_base_m is not None:
        if floor_m is not None:
            raise ValueError("Continental foundation and elevation floor are distinct options")
        continental_base = _grid("continental_base_m", continental_base_m, shape).ravel()
        relief_outlets = (outlets.ravel() - continental_base).reshape(shape)

    if coupling_resume is not None or multiflow_resume is not None:
        target = receiver = order = area = None
    for iteration in range(iteration_start, count):
        receiver, order, area = route_level(target_step=True)
        if multiflow is not None:
            weights = routing.multiflow_weights
        if transient_age is not None:
            restore_unreached(height)
        if glacial_relief is not None:
            surviving, _ = glacial_area(receiver, order)
            ice_arguments = (surviving, ice_source, *ice_parameters)
        if multiflow is None:
            target, capped = _integrate(
                order, receiver, mesh.node_x_m, mesh.node_z_m, u.ravel(), k.ravel(), area,
                floor, relief_outlets.ravel(), config.slope_scale, config.area_exponent,
                config.hillslope_coefficient, config.hack_exponent, config.max_slope, *ice_arguments,
            )
        else:
            target, capped = integrate_multiflow(
                order, receiver, mesh.indptr, mesh.indices, mesh.edge_length_m, weights,
                u.ravel(), k.ravel(), area, floor, relief_outlets.ravel(), config.slope_scale,
                config.area_exponent, config.hillslope_coefficient, config.hack_exponent,
                config.max_slope, *ice_arguments,
            )
        if continental_base is not None:
            target += continental_base
        if transient_age is not None:
            restore_unreached(target)
        if coupling_raw_observer is not None:
            coupling_raw_observer(iteration, target.reshape(shape))
        if hillslope_coupling is not None:
            coupling_report = couple_target(target.reshape(shape), fixed, mesh.node_x_m,
                                            mesh.node_z_m, spacing_m, hillslope_coupling)
        if config.hillslope_diffusion_m:
            if not has_parent:
                gaussian_filter(target.reshape(shape), config.hillslope_diffusion_m / spacing_m,
                                output=target.reshape(shape), mode="nearest")
            else:
                # Relax a correction rather than convolving already approved
                # low frequencies again at every refinement scale.
                target -= height.ravel()
                gaussian_filter(target.reshape(shape), config.hillslope_diffusion_m / spacing_m,
                                output=target.reshape(shape), mode="nearest")
                target += height.ravel()
            if floor.size:
                np.maximum(target, floor, out=target)
        if has_parent:
            if transient_age is not None and config.hillslope_diffusion_m:
                restore_unreached(target)
            anchor(target)
            if floor.size:
                np.maximum(target, floor, out=target)
        if hillslope_coupling is not None or multiflow is not None:
            previous_height = height.copy()
        if coupling_observer is not None:
            observed_target = target.reshape(shape).copy()
        np.multiply(height, 0.5, out=height)
        target *= 0.5
        height += target.reshape(shape)
        if transient_age is not None:
            restore_unreached(height)
        height[fixed] = outlets[fixed]
        entry = dict(iteration=iteration, slope_scale=config.slope_scale,
                     capped_fraction=capped / height.size)
        if multiflow is not None:
            entry.update(multiflow=asdict(multiflow),
                         max_mixed_change_m=float(np.max(np.abs(height[~fixed] - previous_height[~fixed]), initial=0.)))
            del previous_height, weights
        if hillslope_coupling is not None:
            delta = np.abs(height[~fixed] - previous_height[~fixed])
            maximum_change = float(np.max(delta, initial=0.0))
            convergence_repeats = convergence_repeats + 1 if maximum_change < hillslope_coupling.convergence_m else 0
            entry.update(hillslope_coupling=coupling_report, max_mixed_change_m=maximum_change,
                         convergence_repeats=convergence_repeats,
                         converged=convergence_repeats >= hillslope_coupling.convergence_repeats)
            del previous_height, delta
        history.append(entry)
        if log is not None:
            log(entry)
        if coupling_observer is not None:
            coupling_observer(iteration, observed_target, height, entry)
            del observed_target
        if hillslope_coupling is not None and entry["converged"]:
            break

    del target, receiver, order, area
    if has_parent:
        anchor(height)
        if floor.size:
            np.maximum(height.ravel(), floor, out=height.ravel())
        height[fixed] = outlets[fixed]
        if transient_age is not None:
            restore_unreached(height)
    receiver, order, area = route_level()
    if transient_age is not None:
        # Restoring a cell can change its routing. Each repeat can only
        # restore cells that have not already been restored at this stage.
        while restore_unreached(height):
            del receiver, order, area
            receiver, order, area = route_level()
    glacial_report = None
    if finish is not None or glacial_relief is not None:
        if finish is not None:
            finished = finish(height, receiver, order, area.reshape(shape), mesh)
            height = np.array(_grid("finished bed", finished, shape), copy=True, order="C")
            del finished
        if glacial_relief is not None:
            # An ordinary finish can change headings. Use its actual graph
            # for the transverse cuts, and re-route again on the final bed.
            if finish is not None:
                del receiver, order, area
                receiver, order, area = route_level()
            surviving, accumulation = glacial_area(receiver, order)
            incision = (ice_source & (surviving >= glacial_relief.minimum_ice_area_m2)).reshape(shape)
            height, glacial_report = finish_glacial_relief(
                height, receiver, mesh, spacing_m, first_xz_m, glacial_relief, protected=protected,
                surviving=surviving, accumulated=accumulation, longitudinal_mask=incision,
            )
            glacial_report.update(algorithm=GLACIAL_ID, ice_source_cells=int(ice_source.sum()),
                                  longitudinal_eligible_cells=int(incision.sum()),
                                  delta_ela_m=glacial_relief.delta_ela_m)
        if floor.size:
            np.maximum(height.ravel(), floor, out=height.ravel())
        height[fixed] = outlets[fixed]
        if transient_age is not None:
            restore_unreached(height)
        del receiver, order, area
        receiver, order, area = route_level()
        if transient_age is not None:
            while restore_unreached(height):
                del receiver, order, area
                receiver, order, area = route_level()
    info = dict(algorithm=ALGORITHM_ID, params=asdict(config), iterations=history,
                receiver=receiver, order=order, area_m2=area.reshape(shape))
    if multiflow is not None:
        info["multiflow"] = dict(algorithm=MULTIFLOW_ID, **asdict(multiflow))
    if retain_mesh:
        info["mesh"] = mesh
    if glacial_report is not None:
        info["glacial_relief"] = glacial_report
    if transient_age is not None:
        info["algorithm"] = TRANSIENT_ALGORITHM_ID
        info["params"]["transient_age"] = age_summary
        info["travel_time"] = travel_time.reshape(shape)
    return height, info
