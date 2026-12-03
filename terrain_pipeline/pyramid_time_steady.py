"""Opt-in backward-Euler evolution to the unchanged P2 longitudinal equilibrium.

Time is in model units, not years. Routing uses physical elevations; incision
and its slope cap act on relief when a continental foundation is supplied.
No direct-transient kernel or default-world entry is changed by this module.
"""
from __future__ import annotations

import time
from dataclasses import asdict, dataclass

import numpy as np
from numba import njit

from .drainage import accumulate_flow
from .planning_inland import PlanningStepObserver
from .pyramid_erosion import _build_level_mesh, _grid, _integrate
from .pyramid_hash_tie_routing import HashTieRouting
from .stream_power import incise_toward

ALGORITHM_ID = "pyramid-time-steady-backward-euler-candidate-3"  # 3: upstream runoff factor


@dataclass(frozen=True)
class TimeSteadyConfig:
    """Registered model duration, stopping tests and whole-P2 cost probe."""

    steps: int = 300
    duration_tau: float = 3.0
    stable_steps: int = 10
    receiver_change_fraction: float = 0.005
    change_p99_m: float = 0.5
    probe_steps: int = 20
    planned_p2_calls: int = 4
    workflow_budget_s: float = 7200.0

    def __post_init__(self):
        for name in ("steps", "stable_steps", "probe_steps", "planned_p2_calls"):
            value = getattr(self, name)
            if not isinstance(value, (int, np.integer)) or value < 1:
                raise ValueError(f"{name} must be a positive integer")
        values = (self.duration_tau, self.receiver_change_fraction,
                  self.change_p99_m, self.workflow_budget_s)
        if not np.isfinite(values).all() or min(values) <= 0 or self.receiver_change_fraction >= 1:
            raise ValueError("Time-steady durations and stopping thresholds must be finite and positive")


@njit(cache=True)
def front_time(order, receiver, node_x, node_z, erodibility, area, m, c, exponent):
    """Receiver-first sum L / (K A**m + c A**(-exponent))."""
    result = np.zeros(order.size)
    for cell in order:
        downstream = receiver[cell]
        if downstream >= 0:
            length = np.hypot(node_x[cell] - node_x[downstream], node_z[cell] - node_z[downstream])
            speed = erodibility[cell] * area[cell] ** m + c * area[cell] ** (-exponent)
            result[cell] = result[downstream] + length / speed
    return result


@njit(cache=True)
def implicit_step(relief, order, receiver, node_x, node_z, uplift, erodibility,
                  area, fixed, outlet_relief, floor, dt, scale, m, c, exponent, max_slope, runoff_multiplier=None):
    """One n=1 backward-Euler step, with the exact P2 equilibrium and cap.

    The update is ``stream_power.incise_toward`` (shared with the 960 m kernel).
    The planning layer passes c=0 and max_slope=inf, which leaves exactly the
    960 m coefficient dt*K*A**m/L; the P2 time-steady candidate keeps its
    longitudinal hillslope term c*A**(-exponent) and cap.
    """
    capped = 0
    for cell in order:
        if fixed[cell]:
            relief[cell] = outlet_relief[cell]
            continue
        downstream = receiver[cell]
        if downstream < 0:
            raise ValueError("A non-fixed node has no receiver")
        length = np.hypot(node_x[cell] - node_x[downstream], node_z[cell] - node_z[downstream])
        erodibility_here = erodibility[cell]
        if runoff_multiplier is not None:
            erodibility_here *= runoff_multiplier[cell]
        denominator = erodibility_here * area[cell] ** m + c * area[cell] ** (-exponent)
        coefficient = dt * denominator / length
        # Shared with the 960 m kernel: a node at or below its receiver only takes uplift.
        value = incise_toward(relief[cell] + dt * scale * uplift[cell], relief[downstream], coefficient)
        ceiling = relief[downstream] + max_slope * length
        if value > ceiling:
            value = ceiling
            capped += 1
        # The original floor can exceed the longitudinal slope cap.
        if floor.size:
            value = max(value, floor[cell])
        relief[cell] = value
    return capped


def solve_time_steady(initial_bed_m, uplift, erodibility, fixed_mask, outlet_base_m,
                      spacing_m, first_xz_m, *, world_seed, config, time_config,
                      land_mask, external_area_m2=None, floor_m=None,
                      continental_base_m=None, finish=None, observer=None, resume=None,
                      retain_mesh=False, mesh_workers=1, log=None, profile=None,
                      hillslope_diffusion_fraction=0., reference_tau=None,
                      annual_runoff_mm=None, reference_runoff_mm=None,
                      step_limit=None, stop_when_stable=True, external_effective_area_m2=None):
    """Return a P2-compatible bed/info; unfinished cost probes never call finish.

    ``observer(record, bed, state)`` sees a physical pre-finish bed after every
    completed step. It may save ``state`` atomically or raise to stop execution.
    Resume requires the saved float64 bed as initial_bed_m and the complete
    state, including the initial tau/dt and two preceding receiver arrays.
    The caller binds state to source/input identities before saving or loading.
    With runoff erosion, external inflow needs ``external_effective_area_m2``
    (its runoff-weighted area A*R/R_ref) besides ``external_area_m2``.
    """
    if not isinstance(time_config, TimeSteadyConfig):
        raise ValueError("time_config must be a TimeSteadyConfig")
    if config.hillslope_diffusion_m or config.parent_anchor_m:
        raise ValueError("Time-steady P2 requires no diffusion or parent anchoring")
    if not np.isfinite(hillslope_diffusion_fraction) or not 0 <= hillslope_diffusion_fraction <= .25:
        raise ValueError("Hillslope diffusion fraction must be in [0, 0.25]")
    if reference_tau is not None and (not np.isfinite(reference_tau) or reference_tau <= 0):
        raise ValueError("Reference tau must be finite and positive")
    if resume is not None:
        if (resume.get("hillslope_diffusion_fraction", 0.) != hillslope_diffusion_fraction
                or resume.get("reference_tau") != reference_tau):
            raise ValueError("Time-steady experiment resume identity differs")
    started = time.perf_counter()
    height = np.array(initial_bed_m, dtype=np.float64, order="C", copy=True)
    if height.ndim != 2 or min(height.shape) < 1 or not np.isfinite(height).all():
        raise ValueError("Initial bed must be a finite nonempty two-dimensional grid")
    shape = height.shape
    fixed = np.asarray(fixed_mask, dtype=bool)
    land = np.asarray(land_mask, dtype=bool)
    if fixed.shape != shape or land.shape != shape or not fixed.any() or not land.any():
        raise ValueError("Fixed and land masks must match the bed and be nonempty")
    if np.any(~land & ~fixed):
        raise ValueError("Every sea cell must be a fixed outlet")
    outlets = _grid("outlet_base_m", outlet_base_m, shape, finite=False)
    inland = observer.inland if isinstance(observer, PlanningStepObserver) else None
    if not np.isfinite(outlets[fixed if inland is None else inland.fixed]).all():
        raise ValueError("Fixed outlet elevations must be finite")
    u = _grid("uplift", uplift, shape)
    k = _grid("erodibility", erodibility, shape)
    if np.any(u < 0) or np.any(k <= 0):
        raise ValueError("Uplift must be nonnegative and K positive")
    if floor_m is not None and continental_base_m is not None:
        raise ValueError("Continental foundation and elevation floor are distinct options")
    foundation = np.zeros(shape) if continental_base_m is None else _grid("continental_base_m", continental_base_m, shape)
    floor = np.empty(0) if floor_m is None else _grid("floor_m", floor_m, shape).ravel()
    if floor.size:
        np.maximum(height.ravel(), floor, out=height.ravel())
    if inland is not None:
        fixed = fixed.copy()
        height[inland.fixed] = outlets[inland.fixed]
    else:
        height[fixed] = outlets[fixed]
    spacing_m = float(spacing_m)
    local = np.full(height.size, spacing_m ** 2)
    if external_area_m2 is not None:
        extra = _grid("external_area_m2", external_area_m2, shape)
        if np.any(extra < 0):
            raise ValueError("External area must be nonnegative")
        local += extra.ravel()
    stream_local = None
    if annual_runoff_mm is not None:
        from .planning_flow import equivalent_local_area, upstream_runoff_factor
        if reference_runoff_mm is None:
            raise ValueError("Runoff erosion requires a positive reference runoff")
        effective_extra = None
        if external_area_m2 is not None:
            if external_effective_area_m2 is None:
                raise ValueError("External inflow needs its runoff-weighted area under runoff erosion")
            effective_extra = _grid("external_effective_area_m2", external_effective_area_m2, shape)
            if np.any(effective_extra < 0):
                raise ValueError("External effective area must be nonnegative")
        stream_local = equivalent_local_area(annual_runoff_mm, land, spacing_m ** 2,
                                             reference_runoff_mm, effective_extra)
    if step_limit is not None and (not isinstance(step_limit, (int, np.integer)) or step_limit < 1):
        raise ValueError("step_limit must be a positive integer")
    mesh_tick = time.perf_counter()
    mesh = _build_level_mesh(shape, spacing_m, first_xz_m, world_seed, mesh_workers=mesh_workers)
    if profile is not None:
        profile["mesh"] = time.perf_counter() - mesh_tick
    routing = HashTieRouting(mesh, fixed, world_seed)
    records = []
    previous_receiver = np.empty(0, dtype=np.int64)
    before_previous_receiver = np.empty(0, dtype=np.int64)
    stable = start = 0
    elapsed_prior_s = 0.
    probe_passed = False
    tau = dt = None
    if resume is not None:
        if resume["algorithm"] != ALGORITHM_ID or resume["time_config"] != asdict(time_config):
            raise ValueError("Time-steady resume identity differs")
        start = int(resume["completed_steps"])
        if not 0 <= start <= time_config.steps:
            raise ValueError("Invalid completed time-steady steps")
        records = list(resume["history"])
        if len(records) != start:
            raise ValueError("Resume history does not cover the completed steps")
        previous_receiver = np.asarray(resume["previous_receiver"], dtype=np.int64).copy()
        before_previous_receiver = np.asarray(resume["before_previous_receiver"], dtype=np.int64).copy()
        stable = int(resume["stable_steps"])
        tau, dt = float(resume["tau"]), float(resume["dt"])
        elapsed_prior_s = float(resume["elapsed_s"])
        probe_passed = bool(resume["probe_passed"])
    if tau is None and reference_tau is not None:
        tau = float(reference_tau)
        dt = time_config.duration_tau * tau / time_config.steps
    if tau is None:
        receiver, order = routing.route(height)
        area = accumulate_flow(receiver, order, local.copy())
        travel = front_time(order, receiver, mesh.node_x_m, mesh.node_z_m, k.ravel(), area,
                            config.area_exponent, config.hillslope_coefficient, config.hack_exponent)
        tau = float(np.percentile(travel[land.ravel()], 99))
        if not np.isfinite(tau) or tau <= 0:
            raise ValueError("Initial land p99 propagation time must be finite and positive")
        dt = time_config.duration_tau * tau / time_config.steps
    if not np.isfinite((tau, dt)).all() or min(tau, dt) <= 0:
        raise ValueError("Resume tau and dt must be finite and positive")
    outcome = "early_stable" if stable >= time_config.stable_steps else "steps_completed"
    cost_stop = False
    land_flat = land.ravel()
    outlet_relief = (outlets - foundation).ravel()
    step_uplift = None if inland is None else dt * config.slope_scale * u.ravel()

    stop_step = time_config.steps if step_limit is None else min(start+step_limit, time_config.steps)
    for index in range(start, stop_step):
        if stop_when_stable and stable >= time_config.stable_steps and index >= time_config.probe_steps:
            break
        tick = time.perf_counter()
        previous = height.copy()
        receiver_view, order = routing.route(height)
        receiver = receiver_view.copy()
        area = accumulate_flow(receiver, order, local.copy())
        runoff_multiplier = None
        if stream_local is not None:
            weighted_area = accumulate_flow(receiver, order, stream_local)
            runoff_multiplier = upstream_runoff_factor(area, weighted_area, reference_runoff_mm)
        relief = np.ascontiguousarray(height - foundation)
        if inland is not None:
            inland.lift_stage(outlet_relief, step_uplift, foundation.ravel())
        capped = implicit_step(relief.ravel(), order, receiver, mesh.node_x_m, mesh.node_z_m,
            u.ravel(), k.ravel(), area, fixed.ravel(), outlet_relief, floor, dt,
            config.slope_scale, config.area_exponent, config.hillslope_coefficient,
            config.hack_exponent, config.max_slope, runoff_multiplier)
        height = relief + foundation
        if hillslope_diffusion_fraction:
            delta_diffusion = np.zeros_like(height)
            for a, b in ((np.s_[:-1, :], np.s_[1:, :]), (np.s_[:, :-1], np.s_[:, 1:])):
                flux = (height[b] - height[a]) * (land[a] & land[b])
                delta_diffusion[a] += flux
                delta_diffusion[b] -= flux
            height[~fixed] += hillslope_diffusion_fraction * delta_diffusion[~fixed]
        if inland is None:
            height[fixed] = outlets[fixed]
        else:
            height[inland.fixed] = outlets[inland.fixed]
            settle = (index + 1) % inland.settle_every == 0 or index + 1 == stop_step
            inland.finish_step(previous.ravel(), height.ravel(), step_uplift, (receiver, order), settle)
            fixed.ravel()[inland.cells] = ~inland.opened
        delta = np.abs(height[land] - previous[land])
        changed = None if previous_receiver.size == 0 else float(np.mean(receiver[land_flat] != previous_receiver[land_flat]))
        backjump = None if before_previous_receiver.size == 0 else float(np.mean(
            (receiver[land_flat] == before_previous_receiver[land_flat]) & (receiver[land_flat] != previous_receiver[land_flat])))
        change99 = float(np.percentile(delta, 99))
        stable = stable + 1 if changed is not None and changed < time_config.receiver_change_fraction and change99 < time_config.change_p99_m else 0
        record = dict(step=index + 1, model_time=(index + 1) * dt,
            receiver_changed_fraction=changed, receiver_backjump_fraction=backjump,
            change_p99_m=change99, max_change_m=float(delta.max(initial=0.)),
            capped_fraction=capped / height.size, stable_steps=stable,
            seconds_before_observer=time.perf_counter() - tick)
        before_previous_receiver = previous_receiver
        previous_receiver = receiver
        records.append(record)
        elapsed = elapsed_prior_s + time.perf_counter() - started
        state = dict(algorithm=ALGORITHM_ID, time_config=asdict(time_config),
            completed_steps=index + 1, history=records, previous_receiver=previous_receiver,
            before_previous_receiver=before_previous_receiver, stable_steps=stable,
            tau=tau, dt=dt, elapsed_s=elapsed, probe_passed=probe_passed)
        if hillslope_diffusion_fraction:
            state["hillslope_diffusion_fraction"] = hillslope_diffusion_fraction
        if reference_tau is not None:
            state["reference_tau"] = reference_tau
        if observer is not None:
            observer(record, height, state)
        if log is not None:
            log(record)
        # The estimate deliberately assumes no early stopping in any of the
        # four replacement solves. It includes this first solve's setup/QA.
        elapsed = elapsed_prior_s + time.perf_counter() - started
        estimate = elapsed / (index + 1) * time_config.steps * time_config.planned_p2_calls
        if not probe_passed and index + 1 >= time_config.probe_steps:
            if estimate > time_config.workflow_budget_s:
                outcome, cost_stop = "whole_p2_cost_limit", True
                break
            probe_passed = True
        if stop_when_stable and stable >= time_config.stable_steps and index + 1 >= time_config.probe_steps:
            outcome = "early_stable"
            break
    completed_steps = len(records)
    complete = not cost_stop and (completed_steps == time_config.steps or
                                (stop_when_stable and stable >= time_config.stable_steps and completed_steps >= time_config.probe_steps))
    residual_quantiles = None
    if not cost_stop:
        receiver, order = routing.route(height)
        area = accumulate_flow(receiver, order, local.copy())
    if not cost_stop and stream_local is None:
        target, _ = _integrate(order, receiver, mesh.node_x_m, mesh.node_z_m,
            u.ravel(), k.ravel(), area, floor, outlet_relief,
            config.slope_scale, config.area_exponent, config.hillslope_coefficient,
            config.hack_exponent, config.max_slope, np.empty(0), np.empty(0, dtype=bool), 1., 1., 1., 1., 0.)
        target = target.reshape(shape) + foundation
        residual = np.abs(height[land] - target[land])
        residual_quantiles = np.percentile(residual, [50, 99, 100]).tolist()
    if not complete and not cost_stop and step_limit is not None:
        outcome = "climate_update_step_limit"
    report = dict(algorithm=ALGORITHM_ID, time_config=asdict(time_config),
        tau=tau, dt=dt, total_model_time=time_config.duration_tau * tau,
        completed=complete, reason=outcome, steps_completed=completed_steps,
        stable_steps=stable, resumed=resume is not None, start_step=start,
        initial_route_tau_reused=resume is not None, elapsed_s=elapsed_prior_s + time.perf_counter() - started,
        residual_pre_finish_p50_p99_max_m=residual_quantiles,
        estimated_whole_p2_seconds=(elapsed_prior_s + time.perf_counter() - started) / max(completed_steps, 1) * time_config.steps * time_config.planned_p2_calls,
        routing_rule="global-cell-hash", foundation_relief_equation=True,
        finish_applied=bool(complete and finish is not None),
        receiver_is_pre_step=cost_stop)
    if complete and finish is not None:
        height = np.array(_grid("finished bed", finish(height, receiver, order, area.reshape(shape), mesh), shape), copy=True, order="C")
        if floor.size:
            np.maximum(height.ravel(), floor, out=height.ravel())
        height[fixed] = outlets[fixed]
        receiver, order = routing.route(height)
        area = accumulate_flow(receiver, order, local.copy())
    info = dict(algorithm=ALGORITHM_ID, params=asdict(config), iterations=records,
        receiver=receiver.copy(), order=order.copy(), area_m2=area.reshape(shape), time_steady=report)
    info["time_steady_state"] = dict(algorithm=ALGORITHM_ID, time_config=asdict(time_config),
        completed_steps=completed_steps, history=records, previous_receiver=previous_receiver,
        before_previous_receiver=before_previous_receiver, stable_steps=stable, tau=tau, dt=dt,
        elapsed_s=report["elapsed_s"], probe_passed=probe_passed)
    if hillslope_diffusion_fraction:
        info["time_steady_state"]["hillslope_diffusion_fraction"] = hillslope_diffusion_fraction
    if reference_tau is not None:
        info["time_steady_state"]["reference_tau"] = reference_tau
    if stream_local is not None:
        info["effective_area_m2"] = accumulate_flow(receiver, order, stream_local).reshape(shape)
    if retain_mesh:
        info["mesh"] = mesh
    return height, info
