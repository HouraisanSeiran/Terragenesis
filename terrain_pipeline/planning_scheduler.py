"""Default one-way planning and the opt-in terrain–climate experiment."""
import json
import time
from dataclasses import asdict, dataclass
from hashlib import sha256
from pathlib import Path

import numpy as np

from .planning_climate import (
    MACRO_SPACING_M,
    PLANNING_CLIMATE_VERSION,
    PlanningClimate,
    aggregate_to_macro,
    compute_planning_climate,
)
from .planning_construction import _atomic_npz
from .planning_flow import annual_discharge
from .planning_inland import (
    InlandEpoch,
    PlanningStepObserver,
    fill_initial_bed,
    initial_fill_statistics,
)
from .pyramid_closed_basins import ClosedBasinForcing, classify_closed_basins
from .pyramid_erosion import ErosionConfig, _build_level_mesh
from .pyramid_hash_tie_routing import HashTieRouting
from .pyramid_river_water import retain_arid_runoff
from .pyramid_time_steady import ALGORITHM_ID as EROSION_VERSION
from .pyramid_time_steady import TimeSteadyConfig, solve_time_steady

CATEGORY = "A"
VERSION = "planning-terrain-climate-loop-4"  # 4: land-only water sampling
P = "monthly_precipitation_mm"
PET = "monthly_pet_mm"
RUNOFF = "monthly_runoff_mm"


def json_text(value):
    return json.dumps(value, ensure_ascii=False, sort_keys=True, separators=(",",":"), allow_nan=False)


def array_sha(a):
    a = np.ascontiguousarray(a)
    return sha256(memoryview(a).cast("B") if a.size else b"").hexdigest()


def file_sha(path):
    from hashlib import file_digest
    with Path(path).open("rb") as fp:
        return file_digest(fp,"sha256").hexdigest()


@dataclass(frozen=True)
class PlanningLoopConfig:
    climate_period: int = 150
    alpha: float = .35
    p99_relative_precip: float = .02
    precipitation_denominator_floor_mm: float = 10.
    stable_climate_updates: int = 2
    reference_runoff_mm: float = 300.
    max_steps: int = 6000
    checkpoint_every: int = 10
    erosion_slope_scale: float = 196.574
    initial_drain_slope: float = 1e-5
    sediment_period: int = 10
    uniform_erosion_runoff: bool = False
    minimum_climate_updates: int = 1

    def __post_init__(self):
        if any(not isinstance(v,int) or v<1 for v in
               (self.climate_period,self.stable_climate_updates,self.max_steps,self.checkpoint_every,
                self.sediment_period,self.minimum_climate_updates)):
            raise ValueError("Planning update periods and total step ceiling must be positive integers")
        if not 0 < self.alpha <= 1 or not 0 < self.p99_relative_precip < 1:
            raise ValueError("Invalid precipitation relaxation")
        if min(self.precipitation_denominator_floor_mm,self.reference_runoff_mm,self.erosion_slope_scale) <= 0:
            raise ValueError("Depth floors and erosion scale must be positive")
        if not np.isfinite(self.initial_drain_slope) or self.initial_drain_slope <= 0 or self.sediment_period > 10:
            raise ValueError("Initial drainage slope must be positive and sediment must settle at least every 10 steps")


def _read_state(path, identity):
    with np.load(path,allow_pickle=False) as f:
        meta=json.loads(str(f["meta"]))
        if meta["identity"] != identity:
            raise ValueError("Checkpoint belongs to another planning run")
        bed = f["bed"]
        state=meta["erosion"]
        if state is not None:
            state["previous_receiver"] = f["previous_receiver"]
            state["before_previous_receiver"] = f["before_previous_receiver"]
            if any(array_sha(state[k])!=digest for k,digest in meta["receiver_shas"].items()):
                raise ValueError("Checkpoint routing arrays failed the digest")
        if array_sha(bed) != meta["bed_sha"] or array_sha(f["land40"]) != meta["land40_sha"]:
            raise ValueError("Checkpoint bed failed the digest")
    return bed,state,meta


def _save_state(path, identity, bed, state, *, land40, **run_fields):
    fields = {}
    if state is not None:
        fields = {k:state[k] for k in ("previous_receiver","before_previous_receiver")}
        state={k:v for k,v in state.items() if k not in fields}
    meta = dict(identity=identity,bed_sha=array_sha(bed),land40_sha=array_sha(land40),erosion=state,
                receiver_shas={k:array_sha(v) for k,v in fields.items()},**run_fields)
    _atomic_npz(path,bed=bed,land40=land40,meta=json_text(meta),**fields)


def _save_climate(path, raw, previous, alpha, run_id, source_bed_sha, bed40):
    blend = {}
    for k in (P,PET,RUNOFF):
        current = np.asarray(raw.arrays[k], dtype=np.float64)
        blend[k] = current if previous is None else (1-alpha)*previous.arrays[k]+alpha*current
    payload = {k:v for k,v in raw.arrays.items() if v.ndim==3 and v.shape[0]==12}
    meta={"algorithm": PLANNING_CLIMATE_VERSION,"identity": raw.identity,"grid": raw.grid,
              "run_identity": run_id,"source_bed_sha": source_bed_sha,
              "previous_k8_identity": None if previous is None else previous.identity,"alpha": alpha}
    _atomic_npz(path,meta=json_text(meta),bed40=bed40,land40=raw.land40,**payload,
                **{f"relaxed_{k}":v for k,v in blend.items()})


def planning_runoff_mm(arrays):
    """The one long-term runoff of both erosion layers (monthly, mm).

    K8 bucket runoff limited in arid cells by the same Fu-Budyko rule as the
    960 m water year (``retain_arid_runoff``).
    """
    runoff,_=retain_arid_runoff(arrays[RUNOFF],arrays[P],arrays[PET])
    return runoff


def read_saved_climate(path, run_id):
    """Relaxed sampling climate; its runoff is the one planning runoff.

    The K8 bucket runoff is limited in arid cells by the same Fu-Budyko rule as
    the 960 m water year (``retain_arid_runoff``). Flow, Q_eff erosion, closed
    basins and the product ledger all read this field, so they agree.
    The saved file keeps the unretained relaxed bucket runoff.
    """
    with np.load(path,allow_pickle=False) as f:
        meta=json.loads(str(f["meta"]))
        if meta["run_identity"]!=run_id or meta["algorithm"]!=PLANNING_CLIMATE_VERSION:
            raise ValueError("Climate checkpoint identity mismatch")
        arrays={k:f[k] for k in f.files if k!="meta" and not k.startswith("relaxed_")}
        sample={k:f[f"relaxed_{k}"] for k in (P,PET,RUNOFF)}
    sample[RUNOFF]=planning_runoff_mm(sample)
    return PlanningClimate(meta["grid"],sample,meta,meta["identity"],land40=arrays["land40"]), arrays


def _read_closed(land, bed, mesh, sampled, fixed):
    x,z=(part.reshape(land.shape) for part in (mesh.node_x_m,mesh.node_z_m))
    forcing = ClosedBasinForcing(outlet_mask=fixed, monthly_runoff_mm=sampled.at_points(RUNOFF,x,z,land=land),
                                exclude_marine=True)
    return classify_closed_basins(bed,land,mesh,sampled.at_points(P,x,z,land=land),sampled.at_points(PET,x,z,land=land),forcing)


def _annual_at_points(climate, key, x, z, land):
    return climate.at_points(key,x,z,land=land).sum(axis=0,dtype=np.float64)


def run_planning(terrain, options, output_directory, *, log=None):
    """Fix the terrain first, then compute climate, inland drainage and flow once."""
    from .planning_one_way import plan_one_way

    return plan_one_way(terrain, options, output_directory, log=log)


def run_coupled_planning(initial, uplift, rock, land, fixed, boundary, origin_m, spacing_m,
                 world_seed, output_directory, *, tau, loop=PlanningLoopConfig(), settings=None,
                 source_identity=None, log=None, mesh_workers=2):
    """Opt in to the experimental iterative terrain and climate feedback loop."""
    out=Path(output_directory)
    out.mkdir(parents=True,exist_ok=True)
    land=np.asarray(land,dtype=bool); fixed=np.asarray(fixed,dtype=bool)
    initial=np.asarray(initial,dtype=np.float64); boundary=np.asarray(boundary,dtype=np.float64)
    shape=land.shape
    mesh=_build_level_mesh(shape,spacing_m,origin_m,world_seed,mesh_workers=mesh_workers)
    nx,nz=(v.reshape(shape) for v in (mesh.node_x_m,mesh.node_z_m))
    climate_sources=("planning_climate.py","world_climate.py","atmosphere_climate.py",
                     "climate_classification.py","climate_latitude.py","climate_evaporation.py",
                     "climate_snow_melt.py","pyramid_runoff_downscale.py")
    climate_code={name:file_sha(Path(__file__).with_name(name)) for name in climate_sources}
    definitions = {name:file_sha(Path(__file__).with_name(name)) for name in
                   ("planning_scheduler.py","planning_inland.py","planning_flow.py","pyramid_time_steady.py","pyramid_closed_basins.py",
                    "stream_power.py","pyramid_river_water.py")}
    identity={"version": VERSION,"solver": EROSION_VERSION,"climate": PLANNING_CLIMATE_VERSION,
                  "climate_code": climate_code,"modules": definitions,"seed": int(world_seed), "tau": float(tau),
                  "settings": settings, "origin_m": list(origin_m), "spacing_m": float(spacing_m),
                  "loop": asdict(loop),"source_identity": source_identity,
                  "fields": {name:array_sha(a) for name,a in {"initial": initial,"uplift": uplift,"rock": rock,
                                                              "land": land,"fixed": fixed,"boundary": boundary}.items()}}
    identity=json.loads(json_text(identity))
    run_id=sha256(json_text(identity).encode("utf8")).hexdigest()
    ckpt=out/"restart.npz"
    epochs=[]
    state=None
    starting_bed = initial.copy()
    starting_bed[fixed] = boundary[fixed]
    bed = fill_initial_bed(starting_bed, land, fixed, mesh, loop.initial_drain_slope)
    fill = initial_fill_statistics(starting_bed, bed, land, spacing_m**2)
    _, land40 = aggregate_to_macro(bed, land, origin_m, spacing_m, MACRO_SPACING_M)
    boundary = np.where(fixed, bed, boundary)
    active=None
    saved_inland = None
    if ckpt.is_file():
        bed,state,saved=_read_state(ckpt,identity)
        epochs=saved["epochs"]
        active=saved["active"]
        saved_inland = saved["inland"]
        if active is not None:
            if not epochs or epochs[-1] != active:
                raise ValueError("Checkpoint active epoch differs from its history")
            active=epochs[-1]
    tc=TimeSteadyConfig(steps=loop.max_steps,duration_tau=3*loop.max_steps/300,
                        planned_p2_calls=1,workflow_budget_s=1e12)
    # Same incision as the 960 m chain: K*A**m only, no hillslope term, no slope cap.
    cfg=ErosionConfig(loop.erosion_slope_scale,hillslope_coefficient=0.,max_slope=np.inf)

    def tick(message):
        if log:
            log(message)

    def save(bed,state,active,inland=None):
        _save_state(ckpt,identity,bed,state,land40=land40,epochs=epochs,active=active,initial_fill=fill,
                    inland=None if inland is None else inland.snapshot())

    while True:
        done=0 if state is None else state["completed_steps"]
        if active is None:
            number=len(epochs)
            clim_path=out/f"climate-{number:03d}.npz"
            previous=None
            if number:
                previous,_=read_saved_climate(out/epochs[-1]["climate_file"],run_id)
            climate_seconds=0.
            if not clim_path.exists():
                begin=time.perf_counter()
                raw=compute_planning_climate(bed,land,origin_m,spacing_m,world_seed,settings=settings)
                bed40, _ = aggregate_to_macro(bed, land, origin_m, spacing_m, MACRO_SPACING_M)
                _save_climate(clim_path,raw,previous,loop.alpha,run_id,array_sha(bed),bed40)
                climate_seconds=time.perf_counter()-begin
                del raw
            sampled,raw_arrays=read_saved_climate(clim_path,run_id)
            if sampled.metadata["source_bed_sha"] != array_sha(bed):
                raise ValueError("Climate cannot resume on a different terrain")
            annual=_annual_at_points(sampled,P,nx,nz,land)
            if previous is None:
                p99=None
            else:
                old=_annual_at_points(previous,P,nx,nz,land)[land]
                p99=float(np.percentile((np.abs(annual[land]-old)/
                                        np.maximum(old,loop.precipitation_denominator_floor_mm)),99))
            passes=0 if p99 is None or p99>=loop.p99_relative_precip else (epochs[-1]["climate_streak"]+1)
            stable=0 if state is None else int(state["stable_steps"])
            active={"update": number,"start_step": done,"last_step": min(done+loop.climate_period,loop.max_steps),
                        "climate_file": clim_path.name,"climate_sha": file_sha(clim_path), "k8_identity": sampled.identity,
                        "climate_seconds": climate_seconds,"precip_p99": p99,"climate_streak": passes,
                        "terrain_stable_at_update": stable,
                        "converged": (stable>=tc.stable_steps and passes>=loop.stable_climate_updates
                                   and number+1>=loop.minimum_climate_updates)}
            epochs.append(active)
            save(bed,state,active)
            tick(dict(event="climate_update",**active))
            del annual, raw_arrays, previous
        clim_path=out/active["climate_file"]
        if file_sha(clim_path)!=active["climate_sha"]:
            raise ValueError("Saved climate checksum differs from the recovery point")
        sampled,raw_arrays=read_saved_climate(clim_path,run_id)
        # Classify only on the accepted relaxed climate. The epoch stores the initial
        # lake stages; restart.npz separately holds their uplift and sediment state.
        sinks_path=out/f"sinks-{active['update']:03d}.npz"
        if not sinks_path.is_file():
            if array_sha(bed)!=sampled.metadata["source_bed_sha"]:
                raise ValueError("Missing sink classification for a partially advanced cycle")
            closed=_read_closed(land,bed,mesh,sampled,fixed)
            _atomic_npz(sinks_path, mask=closed.inland_anchor_mask, anchors=closed.inland_base_m[closed.inland_anchor_mask],
                        lake_stage_m=closed.lake_stage_m, water_class=closed.water_class,
                        records=json_text([asdict(r) for r in closed.records]),climate_sha=active["climate_sha"])
        with np.load(sinks_path,allow_pickle=False) as f:
            if str(f["climate_sha"])!=active["climate_sha"]:
                raise ValueError("Saved sinks use a different climate")
            sinks,anchors=f["mask"],f["anchors"]
        annual_runoff=_annual_at_points(sampled,RUNOFF,nx,nz,land)
        inland = InlandEpoch(mesh, fixed, sinks, anchors, loop.sediment_period, saved=saved_inland) if sinks.any() else None
        saved_inland = None
        fixed_cycle = fixed.copy()
        if inland is not None:
            fixed_cycle.ravel()[inland.live()] = True
        final_candidate = active["converged"] or done>=loop.max_steps
        if final_candidate:
            routing=HashTieRouting(mesh,fixed_cycle,world_seed)
            receiver,order=routing.route(bed)
            if state is not None and state["previous_receiver"].size:
                change = float(np.mean(receiver[land.ravel()] != state["previous_receiver"][land.ravel()]))
                active["final_route_change"] = change
                if change >= tc.receiver_change_fraction:
                    active["converged"] = False
                    active["terrain_stable_at_update"] = 0
            save(bed,state,active,inland)
        if active["converged"] or done>=loop.max_steps:
            from .drainage import accumulate_flow
            area=accumulate_flow(receiver,order,np.full(bed.size,spacing_m**2)).reshape(shape)
            q=annual_discharge(receiver,order,annual_runoff,land,spacing_m**2)
            return {"converged": active["converged"],"identity": identity,"run_identity": run_id,"epochs": epochs,
                        "terrain_steps": done,"bed": bed,"receiver": receiver.copy(),"order": order.copy(),"area": area,"q": q,
                        "sinks_path": sinks_path,"mesh": mesh,"route_keys": routing.keys.copy(),
                        "climate_grid": sampled.grid,"climate_arrays": raw_arrays,"climate_relaxed": sampled.arrays,
                        "climate_id": sampled.identity,"history": state["history"] if state else [],"initial_fill": fill}
        remaining=active["last_step"]-done
        if remaining > 0:
            def observe(record,height,solver_state, *, active=active, inland=inland):
                if record["step"]%loop.checkpoint_every==0 or record["step"]==active["last_step"]:
                    if inland is not None:
                        active["sediment"] = inland.totals()
                        if record["step"] == active["last_step"]:
                            active["sediment"]["stored_at_cycle_end_by_cell_m3"] = inland.stored_at_cycle_end()
                    save(height,solver_state,active,inland)
                    tick(dict(event="terrain_checkpoint",update=active["update"],**record))
            erosion_runoff = np.full(shape, loop.reference_runoff_mm) if loop.uniform_erosion_runoff else annual_runoff
            bed,info=solve_time_steady(bed,uplift,rock,fixed_cycle,boundary,spacing_m,origin_m,
                                      world_seed=world_seed,config=cfg,time_config=tc,land_mask=land,
                                      reference_tau=tau, annual_runoff_mm=erosion_runoff,
                                      reference_runoff_mm=loop.reference_runoff_mm,
                                      step_limit=remaining,stop_when_stable=False,observer=PlanningStepObserver(inland, observe),
                                      mesh_workers=mesh_workers,resume=state)
            state=info["time_steady_state"]
        active=None
        save(bed,state,active)

