"""Bounded signed terminal/receiver diagnostic; not a DAG coupling consumer.

Storage uses actual owned-part V(H); exchange reuses the existing tidal kernel.
No original bay water-only checkpoint or river event protocol is changed.
"""
from __future__ import annotations
from dataclasses import asdict, dataclass, replace
import copy
import hashlib
import json
from pathlib import Path
import tempfile

import numpy as np

from .delta_bay_tidal_storage import TideForcing, prepare_bay
from .large_delta_tidal_dynamics import Geometry, State, step, IMPLICIT_BOUNDARY_IDENTITY, RAMP_EXPONENTIAL_IDENTITY, SOURCE_TIMING_IDENTITY
from .large_delta_tidal_product_v4 import volume_stage
from .surface_rivers.metric_sediment import MaterialParameters

CATEGORY = "B1"
ALGORITHM = "finite-owned-terminal-signed-receiver-v1"
SCHEMA = "finite-owned-terminal-receiver-checkpoint-v1"


def _json(value):
    return json.dumps(value, sort_keys=True, separators=(",", ":"), allow_nan=False)


def _digest(array):
    a = np.ascontiguousarray(array)
    return hashlib.sha256(str(a.dtype).encode()+_json(a.shape).encode()+a.tobytes()).hexdigest()


def _readonly(a, dtype=None):
    a = np.array(a, dtype=dtype, copy=True)
    a.setflags(write=False)
    return a


@dataclass(frozen=True)
class ReceiverGeometry:
    geometry: Geometry
    terminal_part_bed_m: np.ndarray
    terminal_part_area_m2: np.ndarray
    terminal_part_rc: np.ndarray
    held_geological_solid_m3: np.ndarray
    held_receiver_bed_m: np.ndarray
    initial_stranded_solid_m3: np.ndarray
    receiver_rc: np.ndarray
    open_faces: np.ndarray
    port_faces: np.ndarray
    port_indices: np.ndarray
    port_inside_part: np.ndarray
    boundary_crest_m: np.ndarray
    forcing: TideForcing
    material: MaterialParameters
    cadence_s: float
    upstream_stage_limit_m: float
    initial_water_m3: np.ndarray
    initial_mobile_solid_m3: np.ndarray
    start_time_s: float
    identity_json: str
    identity_sha256: str
    terminal_parts: np.ndarray
    terminal_part_keys: tuple
    terminal_fraction: np.ndarray
    terminal_owner_mask: np.ndarray
    receiver_owner_mask: np.ndarray
    partial_held_mask: np.ndarray
    head_boundary_mode: str
    implicit_sea_boundary: bool
    sea_time_integrator: str | None
    source_timing: str | None = None


@dataclass(frozen=True)
class ReceiverRun:
    state: State
    identity_sha256: str
    completed_steps: int
    consumed_ids: tuple
    port_water_positive_m3: np.ndarray
    port_water_negative_m3: np.ndarray
    port_solid_positive_m3: np.ndarray
    port_solid_negative_m3: np.ndarray
    stranded_solid_m3: np.ndarray


def prepare_receiver(bed_m, valid, receiver_domain, owner_touch, open_faces,
                     terminal_parts, terminal_base_bed_m, port_faces, *,
                     spacing_m, origin_corner_xz_m, terminal_length_m,
                     terminal_width_m, roughness, initial_terminal_stage_m,
                     forcing, material, cadence_s, start_time_s,
                     upstream_stage_limit_m, source_identity, port_width_m, port_distance_m,
                     receiver_mobile_solid_m3=None, receiver_stranded_solid_m3=None,
                     receiver_conductance_m2_s=200., head_boundary_mode="snapshot-diagnostic",
                     implicit_sea_boundary=True, sea_time_integrator=RAMP_EXPONENTIAL_IDENTITY,
                     source_timing=None):
    """Prepare one finite terminal and native receivers, without solving a step.

    terminal_parts rows: [row,col,fraction,BED,mobile,stranded]. Original BED
    is held, initial active BED is zero; deposits form a new finite active layer.
    V(H)=sum(area_part*max(H-actual_part_bed,0)), not width*length*depth.
    Manning port widths/distances are explicit reconstructed apertures and
    lumped paths; terminal_width/length only describe saved account geometry.
    This is not a surveyed wetted perimeter or a momentum solver.
    """
    if sea_time_integrator not in (None,RAMP_EXPONENTIAL_IDENTITY):
        raise ValueError("unknown signed receiver sea time integrator")
    if sea_time_integrator is not None and not implicit_sea_boundary:
        raise ValueError("ramp integrator requires implicit sea boundary opt-in")
    if source_timing not in (None, SOURCE_TIMING_IDENTITY):
        raise ValueError("unknown receiver source timing identity")
    if source_timing is not None and sea_time_integrator != RAMP_EXPONENTIAL_IDENTITY:
        raise ValueError("interval-average source timing requires the ramp exponential integrator")
    if type(implicit_sea_boundary) is not bool:
        raise ValueError("implicit_sea_boundary must be explicit bool")
    if head_boundary_mode not in ("snapshot-diagnostic","live-upstream-cut"):
        raise ValueError("explicit upstream head boundary mode")
    numeric = [spacing_m, terminal_length_m, terminal_width_m, roughness, cadence_s,
               initial_terminal_stage_m, start_time_s, upstream_stage_limit_m]
    if (not np.isfinite(numeric).all() or min(spacing_m,terminal_length_m,
            terminal_width_m,roughness,cadence_s) <= 0 or start_time_s < 0):
        raise ValueError("finite physical geometry/time required")
    if not isinstance(forcing, TideForcing) or not isinstance(material, MaterialParameters):
        raise ValueError("explicit forcing/material required")
    if material.porosity != .4 or material.sediment_erodibility_m_s_pa != 0 or material.rock_erodibility_m_s_pa != 0:
        raise ValueError("diagnostic holds geological BED; porosity .4 and zero erosion required")
    parts = np.asarray(terminal_parts, dtype=float)
    base = np.asarray(terminal_base_bed_m, dtype=float)
    bed = np.asarray(bed_m, dtype=float)
    owner = np.asarray(owner_touch, dtype=bool)
    if (parts.ndim != 2 or parts.shape[1] != 6 or not len(parts)
            or base.shape != (len(parts),) or not np.isfinite(parts).all()
            or not np.isfinite(base).all() or np.any(parts[:,2] <= 0)
            or np.any(parts[:,2] > 1) or np.any(parts[:,3:] < 0)
            or not np.array_equal(parts[:,:2], parts[:,:2].astype(int))):
        raise ValueError("actual finite terminal parts required")
    rc = parts[:,:2].astype(int)
    if (np.any(rc < 0) or np.any(rc[:,0] >= bed.shape[0]) or np.any(rc[:,1] >= bed.shape[1])
            or len(np.unique(rc, axis=0)) != len(rc) or not np.all(owner[tuple(rc.T)])):
        raise ValueError("terminal part support/owner mismatch")
    area = parts[:,2]*spacing_m**2
    actual_bed = base+parts[:,3]/(area*(1-material.porosity))
    stage0 = float(forcing.stage(start_time_s))
    bay = prepare_bay(bed, valid, receiver_domain, open_faces, owner, spacing_m,
                      stage0, source_identity, origin_xz_m=origin_corner_xz_m,
                      internal_conductance_m2_s=receiver_conductance_m2_s,
                      boundary_conductance_m2_s=receiver_conductance_m2_s)
    if np.any(owner[tuple(bay.explicit_open_faces[:,2:].T)]):
        raise ValueError("external sea faces cannot point into owned terminal/channel")
    raw = np.asarray(port_faces)
    if raw.ndim != 2 or raw.shape[1] != 4 or not len(raw) or not np.isfinite(raw).all() or not np.array_equal(raw,raw.astype(int)):
        raise ValueError("explicit integer terminal-to-receiver D4 ports required")
    ports = raw.astype(int)
    lookup = {tuple(cell):i for i,cell in enumerate(rc)}
    part_indices, receiver_indices = [], []
    if len(np.unique(ports,axis=0)) != len(ports):
        raise ValueError("duplicate port face")
    for r,c,rr,cc in ports:
        if ((r,c) not in lookup or abs(r-rr)+abs(c-cc) != 1
                or not (0 <= rr < bed.shape[0] and 0 <= cc < bed.shape[1])
                or not bay.domain[rr,cc]):
            raise ValueError("port lacks actual owned-part/native receiver D4 support")
        part_indices.append(lookup[r,c])
        receiver_indices.append(int(bay.node_index[rr,cc])+1)
    widths=np.asarray(port_width_m,dtype=float)
    distances=np.asarray(port_distance_m,dtype=float)
    if (widths.shape!=(len(ports),) or distances.shape!=widths.shape
            or not np.isfinite(widths).all() or not np.isfinite(distances).all()
            or np.any(widths<=0) or np.any(widths>spacing_m) or np.any(distances<=0)):
        raise ValueError("explicit positive actual subface widths/distances required")
    g = bay.geometry
    ni = len(g.left)
    port_ids = np.arange(ni,ni+len(ports),dtype=int)
    geometry = Geometry(
        _readonly(np.r_[area.sum(),g.area_m2]),
        _readonly(np.r_[actual_bed.min(),g.floor_m]),
        _readonly(np.r_[g.left+1,np.zeros(len(ports),int)]),
        _readonly(np.r_[g.right+1,receiver_indices]),
        _readonly(np.r_[g.conductance_m2_s,np.zeros(len(ports))]),
        _readonly(g.boundary_cell+1),g.boundary_conductance_m2_s,
        porosity=material.porosity, river_faces=_readonly(port_ids),
        river_width_m=_readonly(widths),
        river_distance_m=_readonly(distances), river_roughness=roughness)
    water = np.r_[np.maximum(initial_terminal_stage_m-actual_bed,0.)@area,bay.initial_water_m3]
    if initial_terminal_stage_m > upstream_stage_limit_m:
        raise ValueError("unsupported upstream head at initialization")
    def receiver_stock(value):
        a = np.zeros(len(bay.node_rc)) if value is None else np.asarray(value,dtype=float)
        if a.shape != (len(bay.node_rc),) or not np.isfinite(a).all() or np.any(a < 0):
            raise ValueError("receiver stock shape/range")
        return a
    mobile = np.r_[parts[:,4].sum(),receiver_stock(receiver_mobile_solid_m3)]
    stranded = np.r_[parts[:,5].sum(),receiver_stock(receiver_stranded_solid_m3)]
    identity = dict(algorithm=ALGORITHM, bay=json.loads(bay.identity_json),
        sea_boundary_numerics=IMPLICIT_BOUNDARY_IDENTITY if implicit_sea_boundary else "legacy-explicit-cap-v1",
        sea_time_integrator=sea_time_integrator,
        time_integration_roles="original sinusoid endpoint chord ramp; all active internal and sea frozen secants joint; source at segment end; original settling; net-face integral direction/initial-donor/crest limited actual",
        parts=_digest(parts), terminal_base=_digest(base), ports=_digest(ports),
        port_width_m=widths.tolist(),port_distance_m=distances.tolist(),
        terminal_length_m=terminal_length_m,terminal_width_m=terminal_width_m,roughness=roughness,
        forcing=asdict(forcing), material=asdict(material),cadence_s=cadence_s,start_time_s=start_time_s,
        upstream_stage_limit_m=upstream_stage_limit_m if head_boundary_mode=="snapshot-diagnostic" else None,
        upstream_head_role=head_boundary_mode,
        live_head_rule="per common step actual upstream cut head; check all finite operator states; no reverse across upstream cut",
        initial_water=_digest(water),
        initial_mobile=_digest(mobile),initial_stranded=_digest(stranded),
        stock_policy="original BED held; initial active zero; stranded held separately; new deposits active",
        port_policy="only explicitly listed D4 ports; other owned boundaries closed diagnostic",
        terminal_water="declared initial V(saved stage); not inherited channel water inventory")
    if source_timing is not None:
        # Identity change is registered only when the opt-in timing is chosen;
        # the default path keeps the exact pre-existing identity bytes.
        identity["source_timing"] = {
            "identity": SOURCE_TIMING_IDENTITY,
            "role": "interval-average source added to the ramp exponential augmented RHS constant only, at the same cadence as the trial",
            "actual_water": "unchanged: still one end-of-step entry; donor/crest limits and mobile/concentration/settling order unchanged",
            "not_second_order": "not a certified complete water-sediment second-order scheme",
        }
    text = _json(identity)
    fractions=np.zeros(bed.shape)
    fractions[tuple(rc.T)]=parts[:,2]
    return ReceiverGeometry(geometry,_readonly(actual_bed),_readonly(area),_readonly(rc),
        _readonly(parts[:,3]),_readonly(bed[bay.domain]),_readonly(stranded),bay.node_rc,
        bay.explicit_open_faces,_readonly(ports),_readonly(port_ids),_readonly(part_indices,int),
        bay.boundary_crest_m,forcing,material,float(cadence_s),float(upstream_stage_limit_m),
        _readonly(water),_readonly(mobile),float(start_time_s),text,
        hashlib.sha256(text.encode()).hexdigest(),_readonly(parts),
        tuple((int(row[0]),int(row[1])) for row in parts),_readonly(fractions),
        _readonly(fractions>0),_readonly(bay.domain),_readonly((fractions>0)&(fractions<1)),
        head_boundary_mode,implicit_sea_boundary,sea_time_integrator,source_timing)


def start_receiver(prepared):
    p = prepared
    water = p.initial_water_m3.copy()
    return ReceiverRun(State(p.start_time_s,water,np.zeros_like(water),p.initial_mobile_solid_m3.copy()),
        p.identity_sha256,0,(),*(np.zeros(len(p.port_indices)) for _ in range(4)),
        p.initial_stranded_solid_m3.copy())


def receiver_stages(prepared, run):
    p,g,s = prepared,prepared.geometry,run.state
    shift = s.bed_solid_m3/((1-g.porosity)*g.area_m2)
    stage = g.floor_m+shift+s.water_m3/g.area_m2
    order = np.argsort(p.terminal_part_bed_m,kind="stable")
    h,wet_area = volume_stage(p.terminal_part_bed_m[order][None,:],
        p.terminal_part_area_m2[order][None,:],s.water_m3[:1],shift[:1])
    stage[0] = h[0]
    storage = g.area_m2.copy()
    storage[0] = wet_area[0]
    return stage,storage,shift


def _validate_run(p,run):
    if run.identity_sha256 != p.identity_sha256:
        raise ValueError("receiver source/owner/frame/port/forcing/material/cadence identity")
    n = len(p.geometry.area_m2)
    for name in ("water_m3","bed_solid_m3","mobile_solid_m3"):
        a = getattr(run.state,name)
        if a.shape != (n,) or not np.isfinite(a).all() or np.any(a < 0):
            raise ValueError("receiver stock shape/nonnegative")
    for value in vars(run.state).values():
        if not np.isfinite(value).all():
            raise ValueError("nonfinite state")
    if (run.completed_steps != len(run.consumed_ids) or len(set(run.consumed_ids)) != len(run.consumed_ids)
            or not np.isclose(run.state.time_s,p.start_time_s+run.completed_steps*p.cadence_s,rtol=0,atol=1e-6)
            or not np.array_equal(run.stranded_solid_m3,p.initial_stranded_solid_m3)):
        raise ValueError("receiver receipt/clock/held stranded mismatch")
    for name in ("port_water_positive_m3","port_water_negative_m3","port_solid_positive_m3","port_solid_negative_m3"):
        a=getattr(run,name)
        if a.shape != (len(p.port_indices),) or not np.isfinite(a).all() or np.any(a<0):
            raise ValueError("port ledger shape/range")


def advance_trial(prepared,run,*,input_id,start_time_s,water_m3,solid_m3,
                  upstream_stage_limit_m=None):
    """Pure trial: return a new run/report; caller commits by replacing its run.

    One nonnegative supply enters terminal node0. There is NO old mouth Q or
    receiver source in this API. Port exchange is solved once as internal flow.
    The bound saved upstream head is a diagnostic ceiling, not a return sink.
    """
    p,g=prepared,prepared.geometry
    _validate_run(p,run)
    if (not isinstance(input_id,str) or not input_id or input_id in run.consumed_ids
            or start_time_s != run.state.time_s or not np.isfinite([water_m3,solid_m3]).all()
            or min(water_m3,solid_m3)<0 or (water_m3==0 and solid_m3>0)):
        raise ValueError("invalid/duplicate source receipt or physical sequence")
    if p.head_boundary_mode=="live-upstream-cut" and upstream_stage_limit_m is None:
        raise ValueError("live upstream cut requires actual per-step upstream head")
    limit=p.upstream_stage_limit_m if upstream_stage_limit_m is None else float(upstream_stage_limit_m)
    if not np.isfinite(limit):
        raise ValueError("finite actual upstream head required")
    stage,storage,shift=receiver_stages(p,run)
    checked_heads=[]
    def guard(h,s,water):
        cap=np.maximum(limit-(p.terminal_part_bed_m+s[0]),0.)@p.terminal_part_area_m2
        checked_heads.append(float(h[0]))
        if h[0]>limit or water>cap:
            raise ValueError("unsupported upstream backwater/head-volume boundary")
    trial=copy.deepcopy(run)
    guard(stage,shift,run.state.water_m3[0])
    original_midpoint=float(p.forcing.stage(run.state.time_s+p.cadence_s/2))
    endpoints=None if p.sea_time_integrator is None else np.array([
        float(p.forcing.stage(run.state.time_s)),float(p.forcing.stage(run.state.time_s+p.cadence_s))])
    sea=original_midpoint if endpoints is None else float(endpoints.mean())
    # Actual port crest is the owned footprint part touching that exact D4 face.
    current_bed=g.floor_m+shift
    crest=np.maximum(current_bed[g.left],current_bed[g.right])
    crest[p.port_indices]=np.maximum(p.terminal_part_bed_m[p.port_inside_part]+shift[0],
                                     current_bed[g.right[p.port_indices]])
    offset=crest-np.maximum(current_bed[g.left],current_bed[g.right])
    bc=g.boundary_cell
    boundary_crest=np.maximum(p.boundary_crest_m,current_bed[bc])
    head=stage[bc]-sea
    wet_head=np.maximum(stage[bc],boundary_crest)-np.maximum(sea,boundary_crest)
    conductance=np.divide(g.boundary_conductance_m2_s*wet_head,head,
                         out=np.zeros_like(head),where=head!=0)
    demand=np.bincount(bc,weights=np.maximum(conductance*head,0.)*p.cadence_s,
                       minlength=len(stage))
    available_boundary=np.maximum(stage[bc]-boundary_crest,0.)*g.area_m2[bc]
    share=np.divide(available_boundary,demand[bc],out=np.ones_like(head),where=demand[bc]>0)
    conductance[wet_head>0]*=np.minimum(share[wet_head>0],1.)
    runtime=replace(g,boundary_conductance_m2_s=conductance)
    def available(donor,c):
        result=np.maximum(stage[donor]-c,0.)*g.area_m2[donor]
        term=donor==0
        for j in np.flatnonzero(term):
            below=np.maximum(c[j]-(p.terminal_part_bed_m+shift[0]),0.)@p.terminal_part_area_m2
            result[j]=max(run.state.water_m3[0]-below,0.)
        return result
    # Opt-in interval-average supply timing: only the ramp constant column sees
    # this step's own source rate. Actual water/mobile accounting is unchanged.
    result=step(runtime,trial.state,p.cadence_s,sea,0,water_m3/p.cadence_s,
        solid_m3/p.cadence_s,material=p.material,stage_override=stage,storage_area=storage,
        crest_available=available,face_crest_offset=offset,
        implicit_boundary_faces=np.arange(len(bc),dtype=np.int64) if p.implicit_sea_boundary else None,
        time_integrator=p.sea_time_integrator,sea_stage_endpoints_m=endpoints,
        source_timing=p.source_timing)
    # Check the actual finite operator states, not merely end-of-step head.
    # Water transfer is linear between these states with frozen secants; source
    # is added afterward, then zero-erosion deposition raises the bed.
    signed=result["internal_water_m3"]
    donor=np.where(signed>=0,g.left,g.right)
    receiver=np.where(signed>=0,g.right,g.left)
    outgoing=np.bincount(donor,weights=np.abs(signed),minlength=len(stage))
    outgoing+=np.bincount(g.boundary_cell,weights=np.maximum(result["boundary_water_m3"],0),minlength=len(stage))
    incoming=np.bincount(receiver,weights=np.abs(signed),minlength=len(stage))
    incoming+=np.bincount(g.boundary_cell,weights=np.maximum(-result["boundary_water_m3"],0),minlength=len(stage))
    exchange_water=(run.state.water_m3-outgoing)+incoming
    for volume in (exchange_water[0],trial.state.water_m3[0]):
        intermediate=copy.deepcopy(run)
        intermediate.state.water_m3[0]=volume
        h,_,s=receiver_stages(p,intermediate)
        guard(h,s,volume)
    h,_,s=receiver_stages(p,trial)
    guard(h,s,trial.state.water_m3[0])
    qw=result["internal_water_m3"][p.port_indices]
    qs=result["internal_solid_m3"][p.port_indices]
    trial=replace(trial,completed_steps=run.completed_steps+1,consumed_ids=run.consumed_ids+(input_id,),
        port_water_positive_m3=run.port_water_positive_m3+np.maximum(qw,0),
        port_water_negative_m3=run.port_water_negative_m3+np.maximum(-qw,0),
        port_solid_positive_m3=run.port_solid_positive_m3+np.maximum(qs,0),
        port_solid_negative_m3=run.port_solid_negative_m3+np.maximum(-qs,0))
    _validate_run(p,trial)
    residual=float(trial.state.water_m3.sum()-p.initial_water_m3.sum()-trial.state.source_water_m3
                   -trial.state.sea_water_in_m3+trial.state.sea_water_out_m3)
    solid_residual=float(trial.state.bed_solid_m3.sum()+trial.state.mobile_solid_m3.sum()
        +trial.state.sea_solid_out_m3-p.initial_mobile_solid_m3.sum()-trial.state.source_solid_m3)
    if abs(residual)>max(1e-5,float(p.initial_water_m3.sum())*1e-12):
        raise ValueError("water budget")
    if abs(solid_residual)>max(1e-8,float(p.initial_mobile_solid_m3.sum()+trial.state.source_solid_m3)*1e-12):
        raise ValueError("solid budget")
    return trial,dict(input_id=input_id,start_s=start_time_s,end_s=trial.state.time_s,
        source_water_m3=water_m3,source_solid_m3=solid_m3,port_water_m3=qw.copy(),
        port_solid_m3=qs.copy(),water_residual_m3=residual,solid_residual_m3=solid_residual,
        held_geological_solid_m3=float(p.held_geological_solid_m3.sum()),
        held_stranded_solid_m3=float(trial.stranded_solid_m3.sum()),
        terminal_mobile_model="well-mixed lumped inventory; area-weight part projection is internal redistribution, not erosion/source",
        terminal_stage_m=float(h[0]),maximum_terminal_stage_m=max(checked_heads),
        checked_terminal_heads_m=checked_heads,upstream_stage_limit_m=limit,
        head_boundary_mode=p.head_boundary_mode,
        extremum_scope="initial,post-exchange,post-source,post-deposition operator states; not continuous exponential trajectory extrema",
        time_integration=result.get("time_integration"),sea_sinusoid_midpoint_m=original_midpoint,
        sea_advancing_midpoint_m=sea,sea_ramp_midpoint_error_m=sea-original_midpoint)


def save_receiver_checkpoint(path,prepared,run):
    _validate_run(prepared,run)
    payload={name:np.asarray(value) for name,value in vars(run.state).items()}
    for name in ("port_water_positive_m3","port_water_negative_m3","port_solid_positive_m3","port_solid_negative_m3","stranded_solid_m3"):
        payload[name]=getattr(run,name)
    payload["metadata"]=np.array(_json(dict(schema=SCHEMA,identity=json.loads(prepared.identity_json),
        identity_sha256=prepared.identity_sha256,completed_steps=run.completed_steps,consumed_ids=run.consumed_ids)))
    path=Path(path)
    with tempfile.NamedTemporaryFile(dir=path.parent,suffix=".npz",delete=False) as stream:
        temp=Path(stream.name)
        np.savez_compressed(stream,**payload)
    try:
        temp.replace(path)
    finally:
        temp.unlink(missing_ok=True)


def load_receiver_checkpoint(path,prepared):
    with np.load(path,allow_pickle=False) as data:
        meta=json.loads(str(data["metadata"]))
        if (meta["schema"]!=SCHEMA or meta["identity_sha256"]!=prepared.identity_sha256
                or meta["identity"]!=json.loads(prepared.identity_json)):
            raise ValueError("checkpoint source/owner/frame/port/forcing/material/cadence identity")
        state=State(**{k:data[k].copy() if data[k].ndim else float(data[k]) for k in State.__dataclass_fields__})
        run=ReceiverRun(state,prepared.identity_sha256,meta["completed_steps"],tuple(meta["consumed_ids"]),
            *(data[k].copy() for k in ("port_water_positive_m3","port_water_negative_m3",
              "port_solid_positive_m3","port_solid_negative_m3","stranded_solid_m3")))
    _validate_run(prepared,run)
    return run


def _prepare_node20(product_directory,checkpoint_npz=None,checkpoint_json=None,*,material,
                    event_state=None,event_progress=None,forcing=None,cadence_s=None):
    """Read-only diagnostic initialization from one explicit saved t=600 snapshot.

    No hydraulic solve or event advance. The saved finite water was never in the
    river checkpoint: terminal V(saved head) and receiver H(t) are declared new
    initial water, not a continuation claim. Full current exterior BED is held.
    """
    from .coastal_delta_routes import node_control_length,route_metrics
    product=Path(product_directory)
    manifest=json.loads((product/"manifest.json").read_text(encoding="utf8"))
    live=event_state is not None
    if live:
        progress=copy.deepcopy(event_progress)
        base=event_state.base_bed_m.copy();porosity=event_state.porosity.copy()
        bed=event_state.bed_m.copy();mobile=event_state.mobile_solid_m3.copy()
        stranded=event_state.stranded_solid_m3.copy();valid=event_state.valid_mask.copy()
        meta=dict(spacing_m=event_state.spacing_m,time_s=event_state.time_s,
                  origin_xz_m=event_state.origin_xz_m)
        if forcing is None or cadence_s is None:
            raise ValueError("live event requires explicit absolute forcing and cadence")
    else:
        checkpoint_npz,checkpoint_json=Path(checkpoint_npz),Path(checkpoint_json)
        progress=json.loads(checkpoint_json.read_text(encoding="utf8"))
        with np.load(checkpoint_npz,allow_pickle=False) as data:
            meta=json.loads(str(data["metadata"]))
            base=data["base_bed_m"].copy();porosity=data["porosity"].copy()
            bed=base+data["bed_solid_m3"]/(30.**2*(1-porosity))
            mobile=data["mobile_solid_m3"].copy();stranded=data["stranded_solid_m3"].copy()
            valid=data["valid_mask"].copy()
        if meta["time_s"]!=600.:
            raise ValueError("saved diagnostic requires t600 source")
        if progress.get("state_sha256")!=hashlib.sha256(checkpoint_npz.read_bytes()).hexdigest():
            raise ValueError("saved progress/checkpoint binding mismatch")
        forcing=TideForcing(0.,1.,44714.16);cadence_s=44714.16/16384
    expected_origin=(manifest["site"]["v0_m"]+15.,manifest["site"]["u0_m"]+15.)
    if tuple(meta["origin_xz_m"])!=expected_origin:
        raise ValueError("source local frame centre/corner mismatch")
    if (manifest["site"]["spacing_m"]!=30. or meta["spacing_m"]!=30.
            or not np.all(porosity[valid]==.4)):
        raise ValueError("node20 requires explicit 30m/porosity source")
    owner=np.zeros(bed.shape,bool)
    for row in progress["integrated"]["owner_cells"]:
        owner[tuple(row[:2])]=True
    domain=np.zeros(bed.shape,bool)
    domain[701:725,844:866]=True
    domain &= valid & (bed<1.) & ~owner
    sea_faces=[]
    for r,c in np.argwhere(domain):
        for dr,dc in ((-1,0),(1,0),(0,-1),(0,1)):
            rr,cc=r+dr,c+dc
            if (0<=rr<bed.shape[0] and 0<=cc<bed.shape[1] and valid[rr,cc]
                    and not domain[rr,cc] and not owner[rr,cc]
                    and max(bed[r,c],bed[rr,cc])<1.):
                sea_faces.append([int(r),int(c),int(rr),int(cc)])
    if int(domain.sum())!=397 or len(sea_faces)!=67:
        raise ValueError("actual t600 domain differs from frozen candidate count")
    node=(713,856)
    parts=np.asarray(next(x[2] for x in progress["node_footprints"] if tuple(x[:2])==node))
    rc=parts[:,:2].astype(int)
    section=next(x for x in progress["hydraulic_sections"]["nodes"] if tuple(x[:2])==node)
    h=next(x[2] for x in progress["river_hydraulics"]["nodes"] if tuple(x[:2])==node)
    upstream=(702,871)
    upstream_h=next(x[2] for x in progress["river_hydraulics"]["nodes"] if tuple(x[:2])==upstream)
    site=manifest["site"]
    files=[product/"manifest.json",product/"bed_dem_float64.npy",product/"channel_graph.json"]
    if not live:files.extend([checkpoint_npz,checkpoint_json])
    identity=dict(files={str(f):hashlib.sha256(f.read_bytes()).hexdigest() for f in files},
        prepared_time_s=meta["time_s"],initialization_mode="live-event-new-water" if live else "t600-snapshot-diagnostic",
        actual_bed_sha256=_digest(bed),actual_mobile_sha256=_digest(mobile),actual_stranded_sha256=_digest(stranded),
        owner_geometry_sha256=hashlib.sha256(_json(progress["node_footprints"]).encode()).hexdigest(),
        site=site,td_source=manifest["td_source"],
        world_seed=manifest["world_seed"],source_world_seed=manifest["source_world_seed"],
        mouth_source_node=20,terminal_account=list(node),upstream_account=list(upstream),
        upstream_head_role="per-step live upstream cut head mandatory" if live else "fixed saved t600 head diagnostic ceiling; not a prescribed tailwater",
        river_initial_water="declared V(saved steady stage), not previously evolved channel stock",
        receiver_initial_water="fresh sea-connected H(absolute prepared time) initialization, not inherited bay inventory",
        frame="source[row_u,col_v]; local X=v,Z=u; corner vs centre explicit",
        other_terminal_faces="subdiv4 reconstructed positive-aperture faces open; zero-aperture/native owner-touch remainder closed")
    ports,port_widths,port_distances,witness=replay_terminal_apertures(
        progress,json.loads((product/"channel_graph.json").read_text(encoding="utf8")),
        valid,domain,base.shape,meta["origin_xz_m"],30.)
    identity["subcell_port_witness"]=witness
    p=prepare_receiver(bed,valid,domain,owner,sea_faces,parts,base[tuple(rc.T)],ports,spacing_m=30.,origin_corner_xz_m=(site["v0_m"],site["u0_m"]),
        terminal_length_m=node_control_length(progress,node,30.,route_metrics(progress,30.)),
        terminal_width_m=section[3],roughness=section[5],initial_terminal_stage_m=h,
        forcing=forcing,material=material,cadence_s=cadence_s,
        start_time_s=meta["time_s"],upstream_stage_limit_m=upstream_h,source_identity=identity,
        head_boundary_mode="live-upstream-cut" if live else "snapshot-diagnostic",
        port_width_m=port_widths,port_distance_m=port_distances,
        receiver_mobile_solid_m3=mobile[domain],receiver_stranded_solid_m3=stranded[domain])
    full_interfaces=[]
    for i,(r,c) in enumerate(rc):
        for dr,dc in ((-1,0),(1,0),(0,-1),(0,1)):
            rr,cc=r+dr,c+dc
            if 0<=rr<bed.shape[0] and 0<=cc<bed.shape[1] and domain[rr,cc]:
                full_interfaces.append([int(r),int(c),int(rr),int(cc)])
    diagnostic=dict(terminal_parts=len(parts),terminal_area_m2=float(p.terminal_part_area_m2.sum()),
        terminal_length_m=json.loads(p.identity_json)["terminal_length_m"],receiver_nodes=len(p.receiver_rc),
        sea_faces=sea_faces,port_faces=p.port_faces.tolist(),port_width_m=port_widths,
        port_distance_m=port_distances,subcell_witness=witness,
        closed_terminal_receiver_faces=[f for f in full_interfaces if f not in p.port_faces.tolist()],
        upstream_head_m=upstream_h,initial_terminal_stage_m=h,absolute_start_s=meta["time_s"],
        terminal_held_geological_solid_m3=float(p.held_geological_solid_m3.sum()),
        initial_active_solid_m3=0.,terminal_mobile_solid_m3=float(parts[:,4].sum()),
        terminal_stranded_solid_m3=float(parts[:,5].sum()),
        declared_initial_terminal_water_m3=float(p.initial_water_m3[0]),
        declared_initial_receiver_water_m3=float(p.initial_water_m3[1:].sum()),
        source=identity,identity_sha256=p.identity_sha256)
    return p,diagnostic


def replay_terminal_apertures(progress,source_graph,valid,receiver_domain,shape,
                              origin_center_xz_m,spacing_m):
    """Read-only local replay of _ownership's exact subdiv4 winner rule.

    Uses _accounts' original source widths, NOT feedback hydraulic widths.
    Fractions alone cannot identify apertures. Every T cell count must match
    its saved footprint before returning boundary subface lengths.
    """
    from types import SimpleNamespace
    from .delta_network_coupling import _accounts
    state=SimpleNamespace(base_bed_m=np.empty(shape,dtype=np.uint8),valid_mask=valid,
                          origin_xz_m=origin_center_xz_m,spacing_m=spacing_m)
    routes,points,widths=_accounts(source_graph,state,1200.,15.,control_cell_search_m=30.)
    if [[list(n) for n in path] for path in routes]!=progress["routes"]:
        raise ValueError("source account replay differs from saved routes")
    saved_points={tuple(row[:2]):np.asarray(row[2:]) for row in progress["route_geometry"]["nodes"]}
    if any(not np.array_equal(points[n],saved_points[n]) for n in points):
        raise ValueError("source account replay moved a point")
    terminal=(713,856)
    parts=next(row[2] for row in progress["node_footprints"] if tuple(row[:2])==terminal)
    rc=np.asarray(parts)[:,:2].astype(int)
    r0,c0=rc.min(axis=0)-1
    r1,c1=rc.max(axis=0)+2
    sub=4;dx=spacing_m;origin=np.asarray(origin_center_xz_m)
    xs=origin[0]+(c0-.5+(np.arange((c1-c0)*sub)+.5)/sub)*dx
    zs=origin[1]+(r0-.5+(np.arange((r1-r0)*sub)+.5)/sub)*dx
    x,z=xs[None,:],zs[:,None]
    best=np.full((len(zs),len(xs)),np.inf)
    winner=np.full(best.shape,-1,int)
    nodes=sorted(points);ids={n:i for i,n in enumerate(nodes)}
    edges=sorted({(a,b) for route in routes for a,b in zip(route,route[1:])})
    ties=0
    for a,b in edges:
        pa,pb=np.asarray(points[a]),np.asarray(points[b]);vector=pb-pa
        t=np.clip(((x-pa[0])*vector[0]+(z-pa[1])*vector[1])/(vector@vector),0.,1.)
        ratio=np.hypot(x-pa[0]-t*vector[0],z-pa[1]-t*vector[1])*2/(widths[a]*(1-t)+widths[b]*t)
        own=np.where(t<.5,ids[a],ids[b])
        ties+=int(np.count_nonzero((ratio<=1)&(ratio==best)&(winner!=own)))
        take=(ratio<=1)&(ratio<best)
        best[take]=ratio[take];winner[take]=own[take]
    expected={tuple(row[:2]):row[2] for row in parts}
    found={}
    for r in range(r0,r1):
        for c in range(c0,c1):
            count=int(np.count_nonzero(winner[(r-r0)*sub:(r-r0+1)*sub,
                                               (c-c0)*sub:(c-c0+1)*sub]==ids[terminal]))
            if count:found[r,c]=count/sub**2
    if found!=expected:
        raise ValueError("subdiv4 owner replay differs from saved terminal fractions")
    ports,width_values,distances=[],[],[]
    zero=[]
    subface_records=[]
    for r,c in sorted(expected):
        tile=winner[(r-r0)*sub:(r-r0+1)*sub,(c-c0)*sub:(c-c0+1)*sub]
        for dr,dc in ((-1,0),(1,0),(0,-1),(0,1)):
            rr,cc=r+dr,c+dc
            if not receiver_domain[rr,cc]:continue
            edge=tile[0,:] if dr==-1 else tile[-1,:] if dr==1 else tile[:,0] if dc==-1 else tile[:,-1]
            active=np.flatnonzero(edge==ids[terminal])
            face=[int(r),int(c),int(rr),int(cc)]
            if not len(active):zero.append(face);continue
            midpoint=origin+np.array([(c+cc)/2,(r+rr)/2])*dx
            receiver_center=origin+np.array([cc,rr])*dx
            paths=[]
            coordinates=[]
            for index in active:
                offset=(-.5+(index+.5)/sub)*dx
                point=midpoint+np.array([offset,0.] if dr else [0.,offset])
                coordinates.append(point.tolist())
                paths.append(np.linalg.norm(np.asarray(points[terminal])-point)+
                             np.linalg.norm(receiver_center-point))
            ports.append(face);width_values.append(float(len(active)*dx/sub))
            distances.append(float(np.mean(paths)))
            subface_records.append(dict(face=face,subface_indices=active.tolist(),
                subface_midpoint_model_xz_m=coordinates,subface_width_m=dx/sub,
                owner_node=list(terminal),aperture_m=width_values[-1],distance_m=distances[-1]))
    if not ports:raise ValueError("no positive reconstructed terminal aperture")
    witness=dict(method="original-source-_accounts-and-local-_ownership-subdiv4-rule",
        terminal_fraction_cells_matched=len(found),winner_sha256=_digest(winner),
        terminal_fraction_matches=[dict(cell=list(cell),saved=expected[cell],replayed=found[cell]) for cell in sorted(found)],
        subface_records=subface_records,
        original_geometry_widths_sha256=hashlib.sha256(_json([[*n,widths[n]] for n in sorted(widths)]).encode()).hexdigest(),
        replay_parameters=dict(subdivisions=4,control_spacing_m=1200.,geometry_tolerance_m=15.,control_cell_search_m=30.),
        lexicographic_tie_samples=ties,tie_policy="strict ratio<best; original sorted edge wins",
        aperture_unit_m=dx/sub,total_aperture_m=float(sum(width_values)),
        zero_aperture_native_faces=zero,
        port_distance_rule="mean(source T point to each active subface midpoint + midpoint to receiver centre); excludes U-to-T edge",
        hydraulic_width_role="replayed boundary aperture, not area fraction*spacing or saved full terminal width",
        sampling_limit="subdiv4 discrete shared-face witness, not continuous/surveyed aperture")
    return ports,width_values,distances,witness


def project_receiver(prepared,run,*,baseline_run=None):
    """Return canonical part authority and grid MIRROR deltas, never mutate.

    Deltas are relative to baseline_run (default freshly prepared initial run).
    The event must apply them ONCE to its matching grid mirror, replace T parts
    by terminal_parts and prevent ChannelInventory/marine rewriting this owner.
    Mirror deltas are not additional source/export terms in the physical budget.
    """
    p=prepared
    _validate_run(p,run)
    baseline=start_receiver(p) if baseline_run is None else baseline_run
    _validate_run(p,baseline)
    if (baseline.completed_steps>run.completed_steps or baseline.state.time_s>run.state.time_s
            or run.consumed_ids[:len(baseline.consumed_ids)]!=baseline.consumed_ids):
        raise ValueError("projection baseline must be an earlier matching receipt prefix")
    area=p.terminal_part_area_m2
    def distribute(total):
        values=total*(area/area.sum())
        # One residual allocation to largest actual part, not N duplicated stocks.
        j=int(np.argmax(area))
        values[j]+=total-float(values.sum())
        if np.any(values<0):
            raise ArithmeticError("part projection produced negative allocation")
        return values
    def parts_for(r):
        rows=p.terminal_parts.copy()
        rows[:,3]=p.held_geological_solid_m3+distribute(float(r.state.bed_solid_m3[0]))
        rows[:,4]=distribute(float(r.state.mobile_solid_m3[0]))
        # Held stranded uses the original exact per-part stock, not area shares.
        rows[:,5]=p.terminal_parts[:,5]
        return rows
    now,old=parts_for(run),parts_for(baseline)
    # Initial mobile partition is authority as originally saved, even though a
    # stepped well-mixed aggregate is projected by owned area.
    if baseline.completed_steps==0:
        old[:,4]=p.terminal_parts[:,4]
    if run.completed_steps==0:
        now[:,4]=p.terminal_parts[:,4]
    deltas={k:np.zeros(p.receiver_owner_mask.shape) for k in
            ("bed_solid_m3","mobile_solid_m3","stranded_solid_m3")}
    pr,pc=p.terminal_part_rc.T
    rr,cc=p.receiver_rc.T
    for index,key in enumerate(deltas):
        np.add.at(deltas[key],(pr,pc),now[:,index+3]-old[:,index+3])
        if key=="stranded_solid_m3":
            deltas[key][rr,cc]=run.stranded_solid_m3[1:]-baseline.stranded_solid_m3[1:]
        else:
            deltas[key][rr,cc]=getattr(run.state,key)[1:]-getattr(baseline.state,key)[1:]
    stage,_,shift=receiver_stages(p,run)
    # Original held part beds plus the explicitly partitioned NEW active stock.
    projected_bed=p.terminal_part_bed_m+(now[:,3]-p.held_geological_solid_m3)/(
        area*(1-p.material.porosity))
    projected_volume=float(np.maximum(stage[0]-projected_bed,0.)@area)
    if abs(projected_volume-run.state.water_m3[0])>max(1e-8,run.state.water_m3[0]*1e-12):
        raise ArithmeticError("projected actual-part V(H) differs from signed authority")
    section_bed=float(projected_bed@area/area.sum())
    return dict(schema="signed-terminal-grid-mirror-v1",terminal_part_keys=p.terminal_part_keys,
        terminal_parts=now.tolist(),grid_delta=deltas,
        terminal_stage_m=float(stage[0]),terminal_section_bed_m=section_bed,
        terminal_volume_m3=float(run.state.water_m3[0]),projected_terminal_volume_m3=projected_volume,
        receiver_owner_mask=p.receiver_owner_mask.copy(),terminal_fraction=p.terminal_fraction.copy(),
        terminal_owner_mask=p.terminal_owner_mask.copy(),partial_held_mask=p.partial_held_mask.copy(),
        baseline_steps=baseline.completed_steps,target_steps=run.completed_steps,
        baseline_time_s=baseline.state.time_s,target_time_s=run.state.time_s,
        mirror_transfer_id=(p.identity_sha256,baseline.completed_steps,run.completed_steps),
        terminal_mobile_model="well-mixed lumped; projection redistribution is internal not erosion/source",
        semantics="signed State sole authority; grid delta relative to matching baseline is mirror only, apply once")


def prepare_saved_node20(product_directory,checkpoint_npz,checkpoint_json,*,material):
    """Explicit t600 saved diagnostic, not a live coupled continuation."""
    return _prepare_node20(product_directory,checkpoint_npz,checkpoint_json,material=material)


def prepare_event_receiver(state,progress,product_directory,*,forcing,material,cadence_s):
    """Pure current-time preparation; live cut must supply H_U every trial.

    The caller must declare first-handoff initial water once. No event/solver is
    run here. Current grid/parts/source/frame and absolute clock are bound.
    """
    return _prepare_node20(product_directory,material=material,event_state=state,
        event_progress=progress,forcing=forcing,cadence_s=cadence_s)
