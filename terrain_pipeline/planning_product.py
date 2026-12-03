"""Read and write the fixed 12 km planning product."""
from hashlib import sha256
import json
import os
from pathlib import Path
import tempfile
from types import MappingProxyType

import numpy as np
from numba import njit

from .climate_forcing import MONTH_DAYS
from .drainage import accumulate_flow
from .planning_construction import _atomic_npz
from .planning_scheduler import array_sha, json_text, P, PET, RUNOFF
from .planning_climate import PlanningClimate, PLANNING_CLIMATE_VERSION

CATEGORY = "A"
VERSION = "terrain-planning-product-2"
GROUPS = ("terrain","climate","ledger")
REQUIRED = {
    "terrain": frozenset(("bed_m","land","core","receiver","order","area_m2","q_m3_s","node_x_m",
                          "node_z_m","basin_root","divide","inland","lake_stage_m","water_class",
                          "lake_records_json","mainstem_offsets","mainstem_nodes","mainstem_area_m2",
                          "mainstem_q_m3_s","mainstem_anchor_bed_m","monthly_discharge_m3_s")),
    "climate": frozenset((P,PET,RUNOFF,f"relaxed_{P}",f"relaxed_{PET}",f"relaxed_{RUNOFF}","land40")),
    "ledger": frozenset(("transfer_edges_xzxz","monthly_transfer_m3","ledger_m3","ledger_columns",
                          "transfer_nodes","cross_core_basin_ids","unclosed_basin_ids")),
}


def _check_membership(groups):
    if set(groups)!=set(GROUPS) or any(not members.issubset(groups[key]) for key,members in REQUIRED.items()):
        raise ValueError("Incomplete planning product")


@njit(cache=True)
def _root_and_donor(receiver,order,land,area,keys):
    root=np.full(land.size,-1,np.int64)
    best=np.full(land.size,-1,np.int64)
    for cell in order:
        if not land[cell]:
            continue
        dest=receiver[cell]
        root[cell]=cell if dest<0 or not land[dest] else root[dest]
        if dest>=0 and land[dest]:
            old=best[dest]
            if old<0 or area[cell]>area[old] or (area[cell]==area[old] and keys[cell]<keys[old]):
                best[dest]=cell
    return root,best


@njit(cache=True)
def _divides(indptr,indices,root):
    out=np.zeros(root.size,np.bool_)
    for i in range(root.size):
        if root[i]<0:
            continue
        for k in range(indptr[i],indptr[i+1]):
            j=indices[k]
            if root[j]>=0 and root[j]!=root[i]:
                out[i]=True
                break
    return out


def _mainstems(mesh,receiver,root,best,area,bed,q,min_area=1e10):
    pending=np.flatnonzero((root==np.arange(root.size))&(area>=min_area)).tolist()
    paths, offsets = [], [0]
    while pending:
        cell=pending.pop()
        while cell>=0:
            paths.append(cell)
            main=int(best[cell])
            candidates=mesh.indices[mesh.indptr[cell]:mesh.indptr[cell+1]]
            pending.extend(int(p) for p in candidates if p!=main and receiver[p]==cell
                           and root[p]>=0 and area[p]>=min_area)
            cell=main
        offsets.append(len(paths))
    nodes=np.asarray(paths,np.int64)
    return dict(mainstem_offsets=np.asarray(offsets,np.int64),mainstem_nodes=nodes,
                mainstem_area_m2=area[nodes],mainstem_q_m3_s=q[nodes],mainstem_anchor_bed_m=bed[nodes])


def _ledger(result,land,core,area_cell,spacing,origin,root,sinks):
    receiver,order=result["receiver"],result["order"]
    x,z=result["mesh"].node_x_m,result["mesh"].node_z_m
    land,core=land.ravel(),core.ravel()
    sampled_runoff = result.get("monthly_runoff_mm")
    if sampled_runoff is None:
        climate = PlanningClimate(result["climate_grid"], result["climate_relaxed"], {}, result["climate_id"],
                                  land40=result["climate_arrays"]["land40"])
        runoff = climate.at_points(RUNOFF, x, z, land=land)
    else:
        runoff = sampled_runoff.reshape(12, land.size)
    monthly = result.get("monthly_discharge_m3_s")
    reuse_monthly = monthly is not None
    if not reuse_monthly:
        monthly = np.empty((12, *result["bed"].shape))
    routed_donors=np.flatnonzero(land&(receiver>=0))
    recipients=receiver[routed_donors]
    across=land[recipients] & (core[routed_donors]!=core[recipients])
    src,dst=routed_donors[across],recipients[across]
    outgoing=core[src]
    sea=routed_donors[~land[recipients]&core[routed_donors]]
    sink_in=np.flatnonzero(core&land&(receiver<0)&sinks.ravel())
    fixed_edge=np.flatnonzero(core&land&(receiver<0)&~sinks.ravel())
    transfer=np.empty((12,len(src)))
    ledger=np.empty((12,6))
    support_terminal=np.empty(12)
    for m in range(12):
        local = np.where(land, runoff[m] * area_cell * .001, 0.)
        seconds = MONTH_DAYS[m] * 86400.
        if reuse_monthly:
            flow = monthly[m].ravel() * seconds
        else:
            flow = accumulate_flow(receiver, order, local)
            monthly[m] = flow.reshape(result["bed"].shape) / seconds
        transfer[m]=flow[src]
        total, imported, exported, ocean, internal, frame = (
            local[core].sum(),flow[src[~outgoing]].sum(),flow[src[outgoing]].sum(),
            flow[sea].sum(),flow[sink_in].sum(),flow[fixed_edge].sum())
        residual=total+imported-exported-ocean-internal-frame
        if abs(residual)>max(1e-3,total*2e-10):
            raise ValueError("Core monthly water ledger does not close")
        ledger[m]=(total,imported,exported,ocean,internal,residual)
        support_terminal[m]=frame
    # v6 directed integer grid-point pairs x,z,x,z with matching monthly volume.
    row,col=np.unravel_index(np.r_[src,dst],result["bed"].shape)
    x0,z0=np.rint(np.asarray(origin)/spacing).astype("i8")
    side=np.stack((col+x0,row+z0),axis=1)
    crossing=np.concatenate((side[:len(src)],side[len(src):]),axis=1)
    basin_ids=np.unique(root[core&land])
    outer_ids=np.unique(root[~core&land])
    crossed=np.intersect1d(basin_ids,outer_ids)
    edge=np.zeros(result["bed"].shape,bool)
    edge[[0,-1],:]=True
    edge[:,[0,-1]]=True
    unclosed=np.intersect1d(crossed,np.unique(root[edge.ravel()&land]))
    return dict(transfer_edges_xzxz=crossing,monthly_transfer_m3=transfer,ledger_m3=ledger,
                ledger_columns=np.asarray(["local","incoming","outgoing","marine","inland","residual"]),
                support_terminal_m3=support_terminal,
                transfer_nodes=np.column_stack((src,dst)),cross_core_basin_ids=crossed,
                unclosed_basin_ids=unclosed), monthly


def product_groups(result,land,core,spacing,origin):
    """Assemble product arrays from a completed planning run."""
    if not (result.get("complete") if result.get("mode") == "one_way" else result.get("converged")):
        raise ValueError("Incomplete terrain cannot be assembled as a planning product")
    mesh=result["mesh"]
    bed,receiver,order,area,q=(result[k] for k in ("bed","receiver","order","area","q"))
    root,best=_root_and_donor(receiver,order,land.ravel(),area.ravel(),result["route_keys"])
    divide=_divides(mesh.indptr,mesh.indices,root).reshape(land.shape)
    with np.load(result["sinks_path"],allow_pickle=False) as f:
        sinks,stage,classes,records=(f[k] for k in ("mask","lake_stage_m","water_class","records"))
    terrain=dict(bed_m=bed,land=land,core=core,receiver=receiver,order=order,area_m2=area,q_m3_s=q,
                 node_x_m=mesh.node_x_m,node_z_m=mesh.node_z_m,basin_root=root.reshape(land.shape),
                 divide=divide, inland=sinks,lake_stage_m=stage,water_class=classes,lake_records_json=records,
                 **_mainstems(mesh,receiver,root,best,area.ravel(),bed.ravel(),q.ravel()))
    terrain.update(result.get("basin_fields", {}))
    climate=dict(result["climate_arrays"],**{f"relaxed_{k}":v for k,v in result["climate_relaxed"].items()})
    ledger, monthly = _ledger(result, land, core, spacing**2, spacing, origin, root, sinks)
    terrain["monthly_discharge_m3_s"] = monthly
    return dict(terrain=terrain,climate=climate,ledger=ledger)


def _descriptor(array):
    a=np.asarray(array)
    if a.dtype.hasobject:
        raise TypeError("Planning products cannot contain object arrays")
    return dict(dtype=a.dtype.str,shape=list(a.shape),sha256=array_sha(a))


def write_planning_product(path, groups, metadata):
    path=Path(path)
    if path.exists():
        raise FileExistsError(f"Planning product already exists: {path}")
    path.parent.mkdir(parents=True,exist_ok=True)
    _check_membership(groups)
    staging=Path(tempfile.mkdtemp(prefix=f".{path.name}-",dir=path.parent))
    manifest=dict(format=VERSION,metadata=metadata,arrays={})
    for group in GROUPS:
        payload=groups[group]
        manifest["arrays"][group]={key:_descriptor(value) for key,value in payload.items()}
        _atomic_npz(staging/f"{group}.npz",**payload)
    manifest["identity"]=sha256(json_text(manifest).encode("utf8")).hexdigest()
    (staging/"manifest.json").write_text(json_text(manifest)+"\n",encoding="utf8")
    os.rename(staging,path)
    return manifest["identity"]


def read_planning_product(path, *, expected_identity=None, expected_seed=None, expected_k8_identity=None):
    """Cold read with verified archive membership, shapes, SHA and bound identities."""
    path=Path(path)
    manifest=json.loads((path/"manifest.json").read_text("utf8"))
    saved_id=manifest.pop("identity")
    if (manifest.get("format")!=VERSION or saved_id!=sha256(json_text(manifest).encode("utf8")).hexdigest()
            or (expected_identity is not None and saved_id!=expected_identity)):
        raise ValueError("Planning product manifest identity mismatch")
    metadata=manifest["metadata"]
    if (metadata.get("k8_version")!=PLANNING_CLIMATE_VERSION or not metadata.get("k8_identity")
            or (expected_k8_identity is not None and metadata["k8_identity"]!=expected_k8_identity)
            or (expected_seed is not None and metadata["seed"]!=expected_seed)):
        raise ValueError("Planning product seed or climate identity mismatch")
    _check_membership(manifest["arrays"])
    groups={}
    for name,spec in manifest["arrays"].items():
        payload={}
        with np.load(path/f"{name}.npz",allow_pickle=False) as f:
            if set(f.files)!=set(spec):
                raise ValueError(f"Planning product array list changed: {name}")
            for key,desc in spec.items():
                values=f[key]
                if _descriptor(values)!=desc:
                    raise ValueError(f"Planning array failed SHA/shape/dtype verification: {name}/{key}")
                values.flags.writeable=False
                payload[key]=values
        groups[name]=MappingProxyType(payload)
    return MappingProxyType(dict(**manifest,identity=saved_id)),MappingProxyType(groups)

