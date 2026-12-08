import numpy as np
import pytest
from numba import set_num_threads

from terrain_pipeline.planning_climate import PLANNING_CLIMATE_VERSION, PlanningClimate
from terrain_pipeline.planning_flow import annual_discharge
from terrain_pipeline.planning_product import (
    REQUIRED,
    product_groups,
    read_planning_product,
    write_planning_product,
)
from terrain_pipeline.planning_scheduler import (
    PET,
    RUNOFF,
    P,
    PlanningLoopConfig,
    run_coupled_planning,
)
from terrain_pipeline.pyramid_erosion import ErosionConfig
from terrain_pipeline.pyramid_time_steady import TimeSteadyConfig, solve_time_steady


def test_discharge_stops_at_inland_pit():
    land=np.ones((1,4),bool)
    a=annual_discharge(np.array([-1,0,1,2]),np.arange(4),np.full(land.shape,1000.),
                       land,31_536_000.,sinks=np.array([[0,0,1,0]],bool))
    np.testing.assert_array_equal(a,[[2.,1.,2.,1.]])


def small_grid():
    shape=(7,8)
    z,x=np.indices(shape)
    bed=(z+x).astype("f8")*19.
    land=np.ones(shape,dtype=bool)
    fixed=np.zeros(shape,dtype=bool)
    fixed[[0,-1],:]=True; fixed[:,[0,-1]]=True
    return bed, land, fixed


def test_effective_erosion_uniform_and_resume():
    set_num_threads(1)
    bed,land,fixed=small_grid()
    cfg=ErosionConfig(196.574)
    tc=TimeSteadyConfig(steps=12)
    def integrate(depth, initial=bed, **kw):
        return solve_time_steady(initial,np.full(bed.shape,.05),np.ones(bed.shape),
                                 fixed,bed,12000.,(0.,0.),world_seed=19,config=cfg,
                                 time_config=tc,land_mask=land,reference_tau=35.,
                                 annual_runoff_mm=depth,reference_runoff_mm=300.,**kw)
    old,baseline=integrate(None)
    newer,control=integrate(np.full(bed.shape,300.))
    assert old.tobytes()==newer.tobytes()
    assert baseline["receiver"].tobytes()==control["receiver"].tobytes()
    other,_=integrate(np.full(bed.shape,120.))
    assert np.any(other > old)
    depth=np.where(np.indices(bed.shape)[1]<3,800.,80.)
    changing,follow=integrate(depth)
    assert not np.array_equal(changing,old)
    half,h=integrate(depth,step_limit=6,stop_when_stable=False)
    resumed,_=integrate(depth,initial=half,resume=h["time_steady_state"],stop_when_stable=False)
    assert resumed.tobytes()==changing.tobytes()
    assert not np.array_equal(follow["area_m2"],follow["effective_area_m2"])


def test_planning_checkpoints_require_both_gates(tmp_path,monkeypatch):
    from terrain_pipeline import planning_scheduler as mod
    set_num_threads(1)
    bed,land,fixed=small_grid()
    events=[]
    mock_calls=[]
    def fake_climate(bed,land,origin,spacing,seed,**kw):
        mock_calls.append(bed.copy())
        lo=tuple(np.asarray(origin)-40000)
        grid={"first_xz_m": lo,"spacing_m": 40000.}
        arrays={name:np.full((12,6,6),val) for name,val in ((P,100.),(PET,10.),(RUNOFF,25.))}
        return PlanningClimate(grid,arrays,{},f"fake-{len(mock_calls)}",land40=np.ones((6,6),bool))
    monkeypatch.setattr(mod,"compute_planning_climate",fake_climate)
    cfg=PlanningLoopConfig(climate_period=5,max_steps=35)
    def run():
        # Stable sloping drainage; initial filling is covered separately.
        return run_coupled_planning(bed,np.zeros_like(bed),np.full_like(bed,1e-10),land,fixed,bed,(0.,0.),12000.,
                            41,tmp_path,tau=35.,loop=cfg,log=events.append,mesh_workers=1)
    first=run()
    assert len(first["epochs"])>=3 and first["epochs"][1]["climate_streak"]==1
    assert first["epochs"][0]["converged"] is False
    assert first["converged"] and first["terrain_steps"]==15
    core=~fixed
    groups=product_groups(first,land,core,12000.,(0.,0.))
    assert np.max(np.abs(groups["ledger"]["ledger_m3"][:,-1]))<1e-5
    assert groups["terrain"]["bed_m"].shape==bed.shape
    initial_calls=len(mock_calls)
    again=run()
    assert len(mock_calls)==initial_calls
    assert first["bed"].tobytes()==again["bed"].tobytes()
    assert first["converged"]==again["converged"]


def test_read_only_product_checks_identity_and_array_bytes(tmp_path):
    location=tmp_path/"planning"
    groups={g:{key:np.arange(3) for key in sorted(members)} for g,members in REQUIRED.items()}
    with pytest.raises(ValueError,match="Incomplete"):
        write_planning_product(tmp_path/"missing",{"terrain": {},"climate": {},"ledger": {}},{})
    meta={"k8_version": PLANNING_CLIMATE_VERSION,"k8_identity": "pinned-k8","seed": 27}
    v=write_planning_product(location,groups,meta)
    _, result=read_planning_product(location,expected_seed=27,expected_identity=v,expected_k8_identity="pinned-k8")
    assert not result["terrain"]["bed_m"].flags.writeable
    with pytest.raises(ValueError,match="seed or climate"):
        read_planning_product(location,expected_seed=28)
    np.savez(location/"terrain.npz",**{**groups["terrain"],"bed_m":np.arange(3)+1})
    with pytest.raises(ValueError,match="SHA"):
        read_planning_product(location,expected_identity=v)

