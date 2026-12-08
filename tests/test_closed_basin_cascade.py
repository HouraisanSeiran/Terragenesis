"""Upstream overflow reaches the next depression; one optional runoff field."""
import numpy as np
import pytest

from terrain_pipeline.drainage import build_mesh, grid_mesh
from terrain_pipeline.pyramid_closed_basins import _fu_runoff_mm, solve_closed_basins

N, SPACING = 60, 960.


def _two_depressions():
    # A wet western depression spills east into a dry eastern one (review exp5).
    zz, xx = np.indices((N, N)).astype(float)
    bed = 800 + 8 * np.abs(zz - 30) + 6 * np.minimum(np.abs(xx - 15), np.abs(xx - 45)) - 2 * xx
    precip = np.where(xx < 30, 1500., 300.)
    pet = np.full((N, N), 1200.)
    monthly = lambda a: np.broadcast_to(a / 12., (12, N, N)).copy()
    return bed, np.ones((N, N), bool), build_mesh((N, N), (0, 0), SPACING, 3), monthly(precip), monthly(pet)


def test_downstream_depression_receives_upstream_overflow():
    bed, land, mesh, p, pet = _two_depressions()
    wet, dry = sorted(solve_closed_basins(bed, land, mesh, p, pet).records, key=lambda r: r.floor_cell_rc[1])
    assert not wet.endorheic and wet.downstream_basin_id == dry.basin_id
    # Overflow = own runoff + (P - PET) over the spill-level lake.
    assert wet.outflow_m3_year == pytest.approx(wet.runoff_m3_year + .3 * wet.spill_lake_area_m2)
    assert dry.upstream_inflow_m3_year == wet.outflow_m3_year
    # With only its own 57e6 m3/yr the dry basin would be closed; with the inflow it spills.
    assert dry.runoff_m3_year * 1000. / 900. < dry.spill_lake_area_m2
    assert not dry.endorheic
    assert dry.equilibrium_lake_area_m2 == pytest.approx(
        (dry.runoff_m3_year + wet.outflow_m3_year) * 1000. / 900.)


def test_closed_upstream_depression_passes_no_water():
    bed, land, mesh, p, pet = _two_depressions()
    p = np.full_like(p, 200. / 12.)
    records = solve_closed_basins(bed, land, mesh, p, pet).records
    assert all(r.endorheic for r in records)
    assert all(r.outflow_m3_year == 0. and r.upstream_inflow_m3_year == 0. for r in records)


def test_runoff_field_replaces_the_fu_yield():
    bed, land, mesh, p, pet = _two_depressions()
    fu = _fu_runoff_mm(p.sum(axis=0), pet.sum(axis=0))
    same = solve_closed_basins(bed, land, mesh, p, pet,
                               monthly_runoff_mm=np.broadcast_to(fu / 12., (12, N, N)))
    default = solve_closed_basins(bed, land, mesh, p, pet)
    for a, b in zip(same.records, default.records):
        assert a.runoff_m3_year == pytest.approx(b.runoff_m3_year, rel=1e-12)
        assert a.endorheic == b.endorheic
    doubled = solve_closed_basins(bed, land, mesh, p, pet,
                                  monthly_runoff_mm=np.broadcast_to(2 * fu / 12., (12, N, N)))
    for a, b in zip(doubled.records, default.records):
        assert a.runoff_m3_year == pytest.approx(2 * b.runoff_m3_year, rel=1e-12)
    with pytest.raises(ValueError, match="monthly_runoff_mm"):
        solve_closed_basins(bed, land, mesh, p, pet, monthly_runoff_mm=-np.ones((12, N, N)))


def test_single_depression_record_is_unchanged():
    bed = np.full((11, 11), 100.)
    bed[1:10, 1:10] = 40.
    bed[2:9, 2:9] = 20.
    bed[4, 4] = 0.
    bed[0, 5] = -10.
    bed[1, 5] = 30.
    monthly = np.ones((12, 11, 11))
    record, = solve_closed_basins(bed, bed >= 0., grid_mesh(bed.shape, dx_m=100.),
                                  monthly * 25., monthly * (1000. / 12.)).records
    assert record.upstream_inflow_m3_year == 0. and record.downstream_basin_id == -1
    assert record.runoff_m3_year == pytest.approx((np.hypot(300., 1000.) - 1000.) * record.catchment_area_m2 / 1000.)
