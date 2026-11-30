"""Explicit whole-region sediment inventory probe on the new physical river graph.

Uses the existing transport kernel without changing its defaults. Geometric
classification is a declared foreland proxy, not measured subsidence.
"""
import numpy as np

from .world_process_hydrology import shape_round

VERSION = 'whole-region-alluvial-inventory-r12'
PARAMETERS = dict(rounds=4, equivalent_exposure_seconds=365.*86400.*100.,
                  max_round_bed_change_m=2., roughness=.04, rock_reserve_m=1000.,
                  porosity=.35, initial_loose_thickness_m=1.,
                  sediment_concentration_kg_m3=.05, solid_density_kg_m3=2650.)


def one_sediment_round(bed, initial_bed, loose, rock_removed, mobile,
                       receiver, order, discharge, mesh, land, outlets,
                       external_water_m3_year, *, parameters=None):
    """One existing shape_round with explicit external water and sediment.

    Inputs/stocks are in solid cubic metres. External water is an already
    routed first-entry boundary flux; it is not inferred from domain area.
    """
    p = dict(PARAMETERS if parameters is None else parameters)
    area = float(mesh.spacing_m)**2
    initial_loose = np.full(bed.size, p['initial_loose_thickness_m']*area*(1-p['porosity']))
    source = (np.asarray(external_water_m3_year, float).ravel()
              * (p['equivalent_exposure_seconds']/(365*86400.))
              * p['sediment_concentration_kg_m3']/p['solid_density_kg_m3'])
    if source.shape != (bed.size,) or not np.isfinite(source).all() or np.any(source < 0):
        raise ValueError('Actual nonnegative first-entry exterior water required')
    ocean = ~np.asarray(land, bool)
    result = shape_round(bed, initial_bed, initial_loose, loose, rock_removed,
        np.asarray(mobile)+source, receiver, order, discharge, mesh, ocean,
        np.zeros(bed.shape, bool), np.zeros(bed.shape, np.int32),
        np.asarray(outlets, bool), dict(porosity=p['porosity'], erodibility=.5), p)
    next_bed, next_loose, next_rock, moving, detail, hydraulics = result
    eroded = float(detail['eroded_loose_solid_m3'].sum()+detail['eroded_rock_m3'].sum())
    deposit = float(detail['deposited_solid_m3'].sum())
    exported = float(detail['marine_solid_m3'].sum()+detail['external_solid_m3'].sum())
    residual = float(np.sum(mobile)+source.sum()+eroded-deposit-exported-moving.sum())
    report = dict(external_sediment_solid_m3=float(source.sum()),
        eroded_solid_m3=eroded, deposited_solid_m3=deposit,
        exported_solid_m3=exported, remaining_mobile_solid_m3=float(moving.sum()),
        sediment_residual_m3=residual,
        maximum_raise_m=float(np.max(next_bed-bed, initial=0)),
        maximum_cut_m=float(np.max(bed-next_bed, initial=0)),
        assumption='50 mg/L exterior suspended solid; 100 equivalent years per round; not observed sediment')
    return next_bed, next_loose, next_rock, moving, detail, hydraulics, report


def classify_alluvial_position(bed, uplift, discharge, incoming_solid,
                              spacing_m, equivalent_seconds):
    """Predeclared lowland/mountain-proximity and sediment-concentration rule."""
    from scipy.ndimage import distance_transform_edt
    gz, gx = np.gradient(np.asarray(bed, float), spacing_m)
    slope = np.degrees(np.arctan(np.hypot(gz, gx)))
    mountain = np.asarray(bed) >= 1500
    reference = float(np.median(np.asarray(uplift)[mountain])) if mountain.any() else 0.
    near = distance_transform_edt(~mountain)*spacing_m <= 150000
    weak = np.asarray(uplift) <= reference*.2
    plain = (bed < 700) & (slope < 2) & (discharge >= 5)
    concentration = np.divide(incoming_solid*2650., discharge*equivalent_seconds,
                              out=np.zeros(bed.shape), where=discharge > 0)
    accumulation = plain & near & weak & (concentration >= .05)
    return np.where(accumulation, 1, np.where(plain, 2, 0)).astype('u1')
