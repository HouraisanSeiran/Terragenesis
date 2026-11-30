"""Conservative finite-year dissolved/solid salt inventory on explicit lake budgets.

Water budgets must come from certified geometry and routed actual water, never
an aridity classifier. Concentrations and solubility here are declared scenarios,
not measured geochemistry. Fully mixed outflow precedes pure-water evaporation.
"""

import numpy as np

VERSION = 'pyramid-lake-salt-inventory-v1'
SCENARIOS = {'low-weathering': .02, 'high-weathering': .10}  # kg/m3, 20/100 mg/L
SOLUBILITY_KG_M3 = 360.


def inventory_year(accounts, *, scenario='low-weathering', initial_dissolved_kg=0.,
                   initial_solid_kg=0., initial_water_m3=0.):
    """Replay 12 actual lake water accounts, with an independent salt ledger.

    Each account supplies inflow_m3, outflow_m3, evaporation_m3 and final_water_m3.
    Inflow includes direct precipitation and routed runoff at the scenario's
    assumed concentration. No seepage, groundwater salt, or chemical reactions.
    The empty initial stock is a one-year experiment, not equilibrium salinity.
    """
    if scenario not in SCENARIOS or len(accounts) != 12:
        raise ValueError('Expected registered scenario and 12 actual monthly water budgets')
    dissolved, solid, water = map(float, (initial_dissolved_kg, initial_solid_kg, initial_water_m3))
    if not np.isfinite([dissolved, solid, water]).all() or min(dissolved, solid, water) < 0:
        raise ValueError('Invalid initial stocks')
    records = []
    for month, account in enumerate(accounts, 1):
        inflow, outflow, evaporation, final = [float(account[key]) for key in
            ('inflow_m3', 'outflow_m3', 'evaporation_m3', 'final_water_m3')]
        if not np.isfinite([inflow, outflow, evaporation, final]).all() or min(inflow, outflow, evaporation, final) < 0:
            raise ValueError('Invalid water budget')
        available = water + inflow
        residual = available - outflow - evaporation - final
        if abs(residual) > 1.e-9 * max(available, 1.) or outflow > available:
            raise ValueError('Water mass balance failed')
        old_salt = dissolved + solid
        salt_input = inflow * SCENARIOS[scenario]
        total = old_salt + salt_input
        # Equilibrate salt phases before the well-mixed outlet withdraws water.
        mixed_dissolved = min(total, available * SOLUBILITY_KG_M3)
        exported = 0. if available == 0 else mixed_dissolved * outflow / available
        remaining = total - exported
        dissolved = min(remaining, final * SOLUBILITY_KG_M3)
        solid = remaining - dissolved
        salt_residual = old_salt + salt_input - exported - dissolved - solid
        if abs(salt_residual) > 1.e-10 * max(total, 1.):
            raise ValueError('Salt mass balance failed')
        concentration = dissolved / final if final > 0 else None
        records.append(dict(month=month, initial_water_m3=water,
            inflow_m3=inflow, outflow_m3=outflow, evaporation_m3=evaporation, final_water_m3=final,
            water_residual_m3=residual, salt_input_kg=salt_input, salt_outflow_kg=exported,
            dissolved_kg=dissolved, solid_kg=solid, salt_residual_kg=salt_residual,
            concentration_kg_m3=concentration,
            salinity_class=3 if final == 0 and solid > 0 else 0 if final == 0
                           else 1 if concentration < .5 else 2))
        water = final
    return dict(version=VERSION, scenario=scenario, inflow_concentration_kg_m3=SCENARIOS[scenario],
                solubility_kg_m3=SOLUBILITY_KG_M3, accounts=records,
                assumption='scenario concentration, empty initial lake; not measured or equilibrium salinity')


def descending_outlet_proof(bed, land, receiver, order, outlet_mask):
    """A complete strictly descending bed path to declared outlets rules out pools.

    This sufficient proof fails closed on flats, interior sinks, invalid graph,
    or incomplete order. A failure is not proof of a lake: build certified CSR
    basin geometry next. Negative land elevation alone is not a storage basin.
    """
    bed, land, receiver, order, outlets = (np.asarray(v).ravel() for v in
        (bed, land, receiver, order, outlet_mask))
    n = bed.size
    if any(v.size != n for v in (land, receiver, order, outlets)) or not np.isfinite(bed).all():
        raise ValueError('Full matching finite regional arrays required')
    if np.any((receiver < -1) | (receiver >= n)) or not np.array_equal(np.sort(order), np.arange(n)):
        raise ValueError('Invalid complete receiver/order graph')
    active = land.astype(bool) & ~outlets.astype(bool)
    ids = np.flatnonzero(active)
    sinks = ids[receiver[ids] < 0]
    linked = ids[receiver[ids] >= 0]
    drops = bed[linked] - bed[receiver[linked]]
    passed = len(sinks) == 0 and bool(np.all(drops > 0))
    return dict(no_positive_storage_proven=passed, cells=n, land_cells=int(land.sum()),
                interior_sink_cells=int(len(sinks)), uphill_edges=int(np.sum(drops < 0)),
                flat_edges=int(np.sum(drops == 0)), negative_land_cells=int(np.sum(land & (bed < 0))),
                explanation='Every interior land cell has strictly lower receiver; finite chains terminate only at declared outlets'
                            if passed else 'Zero-pool proof unavailable; requires full certified CSR geometry',
                lake_count=0 if passed else None,
                salt_inventory_applicability='not applicable: no positive bed storage' if passed else 'unresolved')
