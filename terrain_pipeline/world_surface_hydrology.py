"""Physical downstream hydrology over verified saved bed and glacier fields."""
import numpy as np
from scipy import sparse
from scipy.sparse import csgraph
from terrain_pipeline import world_graph_hydrology as gh

def _surface_lake_fragments(mesh, surface, filled, kept_id, excluded):
    """Keep only original-surface water-bearing subsets of breached-bed lakes.

    Cuts can connect a deep lake through a high ORIGINAL saddle. That saddle is
    still terrain in elevation_m, so it cannot be published as water. Re-label
    connected components using mesh edges, SAME original lake id and SAME flood
    level. Do not raise water to the bed or infer new hydraulic spill outlets.
    """
    shape = np.shape(surface)
    surface = np.asarray(surface).ravel(); filled = np.asarray(filled).ravel()
    old = np.asarray(kept_id).ravel()
    candidate = (old > 0) & ~np.asarray(excluded, bool).ravel()
    wet = candidate & np.isfinite(filled) & (filled - surface > gh.WET_TOL)
    src = np.repeat(np.arange(surface.size, dtype=np.int32), np.diff(mesh.indptr))
    dst = mesh.indices
    edge = (wet[src] & wet[dst] & (old[src] == old[dst])
            & (filled[src] == filled[dst]))
    graph = sparse.coo_matrix((np.ones(int(edge.sum()), np.int8), (src[edge], dst[edge])),
                              shape=(surface.size, surface.size))
    _, component = csgraph.connected_components(graph, directed=False)
    ids = np.zeros(surface.size, np.int32)
    _, inverse = np.unique(component[wet], return_inverse=True)
    ids[wet] = inverse + 1
    parents = np.zeros(int(ids.max(initial=0)) + 1, np.int32)
    parents[ids[wet]] = old[wet]
    return ids.reshape(shape), dict(
        method='mesh-connected same-original-lake same-level subsets; filled-original-routing-surface > WET_TOL',
        removed_above_original_surface_cells=int(np.count_nonzero(candidate & ~wet)),
        original_lakes=int(np.unique(old[candidate]).size), fragments=int(parents.size-1),
        source_lake_by_fragment={str(i): int(parents[i]) for i in range(1, parents.size)},
        outlet_semantics='river shore links on published subsets only; NOT reconstructed original-bed hydraulic spill outlets')


def compute_surface_hydrology(r, arrays, extras, physical_time, p, status, boundary_policy, log=None):
    bed = r['bed_m']; g = r['binding']['grid']; S = float(g['spacing_m'])
    first = g['first_xz_m']; shape = bed.shape
    simulated = arrays['glacier_simulated_fraction'] > 0
    ice = simulated & (arrays['glacier_ice_thickness_m'] > 0)
    surface = np.where(simulated, arrays['glacier_ice_surface_m'], bed)
    lagoon = np.asarray(extras.get('registered_lagoon', np.zeros(shape, bool)), bool)
    outlets = r['ocean'] | lagoon
    outlets[[0, -1], :] = True; outlets[:, [0, -1]] = True
    if p['mesh_seed'] is None:
        from terrain_pipeline.world_config import derive_subseed
        p['mesh_seed'] = int(derive_subseed(r['binding']['world_seed'], 'fast-relief/mesh'))
    drain, _ = gh.load_terragenesis()
    mesh = gh.build_graph(shape, first, S, p['mesh_seed'])
    hyd = gh.hydrology(surface, r['ocean'], mesh, outlets, float(p['depth_min_m']),
        float(p['lake_area_min_km2'])*1e6, p['breach_passes'], log,
        forbid=ice | lagoon, min_catch_m2=float(p['lake_min_catch_km2'])*1e6)
    lake_id, lake_revalidation = _surface_lake_fragments(
        mesh, surface, hyd['filled'], hyd['lake_id'], r['ocean'] | lagoon | ice)
    threshold = gh.zoned_threshold(surface, S, float(p['river_lo_km2'])*1e6,
                    float(p['river_hi_km2'])*1e6, float(p['slope_split']))
    active = gh.active_rivers(hyd['receiver'], hyd['order'], hyd['area_m2'], r['ocean'] | lagoon, threshold)
    lines = gh.trace_lines(hyd['receiver'], hyd['area_m2'], active, shape, first, S)
    px, pz = np.asarray(mesh.node_x_m), np.asarray(mesh.node_z_m)
    if p['smooth_rivers']:
        px, pz, _ = gh.smooth_centerline(px, pz, hyd['receiver'], active, S)
    rivers, links = gh.cut_lines_at_lakes(lines, px, pz, hyd['area_m2'], shape, r['ocean'], lake_id)
    for line in rivers:
        line['surface_routing'] = 'schematic bed/ice-surface path, NOT subglacial drainage'
    lakes = gh.lake_vectors_labeled(lake_id, hyd['filled'], first, S)
    for lake in lakes:
        lake['meaning'] = ('Original-surface water-bearing connected subset of a kept breached-bed depression; '
                           'potential inherited flood level, NOT a reconstructed spill outlet or balanced lake')
    arrays.update(elevation_m=bed.copy(), status=status, routing_surface_m=surface,
        hydro_bed_m=np.asarray(hyd['bed']).reshape(shape),
        water_surface_m=np.where(lake_id > 0, hyd['filled'], np.nan),
        drainage_area_m2=hyd['area_m2'].reshape(shape),
        receiver=hyd['receiver'].reshape(shape).astype(np.int32), lake_id=lake_id, **extras)
    # Diagnostic transport only: cumulative generated melt ONCE, never pending.
    arrays['glacier_melt_mean_m3_s'] = np.full(shape, np.nan)
    if physical_time is not None and physical_time[1] > physical_time[0]:
        source = np.nan_to_num(arrays['glacier_cumulative_melt_water_m3'], nan=0).ravel()
        volume = drain.accumulate_graph(hyd['receiver'], hyd['order'], source)
        arrays['glacier_melt_mean_m3_s'] = np.asarray(volume).reshape(shape)/(physical_time[1]-physical_time[0])
    return dict(arrays=arrays, rivers=rivers, lakes=lakes, lake_links=links,
        physical_time_s=physical_time, parameters=p,
        boundary_policy=boundary_policy, passes=hyd['passes'], lake_revalidation=lake_revalidation,
        unresolved_depressions=hyd['unresolved_depressions'])
