"""Check frozen river mouths against the actual finite channel footprints.

This is the physical adapter's geometry check without a hydraulic solve or an
event. It never moves source endpoints, changes accounts, or excavates terrain.
Callers may reject a candidate and try their existing finite geometry fallback.
"""
from collections import defaultdict

import numpy as np

from .coastal_delta_branching import mouth_exterior_faces
from .coastal_delta_routes import world_to_cell
from .coastal_marine_sediment import make_state
from .delta_network_coupling import _accounts, _ownership


ALGORITHM_VERSION = 'frozen-mouth-footprint-connectivity-v1'
_DIRECTIONS = ((0, 1), (1, 0), (0, -1), (-1, 0))


def _account_sources(graph, state, routes):
    nodes = {world_to_cell([n['v_m'], n['u_m']], state.origin_xz_m,
                          state.spacing_m, state.base_bed_m.shape): int(n['id'])
             for n in graph['nodes']}
    edges = defaultdict(list)
    for ordinal, edge in enumerate(graph['edges']):
        edges[int(edge['from']), int(edge['to'])].append(int(edge.get('id', ordinal)))
    sources = defaultdict(set)
    for route in routes:
        start = 0
        for index in range(1, len(route)):
            if route[index] in nodes:
                ids = edges[nodes[route[start]], nodes[route[index]]]
                for cell in route[start:index+1]:
                    sources[cell].update(ids)
                start = index
    return nodes, sources


def _failed_details(state, footprints, end, node_sources, edge_sources, sea_level_m):
    passable = set()
    for r, c, fraction, stock, *_ in footprints[end]:
        height = state.base_bed_m[r, c] + stock / (
            fraction * state.spacing_m**2 * (1-state.porosity[r, c]))
        if height < sea_level_m:
            passable.add((r, c))
    connected = {end} & passable
    pending = list(connected)
    while pending:
        r, c = pending.pop()
        for dr, dc in _DIRECTIONS:
            cell = r+dr, c+dc
            if cell in passable and cell not in connected:
                connected.add(cell)
                pending.append(cell)
    boundary = {(r+dr, c+dc) for r, c in connected for dr, dc in _DIRECTIONS} - connected
    blockers = []
    bed = state.bed_m
    for owner, entries in footprints.items():
        if owner == end:
            continue
        contacts = [[r, c] for r, c, *_ in entries
                    if (r, c) in boundary and state.valid_mask[r, c] and bed[r, c] < sea_level_m]
        if contacts:
            blockers.append(dict(account_cell_zx=list(owner),
                source_node_id=node_sources.get(owner),
                source_edge_ids=sorted(edge_sources[owner]), contact_cells_zx=contacts))
    return dict(endpoint_bed_m=float(state.bed_m[end]),
        wet_footprint_cell_count=len(passable), connected_wet_footprint_cell_count=len(connected),
        footprint_cell_count=len(footprints[end]), blocking_accounts=blockers)


def diagnose_mouth_exits(graph_dict, bed_m, site, valid_mask, ocean_seed_mask, *,
                         control_spacing_m=1200., geometry_tolerance_m=15.,
                         control_cell_search_m=30., subdivisions=4, sea_level_m=0.):
    """Return actual per-mouth exterior faces without solving or changing inputs.

    ``graph_dict`` is the saved graph format. Saved ``width_profile_m`` values
    are honored by the real adapter. Without profiles the check uses nominal
    widths; that is a different construction envelope and is reported explicitly.
    ``ocean_seed_mask`` has the same real boundary-seed meaning as the adapter.
    Invalid geometry raises its existing ValueError; sealed mouths return ok=False.
    """
    bed = np.asarray(bed_m, float)
    valid = np.asarray(valid_mask, bool)
    dx = float(site['spacing_m'])
    if (bed.shape != (site['nu'], site['nv']) or valid.shape != bed.shape
            or np.asarray(ocean_seed_mask).shape != bed.shape
            or not np.isfinite([control_spacing_m, geometry_tolerance_m, sea_level_m,
                dx if control_cell_search_m is None else control_cell_search_m]).all()
            or control_spacing_m <= 0 or geometry_tolerance_m < 0
            or (control_cell_search_m is not None and control_cell_search_m < 0)
            or not isinstance(subdivisions, int) or subdivisions < 1):
        raise ValueError('invalid mouth diagnostic geometry')
    # Match the unchanged initial stock decomposition used by initialize_graph.
    state = make_state(base_bed_m=bed-np.where(valid, .5, 0.),
        bed_solid_m3=np.where(valid, .5*dx**2*.6, 0.), mobile_solid_m3=0., porosity=.4,
        valid_mask=valid, ocean_seed_mask=ocean_seed_mask, spacing_m=dx,
        origin_xz_m=(site['v0_m']+dx/2, site['u0_m']+dx/2), source_identity=ALGORITHM_VERSION)
    placements = []
    routes, points, widths = _accounts(graph_dict, state, control_spacing_m, geometry_tolerance_m,
        placements=placements, control_cell_search_m=control_cell_search_m)
    footprint_rows, _ = _ownership(state, routes, points, widths, subdivisions)
    progress = dict(routes=routes, node_footprints=footprint_rows)
    faces = mouth_exterior_faces(state, progress, sea_level_m=sea_level_m)
    node_sources, edge_sources = _account_sources(graph_dict, state, routes)
    mouth_routes = defaultdict(list)
    for index, route in enumerate(routes):
        mouth_routes[route[-1]].append(index)
    footprints = {tuple(row[:2]): row[2] for row in footprint_rows}
    mouths = []
    for end, indices in sorted(mouth_routes.items()):
        row = dict(source_node_id=node_sources[end], source_edge_ids=sorted(edge_sources[end]),
            account_cell_zx=list(end), route_indices=indices, faces=faces[indices[0]],
            ok=bool(faces[indices[0]]))
        if not row['ok']:
            row.update(_failed_details(state, footprints, end, node_sources, edge_sources, sea_level_m))
        mouths.append(row)
    failed = sorted(row['source_node_id'] for row in mouths if not row['ok'])
    profile_count = sum('width_profile_m' in edge for edge in graph_dict['edges'])
    return dict(algorithm=ALGORITHM_VERSION, ok=not failed, failed_source_mouths=failed,
        mouths=mouths, route_faces=faces, hydraulic_account_count=len(points),
        control_cell_adjustments=placements,
        width_semantics=('saved_profiles' if profile_count == len(graph_dict['edges'])
            else 'nominal' if profile_count == 0 else 'mixed_saved_profiles_and_nominal'))
