"""Prepare bounded river windows from the seeded coarse CPU geography.

The block containing a terminal owns its complete raw catchment. Storage
windows only project that solution; they never supply routing boundaries.
"""
from __future__ import annotations

from collections import OrderedDict
from dataclasses import asdict
from math import ceil, floor, isfinite
from operator import index
from pathlib import Path

import numpy as np

from terrain_pipeline.common_infra import file_sha256, identity, load_bundle, readonly, save_bundle

CATEGORY = 'B'
ALGORITHM = 'coarse-world-terminal-catchments-v1'
LEGACY_KINEMATIC_ALGORITHM = 'kinematic-world-spill-catchments-v2'
PREVIOUS_KINEMATIC_ALGORITHM = 'kinematic-world-spill-catchments-delaunay-v3'
MAINSTEM_ONLY_ALGORITHM = 'kinematic-world-spill-catchments-delaunay-v4'
V5_KINEMATIC_ALGORITHM = 'kinematic-world-spill-catchments-delaunay-v5'
KINEMATIC_ALGORITHM = 'kinematic-world-spill-catchments-delaunay-v6'
ATLAS_ROUTING = {'world': 'delaunay-irregular', 'tributaries': 'delaunay-irregular'}
SCHEMA = 'world-river-window-v1'
KINEMATIC_SCHEMA = 'world-river-spill-window-v1'
NO_CELL = np.iinfo(np.int64).min
UNRESOLVED, ROUTED_LAND, MODELED_OCEAN = 0, 1, 2
OCEAN_OUTLET, INLAND_SINK = 1, 2
LEDGER_COLUMNS = ('local_runoff', 'incoming', 'outgoing', 'marine_export', 'retained_inflow', 'residual')
MAX_WINDOW_CELLS = 65_536
MAX_SUPPORT_CELLS = 70_000
MAX_REQUEST_SUPPORTS = 16
CACHE_SUPPORTS = 8
KINEMATIC_CACHE_SUPPORTS = 24
SPINUP_YEARS = 2
# Delaunay circumradius <= 2 cells. An edge spans at most 4 grid indices
# with the mesh's 70% jitter; retain 8 cells for full triangulation context.
MESH_RIM = 8
PROOF_RIM = MESH_RIM + 4
WORLD_SPACING_M = 24_000
MAINSTEM_MIN_BASIN_CELLS = 18
MAX_BASIN_TRIBUTARIES = 2
TRIBUTARY_MIN_BASIN_CELLS = 4
TRIBUTARY_MIN_BASIN_FRACTION = .10
NO_CHANNEL, MAINSTEM, TRIBUTARY = 0, 1, 2
COUNTRY_SPACING_M = 960
TOWN_SPACING_M = 30


def _regional_skeleton_version():
    from terrain_pipeline.world_skeleton import REGIONAL_SKELETON
    return REGIONAL_SKELETON


def _height(seed, config, origin, shape, spacing):
    from terrain_pipeline.hydrology_planning import coarse_condition_field

    x = (origin[0] + np.arange(shape[1])) * spacing
    z = (origin[1] + np.arange(shape[0])) * spacing
    return coarse_condition_field(seed, x[None, :], z[:, None], config)[0]


def _interior(shape, rim):
    mask = np.zeros(shape, bool)
    mask[rim:-rim, rim:-rim] = True
    return mask.ravel()


def _certified_ocean(bed, mesh, config):
    """Prove sea with an interior deep-sea path, or dry by a closed component."""
    from scipy.sparse import csr_matrix
    from scipy.sparse.csgraph import connected_components

    below = (bed.ravel() <= config.sea_level_m) & _interior(bed.shape, MESH_RIM)
    nodes = np.flatnonzero(below)
    ocean = np.zeros(bed.size, bool)
    unknown = np.zeros_like(ocean)
    if nodes.size:
        adjacency = csr_matrix((np.ones(mesh.indices.size, np.uint8), mesh.indices, mesh.indptr),
                               shape=(bed.size, bed.size))
        count, labels = connected_components(adjacency[nodes][:, nodes], directed=False)
        deep = np.zeros(count, bool)
        deep[labels[bed.ravel()[nodes] < config.sea_level_m - config.marine_depth_m]] = True
        open_component = np.zeros(count, bool)
        open_component[labels[~_interior(bed.shape, PROOF_RIM)[nodes]]] = True
        ocean[nodes] = deep[labels]
        unknown[nodes] = open_component[labels] & ~deep[labels]
    return ocean, unknown


class _Support:
    """Certify whole terminal catchments; compute water only when a crop uses them."""

    def __init__(self, world, core_x, core_z):
        from terrain_pipeline.drainage import build_mesh, strict_receivers
        from terrain_pipeline.surface_rivers.metric_domain_closure import terminal_indices

        margin, core = world._margin, world._core
        self.origin = (core_x * core - margin, core_z * core - margin)
        shape = (core + 1 + 2 * margin,) * 2
        bed = _height(world.world_seed, world.planning, self.origin, shape, world.spacing_m)
        mesh = build_mesh(shape, origin_native_xz=self.origin, spacing_m=world.spacing_m,
                          world_seed=world.world_seed)
        self.ocean, uncertain = _certified_ocean(bed, mesh, world.planning)
        # An uncertain sea cell is tentatively routed as land. If it could
        # enter a basin, that basin is refused rather than losing a donor.
        receiver, _, _ = strict_receivers(bed, mesh, outlet_mask=self.ocean.reshape(shape))
        terminal = terminal_indices(receiver, bed).ravel()
        rows, cols = np.divmod(np.arange(bed.size), shape[1])
        terminal_rows, terminal_cols = rows[terminal], cols[terminal]
        too_far = ((abs(rows - terminal_rows) > world._reach) |
                   (abs(cols - terminal_cols) > world._reach))
        unsafe = ~_interior(shape, PROOF_RIM) | uncertain | too_far
        rejected = np.zeros(bed.size, bool)
        rejected[terminal[unsafe]] = True
        # A missing upstream chain would need a first edge into a protected
        # member. The four-cell proof band includes all such possible donors.
        in_core = ((terminal_rows >= margin) & (terminal_rows < margin + core) &
                   (terminal_cols >= margin) & (terminal_cols < margin + core))
        self.land = in_core & ~rejected[terminal] & ~self.ocean
        self.ids = np.flatnonzero(self.land)
        self.donors = self.ids[receiver[self.ids] >= 0]
        self.targets = receiver[self.donors]
        self.receiver = receiver
        self.terminal = terminal
        self.bed = bed
        self._water = None

    def world_cells(self, nodes):
        rows, cols = np.divmod(nodes, self.bed.shape[1])
        return np.column_stack((cols + self.origin[0], rows + self.origin[1]))

    def copy_core_ocean(self, origin, sea, core, margin):
        """Publish sea only from the containing core, regardless of crop extent."""
        window_slices, support_slices = [], []
        for window_start, size, support_start in zip(origin, reversed(sea.shape), self.origin):
            core_start = support_start + margin
            start = max(window_start, core_start)
            stop = min(window_start + size, core_start + core)
            if stop <= start:
                return
            window_slices.append(slice(start - window_start, stop - window_start))
            support_slices.append(slice(start - support_start, stop - support_start))
        sea[tuple(reversed(window_slices))] = self.ocean.reshape(self.bed.shape)[tuple(reversed(support_slices))]

    def runoff(self, world):
        if self._water is None:
            from terrain_pipeline.common_infra import receiver_first_order
            from terrain_pipeline.drainage import accumulate_graph
            from terrain_pipeline.runoff import RunoffParameters
            from terrain_pipeline.world_graph_hydrology import land_runoff_month, water_forcing

            first = tuple(value * world.spacing_m for value in self.origin)
            fields, seconds, source = water_forcing(
                self.bed, self.ocean.reshape(self.bed.shape), world.spacing_m, first, world.world_seed)
            receiver = np.where(self.land, self.receiver, -1)
            order = receiver_first_order(receiver, cycle_message='regional downhill graph contains a cycle')
            soil = np.zeros((3, self.bed.size))
            snow = np.zeros_like(self.bed)
            local_year = np.zeros((12, self.bed.size))
            flow_year = np.zeros_like(local_year)
            params = RunoffParameters()
            for year in range(SPINUP_YEARS + 1):
                for month in range(12):
                    local, _, _, _ = land_runoff_month(fields, month, seconds[month], self.land,
                        soil, snow, world.spacing_m**2, params)
                    if year == SPINUP_YEARS:
                        local_year[month] = local.ravel()
                        flow_year[month] = accumulate_graph(receiver, order, local.ravel())
            self._water = local_year, flow_year, source
        return self._water


class _KinematicSupport(_Support):
    """Freeze only catchments insensitive to the unknown exterior flood condition."""

    def __init__(self, world, core_x, core_z):
        from terrain_pipeline.common_infra import receiver_first_order
        from terrain_pipeline.drainage import build_mesh, route_graph, strict_receivers
        from terrain_pipeline.surface_rivers.metric_domain_closure import graph_terminals
        from terrain_pipeline.world_graph_hydrology import graph_depression_labels
        from terrain_pipeline.world_skeleton import regional_surface

        margin, core = world._margin, world._core
        self.origin = (core_x * core - margin, core_z * core - margin)
        shape = (core + 1 + 2 * margin,) * 2
        mesh = build_mesh(shape, self.origin, world.spacing_m, world.world_seed)
        self.bed = regional_surface(world.world_seed, mesh.node_x_m, mesh.node_z_m,
                                    historical=world.historical)[0].reshape(shape)
        self.ocean, uncertain = _certified_ocean(self.bed, mesh, world.planning)
        rim = ~_interior(shape, MESH_RIM)
        if np.all(self.ocean | rim):
            self.ids = np.empty(0, np.int64)
            return
        # A low unknown rim challenges any outlet proof. A high rim prevents
        # interior paths from being certified via a route around the support.
        low_bed = np.where(rim.reshape(shape), self.bed.min() - 1., self.bed)
        open_route = route_graph(low_bed, (self.ocean | rim).reshape(shape), mesh)
        if self.ocean.any():
            high_bed = np.where(rim.reshape(shape), self.bed.max() + 1., self.bed)
            sealed_route = route_graph(high_bed, self.ocean.reshape(shape), mesh)
            rec = open_route.receiver.copy()
            filled = open_route.filled.ravel()
            uncertain |= (~rim & ((rec != sealed_route.receiver) |
                                  (filled != sealed_route.filled.ravel())))
        else:
            # Still admit fully closed raw land basins. Their inward flow is
            # retained at the sink, without inventing a reachable ocean sill.
            rec, _, _ = strict_receivers(self.bed, mesh)
            filled = self.bed.ravel()
        order = open_route.order if self.ocean.any() else receiver_first_order(
            rec, cycle_message='coarse spill graph contains a cycle')
        terminal = graph_terminals(rec, order)
        if self.ocean.any():
            uncertain |= ~self.ocean[terminal]
        rows, cols = np.indices(shape).reshape(2, -1)
        rz, rx = rows[terminal], cols[terminal]
        unsafe = (uncertain | ~_interior(shape, PROOF_RIM) |
                  (abs(rows-rz) > world._reach) | (abs(cols-rx) > world._reach))
        labels, _ = graph_depression_labels(mesh, self.bed.ravel(), filled, self.ocean | rim)
        pool = labels > 0
        if pool.any():
            count = int(labels.max()) + 1
            root_min = np.full(count, self.bed.size)
            root_max = np.full(count, -1)
            np.minimum.at(root_min, labels[pool], terminal[pool])
            np.maximum.at(root_max, labels[pool], terminal[pool])
            unsafe |= pool & (root_min[labels] != root_max[labels])
        rejected = np.zeros(self.bed.size, bool)
        rejected[terminal[unsafe]] = True
        core_root = ((rz >= margin) & (rz < margin + core) & (rx >= margin) & (rx < margin + core))
        self.land = core_root & ~rejected[terminal] & ~self.ocean
        self.ids = np.flatnonzero(self.land)
        self.donors = self.ids[rec[self.ids] >= 0]
        self.targets = rec[self.donors]
        self.receiver, self.terminal = rec, terminal
        route = np.where(self.land, rec, -1)
        self.original = dict(receiver=route, order=order,
            lake_id=np.where(self.land, labels, 0).reshape(shape), filled=filled.reshape(shape))
        self.mesh = mesh
        self._water = None
        self._surface = None

    def runoff(self, world):
        if self._water is None:
            from terrain_pipeline.world_graph_hydrology import flow_hydrology

            first = tuple(value * world.spacing_m for value in self.origin)
            options = dict(water_spinup_years=SPINUP_YEARS, river_min_mean_q_m3_s=0.)
            hyd, _, _, water = flow_hydrology(self.bed, {'original_route': self.original}, self.mesh,
                (~self.land).reshape(self.bed.shape), world.spacing_m, np.zeros_like(self.bed),
                world_seed=world.world_seed, first_xz_m=first, params=options,
                retain_monthly_channels=True, retain_spill_accounting=True)
            wa = water['arrays']
            self.receiver = wa['accounting_receiver']
            self.donors = self.ids[self.receiver[self.ids] >= 0]
            self.targets = self.receiver[self.donors]
            channel_kind = _basin_channel_kinds(self.receiver, self.land, self.bed.shape[1])
            def owned(array):
                return array.reshape(12, -1)[:, self.ids]

            self._water = (owned(wa['accounting_local_m3']), owned(wa['accounting_flow_m3']),
                           water['metadata']['forcing'])
            self._surface = dict(pool_use=owned(wa['accounting_pool_use_m3']),
                water_surface=np.where(hyd['lake_id'] > 0, hyd['filled'], np.nan).ravel()[self.ids],
                channel_receiver=owned(wa['last_year_channel_receiver']),
                channel_flow=owned(wa['monthly_discharge_m3_s']), area=hyd['channel_area_m2'][self.ids],
                channel_kind=channel_kind[self.ids])
            del self.mesh, self.original
        return self._water


def _basin_channel_kinds(receiver, land, columns, *, terminals=None):
    """Pick a mainstem and a few direct branches on each complete certified basin."""
    from terrain_pipeline.common_infra import receiver_first_order
    from terrain_pipeline.drainage import accumulate_graph

    order = receiver_first_order(receiver, cycle_message='mainstem accounting graph contains a cycle')
    upstream = accumulate_graph(receiver, order, land)
    donors = np.flatnonzero(land & (receiver >= 0))
    targets = receiver[donors]
    # Greatest contributing area first; break ties by absolute (x, z).
    z, x = np.divmod(donors, columns)
    ranked = np.lexsort((z, x, -upstream[donors], targets))
    ranked_donors = donors[ranked]
    targets, first, counts = np.unique(targets[ranked], return_index=True, return_counts=True)
    best = np.full(receiver.size, -1, np.int64)
    best[targets] = ranked_donors[first]
    donor_start = np.zeros(receiver.size, np.int64)
    donor_end = np.zeros(receiver.size, np.int64)
    donor_start[targets], donor_end[targets] = first, first + counts
    kinds = np.full(receiver.size, NO_CHANNEL, np.uint8)
    if terminals is None:
        terminals = np.flatnonzero(receiver < 0)
    terminals = [terminal for terminal in terminals
                 if receiver[terminal] < 0 and upstream[terminal] >= MAINSTEM_MIN_BASIN_CELLS]
    for terminal in terminals:
        min_area = max(TRIBUTARY_MIN_BASIN_CELLS, TRIBUTARY_MIN_BASIN_FRACTION * upstream[terminal])
        branches = []
        node = best[terminal]
        while node >= 0:
            kinds[node] = MAINSTEM
            # A donor must enter the mainstem, not just share its final sea node.
            for donor in ranked_donors[donor_start[node]+1:donor_end[node]]:
                if upstream[donor] < min_area:
                    break
                branches.append(donor)
            node = best[node]
        branches.sort(key=lambda donor: (-upstream[donor], donor % columns, donor // columns))
        for node in branches[:MAX_BASIN_TRIBUTARIES]:
            while node >= 0:
                kinds[node] = TRIBUTARY
                node = best[node]
    return kinds


def _inside(cells, origin, shape):
    return ((cells[:, 0] >= origin[0]) & (cells[:, 0] < origin[0] + shape[1]) &
            (cells[:, 1] >= origin[1]) & (cells[:, 1] < origin[1] + shape[0]))


class RiverRegionWorld:
    """Seeded river preparation with a bounded support cache."""

    def __init__(self, world_seed, *, planning=None, kinematic=True, historical=False):
        from terrain_pipeline.hydrology_planning import PlanningConfig
        from terrain_pipeline.surface_rivers.metric_domain_closure import DEFAULT_CORE_SPANS, DEFAULT_MARGIN_NODES

        self._seed = index(world_seed)
        self.kinematic = kinematic
        if not isinstance(historical, bool):
            raise TypeError('historical must be a bool')
        self.historical = historical
        self._planning = PlanningConfig() if planning is None else planning
        if not isinstance(self.planning, PlanningConfig):
            raise TypeError('planning must be a PlanningConfig')
        self.planning.validate()
        self._core = DEFAULT_CORE_SPANS * index(self.planning.samples_per_span)
        self._margin = DEFAULT_MARGIN_NODES
        self._reach = self._margin - PROOF_RIM
        spacing = self.planning.macro_span_m / self.planning.samples_per_span
        if not spacing.is_integer() or spacing < 1:
            raise ValueError('regional planning needs a whole-metre grid spacing')
        self._spacing = int(spacing)
        if kinematic:
            if planning is not None:
                raise ValueError('the kinematic world uses a fixed global planning lattice')
            self._spacing, self._core, self._margin = WORLD_SPACING_M, 84, 128
            self._reach = self._margin - PROOF_RIM
        if not kinematic and (self._core + 1 + 2 * self._margin)**2 > MAX_SUPPORT_CELLS:
            raise ValueError('regional planning support cell budget exceeded')
        self._cache = OrderedDict()

    @property
    def world_seed(self):
        return self._seed

    @property
    def planning(self):
        return self._planning

    @property
    def spacing_m(self):
        return self._spacing

    def _support(self, key):
        if key not in self._cache:
            capacity = KINEMATIC_CACHE_SUPPORTS if self.kinematic else CACHE_SUPPORTS
            if len(self._cache) == capacity:
                self._cache.popitem(last=False)
            support_type = _KinematicSupport if self.kinematic else _Support
            self._cache[key] = support_type(self, *key)
        self._cache.move_to_end(key)
        return self._cache[key]

    def _height(self, origin, shape):
        if self.kinematic:
            from terrain_pipeline.world_skeleton import regional_surface

            return regional_surface(self.world_seed,
                (origin[0] + np.arange(shape[1]))[None, :] * self.spacing_m,
                (origin[1] + np.arange(shape[0]))[:, None] * self.spacing_m, historical=self.historical)[0]
        return _height(self.world_seed, self.planning, origin, shape, self.spacing_m)

    def prepare(self, origin_cell_xz, shape_zx):
        """Prepare a raster crop. Cell IDs are signed (x,z); array axes are (z,x)."""
        origin = tuple(map(index, origin_cell_xz))
        shape = tuple(map(index, shape_zx))
        if len(origin) != 2 or len(shape) != 2 or min(shape) < 1 or shape[0] * shape[1] > MAX_WINDOW_CELLS:
            raise ValueError('regional window requires a bounded origin (x,z) and positive shape (z,x)')
        # Keep offset arithmetic and metric world sampling within exact integer range.
        if any((abs(value) + size + 2*self._margin + self._core) * self.spacing_m >= 2**40
               for value, size in zip(origin, reversed(shape))):
            raise ValueError('regional window exceeds metric coordinate range')
        candidates = [range((start - self._reach) // self._core,
                            (start + size - 1 + self._reach) // self._core + 1)
                      for start, size in zip(origin, reversed(shape))]
        x_cores, z_cores = candidates
        if len(x_cores) * len(z_cores) > (36 if self.kinematic else MAX_REQUEST_SUPPORTS):
            raise ValueError('regional support count budget exceeded; split the storage request')

        from terrain_pipeline.climate_forcing import MONTH_DAYS

        bed = self._height(origin, shape)
        sea = np.zeros(shape, bool)
        kind = np.zeros(shape, np.uint8)
        receiver = np.full((*shape, 2), NO_CELL, np.int64)
        terminal = receiver.copy()
        runoff = np.full((12, *shape), np.nan)
        flow = runoff.copy()
        edge_groups, edge_water, forcing_sources = [], [], []
        ledger = np.zeros((12, len(LEDGER_COLUMNS)))
        if self.kinematic:
            pool_use = runoff.copy()
            surface_m = np.full(shape, np.nan)
            channel_groups, channel_q, channel_area, channel_kind = [], [], [], []
        for core_z in z_cores:
            for core_x in x_cores:
                support = self._support((core_x, core_z))
                support.copy_core_ocean(origin, sea, self._core, self._margin)
                cells = support.world_cells(support.ids)
                in_window = _inside(cells, origin, shape)
                if not in_window.any():
                    continue
                used = support.ids[in_window]
                local, accumulated, source = support.runoff(self)
                dest_x, dest_z = (cells[in_window] - origin).T
                if kind[dest_z, dest_x].any():
                    raise ValueError('two canonical supports claimed the same land cell')
                # The kinematic graph samples actual node positions; the public
                # bed raster is sampled independently at regular storage coordinates.
                if not self.kinematic and not np.array_equal(bed[dest_z, dest_x], support.bed.ravel()[used]):
                    raise ValueError('regional bed disagrees with canonical support')
                mouths = support.terminal[used]
                kind[dest_z, dest_x] = np.where(support.ocean[mouths], OCEAN_OUTLET, INLAND_SINK)
                terminal[dest_z, dest_x] = support.world_cells(mouths)
                rec = support.receiver[used]
                links = rec >= 0
                receiver[dest_z[links], dest_x[links]] = support.world_cells(rec[links])
                forcing_sources.append(dict(core_xz=[core_x, core_z], identity=source['identity']))
                columns = np.flatnonzero(in_window) if self.kinematic else used
                runoff[:, dest_z, dest_x] = local[:, columns]
                flow[:, dest_z, dest_x] = accumulated[:, columns]
                if self.kinematic:
                    physical = support._surface
                    pool_use[:, dest_z, dest_x] = physical['pool_use'][:, columns]
                    surface_m[dest_z, dest_x] = physical['water_surface'][columns]
                    for month, physical_receiver in enumerate(physical['channel_receiver']):
                        selected = ((physical['channel_kind'][columns] != NO_CHANNEL) & links &
                                    (physical_receiver[columns] == rec) &
                                    (physical['channel_flow'][month, columns] >= .001))
                        donor = used[selected]
                        selected_columns = columns[selected]
                        target = physical_receiver[selected_columns]
                        channel_groups.append(np.column_stack((support.world_cells(donor),
                                       support.world_cells(target), np.full(donor.size, month))))
                        channel_q.append(physical['channel_flow'][month, selected_columns])
                        channel_area.append(physical['area'][selected_columns])
                        channel_kind.append(physical['channel_kind'][selected_columns])

                upstream, downstream = support.world_cells(support.donors), support.world_cells(support.targets)
                from_inside = _inside(upstream, origin, shape)
                to_inside = _inside(downstream, origin, shape)
                marine = support.ocean[support.targets]
                incoming = ~from_inside & to_inside & ~marine
                outgoing = from_inside & ~to_inside & ~marine
                crossing = incoming | outgoing
                donor_columns = (np.searchsorted(support.ids, support.donors)
                                 if self.kinematic else support.donors)
                edge_groups.append(np.column_stack((upstream[crossing], downstream[crossing])))
                edge_water.append(accumulated[:, donor_columns[crossing]])
                ledger[:, 1] += accumulated[:, donor_columns[incoming]].sum(axis=1)
                ledger[:, 2] += accumulated[:, donor_columns[outgoing]].sum(axis=1)
                ledger[:, 3] += accumulated[:, donor_columns[from_inside & marine]].sum(axis=1)
                ledger[:, 4] += accumulated[:, columns[~links]].sum(axis=1)

        if self.kinematic:
            ledger[:, 4] += np.nansum(pool_use, axis=(1, 2))

        ledger[:, 0] = np.nansum(runoff, axis=(1, 2))
        ledger[:, 5] = ledger[:, :2].sum(axis=1) - ledger[:, 2:5].sum(axis=1)
        if np.any(abs(ledger[:, 5]) > 1e-9 * np.maximum(ledger[:, :2].sum(axis=1), 1.)):
            raise ValueError('regional runoff ledger does not close')
        edges = np.concatenate(edge_groups) if edge_groups else np.empty((0, 4), np.int64)
        transfers = np.concatenate(edge_water, axis=1) if edge_water else np.empty((12, 0))
        order = np.lexsort((edges[:, 0], edges[:, 1]))
        seconds = MONTH_DAYS * 86400.
        if np.any(sea & (kind != 0)):
            raise ValueError('certified land overlaps modeled ocean')
        status = np.where(sea, MODELED_OCEAN, np.where(kind != 0, ROUTED_LAND, UNRESOLVED)).astype(np.uint8)
        arrays = dict(bed_m=bed, cell_status=status, terminal_kind=kind,
                      receiver_cell_xz=receiver, terminal_cell_xz=terminal,
                      monthly_local_runoff_m3=runoff, monthly_throughflow_m3=flow,
                      mean_discharge_m3_s=flow.sum(axis=0) / seconds.sum(),
                      transfer_edges_xzxz=edges[order], monthly_transfer_m3=transfers[:, order], ledger_m3=ledger)
        metadata = dict(schema=SCHEMA, algorithm=ALGORITHM, world_seed=self.world_seed,
                        terrain_source='hydrology_planning.coarse_condition_field (CPU physical geography)',
                        planning=asdict(self.planning), spacing_m=self.spacing_m,
                        core_cells=self._core, support_margin_cells=self._margin,
                        catchment_reach_cells=self._reach,
                        origin_cell_xz=list(origin), shape_zx=list(shape), month_seconds=seconds.tolist(),
                        spinup_years=SPINUP_YEARS, forcing='TG legacy-synthetic; per canonical support',
                        forcing_sources=forcing_sources, ledger_columns=list(LEDGER_COLUMNS),
                        cell_status={'unresolved': UNRESOLVED, 'routed_land': ROUTED_LAND,
                                     'modeled_ocean': MODELED_OCEAN},
                        terminal_kinds={'no_routed_land': 0, 'modeled_ocean': OCEAN_OUTLET,
                                        'inland_sink': INLAND_SINK},
                        no_cell=NO_CELL, lake_model='retained inflow only; no stage or spill simulation')
        if self.kinematic:
            channels = np.concatenate(channel_groups) if channel_groups else np.empty((0, 5), np.int64)
            q = np.concatenate(channel_q) if channel_q else np.empty(0)
            area = np.concatenate(channel_area) if channel_area else np.empty(0)
            kinds = np.concatenate(channel_kind) if channel_kind else np.empty(0, np.uint8)
            sorted_channels = np.lexsort((channels[:, 3], channels[:, 2], channels[:, 4], channels[:, 0], channels[:, 1]))
            arrays.update(pool_use_m3=pool_use, water_surface_m=surface_m, channels_xzxzm=channels[sorted_channels],
                          channel_q_m3_s=q[sorted_channels], channel_area_m2=area[sorted_channels],
                          channel_kind=kinds[sorted_channels])
            metadata.update(schema=KINEMATIC_SCHEMA, algorithm=KINEMATIC_ALGORITHM, routing=ATLAS_ROUTING['world'],
                terrain_source=f'world_skeleton.{_regional_skeleton_version()}', planning=None,
                lake_model='monthly fill/spill/merge; isolated inland closure is retained inflow',
                channel_policy=(f'one dominant path per certified basin with at least {MAINSTEM_MIN_BASIN_CELLS} '
                                f'land cells and up to {MAX_BASIN_TRIBUTARIES} direct tributaries, each with at least '
                                f'{TRIBUTARY_MIN_BASIN_CELLS} land cells and '
                                f'{TRIBUTARY_MIN_BASIN_FRACTION:.0%} of the basin; other runoff still routed'),
                channel_kinds={'mainstem': MAINSTEM, 'tributary': TRIBUTARY},
                ledger_columns=[*LEDGER_COLUMNS[:4], 'pool_net_use_and_retained', 'residual'],
                channel_columns=['donor_x', 'donor_z', 'receiver_x', 'receiver_z', 'month_index'],
                accounting='local bucket runoff plus direct lake rain; pool use includes stock change and evaporation')
        key = identity(arrays, metadata)
        return dict(metadata=metadata, arrays={name: readonly(array) for name, array in arrays.items()},
                    identity_sha256=key)

    def freeze(self, path, origin_cell_xz, shape_zx):
        """Publish an immutable window and return its external archive SHA256."""
        if Path(path).exists():
            raise FileExistsError(path)
        save_bundle(path, self.prepare(origin_cell_xz, shape_zx), validator=_validate_bundle)
        return file_sha256(path)


def _validate_bundle(result):
    meta, arrays = result['metadata'], result['arrays']
    mode = (meta.get('schema'), meta.get('algorithm'))
    kinematic_modes = tuple((KINEMATIC_SCHEMA, algorithm) for algorithm in
        (KINEMATIC_ALGORITHM, V5_KINEMATIC_ALGORITHM, MAINSTEM_ONLY_ALGORITHM,
         PREVIOUS_KINEMATIC_ALGORITHM, LEGACY_KINEMATIC_ALGORITHM))
    if mode != (SCHEMA, ALGORITHM) and mode not in kinematic_modes:
        raise ValueError('unsupported river-region product')
    shape = tuple(meta['shape_zx'])
    if len(shape) != 2 or min(shape) < 1 or shape[0] * shape[1] > MAX_WINDOW_CELLS:
        raise ValueError('invalid river-region shape')
    transfer_count = arrays['transfer_edges_xzxz'].shape[0]
    expected = dict(bed_m=(shape, np.float64), cell_status=(shape, np.uint8), terminal_kind=(shape, np.uint8),
        receiver_cell_xz=((*shape, 2), np.int64), terminal_cell_xz=((*shape, 2), np.int64),
        monthly_local_runoff_m3=((12, *shape), np.float64), monthly_throughflow_m3=((12, *shape), np.float64),
        mean_discharge_m3_s=(shape, np.float64), transfer_edges_xzxz=((transfer_count, 4), np.int64),
        monthly_transfer_m3=((12, transfer_count), np.float64), ledger_m3=((12, len(LEDGER_COLUMNS)), np.float64))
    if mode in kinematic_modes:
        count = arrays['channels_xzxzm'].shape[0]
        expected.update(pool_use_m3=((12, *shape), np.float64), water_surface_m=(shape, np.float64),
                        channels_xzxzm=((count, 5), np.int64), channel_q_m3_s=((count,), np.float64),
                        channel_area_m2=((count,), np.float64))
        if mode[1] in (KINEMATIC_ALGORITHM, V5_KINEMATIC_ALGORITHM):
            expected['channel_kind'] = ((count,), np.uint8)
    if arrays.keys() != expected.keys() or any(arrays[k].shape != s or arrays[k].dtype != t
                                               for k, (s, t) in expected.items()):
        raise ValueError('invalid river-region array layout')
    if identity(arrays, meta) != result['identity_sha256']:
        raise ValueError('river-region product identity mismatch')


def load_region(path, *, expected_sha256):
    """Read a frozen regional window without regenerating geography or water."""
    return load_bundle(path, expected_sha256=expected_sha256, validator=_validate_bundle)


ATLAS_SCHEMA = 'world-river-atlas-v2'
ATLAS_GEOMETRY = 'terrain-fitted-shared-reaches-v2'
# Storage size, not a watershed or the caller's viewport.
LEVELS = {'world': (WORLD_SPACING_M, 84), 'country': (COUNTRY_SPACING_M, 250),
          'town': (TOWN_SPACING_M, 512)}
PARENTS = {'country': 'world', 'town': 'country'}


def _tiles(level, bounds):
    if level not in LEVELS or len(bounds) != 4 or not all(map(isfinite, bounds)):
        raise ValueError('river atlas requires finite world bounds and a known level')
    x0, z0, x1, z1 = bounds
    if not (x0 < x1 and z0 < z1) or max(map(abs, bounds)) >= 2**39:
        raise ValueError('invalid river atlas viewport')
    spacing, cells = LEVELS[level]
    side = spacing*cells
    ix0, iz0, ix1, iz1 = floor(x0/side), floor(z0/side), ceil(x1/side), ceil(z1/side)
    if (ix1-ix0)*(iz1-iz0) > 256:
        raise ValueError('river atlas viewport exceeds 256 pages')
    return [(ix, iz) for iz in range(iz0, iz1) for ix in range(ix0, ix1)]


def _page_bounds(level, tile):
    spacing, cells = LEVELS[level]
    side = spacing*cells
    x, z = tile
    return x*side, z*side, (x+1)*side, (z+1)*side


def _intersects(a, b):
    return a[0] <= b[2] and a[1] <= b[3] and a[2] >= b[0] and a[3] >= b[1]


def _line_bounds(points):
    x, z = zip(*points)
    return [min(x), min(z), max(x), max(z)]


class RiverAtlasReader:
    """A bounded cache of immutable vector pages. Reading never runs a solver."""

    def __init__(self, directory, *, expected_identity=None):
        from terrain_pipeline.common_infra import json_sha256, strict_json

        self.root = Path(directory)
        record = strict_json((self.root / 'manifest.json').read_text(encoding='utf-8'))
        self.identity = record.pop('identity')
        if record['schema'] != ATLAS_SCHEMA or json_sha256(record) != self.identity:
            raise ValueError('invalid river atlas declaration')
        if expected_identity is not None and expected_identity != self.identity:
            raise ValueError('river atlas identity mismatch')
        self.metadata = record
        self.cache = OrderedDict()
        self._cache_bytes = 0

    def _path(self, level, tile):
        if level not in LEVELS or len(tile) != 2:
            raise ValueError('invalid river atlas page address')
        return self.root / level / f'{tile[0]}_{tile[1]}.json'

    def page(self, level, tile, *, mainstems=False):
        from terrain_pipeline.common_infra import json_sha256, strict_json

        tile = tuple(map(index, tile))
        path = self._path(level, tile)
        if mainstems:
            path = path.with_suffix('.main.json')
        try:
            stat = path.stat()
        except FileNotFoundError:
            return None
        stamp = (stat.st_size, stat.st_mtime_ns)
        key = (level, tile, mainstems, stamp)
        if key not in self.cache:
            record = strict_json(path.read_text(encoding='utf-8'))
            digest = record.pop('identity')
            if (record['atlas'] != self.identity or record['level'] != level or record['tile'] != list(tile)
                    or record.get('mainstems_only', False) != mainstems
                    or (level in PARENTS and record.get('geometry') != ATLAS_GEOMETRY)
                    or json_sha256(record) != digest):
                raise ValueError('invalid river atlas page identity')
            record['identity'] = digest
            self.cache[key] = record
            self._cache_bytes += stat.st_size
            while len(self.cache) > 1 and (len(self.cache) > 96 or self._cache_bytes > 32 * 2**20):
                evicted, _ = self.cache.popitem(last=False)
                self._cache_bytes -= evicted[-1][0]
        self.cache.move_to_end(key)
        return self.cache[key]

    def query(self, bounds, *, level, all_reaches=False):
        """Return immutable-source features for a box, plus explicit fallback/missing pages."""
        from copy import deepcopy

        rivers, lakes = {}, {}
        missing, fallback, pages = [], [], set()
        unresolved = {}

        def read_area(box, layer):
            for tile in _tiles(layer, box):
                frame = _page_bounds(layer, tile)
                mainstems = (layer == level == 'world' and not all_reaches and
                             self.metadata['algorithm'] not in (KINEMATIC_ALGORITHM, V5_KINEMATIC_ALGORITHM))
                record = self.page(layer, tile, mainstems=mainstems)
                if record is None:
                    missing.append((layer, *tile))
                    if layer in PARENTS:
                        parent = PARENTS[layer]
                        fallback.append((layer, *tile, parent))
                        read_area((max(box[0], frame[0]), max(box[1], frame[1]),
                                   min(box[2], frame[2]), min(box[3], frame[3])), parent)
                    continue
                pages.add(record['identity'])
                if record.get('unknown_count', 0):
                    unresolved[layer, *tile] = record['unknown_count']
                for lake in record.get('lakes', ()):
                    if _intersects(lake['bounds_m'], box):
                        lakes.setdefault(lake['id'], lake)
                for river in record['rivers']:
                    if _intersects(river['bounds_m'], box):
                        key = river['id']
                        if key not in rivers or river['spacing_m'] < rivers[key]['spacing_m']:
                            rivers[key] = river

        read_area(bounds, level)
        return dict(rivers=deepcopy(list(rivers.values())), lakes=deepcopy(list(lakes.values())),
                    missing=sorted(set(missing)), fallback=sorted(set(fallback)), pages=sorted(pages),
                    unresolved=[dict(level=key[0], tile=list(key[1:]), count=value)
                                for key, value in sorted(unresolved.items())],
                    atlas_identity=self.identity)

    def terrain(self, level, tile):
        """Cold read only the one requested terrain page."""
        record = self.page(level, tile)
        if record is None or not record.get('terrain_sha256'):
            return None
        path = self._path(level, tile).with_suffix('.npz')
        return load_bundle(path, expected_sha256=record['terrain_sha256'], validator=_validate_atlas_terrain)


class RiverAtlas:
    """Explicit authoring over the same seed and paged atlas declaration."""

    def __init__(self, world, directory, *, town_terrain='skeleton', td_bed_provider=None):
        from terrain_pipeline.common_infra import atomic_write_json, json_sha256

        if not world.kinematic:
            raise ValueError('hierarchical atlas requires the kinematic regional source')
        if town_terrain not in ('skeleton', 'td', 'td-anchored'):
            raise ValueError("town_terrain must be 'skeleton', 'td', or 'td-anchored'")
        self.world = world
        self.town_terrain = town_terrain
        self.td_bed_provider = td_bed_provider
        self.root = Path(directory)
        self.root.mkdir(parents=True, exist_ok=True)
        meta = dict(schema=ATLAS_SCHEMA, world_seed=world.world_seed, algorithm=KINEMATIC_ALGORITHM,
                    terrain_source=f'world_skeleton.{_regional_skeleton_version()}',
                    routing=ATLAS_ROUTING, purpose='game', levels={key: list(value) for key, value in LEVELS.items()})
        if town_terrain == 'td':
            meta['town_terrain'] = 'td'
            meta['town_terrain_source'] = f'terrain-diffusion-30m:world_skeleton.{_regional_skeleton_version()}'
            meta['town_model_id'] = 'terrain-diffusion-30m'
            meta['town_conditioning_spacing_m'] = 7680
            meta['town_native_spacing_m'] = TOWN_SPACING_M
        elif town_terrain == 'td-anchored':
            meta['town_terrain'] = 'td-anchored'
            meta['town_terrain_source'] = f'terrain-diffusion-30m-anchored-v1:world_skeleton.{_regional_skeleton_version()}'
            meta['town_model_id'] = 'terrain-diffusion-30m-anchored-v1'
            meta['town_anchor_mode'] = 'lowfreq-residual-v1'
            meta['town_anchor_sigma_m'] = 480.0
            meta['town_conditioning_spacing_m'] = 7680
            meta['town_native_spacing_m'] = TOWN_SPACING_M
        key = json_sha256(meta)
        target = self.root / 'manifest.json'
        if not target.exists():
            atomic_write_json(target, dict(meta, identity=key), indent=None)
        self.reader = RiverAtlasReader(self.root, expected_identity=key)

    def prepare(self, bounds, *, level):
        self.publish(bounds, level=level)
        return self.reader.query(bounds, level=level)

    def publish(self, bounds, *, level):
        """Explicitly prepare canonical pages and return their identities, without assembling a map."""
        pages = []
        for tile in _tiles(level, bounds):
            page = self._prepare_page(level, tile)
            pages.append(dict(tile=list(tile), identity=page['identity'], unknown_count=page['unknown_count']))
        return pages

    def _prepare_page(self, level, tile):
        from terrain_pipeline.common_infra import atomic_write_json, json_sha256

        old = self.reader.page(level, tile)
        if old is not None:
            if level == 'world' and self.reader.page(level, tile, mainstems=True) is None:
                raise ValueError('published world page is missing its overview index')
            return old
        bounds = _page_bounds(level, tile)
        if level == 'world':
            rivers, lakes, unresolved, source, ground = self._world_page(tile)
            parents = []
        else:
            parent = PARENTS[level]
            spacing, _ = LEVELS[level]
            guard = 25 if level == 'country' else 64
            # Include paths whose finer centerline can bend into this tile and
            # parent lake cells whose bounded shoreline halo can reach this tile.
            pad = max(PROOF_RIM + 2, guard) * spacing
            envelope = (bounds[0]-pad, bounds[1]-pad, bounds[2]+pad, bounds[3]+pad)
            for owner in _tiles(parent, envelope):
                self._prepare_page(parent, owner)
            record = self.reader.query(envelope, level=parent, all_reaches=True)
            parents = record['pages']
            rivers, unresolved = self._refine(record['rivers'], envelope, level)
            lakes = record['lakes']
            source = None
            ground = self._fine_terrain(level, tile, rivers, lakes, envelope=envelope)
            rivers = [river for river in rivers if _intersects(river['bounds_m'], bounds)]
            lakes = [lake for lake in lakes if _intersects(lake['bounds_m'], bounds)]
        record = dict(atlas=self.reader.identity, level=level, tile=list(tile), rivers=rivers, lakes=lakes,
                      unknown_count=unresolved, source=source, parents=parents)
        if level in PARENTS:
            record['geometry'] = ATLAS_GEOMETRY
            is_town_td = level == 'town' and self.town_terrain in ('td', 'td-anchored')
            if is_town_td and self.town_terrain == 'td-anchored':
                town_source = f'terrain-diffusion-30m-anchored-v1:world_skeleton.{_regional_skeleton_version()}'
                model_id = 'terrain-diffusion-30m-anchored-v1'
            elif is_town_td:
                town_source = f'terrain-diffusion-30m:world_skeleton.{_regional_skeleton_version()}'
                model_id = 'terrain-diffusion-30m'
            else:
                town_source = f'world_skeleton.{_regional_skeleton_version()}'
                model_id = None
            record['shoreline'] = dict(
                method='bounded-iso-level-connectivity-v1',
                parent_level=PARENTS[level],
                terrain_source=town_source,
                water_level_source='parent-final-month-water-surface',
                halo_m=12_000 if level == 'country' else 960,
                hydrologically_resolved=False,
            )
            if is_town_td:
                prov = dict(
                    terrain_source=town_source,
                    model_id=model_id,
                    conditioning_spacing_m=7680,
                    native_spacing_m=TOWN_SPACING_M,
                    hydrologically_resolved=False,
                )
                if self.town_terrain == 'td-anchored':
                    prov['anchor_mode'] = 'lowfreq-residual-v1'
                    prov['anchor_sigma_m'] = 480.0
                record['terrain_provenance'] = prov
        path = self.reader._path(level, tile)
        path.parent.mkdir(parents=True, exist_ok=True)
        ground_path = path.with_suffix('.npz')
        geo = dict(atlas=self.reader.identity, level=level, tile=list(tile), spacing_m=LEVELS[level][0])
        product = dict(metadata=geo, arrays=ground, identity_sha256=identity(ground, geo))
        if ground_path.exists():
            saved = load_bundle(ground_path, expected_sha256=file_sha256(ground_path), validator=_validate_atlas_terrain)
            if saved['identity_sha256'] != product['identity_sha256']:
                raise ValueError('staged terrain differs from regenerated atlas page')
        else:
            save_bundle(ground_path, product, validator=_validate_atlas_terrain)
        record['terrain_sha256'] = file_sha256(ground_path)
        digest = json_sha256(record)
        if level == 'world':
            main = dict(record, mainstems_only=True, full_page_identity=digest,
                        rivers=[river for river in rivers if river['kind'] == 'mainstem'])
            atomic_write_json(path.with_suffix('.main.json'), dict(main, identity=json_sha256(main)), indent=None)
        atomic_write_json(path, dict(record, identity=digest), indent=None)
        return self.reader.page(level, tile)

    def _world_page(self, tile):
        from terrain_pipeline.common_infra import json_sha256
        from terrain_pipeline.drainage import native_node_positions
        from terrain_pipeline.world_skeleton import regional_surface

        cells = LEVELS['world'][1]
        origin = np.asarray(tile)*cells
        # Core plus shared edge neighbourhood, used to recover target heads.
        data = self.world.prepare(tuple(origin-4), (cells+8, cells+8))
        a = data['arrays']
        rows = a['channels_xzxzm']
        xs, zs = native_node_positions(rows[:, (0, 2)], rows[:, (1, 3)], WORLD_SPACING_M, self.world.world_seed)
        geometry = np.stack((xs, zs), axis=-1)
        lo, hi = origin * WORLD_SPACING_M, (origin + cells) * WORLD_SPACING_M
        own = ((geometry.max(axis=1) >= lo) & (geometry.min(axis=1) <= hi)).all(axis=1)
        eligible = own & (a['channel_area_m2'] >= 2. * WORLD_SPACING_M**2)
        edge_geometry = geometry[eligible]
        edge_bed = (regional_surface(self.world.world_seed, edge_geometry[:, :, 0], edge_geometry[:, :, 1],
                                     historical=self.world.historical)[0]
                    if edge_geometry.size else np.empty((0, 2)))
        lines = {}
        for row, q, area, kind, points, bed in zip(rows[eligible], a['channel_q_m3_s'][eligible],
                a['channel_area_m2'][eligible], a['channel_kind'][eligible], edge_geometry, edge_bed):
            edge = tuple(map(int, row[:4]))
            if edge not in lines:
                x, z, rx, rz = np.asarray(edge) - np.tile(origin-4, 2)
                stage = np.array([a['water_surface_m'][z, x], a['water_surface_m'][rz, rx]])
                ocean = np.array([a['cell_status'][z, x], a['cell_status'][rz, rx]]) == MODELED_OCEAN
                stage = np.where(ocean, 0., np.where(np.isfinite(stage), stage, bed))
                if stage[1] > stage[0] + 1e-7:
                    # Stages here are the last month's snapshot. It cannot
                    # represent a seasonal edge with a conflicting lake level.
                    continue
                key = json_sha256([self.reader.identity, *edge])
                lines[edge] = dict(id=key, reach_id=key, points_xz_m=points.tolist(),
                    stage_m=stage.tolist(), spacing_m=WORLD_SPACING_M, monthly_q_m3_s=[0.]*12,
                    monthly_local_m3=np.nan_to_num(a['monthly_local_runoff_m3'][:, z, x]).tolist(),
                    drainage_area_m2=float(area), bounds_m=_line_bounds(points),
                    terminal_cell_xz=a['terminal_cell_xz'][z, x].tolist(),
                    allocation_cell_xz=list(edge[:2]),
                    outlet='ocean' if ocean[1] else None,
                    kind='mainstem' if kind == MAINSTEM else 'tributary')
            lines[edge]['monthly_q_m3_s'][row[4]] = float(q)
        surface = a['water_surface_m'][4:-4, 4:-4]
        lakes = []
        for row, col in zip(*np.nonzero(np.isfinite(surface))):
            x, z = (origin + [col, row])*WORLD_SPACING_M
            half = WORLD_SPACING_M // 2
            lakes.append(dict(id=json_sha256([self.reader.identity, 'lake-cell', int(x), int(z)]),
                bounds_m=[int(x-half), int(z-half), int(x+half), int(z+half)], surface_m=float(surface[row, col]),
                spacing_m=WORLD_SPACING_M))
        ground = {key: a[key][4:cells+5, 4:cells+5].copy() for key in ('bed_m', 'cell_status', 'water_surface_m')}
        return (list(lines.values()), lakes, int(np.count_nonzero(ground['cell_status'] == UNRESOLVED)),
                data['identity_sha256'], ground)

    def _refine(self, rivers, bounds, level):
        from terrain_pipeline.climate_forcing import MONTH_DAYS
        from terrain_pipeline.common_infra import json_sha256
        from terrain_pipeline.new_world_native_network import refine_world_reach
        from terrain_pipeline.world_skeleton import regional_surface

        spacing, _ = LEVELS[level]
        cut_max = 80. if level == 'country' else 4.

        def bed(x, z):
            return regional_surface(self.world.world_seed, x, z, historical=self.world.historical)[0]

        result = []
        pending = 0
        for river in rivers:
            if not _intersects(river['bounds_m'], bounds):
                continue
            geometry = river['points_xz_m']
            stages = river['stage_m']
            # Only refine the segments within the fixed viewport neighbourhood.
            # Their parent vertex IDs and samples are identical across pages.
            for pos, (start, end) in enumerate(zip(geometry, geometry[1:])):
                x0, z0, x1, z1 = _line_bounds([start, end])
                pad = 3 * spacing
                if not _intersects((x0-pad, z0-pad, x1+pad, z1+pad), bounds):
                    continue
                mean_q = np.dot(river['monthly_q_m3_s'], MONTH_DAYS)/MONTH_DAYS.sum()
                detail = refine_world_reach(start, end, stages[pos:pos+2], mean_q, spacing, bed, max_cut_m=cut_max)
                if detail is None:
                    pending += 1
                    detail = dict(points_xz_m=[start, end], stage_m=stages[pos:pos+2])
                    if 'bed_m' in river:
                        detail['parent_bed_m'] = river['bed_m'][pos:pos+2]
                segment_id = river['id'] if len(geometry) == 2 else json_sha256([river['id'], pos])
                result.append({**{key: val for key, val in river.items() if key != 'bed_m'}, **detail,
                    'id': segment_id, 'parent_segment_id': river['id'],
                    'spacing_m': spacing if 'bed_m' in detail else river['spacing_m'],
                    'bounds_m': _line_bounds(detail['points_xz_m']),
                    'status': 'resolved' if 'bed_m' in detail else 'parent_geometry'})
        return result, pending

    def _fine_lake_stage(self, level, xs, zs, height, sea, lakes, envelope):
        from scipy.ndimage import label
        from terrain_pipeline.drainage import native_node_positions

        stage = np.full(height.shape, np.nan)
        halo_m = 12_000.0 if level == 'country' else 960.0
        ox, oz = float(xs[0]), float(zs[0])
        spacing = float(xs[1] - xs[0])
        seed_boxes = []
        if level == 'town' and envelope is not None:
            p_spacing, p_count = LEVELS['country']
            half = p_spacing * 0.5
            for owner in _tiles('country', envelope):
                parent_terrain = self.reader.terrain('country', owner)
                if parent_terrain is None:
                    continue
                p_surf = parent_terrain['arrays']['water_surface_m']
                rows, cols = np.nonzero(np.isfinite(p_surf))
                if not rows.size:
                    continue
                px0 = owner[0] * p_count * p_spacing
                pz0 = owner[1] * p_count * p_spacing
                for r, c in zip(rows.tolist(), cols.tolist()):
                    cx = px0 + c * p_spacing
                    cz = pz0 + r * p_spacing
                    box = [cx - half, cz - half, cx + half, cz + half]
                    if _intersects(box, envelope):
                        seed_boxes.append((box, float(p_surf[r, c]), None))
        if not seed_boxes:
            for lake in lakes:
                x0, z0, x1, z1 = lake['bounds_m']
                cx = int(round(((x0 + x1) * 0.5) / WORLD_SPACING_M))
                cz = int(round(((z0 + z1) * 0.5) / WORLD_SPACING_M))
                nx, nz = native_node_positions(np.array([cx]), np.array([cz]), WORLD_SPACING_M, self.world.world_seed)
                seed_boxes.append((lake['bounds_m'], float(lake['surface_m']), (float(nx[0]), float(nz[0]))))
        if not seed_boxes:
            return stage

        by_surface = {}
        for box, surf, seed_xy in seed_boxes:
            by_surface.setdefault(round(surf, 6), []).append((box, surf, seed_xy))

        # Protect each parent lake box from being overwritten by a different-level halo.
        box_masks = {}
        for key, group in by_surface.items():
            own = np.zeros(height.shape, dtype=bool)
            for box, _, _ in group:
                x0, z0, x1, z1 = box
                own |= ((xs[None, :] >= x0) & (xs[None, :] < x1) & (zs[:, None] >= z0) & (zs[:, None] < z1))
            box_masks[key] = own
        all_boxes = np.zeros(height.shape, dtype=bool)
        for own in box_masks.values():
            all_boxes |= own

        for key, group in sorted(by_surface.items()):
            surf = group[0][1]
            in_halo = np.zeros(height.shape, dtype=bool)
            for box, _, _ in group:
                x0, z0, x1, z1 = box
                in_halo |= ((xs[None, :] >= x0 - halo_m) & (xs[None, :] < x1 + halo_m) &
                            (zs[:, None] >= z0 - halo_m) & (zs[:, None] < z1 + halo_m))
            other_boxes = all_boxes & ~box_masks[key]
            wet_candidate = (~sea) & (height < surf) & in_halo & ~other_boxes
            comp, _ = label(wet_candidate)
            seed_labels = set()
            for box, _, seed_xy in group:
                if seed_xy is not None:
                    ix = int(round((seed_xy[0] - ox) / spacing))
                    iz = int(round((seed_xy[1] - oz) / spacing))
                    if 0 <= ix < xs.size and 0 <= iz < zs.size and comp[iz, ix] > 0:
                        seed_labels.add(int(comp[iz, ix]))
                        continue
                x0, z0, x1, z1 = box
                xx = np.flatnonzero((xs >= x0) & (xs < x1))
                zz = np.flatnonzero((zs >= z0) & (zs < z1))
                if xx.size and zz.size:
                    sub = comp[np.ix_(zz, xx)]
                    vals = sub[sub > 0]
                    if vals.size:
                        seed_labels.update(int(v) for v in np.unique(vals))
            if seed_labels:
                stage[np.isin(comp, list(seed_labels))] = surf
        return stage

    def _fine_terrain(self, level, tile, rivers, lakes, *, envelope=None):
        from terrain_pipeline.world_skeleton import regional_surface

        spacing, count = LEVELS[level]
        first = np.asarray(tile, np.int64)*count*spacing
        guard = 25 if level == 'country' else 64
        ox, oz = first - guard*spacing
        axis = np.arange(count+1+2*guard)*spacing
        xs = ox + axis
        zs = oz + axis
        if level == 'town' and self.town_terrain in ('td', 'td-anchored'):
            if self.td_bed_provider is not None:
                height = np.asarray(
                    self.td_bed_provider(self.world.world_seed, int(ox), int(oz), int(axis.size), int(axis.size)),
                    dtype=np.float64,
                )
            elif self.town_terrain == 'td-anchored':
                from diffusion.skeleton_td import skeleton_td_anchored_bed

                height, _ = skeleton_td_anchored_bed(self.world.world_seed, int(ox), int(oz), int(axis.size), int(axis.size),
                                                     historical=self.world.historical)
            else:
                from diffusion.skeleton_td import skeleton_td_bed

                height, _ = skeleton_td_bed(self.world.world_seed, int(ox), int(oz), int(axis.size), int(axis.size),
                                            historical=self.world.historical)
            if height.shape != (axis.size, axis.size):
                raise ValueError(f'TD bed shape {height.shape} does not match expected {(axis.size, axis.size)}')
        else:
            height = regional_surface(self.world.world_seed, xs[None, :], zs[:, None],
                                      historical=self.world.historical)[0]
        original = height.copy()
        sea = height <= 0.
        stage = self._fine_lake_stage(level, xs, zs, height, sea, lakes, envelope)
        limit = 80. if level == 'country' else 4.
        points = set()
        for river in rivers:
            if river.get('status') != 'resolved':
                continue
            xy = np.asarray(river['points_xz_m'])
            ij = np.floor((xy - [ox, oz])/spacing + .5).astype(int)
            mask = ((ij >= 0) & (ij < height.shape[0])).all(axis=1)
            x, z = ij[mask].T
            raw = original[z, x]
            center_bed = np.asarray(river['bed_m'])[mask]
            applied = np.maximum(raw-limit, center_bed)
            dry = ~sea[z, x] & ~np.isfinite(stage[z, x])
            np.minimum.at(height, (z[dry], x[dry]), applied[dry])
            points.update(zip(x.tolist(), z.tolist()))
        interior = np.s_[guard:-guard, guard:-guard]
        status = np.where(sea, MODELED_OCEAN, UNRESOLVED).astype(np.uint8)
        status[np.isfinite(stage)] = ROUTED_LAND
        for x, z in points:
            if not sea[z, x]:
                status[z, x] = ROUTED_LAND
        return dict(bed_m=height[interior], cell_status=status[interior], water_surface_m=stage[interior])


def _validate_atlas_terrain(product):
    arrays, meta = product['arrays'], product['metadata']
    _, count = LEVELS[meta['level']]
    if arrays.keys() != {'bed_m', 'cell_status', 'water_surface_m'} or any(
            a.shape != (count+1, count+1) for a in arrays.values()):
        raise ValueError('invalid atlas terrain page')
    if identity(arrays, meta) != product['identity_sha256']:
        raise ValueError('invalid atlas terrain identity')
