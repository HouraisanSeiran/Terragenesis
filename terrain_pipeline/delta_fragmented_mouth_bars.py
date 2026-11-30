"""Finite-stock geological placement of separate near-mouth sand bars.

The metric plan is reusable at another grid spacing. This is an explicitly
constructed geological initial condition, not sediment delivered by a short
river event. Existing dry land, channel corridors and wet exits are preserved.
"""
from dataclasses import asdict, dataclass
import hashlib
import json

import numpy as np
from scipy import ndimage
from scipy.spatial import cKDTree

ALGORITHM_VERSION = 'finite-stock-fragmented-mouth-bars-v1'
# Searching one plan that every saved grid accepts is a different selection
# semantics, so it carries its own identity. ALGORITHM_VERSION keeps meaning the
# single-source placement below; `_rng` deliberately keeps using it so the
# candidate stream of a given grid is unchanged by joint planning.
JOINT_ALGORITHM_VERSION = 'finite-stock-fragmented-mouth-bars-v1-joint-dual-source'


@dataclass(frozen=True)
class MouthBarPolicy:
    maximum_bar_count: int = 36
    maximum_trials: int = 600
    maximum_stock_fraction: float = .12
    maximum_solid_m3: float = 8e6
    minimum_coast_clearance_m: float = 120.
    maximum_coast_distance_m: float = 2200.
    minimum_channel_clearance_m: float = 120.
    minimum_mouth_clearance_m: float = 300.
    maximum_mouth_distance_m: float = 3500.
    minimum_fragment_gap_m: float = 120.
    maximum_source_depth_m: float = 16.
    minimum_length_m: float = 200.
    maximum_length_m: float = 650.
    minimum_width_m: float = 90.
    maximum_width_m: float = 220.
    minimum_crest_m: float = .15
    maximum_crest_m: float = .7
    minimum_fragment_area_m2: float = 2700.

    def __post_init__(self):
        values = np.asarray(list(asdict(self).values()), float)
        if (not np.isfinite(values).all() or np.any(values <= 0)
                or not isinstance(self.maximum_bar_count, int) or not isinstance(self.maximum_trials, int)
                or self.maximum_stock_fraction > 1
                or self.minimum_length_m > self.maximum_length_m
                or self.minimum_width_m > self.maximum_width_m
                or self.minimum_crest_m > self.maximum_crest_m
                or self.minimum_coast_clearance_m >= self.maximum_coast_distance_m
                or self.minimum_mouth_clearance_m >= self.maximum_mouth_distance_m):
            raise ValueError('invalid fragmented mouth bar policy')


def _rng(world_seed):
    digest = hashlib.sha256(f'{ALGORITHM_VERSION}:{int(world_seed)}'.encode()).digest()
    return np.random.default_rng(int.from_bytes(digest[:8], 'little'))


def _ocean(bed, valid, seeds):
    wet = valid & (bed < 0.)
    return ndimage.binary_propagation(seeds & wet, mask=wet)


def _constraints(bed, valid, seeds, channel, site, mouths, policy):
    dx = float(site['spacing_m'])
    ocean = _ocean(bed, valid, seeds)
    shore_distance = ndimage.distance_transform_edt(valid & (bed < 0.))*dx
    channel_distance = ndimage.distance_transform_edt(~channel)*dx
    mouth_uv = np.array([m['uv_m'] for m in mouths], float)
    tree = cKDTree(mouth_uv)
    rc = np.argwhere(ocean & (shore_distance >= policy.minimum_coast_clearance_m)
        & (shore_distance <= policy.maximum_coast_distance_m)
        & (channel_distance >= policy.minimum_channel_clearance_m)
        & (bed >= -policy.maximum_source_depth_m))
    uv = np.array([site['u0_m'], site['v0_m']])+(rc+.5)*dx
    distance, nearest = tree.query(uv)
    clearance = np.array([max(policy.minimum_mouth_clearance_m, 2*m['width_m']) for m in mouths])
    keep = (distance >= clearance[nearest]) & (distance <= policy.maximum_mouth_distance_m)
    rc, uv, nearest, distance = rc[keep], uv[keep], nearest[keep], distance[keep]
    allowed = ocean & (shore_distance >= policy.minimum_coast_clearance_m)
    allowed &= channel_distance >= policy.minimum_channel_clearance_m
    allowed &= bed >= -policy.maximum_source_depth_m
    # Keep every actual mouth's exit clear, not only that of the nearest mouth.
    for mouth, radius in zip(mouth_uv, clearance):
        lo = np.maximum(np.floor((mouth-radius-[site['u0_m'],site['v0_m']])/dx).astype(int), 0)
        hi = np.minimum(np.ceil((mouth+radius-[site['u0_m'],site['v0_m']])/dx).astype(int)+1, bed.shape)
        rows, cols = np.meshgrid(np.arange(lo[0],hi[0]),np.arange(lo[1],hi[1]),indexing='ij')
        points = np.stack([site['u0_m']+(rows+.5)*dx,site['v0_m']+(cols+.5)*dx],axis=-1)
        allowed[rows,cols] &= np.linalg.norm(points-mouth,axis=-1) >= radius
    return ocean, allowed, rc, uv, nearest, distance


def _patch(bed, site, bar):
    dx = float(site['spacing_m'])
    centre = np.asarray(bar['centre_uv_m'], float)
    half_length, half_width = bar['length_m']/2., bar['width_m']/2.
    radius = 2.5*max(half_length, half_width)
    lo = np.maximum(np.floor((centre-radius-[site['u0_m'],site['v0_m']])/dx).astype(int),0)
    hi = np.minimum(np.ceil((centre+radius-[site['u0_m'],site['v0_m']])/dx).astype(int)+1,bed.shape)
    rows,cols = np.meshgrid(np.arange(lo[0],hi[0]),np.arange(lo[1],hi[1]),indexing='ij')
    points = np.stack([site['u0_m']+(rows+.5)*dx,site['v0_m']+(cols+.5)*dx],axis=-1)
    direction = np.asarray(bar['direction_uv'], float)
    normal = np.array([-direction[1],direction[0]])
    along = (points-centre)@direction/half_length
    across = (points-centre)@normal/half_width
    theta = np.arctan2(across,along)
    phase = bar['outline_phases_rad']
    outline = 1.+.12*np.sin(3*theta+phase[0])+.07*np.sin(5*theta+phase[1])
    radial = np.hypot(along,across)/outline
    fade = np.clip(2.-radial,0.,1.)
    fade = fade*fade*(3.-2.*fade)
    crest = bar['crest_m']*np.maximum(1.-radial**2,0.)**2
    crop = np.s_[lo[0]:hi[0],lo[1]:hi[1]]
    target = bed[crop]+(crest-bed[crop])*fade
    return crop, np.maximum(target-bed[crop],0.)


def _candidates(bed, site, valid, seeds, channel, mouths, policy, world_seed, trials):
    """Deterministic candidate stream for one grid; the single search step."""
    ocean, allowed, rc, uv, nearest, distance = _constraints(
        bed, valid, seeds, channel, site, mouths, policy)
    rng = _rng(world_seed)
    candidates = []
    if not len(rc):
        return candidates
    q = np.array([m['discharge_m3_s'] for m in mouths],float)
    weight = q[nearest]**.4/(1.+distance/600.)*np.exp(bed[tuple(rc.T)]/10.)
    score = -np.log(np.maximum(rng.random(len(rc)),1e-15))/weight
    for index in np.argsort(score,kind='stable')[:trials]:
        mouth = mouths[int(nearest[index])]
        angle = rng.uniform(-.65,.65)
        direction = np.asarray(mouth['direction_uv'],float)
        direction = np.array([direction[0]*np.cos(angle)-direction[1]*np.sin(angle),
                              direction[0]*np.sin(angle)+direction[1]*np.cos(angle)])
        candidates.append(dict(source_mouth_id=int(mouth['id']), centre_uv_m=uv[index].tolist(),
            direction_uv=direction.tolist(), length_m=float(np.exp(rng.uniform(np.log(policy.minimum_length_m),np.log(policy.maximum_length_m)))),
            width_m=float(np.exp(rng.uniform(np.log(policy.minimum_width_m),np.log(policy.maximum_width_m)))),
            crest_m=float(rng.uniform(policy.minimum_crest_m,policy.maximum_crest_m)),
            outline_phases_rad=rng.uniform(0,2*np.pi,2).tolist()))
    return candidates


def _new_search_grid(bed, site, valid_mask, ocean_seed_mask, channel_mask, mouths,
                     *, policy, available_solid_m3, porosity):
    """Mutable placement state for one saved grid; the same accept steps below."""
    bed = np.asarray(bed,float)
    valid,seeds,channel = [np.asarray(a,bool) for a in (valid_mask,ocean_seed_mask,channel_mask)]
    if (bed.ndim != 2 or any(a.shape != bed.shape for a in (valid,seeds,channel))
            or not np.isfinite(bed).all() or not mouths or not np.isfinite(available_solid_m3)
            or available_solid_m3 < 0 or not 0 <= porosity < 1):
        raise ValueError('finite source bed, masks, mouths and construction stock required')
    dx = float(site['spacing_m'])
    ocean,allowed,rc,uv,nearest,distance = _constraints(bed,valid,seeds,channel,site,mouths,policy)
    mouth_rc = np.floor((np.array([m['uv_m'] for m in mouths])-[site['u0_m'],site['v0_m']])/dx).astype(int)
    if (np.any(mouth_rc<0) or np.any(mouth_rc>=bed.shape)
            or not np.all(ocean[tuple(mouth_rc.T)])):
        raise ValueError('all mouths must start in saved seed-connected sea')
    return dict(bed=bed,site=site,valid=valid,seeds=seeds,channel=channel,mouths=mouths,
        policy=policy,dx=dx,factor=dx**2*(1.-porosity),allowed=allowed,mouth_rc=mouth_rc,
        budget=min(float(available_solid_m3)*policy.maximum_stock_fraction,policy.maximum_solid_m3),
        result=bed.copy(),sand=np.zeros(bed.shape,bool),dry_guard=np.zeros(bed.shape,bool),used=0.)


def _attempt(grid, candidate):
    """Run the unchanged accept steps for one candidate; no mutation on failure."""
    policy = grid['policy']
    dx = grid['dx']
    bed, result = grid['bed'], grid['result']
    crop,rise = _patch(bed,grid['site'],candidate)
    rise = np.where(grid['allowed'][crop],rise,0.)
    proposed = np.maximum(result[crop],bed[crop]+rise)
    dry = (proposed>=0.) & (result[crop]<0.)
    labels,count = ndimage.label(dry)
    areas = np.bincount(labels.ravel(),minlength=count+1)*dx**2
    if not count or areas[1:].max() < policy.minimum_fragment_area_m2:
        return dict(ok=False,reason='fragment')
    # A clipped candidate may have several emergent pieces. Retain one resolved
    # body and its own underwater apron; later candidates add fragments with the
    # same explicit physical gap.
    largest = int(np.argmax(areas[1:])+1)
    nearest_dry = ndimage.distance_transform_edt(labels==0,return_distances=False,return_indices=True)
    catchment = labels[tuple(nearest_dry)] == largest
    proposed = np.where(catchment,proposed,result[crop])
    dry = (proposed>=0.) & (result[crop]<0.)
    added = proposed-result[crop]
    if np.any(dry & grid['dry_guard'][crop]):
        return dict(ok=False,reason='gap')
    solid = float(added.sum()*grid['factor'])
    if solid > grid['budget']-grid['used']+1e-7:
        return dict(ok=False,reason='budget')
    previous = result[crop].copy()
    result[crop] = proposed
    # This guards actual sea paths, including narrow bays between bars.
    wet = _ocean(result,grid['valid'],grid['seeds'])
    if not np.all(wet[tuple(grid['mouth_rc'].T)]):
        result[crop] = previous
        return dict(ok=False,reason='exit')
    result[crop] = previous
    return dict(ok=True,reason=None,crop=crop,proposed=proposed,dry=dry,solid=solid)


def _commit(grid, trial):
    policy = grid['policy']
    grid['result'][trial['crop']] = trial['proposed']
    grid['sand'][trial['crop']] |= trial['dry']
    # A physical metre-space gap survives independently of display pixels.
    grid['dry_guard'] = ndimage.distance_transform_edt(~grid['sand'])*grid['dx'] < policy.minimum_fragment_gap_m
    grid['used'] += trial['solid']


def _report(grid, policy, world_seed, available_solid_m3, accepted, rejected, *,
            algorithm_version=ALGORITHM_VERSION):
    factor = grid['factor']
    thickness = grid['result']-grid['bed']
    measured = float(thickness.sum()*factor)
    return dict(algorithm_version=algorithm_version, world_seed=int(world_seed),policy=asdict(policy),
        source_stock_solid_m3=float(available_solid_m3),budget_solid_m3=grid['budget'],
        construction_stock_consumed_solid_m3=measured,remaining_source_stock_solid_m3=float(available_solid_m3)-measured,
        ledger_residual_solid_m3=measured-grid['used'],external_input_solid_m3=0.,physical_elapsed_seconds=0.,
        accepted=accepted,rejected=rejected,accepted_bar_count=len(accepted),
        resolved_emergent_components=int(ndimage.label(grid['sand'])[1]),new_sand_area_m2=float(grid['sand'].sum()*grid['dx']**2),
        mouth_sea_paths_preserved=bool(np.all(_ocean(grid['result'],grid['valid'],grid['seeds'])[tuple(grid['mouth_rc'].T)])),
        semantics='Finite construction-stock relocation into declared geological t=0 mouth bars; not short-event formation',
        source_bed_sha256=hashlib.sha256(grid['bed'].astype('<f8').tobytes()).hexdigest())


def build_fragmented_mouth_bars(bed_m, site, valid_mask, ocean_seed_mask, channel_mask, mouths,
        *, available_solid_m3, porosity=.4, world_seed, policy=MouthBarPolicy(), plan=None):
    """Return saved-bed changes, a metric bar plan and an explicit finite ledger.

    ``mouths`` rows carry id, uv_m, direction_uv, discharge_m3_s, width_m.
    Supply must be a named caller-owned construction stock. A supplied plan
    replays the same metric candidates; bathymetry and grid-resolved counts
    may differ between source grids. There is no external river supply here.
    """
    grid = _new_search_grid(bed_m, site, valid_mask, ocean_seed_mask, channel_mask, mouths,
        policy=policy, available_solid_m3=available_solid_m3, porosity=porosity)
    if plan is None:
        candidates = _candidates(grid['bed'], site, grid['valid'], grid['seeds'], grid['channel'],
            mouths, policy, world_seed, policy.maximum_trials)
    else:
        candidates = list(plan)
    accepted, rejected = [],dict(budget=0,fragment=0,gap=0,exit=0)
    for candidate in candidates:
        if len(accepted) >= policy.maximum_bar_count:
            break
        trial = _attempt(grid,candidate)
        if not trial['ok']:
            rejected[trial['reason']]+=1
            continue
        _commit(grid,trial)
        accepted.append(dict(candidate, placed_solid_m3=trial['solid'],
            emergent_area_m2=float(trial['dry'].sum()*grid['dx']**2)))
    return dict(bed=grid['result'],sand=grid['sand'],deposit_thickness_m=grid['result']-grid['bed'],
        plan=accepted,report=_report(grid,policy,world_seed,available_solid_m3,accepted,rejected))


def plan_fragmented_mouth_bars_joint(grids, *, world_seed, policy=MouthBarPolicy(),
        candidate_orders):
    """Search one metric plan that every listed saved grid accepts on its own bed.

    This is a distinct selection semantics from :func:`build_fragmented_mouth_bars`,
    hence :data:`JOINT_ALGORITHM_VERSION`. Each candidate is generated from one
    grid's deterministic stream and then run through the unchanged accept steps on
    every grid; it is committed to all of them or to none, so no grid's stock is
    consumed by a bar the others reject. No threshold, crest, gap, area, seed or
    stock value is altered, and no existing land is moved.

    ``grids`` is a sequence (coarse-first order is the caller's choice) of dicts
    with ``bed``, ``site``, ``valid_mask``, ``ocean_seed_mask``, ``channel_mask``,
    ``mouths``, ``porosity`` and that grid's own ``available_solid_m3``. Every grid
    keeps its own finite stock and ledger; nothing is shared between them.
    ``candidate_orders`` gives, per entry of ``grids``, how many candidates of that
    grid's stream to try, in sequence. Returns ``(results, plan, report)`` where
    ``results`` mirrors ``grids``.
    """
    if not grids or len(candidate_orders) != len(grids):
        raise ValueError('joint planning needs one candidate budget per grid')
    if any(not isinstance(n, int) or isinstance(n, bool) or n <= 0 for n in candidate_orders):
        raise ValueError('candidate budgets must be positive integers')
    if policy.maximum_bar_count <= 0:
        raise ValueError('joint planning needs a positive bar budget')
    stocks = [entry.get('available_solid_m3') for entry in grids]
    if any(stock is None or not np.isfinite(stock) or stock < 0 for stock in stocks):
        raise ValueError('every grid needs its own finite construction stock')
    searches = [_new_search_grid(entry['bed'], entry['site'], entry['valid_mask'],
            entry['ocean_seed_mask'], entry['channel_mask'], entry['mouths'],
            policy=policy, available_solid_m3=stock,
            porosity=entry.get('porosity', .4)) for entry, stock in zip(grids, stocks)]
    streams = [(index, candidate) for index, budget in enumerate(candidate_orders)
        for candidate in _candidates(searches[index]['bed'], searches[index]['site'],
            searches[index]['valid'], searches[index]['seeds'], searches[index]['channel'],
            searches[index]['mouths'], policy, world_seed, budget)]
    accepted = []
    committed = []
    rejected = dict(budget=0,fragment=0,gap=0,exit=0)
    rejected_by_grid = [dict(budget=0,fragment=0,gap=0,exit=0) for _ in searches]
    for index, candidate in streams:
        if len(accepted) >= policy.maximum_bar_count:
            break
        trials, refused = [], None
        for position, search in enumerate(searches):
            trial = _attempt(search, candidate)
            if not trial['ok']:
                rejected[trial['reason']] += 1
                rejected_by_grid[position][trial['reason']] += 1
                refused = trial['reason']
                break
            trials.append(trial)
        if refused is not None:
            continue
        for search, trial in zip(searches, trials):
            _commit(search, trial)
        accepted.append(dict(candidate, candidate_source_grid=index))
        committed.append(trials)
    results = [dict(bed=search['result'], sand=search['sand'],
        deposit_thickness_m=search['result']-search['bed'], plan=[],
        report=_report(search, policy, world_seed, stock, [], rejected,
            algorithm_version=JOINT_ALGORITHM_VERSION))
        for search, stock in zip(searches, stocks)]
    # Each grid records the solid and area it actually received, against its own
    # stock: a single shared figure would misreport the grid that resolves the same
    # plan differently or spends from a different finite source.
    for position, (result, search, own, stock) in enumerate(
            zip(results, searches, rejected_by_grid, stocks)):
        rows = []
        for row, per_grid in zip(accepted, committed):
            trial = per_grid[position]
            rows.append(dict(row, placed_solid_m3=float(trial['solid']),
                emergent_area_m2=float(trial['dry'].sum()*search['dx']**2)))
        result['plan'] = rows
        result['report'] = _report(search, policy, world_seed, stock, rows, rejected,
            algorithm_version=JOINT_ALGORITHM_VERSION)
        result['report']['rejected_by_grid'] = own
    report = dict(algorithm_version=JOINT_ALGORITHM_VERSION, world_seed=int(world_seed),
        policy=asdict(policy), candidate_orders=list(candidate_orders),
        candidate_grid_order=list(range(len(searches))),
        grid_spacings=[float(search['dx']) for search in searches],
        accepted_bar_count=len(accepted), rejected=rejected, rejected_by_grid=rejected_by_grid,
        source_stock_solid_m3=[float(stock) for stock in stocks],
        budgets_solid_m3=[search['budget'] for search in searches],
        consumed_solid_m3=[float((search['result']-search['bed']).sum()*search['factor']) for search in searches],
        semantics='One metric plan jointly validated on every listed saved bed; a candidate refused by '
                  'any grid is not committed anywhere, so no grid spends stock on it. Placement itself '
                  'reuses the unchanged single-source accept steps and thresholds.')
    return results, accepted, report
