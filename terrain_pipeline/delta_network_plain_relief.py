"""Finite geological redistribution within original-bed bank-reachable units.

This initializes relief; it creates neither physical elapsed time nor water.
All coordinates are native raster row/column indices and metric lengths.
"""
from collections import deque
from dataclasses import asdict, dataclass
import math

import numpy as np
from scipy import ndimage


@dataclass(frozen=True)
class PlainReliefConfig:
    max_path_m: float = 2500.
    far_start_m: float = 700.
    far_full_m: float = 1500.
    max_raise_m: float = .6
    max_lower_m: float = .25
    stage_clearance_m: float = .05
    min_dry_bed_m: float = .05

    def __post_init__(self):
        values = asdict(self)
        if any(isinstance(v, bool) or not isinstance(v, (int, float))
               or not math.isfinite(v) for v in values.values()):
            raise ValueError('plain relief parameters must be finite numbers')
        if (not 0 < self.far_start_m < self.far_full_m <= self.max_path_m
                or min(self.max_raise_m, self.max_lower_m, self.stage_clearance_m) < 0):
            raise ValueError('invalid plain relief lengths or capacities')

    def identity(self):
        return dict(algorithm='finite-bank-reachable-geological-relief-v1', **asdict(self))


def _mask(value, shape, name):
    array = np.asarray(value)
    if array.shape != shape or array.dtype.kind != 'b':
        raise ValueError(f'{name} must be a matching boolean raster')
    return array


def _bank_groups(bank_faces, shape):
    groups = {}
    for face in bank_faces:
        try:
            bank = face['bank_id']
            cell = tuple(face['outer_cell'])
            stage = float(face['stage_limit_m'])
            crest = float(face['face_crest_m'])
            scale = float(face['deposition_scale_m'])
        except (KeyError, TypeError, ValueError) as exc:
            raise ValueError('invalid bank face record') from exc
        if (isinstance(bank, (bool, np.bool_)) or not isinstance(bank, (int, np.integer))
                or bank < 0 or bank > np.iinfo(np.int64).max
                or len(cell) != 2
                or any(isinstance(v, (bool, np.bool_)) or not isinstance(v, (int, np.integer)) for v in cell)
                or not all(0 <= cell[i] < shape[i] for i in range(2))
                or not np.isfinite([stage, crest, scale]).all() or scale <= 0):
            raise ValueError('invalid bank face values')
        bank = int(bank)
        group = groups.setdefault(bank, dict(stage=stage, scale=scale, faces=set()))
        if group['stage'] != stage or group['scale'] != scale:
            raise ValueError('one bank_id must share its stage and deposition scale')
        group['faces'].add((int(cell[0]), int(cell[1]), crest))
    return groups


def _bank_distance(bed, eligible, group, spacing, maximum):
    """Independent multi-face BFS; no competing bank can prune this search."""
    distance = np.full(bed.shape, np.inf)
    queue = deque()
    stage = group['stage']
    initial = .5 * spacing
    for row, col, crest in sorted(group['faces']):
        if (initial <= maximum and eligible[row, col]
                and max(crest, bed[row, col]) < stage and not np.isfinite(distance[row, col])):
            distance[row, col] = initial
            queue.append((row, col))
    rows, cols = bed.shape
    while queue:
        row, col = queue.popleft()
        candidate = distance[row, col] + spacing
        if candidate > maximum:
            continue
        for rr, cc in ((row - 1, col), (row, col - 1), (row, col + 1), (row + 1, col)):
            if (0 <= rr < rows and 0 <= cc < cols and eligible[rr, cc]
                    and not np.isfinite(distance[rr, cc])
                    and max(bed[row, col], bed[rr, cc]) < stage):
                distance[rr, cc] = candidate
                queue.append((rr, cc))
    return distance


def _smoothstep(value):
    value = np.clip(value, 0., 1.)
    return value * value * (3. - 2. * value)


def redistribute_plain(bed_m, td_original_bed_m, *, eligible_mask, donor_mask,
                       bank_faces, spacing_m, porosity=.4, config=PlainReliefConfig()):
    """Pair bounded cuts and fills within each closest-bank D4 component.

    Masks supplied by the adapter exclude rivers, protected terrain and coast.
    Donors must be a subset of eligible terrain. Bedrock floor is original TD.
    No-op bed outputs retain the original input dtype and exact values.
    """
    original = np.asarray(bed_m)
    bed = np.asarray(bed_m, dtype=np.float64)
    td = np.asarray(td_original_bed_m, dtype=np.float64)
    if (bed.ndim != 2 or not bed.size or td.shape != bed.shape
            or not np.isfinite(bed).all() or not np.isfinite(td).all()):
        raise ValueError('matching finite two-dimensional beds required')
    if (isinstance(spacing_m, (bool, np.bool_)) or isinstance(porosity, (bool, np.bool_))
            or not np.isfinite([spacing_m, porosity]).all()
            or spacing_m <= 0 or not 0 <= porosity < 1):
        raise ValueError('invalid metric spacing or porosity')
    if not isinstance(config, PlainReliefConfig):
        raise ValueError('invalid plain relief configuration')
    eligible = _mask(eligible_mask, bed.shape, 'eligible_mask')
    donors = _mask(donor_mask, bed.shape, 'donor_mask')
    if np.any(donors & ~eligible):
        raise ValueError('donor_mask must be a subset of eligible_mask')
    groups = _bank_groups(bank_faces, bed.shape)
    distance = np.full(bed.shape, np.inf)
    owner = np.full(bed.shape, -1, dtype=np.int64)
    for bank, group in sorted(groups.items()):
        candidate = _bank_distance(bed, eligible, group, float(spacing_m), config.max_path_m)
        closer = candidate < distance
        distance[closer] = candidate[closer]
        owner[closer] = bank
    reachable = owner >= 0
    raised = np.zeros(bed.shape)
    lowered = np.zeros(bed.shape)
    receivers = np.zeros(bed.shape, bool)
    donor_candidates = np.zeros(bed.shape, bool)
    factor = float(spacing_m) ** 2 * (1. - porosity)
    components = []
    for bank, group in sorted(groups.items()):
        owned = owner == bank
        labels, count = ndimage.label(owned)
        local_distance = np.where(owned, distance, 0.)
        near = np.exp(-local_distance / group['scale'])
        near *= 1. - _smoothstep(local_distance / config.far_start_m)
        room = np.minimum(config.max_raise_m * near,
                          np.maximum(group['stage'] - config.stage_clearance_m - bed, 0.))
        room *= owned & (distance < config.far_start_m)
        far = _smoothstep((local_distance - config.far_start_m)
                          / (config.far_full_m - config.far_start_m))
        capacity = np.minimum(config.max_lower_m * far, np.maximum(bed - td, 0.))
        capacity = np.minimum(capacity, np.maximum(bed - config.min_dry_bed_m, 0.))
        capacity *= owned & donors & (distance > config.far_start_m)
        receivers |= room > 0
        donor_candidates |= capacity > 0
        for component in range(1, count + 1):
            cells = labels == component
            receiver_capacity = float(room[cells].sum(dtype=np.float64) * factor)
            donor_capacity = float(capacity[cells].sum(dtype=np.float64) * factor)
            amount = min(receiver_capacity, donor_capacity)
            if amount > 0:
                raised[cells] = room[cells] * (amount / receiver_capacity) * factor
                lowered[cells] = capacity[cells] * (amount / donor_capacity) * factor
            added = float(raised[cells].sum(dtype=np.float64))
            removed = float(lowered[cells].sum(dtype=np.float64))
            components.append(dict(bank_id=bank, component_id=component,
                cell_count=int(cells.sum()), receiver_capacity_solid_m3=receiver_capacity,
                donor_capacity_solid_m3=donor_capacity, raised_solid_m3=added,
                lowered_solid_m3=removed, solid_residual_m3=removed - added))
    changed = (raised > 0) | (lowered > 0)
    result_bed = original.copy()
    if changed.any():
        result_bed = bed.copy()
        result_bed[changed] += (raised[changed] - lowered[changed]) / factor
    added = float(raised.sum(dtype=np.float64))
    removed = float(lowered.sum(dtype=np.float64))
    ledger = dict(raised_solid_m3=added, lowered_solid_m3=removed,
        unplaced_solid_m3=0., external_input_solid_m3=0., physical_event_input_solid_m3=0.,
        physical_elapsed_seconds=0., water_created_m3=0., solid_residual_m3=removed - added,
        dem_net_solid_m3=float(((result_bed - bed) * factor).sum(dtype=np.float64)),
        reachable_cell_count=int(reachable.sum()), changed_cell_count=int(changed.sum()),
        components=components)
    return dict(bed_m=result_bed, raised_solid_m3=raised, lowered_solid_m3=lowered,
        path_distance_m=distance, owner_bank_id=owner, reachable_mask=reachable,
        receiver_mask=receivers, donor_mask=donor_candidates, ledger=ledger,
        identity=dict(config.identity(), spacing_m=float(spacing_m), porosity=float(porosity)))
