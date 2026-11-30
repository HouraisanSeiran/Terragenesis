"""Finite prescribed geological t0 slots; inactive geometry, age/history unknown.

Rows are local u, columns local v. Origins are grid corners in metres.
This Module neither generates historical routes nor advances physical time.
"""
from dataclasses import asdict, dataclass
import math

import numpy as np
from scipy import ndimage


@dataclass(frozen=True)
class RelictSlotConfig:
    shoulder_width_m: float = 400.
    max_raise_m: float = .15
    min_dry_bed_m: float = .05

    def __post_init__(self):
        values = asdict(self).values()
        if any(isinstance(v, (bool, np.bool_)) or not isinstance(v, (int, float))
               or not math.isfinite(v) for v in values):
            raise ValueError('slot configuration must contain finite numbers')
        if self.shoulder_width_m <= 0 or self.max_raise_m < 0 or self.min_dry_bed_m < .05:
            raise ValueError('invalid shoulder capacity or dry floor')

    def identity(self):
        return dict(algorithm='finite-prescribed-relict-slots-v1', **asdict(self))


def _specs(slot_specs):
    result = []
    ids = set()
    for spec in slot_specs:
        try:
            slot_id = spec['slot_id']
            path = np.asarray(spec['path_uv_m'], dtype=np.float64)
            dimensions = [spec[k] for k in ('width_m', 'depth_m', 'end_taper_m')]
            if any(isinstance(v, (bool, np.bool_)) for v in dimensions):
                raise ValueError('slot dimensions cannot be booleans')
            width, depth, taper = map(float, dimensions)
        except (KeyError, TypeError, ValueError) as exc:
            raise ValueError('invalid slot specification') from exc
        if (isinstance(slot_id, (bool, np.bool_)) or not isinstance(slot_id, (int, np.integer))
                or slot_id < 0 or slot_id > np.iinfo(np.int64).max or slot_id in ids
                or path.ndim != 2 or path.shape[1] != 2 or len(path) < 2
                or not np.isfinite(path).all() or not np.isfinite([width, depth, taper]).all()
                or min(width, depth, taper) <= 0):
            raise ValueError('slots require unique nonnegative integer ids and finite positive dimensions')
        lengths = np.linalg.norm(np.diff(path, axis=0), axis=1)
        if np.any(lengths <= 0):
            raise ValueError('slot path segments must have positive length')
        ids.add(slot_id)
        result.append(dict(slot_id=int(slot_id), path_uv_m=path.tolist(), width_m=width,
                           depth_m=depth, end_taper_m=taper))
    return sorted(result, key=lambda spec: spec['slot_id'])


def _geometry(spec, shape, origin, spacing, shoulder):
    path = np.asarray(spec['path_uv_m'])
    radius = spec['width_m'] / 2.
    # Only the bounded metric crop is materialized, including exterior shoulders.
    lower = np.maximum(0, np.floor((path.min(axis=0) - radius - shoulder - origin) / spacing).astype(int))
    upper = np.minimum(shape, np.ceil((path.max(axis=0) + radius + shoulder - origin) / spacing).astype(int))
    lower = np.minimum(lower, shape)
    upper = np.maximum(upper, lower)
    crop = tuple(slice(int(a), int(b)) for a, b in zip(lower, upper))
    u = origin[0] + (np.arange(lower[0], upper[0]) + .5) * spacing
    v = origin[1] + (np.arange(lower[1], upper[1]) + .5) * spacing
    uu, vv = np.meshgrid(u, v, indexing='ij')
    distance = np.full(uu.shape, np.inf)
    along = np.zeros(uu.shape)
    offset = 0.
    for start, end in zip(path[:-1], path[1:]):
        vector = end - start
        length = float(np.linalg.norm(vector))
        t = np.clip(((uu - start[0]) * vector[0] + (vv - start[1]) * vector[1]) / length**2, 0., 1.)
        candidate = np.hypot(uu - start[0] - t * vector[0], vv - start[1] - t * vector[1])
        closer = candidate < distance
        along[closer] = offset + t[closer] * length
        distance = np.minimum(distance, candidate)
        offset += length
    end_fraction = np.clip(np.minimum(along, offset - along) / spec['end_taper_m'], 0., 1.)
    taper = end_fraction**2 * (3. - 2. * end_fraction)
    footprint = (distance < radius) & (taper > 0.)
    depth = np.where(footprint, spec['depth_m'] * np.cos(np.pi * distance / spec['width_m'])**2 * taper, 0.)
    exterior = (distance >= radius) & (distance < radius + shoulder) & (taper > 0.)
    weights = np.where(exterior, np.cos(.5 * np.pi * np.clip((distance - radius) / shoulder, 0., 1.))**2 * taper, 0.)
    return crop, footprint, depth, weights


def _allocate(amount, capacity, weights):
    """Weighted finite fill, saturating individual cells without losing stock."""
    fill = np.zeros_like(capacity)
    remaining = amount
    active = (capacity > 0.) & (weights > 0.)
    while remaining > 0. and np.any(active):
        proposal = remaining * weights[active] / weights[active].sum()
        room = capacity[active] - fill[active]
        increment = np.minimum(proposal, room)
        fill[active] += increment
        remaining = max(0., amount - float(fill.sum()))
        saturated = proposal >= room
        if not np.any(saturated):
            break
        active &= fill < capacity
    return fill


def construct_relict_slots(bed_m, td_original_bed_m, *, eligible_mask, slot_specs,
                           origin_uv_m, spacing_m, porosity=.4, config=RelictSlotConfig()):
    """Return bounded cut/fill arrays and explicit per-slot disposition records.

    Specifications are processed by id; the later overlapping slot is rejected.
    All represented cut footprints (even rejected ones) are excluded from fill.
    The entire path's metric bounding envelope expanded by half-width must fit
    inside the grid. This conservative near-boundary constraint also includes
    tapered ends; a clipped route is never accepted as a complete prescription.
    Requested solid is the prescribed profile before TD/dry-floor/capacity caps;
    unmet solid includes all of those limitations. No-op beds retain input bytes.
    """
    original = np.asarray(bed_m)
    bed = np.asarray(bed_m, dtype=np.float64)
    td = np.asarray(td_original_bed_m, dtype=np.float64)
    eligible = np.asarray(eligible_mask)
    origin = np.asarray(origin_uv_m, dtype=np.float64)
    if (bed.ndim != 2 or not bed.size or td.shape != bed.shape
            or not np.isfinite(bed).all() or not np.isfinite(td).all()):
        raise ValueError('matching finite two-dimensional beds required')
    if eligible.shape != bed.shape or eligible.dtype.kind != 'b':
        raise ValueError('eligible_mask must be a matching boolean raster')
    if (origin.shape != (2,) or not np.isfinite(origin).all()
            or isinstance(spacing_m, (bool, np.bool_)) or isinstance(porosity, (bool, np.bool_))
            or not np.isfinite([spacing_m, porosity]).all() or spacing_m <= 0 or not 0 <= porosity < 1):
        raise ValueError('invalid grid origin, spacing or porosity')
    if not isinstance(config, RelictSlotConfig):
        raise ValueError('invalid relict slot configuration')
    specs = _specs(slot_specs)
    factor = float(spacing_m)**2 * (1. - porosity)
    cut = np.zeros(bed.shape)
    fill = np.zeros(bed.shape)
    footprint_ids = np.full(bed.shape, -1, dtype=np.int64)
    all_footprints = np.zeros(bed.shape, bool)
    geometries = []
    for spec in specs:
        geometry = None
        if spec['width_m'] >= 2. * spacing_m:
            geometry = _geometry(spec, bed.shape, origin, spacing_m, config.shoulder_width_m)
            crop, footprint, _, _ = geometry
            all_footprints[crop] |= footprint
        geometries.append(geometry)
    records = []
    reserved = np.zeros(bed.shape, bool)
    for spec, geometry in zip(specs, geometries):
        record = dict(spec, prescription='prescribed geological t0', geometry_state='inactive',
                      age_history='unknown', requested_cut_solid_m3=0., available_cut_solid_m3=0.,
                      cut_solid_m3=0., fill_solid_m3=0., unmet_cut_solid_m3=0.)
        records.append(record)
        if geometry is None:
            record.update(status='unrepresentable', reason='width_below_two_cells')
            continue
        crop, footprint, desired, weights = geometry
        requested = float(desired.sum()) * factor
        record.update(requested_cut_solid_m3=requested, unmet_cut_solid_m3=requested)
        overlaps = bool(np.any(reserved[crop] & footprint))
        reserved[crop] |= footprint
        path = np.asarray(spec['path_uv_m'])
        radius = spec['width_m'] / 2.
        if (np.any(path.min(axis=0) - radius < origin)
                or np.any(path.max(axis=0) + radius > origin + np.asarray(bed.shape) * spacing_m)):
            record.update(status='rejected', reason='cut_envelope_outside_grid')
            continue
        if not np.any(footprint):
            record.update(status='unrepresentable', reason='no_nonzero_cut_cells')
            continue
        if np.any(footprint & ~eligible[crop]):
            record.update(status='rejected', reason='ineligible_cut_footprint')
            continue
        if overlaps:
            record.update(status='rejected', reason='overlapping_cut_footprint')
            continue
        footprint_ids[crop][footprint] = spec['slot_id']
        room_to_cut = np.maximum(0., bed[crop] - np.maximum(td[crop], config.min_dry_bed_m))
        proposed_cut = np.minimum(desired, room_to_cut)
        available = float(proposed_cut.sum()) * factor
        # D4 traversal stays inside this slot's bounded, compact band and cannot
        # cross an excluded cell or another slot's footprint.
        traversable = eligible[crop] & (footprint | ((weights > 0.) & ~all_footprints[crop]))
        reached = ndimage.binary_propagation(footprint, mask=traversable,
                                             structure=ndimage.generate_binary_structure(2, 1))
        receiver = reached & (weights > 0.) & ~all_footprints[crop]
        capacity = np.where(receiver, np.maximum(0., config.max_raise_m - fill[crop] / factor) * factor, 0.)
        amount = min(available, float(capacity.sum()))
        placed = _allocate(amount, capacity, weights)
        actual = float(placed.sum())
        removed = proposed_cut * (actual / available) * factor if available > 0. else np.zeros_like(desired)
        cut[crop] += removed
        fill[crop] += placed
        record.update(status='accepted', reason='paired_local_stock' if actual else 'no_paired_capacity',
                      available_cut_solid_m3=available, cut_solid_m3=float(removed.sum()),
                      fill_solid_m3=actual, unmet_cut_solid_m3=max(0., requested - actual))
    changed = bool(np.any(cut) or np.any(fill))
    output = bed + (fill - cut) / factor if changed else original.copy()
    gross_cut, gross_fill = float(cut.sum()), float(fill.sum())
    net = float(np.sum((output.astype(np.float64) - bed) * factor))
    return dict(bed_m=output, cut_solid_m3=cut, fill_solid_m3=fill,
                slot_footprint_ids=footprint_ids, slot_records=records,
                ledger=dict(gross_cut_solid_m3=gross_cut, gross_fill_solid_m3=gross_fill,
                            net_dem_solid_m3=net, solid_residual_m3=gross_fill - gross_cut,
                            dem_reconciliation_residual_m3=net - (gross_fill - gross_cut),
                            unmet_cut_solid_m3=sum(r['unmet_cut_solid_m3'] for r in records),
                            external_solid_m3=0., event_solid_m3=0., water_created_m3=0., elapsed_time_s=0.),
                identity=dict(config.identity(), origin_uv_m=origin.tolist(), spacing_m=float(spacing_m),
                              porosity=float(porosity), prescription='prescribed geological t0',
                              geometry_state='inactive', age_history='unknown', slot_specs=specs))
