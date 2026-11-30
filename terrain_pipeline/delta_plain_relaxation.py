"""Conservative geological-initial-condition regularization of ownership seams.

This numerical relaxation has no physical diffusion clock. Raster cells have
uniform metric spacing; transfers use D4 neighbours and solid cubic metres.
"""
from dataclasses import asdict, dataclass
import math

import numpy as np
from scipy import ndimage


SEAM_BAND_M = 300.
RELAXATION_LENGTH_M = 150.


@dataclass(frozen=True)
class SeamRelaxationConfig:
    flux_coefficient: float = .2

    def __post_init__(self):
        value = self.flux_coefficient
        if (isinstance(value, (bool, np.bool_))
                or not isinstance(value, (int, float, np.number))
                or not math.isfinite(value) or not 0 < value <= .2):
            raise ValueError('flux_coefficient must be finite and in (0, 0.2]')

    def identity(self):
        return dict(algorithm='finite-increment-seam-relaxation-v2',
                    seam_band_m=SEAM_BAND_M,
                    relaxation_length_m=RELAXATION_LENGTH_M,
                    support_weight_rule='eligible nonnegative owner: 1 for seam-centre distance d<=150m; 1-(3*t*t-2*t*t*t) for 150<d<300m, t=(d-150)/150; 0 at/beyond300m or excluded',
                    edge_conductance_rule='min(endpoint support_weight) multiplies proposed undirected D4 flux before shared donor/receiver scaling',
                    **asdict(self))


def _finite_raster(value, shape, name):
    array = np.asarray(value)
    if (array.shape != shape or array.dtype.kind not in 'fiu'
            or not np.isfinite(array).all()):
        raise ValueError(f'{name} must be a matching finite real raster')
    return array.astype(np.float64, copy=False)


def relax_relief_seams(bed_m, reference_bed_m, *, eligible_mask, owner_bank_id,
                      donor_floor_m, receiver_ceiling_m, spacing_m, porosity=.4,
                      config=SeamRelaxationConfig()):
    """Return bounded, paired D4 transfers of *bed minus reference* relief.

    Eligible cells must also have nonnegative bank ids. Seams are endpoints
    of D4 edges with different nonnegative ids; their centre-distance band is
    300m. Conductance is 1 through 150m, smoothly tapers to zero at 300m,
    and each edge uses the lesser endpoint weight before capacity scaling.
    The working mask retains the closed 300m band, including zero-weight
    boundary cells; support_weight identifies actual nonzero conductance.
    Excluded cells never exchange stock. Floors must not exceed initial
    bed; an initial bed above its ceiling may donate but cannot receive until
    below that ceiling. Changed beds are float64, exact no-ops retain dtype
    and bytes. Inputs are never mutated. Runtime is O(cells * fixed steps).
    """
    original = np.asarray(bed_m)
    if original.ndim != 2 or not original.size:
        raise ValueError('bed_m must be a nonempty two-dimensional raster')
    shape = original.shape
    bed = _finite_raster(original, shape, 'bed_m').copy()
    reference = _finite_raster(reference_bed_m, shape, 'reference_bed_m')
    floor = _finite_raster(donor_floor_m, shape, 'donor_floor_m')
    ceiling = _finite_raster(receiver_ceiling_m, shape, 'receiver_ceiling_m')
    eligible = np.asarray(eligible_mask)
    owner = np.asarray(owner_bank_id)
    if eligible.shape != shape or eligible.dtype.kind != 'b':
        raise ValueError('eligible_mask must be a matching boolean raster')
    if owner.shape != shape or owner.dtype.kind not in 'iu':
        raise ValueError('owner_bank_id must be a matching integer raster')
    if np.any(floor > bed):
        raise ValueError('donor floor cannot exceed initial bed')
    if (isinstance(spacing_m, (bool, np.bool_))
            or isinstance(porosity, (bool, np.bool_))
            or not isinstance(spacing_m, (int, float, np.number))
            or not isinstance(porosity, (int, float, np.number))
            or not np.isfinite([spacing_m, porosity]).all()
            or spacing_m <= 0 or not 0 <= porosity < 1):
        raise ValueError('invalid metric spacing or porosity')
    if not isinstance(config, SeamRelaxationConfig):
        raise ValueError('invalid seam relaxation configuration')
    steps = max(1, math.ceil(RELAXATION_LENGTH_M ** 2 / (.8 * spacing_m ** 2)))
    coefficient = min(config.flux_coefficient,
                      RELAXATION_LENGTH_M ** 2 / (4 * steps * spacing_m ** 2))
    seam = np.zeros(shape, bool)
    for first, second in ((np.s_[:-1, :], np.s_[1:, :]),
                          (np.s_[:, :-1], np.s_[:, 1:])):
        differs = ((owner[first] >= 0) & (owner[second] >= 0)
                   & (owner[first] != owner[second]))
        seam[first] |= differs
        seam[second] |= differs
    working = np.zeros(shape, bool)
    support_weight = np.zeros(shape)
    if seam.any():
        distance = ndimage.distance_transform_edt(~seam, sampling=float(spacing_m))
        working = eligible & (owner >= 0) & (distance <= SEAM_BAND_M)
        taper = np.clip((distance - RELAXATION_LENGTH_M) /
                        (SEAM_BAND_M - RELAXATION_LENGTH_M), 0., 1.)
        support_weight = np.where(working, 1. - (3. * taper**2 - 2. * taper**3), 0.)
    labels, count = ndimage.label(working)
    indices = np.arange(bed.size).reshape(shape)
    starts = []
    ends = []
    for first, second in ((np.s_[:-1, :], np.s_[1:, :]),
                          (np.s_[:, :-1], np.s_[:, 1:])):
        active = working[first] & working[second]
        starts.append(indices[first][active])
        ends.append(indices[second][active])
    start = np.concatenate(starts)
    end = np.concatenate(ends)
    edge_conductance = np.minimum(support_weight.ravel()[start], support_weight.ravel()[end])
    current = bed.ravel()
    base = reference.ravel()
    lower = floor.ravel()
    upper = ceiling.ravel()
    cut = np.zeros(bed.size)
    fill = np.zeros(bed.size)
    factor = float(spacing_m) ** 2 * (1. - float(porosity))
    executed = 0
    for _ in range(steps):
        if not start.size:
            break
        increment = current - base
        difference = increment[start] - increment[end]
        donor = np.where(difference > 0, start, end)
        receiver = np.where(difference > 0, end, start)
        proposed = coefficient * np.abs(difference) * edge_conductance
        outgoing = np.bincount(donor, weights=proposed, minlength=bed.size)
        incoming = np.bincount(receiver, weights=proposed, minlength=bed.size)
        donor_scale = np.ones(bed.size)
        receiver_scale = np.ones(bed.size)
        np.divide(np.maximum(current - lower, 0.), outgoing,
                  out=donor_scale, where=outgoing > 0)
        np.divide(np.maximum(upper - current, 0.), incoming,
                  out=receiver_scale, where=incoming > 0)
        transfer = proposed * np.minimum(1., np.minimum(donor_scale[donor],
                                                       receiver_scale[receiver]))
        executed += 1
        if not np.any(transfer > 0):
            break
        removed = np.bincount(donor, weights=transfer, minlength=bed.size)
        added = np.bincount(receiver, weights=transfer, minlength=bed.size)
        current += added - removed
        cut += removed * factor
        fill += added * factor
    cut = cut.reshape(shape)
    fill = fill.reshape(shape)
    net_solid = (bed - original) * factor
    component_cut = np.bincount(labels.ravel(), weights=cut.ravel(), minlength=count + 1)
    component_fill = np.bincount(labels.ravel(), weights=fill.ravel(), minlength=count + 1)
    component_net = np.bincount(labels.ravel(), weights=net_solid.ravel(), minlength=count + 1)
    components = [dict(component_id=index, cut_solid_m3=float(component_cut[index]),
                       fill_solid_m3=float(component_fill[index]),
                       net_dem_solid_m3=float(component_net[index]),
                       solid_residual_m3=float(component_fill[index] - component_cut[index]),
                       dem_reconciliation_residual_m3=float(component_net[index]
                           - component_fill[index] + component_cut[index]))
                  for index in range(1, count + 1)]
    gross_cut = float(cut.sum())
    gross_fill = float(fill.sum())
    net = float(net_solid.sum())
    ledger = dict(cut_solid_m3=gross_cut, fill_solid_m3=gross_fill,
                  net_dem_solid_m3=net, solid_residual_m3=gross_fill - gross_cut,
                  dem_reconciliation_residual_m3=net - gross_fill + gross_cut,
                  components=components, step_count=steps, executed_step_count=executed,
                  flux_coefficient=float(coefficient), external_solid_m3=0.,
                  event_solid_m3=0., water_created_m3=0., physical_elapsed_s=0.)
    output = bed if np.any(bed != original) else original.copy()
    return dict(bed_m=output, cut_solid_m3=cut, fill_solid_m3=fill,
                seam_mask=seam, working_mask=working, support_weight=support_weight, ledger=ledger,
                identity=dict(**config.identity(), spacing_m=float(spacing_m),
                              porosity=float(porosity), step_count=steps,
                              actual_flux_coefficient=float(coefficient)))
