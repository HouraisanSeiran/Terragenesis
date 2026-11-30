"""Conservative reduced storage-graph primitives for tidal delta experiments.

Volumes are m3, beds/stages metres, times physical seconds. Optional face
sections use Manning and weir closures; legacy faces use linear conductance.
No momentum is stored.
This module is experimental and does not itself prepare a regional product.
"""
from dataclasses import dataclass
import numpy as np
from scipy.sparse import coo_matrix, bmat, csr_matrix, diags
from scipy.sparse.linalg import spsolve, expm_multiply
from terrain_pipeline.surface_rivers.metric_sediment import MaterialParameters


NUMERICAL_IDENTITY = "actual-outgoing-roundoff-safe-v1"
IMPLICIT_BOUNDARY_IDENTITY = "joint-storage-backward-euler-sea-boundary-v1"
RAMP_EXPONENTIAL_IDENTITY = "frozen-secant-ramp-exponential-v1"
SOURCE_TIMING_IDENTITY = "interval-average-source-augmented-rhs-v1"


@dataclass(frozen=True)
class Geometry:
    area_m2: np.ndarray
    floor_m: np.ndarray
    left: np.ndarray
    right: np.ndarray
    conductance_m2_s: np.ndarray
    boundary_cell: np.ndarray
    boundary_conductance_m2_s: np.ndarray
    porosity: float = .4
    river_faces: np.ndarray = None
    river_width_m: np.ndarray = None
    river_distance_m: np.ndarray = None
    river_roughness: float = .035
    bank_faces: np.ndarray = None
    bank_length_m: np.ndarray = None
    coast_faces: np.ndarray = None
    coast_width_m: np.ndarray = None
    coast_distance_m: float = 1.
    coast_roughness: float = .04


@dataclass
class State:
    time_s: float
    water_m3: np.ndarray
    bed_solid_m3: np.ndarray
    mobile_solid_m3: np.ndarray
    sea_water_in_m3: float = 0.
    sea_water_out_m3: float = 0.
    sea_solid_out_m3: float = 0.
    source_water_m3: float = 0.
    source_solid_m3: float = 0.
    wave_bed_transfer_m3: float = 0.


def tide_stage(time_s, m2_amplitude_m=1., s2_amplitude_m=.35):
    """Uncalibrated M2/S2 sea stage; phase is absolute physical time."""
    return (m2_amplitude_m * np.sin(2*np.pi*time_s/(12.4206*3600))
            + s2_amplitude_m * np.sin(2*np.pi*time_s/(12*3600)))


def bed_elevation(geometry, state):
    return geometry.floor_m + state.bed_solid_m3 / ((1-geometry.porosity)*geometry.area_m2)


def _limit_actual_outgoing(stock, donor, internal, boundary_cell, exported):
    """Round transfers down, never stocks up, until actual donor debits fit.

    Recheck the same two bincount sums used for the debit: proportional
    floating-point products can overshoot even after the earlier demand cap.
    Internal receipts and external export ledgers use these adjusted arrays.
    Incoming transfers and future sources are deliberately not collateral.
    """
    stock = np.asarray(stock)
    internal = np.array(internal, dtype=float, copy=True)
    exported = np.array(exported, dtype=float, copy=True)
    size = len(stock)
    if (stock.ndim != 1 or internal.shape != donor.shape or exported.shape != boundary_cell.shape
            or any(not np.isfinite(a).all() or np.any(a < 0) for a in (stock, internal, exported))):
        raise ValueError('actual outgoing requires finite nonnegative stocks/transfers')
    # At most eight correction passes; every positive affected transfer moves
    # toward zero. A failure raises before any State or caller array is changed.
    for attempt in range(9):
        outgoing = np.bincount(donor, weights=internal, minlength=size).astype(float)
        outgoing += np.bincount(boundary_cell, weights=exported, minlength=size)
        if not np.isfinite(outgoing).all():
            raise ValueError('nonfinite actual outgoing sum')
        excess = outgoing > stock
        if not np.any(excess):
            return internal, exported, outgoing
        if attempt == 8:
            raise ArithmeticError('actual outgoing roundoff correction did not converge')
        scale = np.ones(size)
        scale[excess] = np.nextafter(stock[excess] / outgoing[excess], 0.)
        internal_bad = excess[donor]
        exported_bad = excess[boundary_cell]
        internal[internal_bad] = np.nextafter(internal[internal_bad]*scale[donor[internal_bad]], 0.)
        exported[exported_bad] = np.nextafter(exported[exported_bad]*scale[boundary_cell[exported_bad]], 0.)


def _ramp_exponential_fluxes(g, stage, bed, crest, storage, dt, endpoints, *,
                              source_cell=None, source_rate_m3_s=0.):
    """Mature sparse exponential applied to one frozen linear storage graph.

    Integrate h and integral(h) together, then integrate EACH face transfer.
    These are signed net proposed volumes, not gross substep reversal traces.
    Actual finite donor/crest allocation remains in step, after this function.

    ``source_cell``/``source_rate_m3_s`` are the opt-in interval-average supply
    entering the augmented constant column only. The default None adds nothing:
    the constant term is built and summed exactly as before.
    """
    left,right,bc=g.left,g.right,g.boundary_cell
    count=len(stage)
    k=np.array(g.conductance_m2_s,dtype=float,copy=True)
    k=np.where(np.maximum(stage[left],stage[right])>crest,k,0.)
    river=g.river_faces if g.river_faces is not None else np.empty(0,int)
    bank=g.bank_faces if g.bank_faces is not None else np.empty(0,int)
    offsets=np.zeros(len(left))
    if len(river):
        depth=np.maximum(np.maximum(stage[left[river]],stage[right[river]])-crest[river],0.)
        width=g.river_width_m
        section=width*depth
        radius=np.divide(section,width+2*depth,out=np.zeros_like(depth),where=width+2*depth>0)
        k[river]=section*radius**(2/3)/g.river_roughness/np.sqrt(
            g.river_distance_m*np.maximum(np.abs(stage[left[river]]-stage[right[river]]),1e-4))
    if len(bank):
        hl=np.maximum(stage[left[bank]]-crest[bank],0.)
        hr=np.maximum(stage[right[bank]]-crest[bank],0.)
        bh=hl-hr
        k[bank]=np.divide(1.7*g.bank_length_m*(hl**1.5-hr**1.5),bh,
                          out=np.zeros_like(bh),where=np.abs(bh)>1e-12)
        offsets[bank]=np.maximum(crest[bank]-stage[left[bank]],0.)-np.maximum(crest[bank]-stage[right[bank]],0.)
    mean_sea=float((endpoints[0]+endpoints[1])/2)
    kb=np.where(np.maximum(stage[bc],mean_sea)>bed[bc],g.boundary_conductance_m2_s,0.)
    if (not np.isfinite(k).all() or np.any(k<0) or not np.isfinite(stage).all()
            or not np.isfinite(storage).all() or np.any(storage<=0)):
        raise ValueError('ramp frozen graph requires finite nonnegative secants and positive storage')
    diagonal=(np.bincount(left,weights=k,minlength=count)+np.bincount(right,weights=k,minlength=count)).astype(float)
    diagonal+=np.bincount(bc,weights=kb,minlength=count)
    laplacian=coo_matrix((np.r_[diagonal,-k,-k],
        (np.r_[np.arange(count),left,right],np.r_[np.arange(count),right,left])),shape=(count,count)).tocsr()
    inv=diags(1/np.asarray(storage))
    operator=-inv@laplacian
    boundary=np.bincount(bc,weights=kb,minlength=count)/storage
    affine=(-np.bincount(left,weights=k*offsets,minlength=count)+
             np.bincount(right,weights=k*offsets,minlength=count))/storage
    slope=float((endpoints[1]-endpoints[0])/dt)
    zero=csr_matrix((count,count));column=csr_matrix((count,1));row=csr_matrix((1,count));scalar=csr_matrix((1,1))
    # One constant column; the opt-in interval-average source is added into it.
    # With source_cell None the expression below is untouched, so the legacy
    # construction and summation order remain bitwise identical.
    constant=boundary*endpoints[0]+affine
    if source_cell is not None:
        constant=np.array(constant,copy=True)
        constant[source_cell]+=source_rate_m3_s/storage[source_cell]
    augmented=bmat([[operator,zero,csr_matrix((boundary*slope)[:,None]),
                    csr_matrix(constant[:,None])],
        [diags(np.ones(count)),zero,column,column],
        [row,row,scalar,csr_matrix([[1.]])],[row,row,scalar,scalar]],format='csr')
    solution=expm_multiply(augmented*dt,np.r_[stage,np.zeros(count),0.,1.],
                          traceA=float(operator.diagonal().sum()*dt))
    if not np.isfinite(solution).all():
        raise ArithmeticError('nonfinite ramp exponential trial')
    integral=solution[count:2*count]
    proposed=k*(integral[left]-integral[right]+offsets*dt)
    boundary_proposed=kb*(integral[bc]-mean_sea*dt)
    supported_head=stage[left]-stage[right]+offsets
    supported_boundary=stage[bc]-mean_sea
    actual=np.where(proposed*supported_head>0,proposed,0.)
    external=np.where(boundary_proposed*supported_boundary>0,boundary_proposed,0.)
    diagnostic=dict(identity=RAMP_EXPONENTIAL_IDENTITY,sea_endpoints_m=np.array(endpoints,copy=True),
        sea_ramp_midpoint_m=mean_sea,
        direction_closed_internal_faces=np.flatnonzero(actual!=proposed),
        direction_closed_internal_volume_m3=float(np.abs(proposed-actual).sum()),
        direction_closed_boundary_faces=np.flatnonzero(external!=boundary_proposed),
        direction_closed_boundary_volume_m3=float(np.abs(boundary_proposed-external).sum()))
    if source_cell is not None:
        diagnostic['source_timing']=SOURCE_TIMING_IDENTITY
        diagnostic['source_cell']=int(source_cell)
        diagnostic['interval_average_source_rate_m3_s']=float(source_rate_m3_s)
    return actual/dt,external/dt,diagnostic


def step(geometry, state, dt_s, sea_stage_m, source_cell, source_water_m3_s,
         source_solid_m3_s, material=MaterialParameters(porosity=.4),
         stage_override=None, face_crest_offset=None, storage_area=None,
         crest_available=None, *, implicit_boundary_faces=None,
         time_integrator=None, sea_stage_endpoints_m=None, source_timing=None):
    """Advance conservative graph storage; clear water enters from sea.

    River faces use frozen Manning secants and bank faces use weir secants,
    coupled through implicit tangent storage. Optional coastal Manning faces
    retain the explicit stability bound.
    A caller supplying crest_available bounds withdrawal above each sill.
    Bed material exchanges with a well-mixed mobile stock. Time is seconds.

    ``source_timing`` is the opt-in interval-average supply identity. It only
    augments the ramp exponential constant column, so the predicted stage and
    integrated transfers see this step's own supply. The actual donor/crest
    limits, the single end-of-step water entry, the mobile supply, the
    concentration and the settling order are unchanged: this is NOT a
    certified complete water-sediment second-order scheme.
    """
    g, s = geometry, state
    # Optional indices refer to boundary faces, not storage node indices.
    # Validate before any solver or State mutation; None keeps legacy arithmetic.
    ib = np.empty(0, dtype=np.int64)
    if implicit_boundary_faces is not None:
        raw = np.asarray(implicit_boundary_faces)
        if (raw.ndim != 1 or raw.dtype.kind not in 'iu' or raw.dtype.kind == 'b'
                or np.any(raw < 0) or np.any(raw >= len(g.boundary_cell))
                or len(np.unique(raw)) != len(raw)):
            raise ValueError('implicit boundary faces require unique in-range integer indices')
        ib = raw.astype(np.int64)
        if storage_area is None or np.asarray(storage_area).shape != g.area_m2.shape:
            raise ValueError('implicit boundary requires matching storage area')
        if (not np.isfinite(storage_area).all() or np.any(np.asarray(storage_area) <= 0)
                or not np.isfinite(g.boundary_conductance_m2_s[ib]).all()
                or np.any(g.boundary_conductance_m2_s[ib] < 0)):
            raise ValueError('implicit boundary storage/conductance physical range')
    ramp = time_integrator is not None
    if ramp:
        endpoints = np.asarray(sea_stage_endpoints_m, dtype=float)
        if (time_integrator != RAMP_EXPONENTIAL_IDENTITY or endpoints.shape != (2,)
                or not np.isfinite(endpoints).all() or not np.isfinite(sea_stage_m)
                or not np.isfinite(dt_s) or dt_s<=0
                or sea_stage_m != float((endpoints[0]+endpoints[1])/2)
                or storage_area is None or np.asarray(storage_area).shape != g.area_m2.shape
                or not np.isfinite(storage_area).all() or np.any(np.asarray(storage_area) <= 0)
                or len(ib) != len(g.boundary_cell) or g.coast_faces is not None):
            raise ValueError('ramp exponential requires finite endpoints/storage, all implicit sea faces, no coastal Manning')
    elif sea_stage_endpoints_m is not None:
        raise ValueError('sea endpoints require explicit ramp exponential identity')
    if dt_s <= 0 or source_water_m3_s < 0 or source_solid_m3_s < 0:
        raise ValueError('invalid interval or source')
    # The opt-in supply timing is validated here, before any solver or State
    # mutation, so an unknown identity or a non-ramp combination is refused
    # atomically rather than silently degraded.
    augment_source = source_timing is not None
    if augment_source:
        if source_timing != SOURCE_TIMING_IDENTITY:
            raise ValueError('unknown source timing identity')
        if not ramp:
            raise ValueError('interval-average source timing requires the ramp exponential integrator')
        if (not isinstance(source_cell,(int,np.integer)) or isinstance(source_cell,bool)
                or not 0 <= int(source_cell) < len(g.area_m2)):
            raise ValueError('source timing requires one in-range integer source cell')
        if (not np.isfinite([source_water_m3_s,dt_s]).all() or source_water_m3_s < 0
                or not np.isfinite(storage_area[source_cell])
                or storage_area[source_cell] <= 0):
            raise ValueError('source timing requires a finite nonnegative rate and positive storage')
    bed = bed_elevation(g, s)
    stage = bed + s.water_m3/g.area_m2 if stage_override is None else stage_override
    left, right, bc = g.left, g.right, g.boundary_cell
    crest = np.maximum(bed[left], bed[right])
    if face_crest_offset is not None:
        crest = crest + face_crest_offset
    head = stage[left] - stage[right]
    q = g.conductance_m2_s * head
    q = np.where(np.maximum(stage[left], stage[right]) > crest, q, 0.)
    # Coarse coastal faces use a Manning section based on the actual common
    # valid coast edge and water above its sill. They remain explicit and use
    # the existing storage stability limit below.
    if g.coast_faces is not None:
        cf = g.coast_faces
        cl, cr = left[cf], right[cf]
        depth = np.maximum(np.maximum(stage[cl], stage[cr])-crest[cf], 0.)
        area = g.coast_width_m*depth
        perimeter = g.coast_width_m+2*depth
        radius = np.divide(area, perimeter, out=np.zeros_like(area), where=perimeter > 0)
        slope_head = np.maximum(stage[cl], crest[cf])-np.maximum(stage[cr], crest[cf])
        q[cf] = area*radius**(2/3)/g.coast_roughness * np.sign(slope_head)*np.sqrt(np.abs(slope_head)/g.coast_distance_m)
    bq = g.boundary_conductance_m2_s * (stage[bc]-sea_stage_m)
    bq = np.where(np.maximum(stage[bc], sea_stage_m) > bed[bc], bq, 0.)
    # River friction and lateral overflow are linearized together. Bank
    # heads are measured above the actual crest, including when one side is
    # dry. Offsets freeze that piecewise relation for this interval.
    river = g.river_faces if g.river_faces is not None else np.empty(0, int)
    bank = g.bank_faces if g.bank_faces is not None else np.empty(0, int)
    implicit_faces = np.r_[river, bank]
    if ramp:
        q, bq, ramp_diagnostic = _ramp_exponential_fluxes(
            g, stage, bed, crest, storage_area, dt_s, endpoints,
            source_cell=int(source_cell) if augment_source else None,
            source_rate_m3_s=float(source_water_m3_s) if augment_source else 0.)
    if not ramp and (len(implicit_faces) or len(ib)):
        if storage_area is None:
            raise ValueError('implicit exchange requires wetted storage area')
        rl, rr = left[river], right[river]
        depth = np.maximum(np.maximum(stage[rl], stage[rr])-crest[river], 0.)
        width = g.river_width_m if len(river) else np.empty(0)
        section = width * depth
        radius = np.divide(section, width+2*depth, out=np.zeros_like(depth), where=width+2*depth > 0)
        conveyance = section * radius**(2/3) / g.river_roughness
        distance = g.river_distance_m if len(river) else np.empty(0)
        river_secant = conveyance / np.sqrt(distance * np.maximum(np.abs(head[river]), 1e-4))
        bl, br = left[bank], right[bank]
        hl = np.maximum(stage[bl]-crest[bank], 0.)
        hr = np.maximum(stage[br]-crest[bank], 0.)
        bank_head = hl-hr
        # One effective overflow crest per reach. A submerged tailwater
        # reduces exchange through the difference of the two weir powers.
        bank_length = g.bank_length_m if len(bank) else np.empty(0)
        bank_secant = np.divide(1.7*bank_length*(hl**1.5-hr**1.5), bank_head,
                                 out=np.zeros_like(bank_head), where=np.abs(bank_head) > 1e-12)
        secant = np.r_[river_secant, bank_secant]
        left_offset = np.r_[np.zeros(len(river)), np.maximum(crest[bank]-stage[bl], 0.)]
        right_offset = np.r_[np.zeros(len(river)), np.maximum(crest[bank]-stage[br], 0.)]
        fl, fr = left[implicit_faces], right[implicit_faces]
        if len(ib):
            nodes = np.unique(np.r_[fl, fr, bc[ib]])
            il, ir = np.searchsorted(nodes, fl), np.searchsorted(nodes, fr)
            boundary_index = np.searchsorted(nodes, bc[ib])
            boundary_open = np.maximum(stage[bc[ib]], sea_stage_m) > bed[bc[ib]]
            boundary_secant = np.where(boundary_open,g.boundary_conductance_m2_s[ib],0.)
        else:
            nodes, inverse = np.unique(np.r_[fl, fr], return_inverse=True)
            il, ir = np.split(inverse, 2)
        area = storage_area[nodes]
        diag = area.copy()
        np.add.at(diag, il, dt_s*secant)
        np.add.at(diag, ir, dt_s*secant)
        if len(ib):
            np.add.at(diag, boundary_index, dt_s*boundary_secant)
        k = len(nodes)
        matrix = coo_matrix((np.r_[diag, -dt_s*secant, -dt_s*secant],
                             (np.r_[np.arange(k), il, ir], np.r_[np.arange(k), ir, il])),
                            shape=(k, k)).tocsc()
        rhs = area*stage[nodes]
        correction = dt_s*secant*(left_offset-right_offset)
        np.add.at(rhs, il, -correction)
        np.add.at(rhs, ir, correction)
        if len(ib):
            np.add.at(rhs, boundary_index, dt_s*boundary_secant*sea_stage_m)
        implicit_stage = spsolve(matrix, rhs)
        proposed = secant*(implicit_stage[il]+left_offset-implicit_stage[ir]-right_offset)
        old_head = np.r_[head[river], bank_head]
        q[implicit_faces] = np.where(proposed*old_head > 0, proposed, 0.)
        if len(ib):
            # Same joint storage solution as Manning/weir faces. Sea is a
            # midpoint Dirichlet head, not a post-hoc cell-stage overwrite.
            boundary_proposed = boundary_secant*(implicit_stage[boundary_index]-sea_stage_m)
            # Frozen wet/sill secants may not reverse a blocked face by using
            # another face's future receipt. The actual donor quota below is
            # still evaluated only against step-initial stock/crest_available.
            bq[ib] = np.where(boundary_proposed*bq[ib] > 0., boundary_proposed, 0.)
    if storage_area is not None and not ramp:
        capacity = .2*np.abs(head)/(1/storage_area[left]+1/storage_area[right])
        capped = np.sign(q)*np.minimum(np.abs(q),capacity/dt_s)
        capped[implicit_faces] = q[implicit_faces]
        q = capped
        limit = .2*np.abs(stage[bc]-sea_stage_m)*storage_area[bc]/dt_s
        if len(ib):
            limited = np.sign(bq)*np.minimum(np.abs(bq),limit)
            limited[ib] = bq[ib]
            bq = limited
        else:
            bq = np.sign(bq)*np.minimum(np.abs(bq),limit)
    donor = np.where(q >= 0, left, right)
    receiver = np.where(q >= 0, right, left)
    demand = np.bincount(donor, weights=np.abs(q)*dt_s, minlength=len(bed)).astype(float)
    demand += np.bincount(bc, weights=np.maximum(bq, 0)*dt_s, minlength=len(bed))
    scale = np.minimum(1., np.divide(np.maximum(s.water_m3, 0.), demand, out=np.ones_like(demand), where=demand > 0))
    face_scale = scale[donor].copy()
    boundary_scale = scale[bc].copy()
    if crest_available is not None:
        # Allocate each crest its proportional share of the donor's water
        # above that crest. A high sill must not suppress a separate low outlet.
        flowing = np.abs(q) > 0
        face_available = crest_available(donor[flowing], crest[flowing])
        share = np.divide(face_available, demand[donor[flowing]],
                          out=np.ones_like(face_available), where=demand[donor[flowing]] > 0)
        face_scale[flowing] = np.minimum(face_scale[flowing], np.maximum(share, 0.))
        boundary_out = bq > 0
        boundary_available = crest_available(bc[boundary_out], bed[bc[boundary_out]])
        share = np.divide(boundary_available, demand[bc[boundary_out]],
                          out=np.ones_like(boundary_available), where=demand[bc[boundary_out]] > 0)
        boundary_scale[boundary_out] = np.minimum(boundary_scale[boundary_out], np.maximum(share, 0.))
    flow = np.abs(q)*dt_s*face_scale
    out = np.maximum(bq, 0)*dt_s*boundary_scale
    incoming = np.maximum(-bq, 0)*dt_s
    flow, out, water_outgoing = _limit_actual_outgoing(s.water_m3, donor, flow, bc, out)
    concentration = np.divide(s.mobile_solid_m3, s.water_m3, out=np.zeros_like(bed), where=s.water_m3 > 0)
    solid = flow*concentration[donor]
    exported = out*concentration[bc]
    solid, exported, solid_outgoing = _limit_actual_outgoing(s.mobile_solid_m3, donor, solid, bc, exported)
    water_incoming = np.bincount(receiver, weights=flow, minlength=len(bed)).astype(float)
    water_incoming += np.bincount(bc, weights=incoming, minlength=len(bed))
    solid_incoming = np.bincount(receiver, weights=solid, minlength=len(bed)).astype(float)
    # Subtract the bounded debit first, not a rounded internal+boundary net.
    # Thus simultaneous receipts and this step's source cannot fund withdrawals.
    s.water_m3 -= water_outgoing
    s.water_m3 += water_incoming
    s.water_m3[source_cell] += source_water_m3_s*dt_s
    s.mobile_solid_m3 -= solid_outgoing
    s.mobile_solid_m3 += solid_incoming
    s.mobile_solid_m3[source_cell] += source_solid_m3_s*dt_s
    # Head gradient gives a deliberately reduced friction-shear proxy.  The
    # sediment exchange parameters are those of the existing sediment module.
    gradient = np.abs(head) / np.maximum(np.sqrt(g.area_m2[left])+np.sqrt(g.area_m2[right]), 1.)
    shear_face = 1000*9.81*np.maximum(np.maximum(stage[left], stage[right])-crest, 0)*gradient
    shear = np.zeros(len(bed))
    np.maximum.at(shear, left, shear_face)
    np.maximum.at(shear, right, shear_face)
    erosion = np.minimum(s.bed_solid_m3, material.sediment_erodibility_m_s_pa * .001 * np.maximum(shear-material.sediment_critical_shear_pa, 0)*g.area_m2*(1-g.porosity)*dt_s)
    # A finite concentration ceiling avoids mobilizing an implausible slurry.
    erosion = np.minimum(erosion, np.maximum(.002*s.water_m3-s.mobile_solid_m3, 0.))
    depth = s.water_m3/g.area_m2
    settling_fraction = 1-np.exp(-material.settling_velocity_m_s*dt_s/np.maximum(depth, .001))
    deposition = s.mobile_solid_m3*settling_fraction
    s.bed_solid_m3 += deposition-erosion
    s.mobile_solid_m3 += erosion-deposition
    s.time_s += dt_s
    s.sea_water_in_m3 += incoming.sum()
    s.sea_water_out_m3 += out.sum()
    s.sea_solid_out_m3 += exported.sum()
    s.source_water_m3 += source_water_m3_s*dt_s
    s.source_solid_m3 += source_solid_m3_s*dt_s
    result = {'internal_water_m3': np.sign(q)*flow, 'boundary_water_m3': out-incoming,
              'internal_solid_m3': np.sign(q)*solid, 'boundary_solid_m3': exported}
    if ramp:
        result['time_integration'] = {**ramp_diagnostic,
            'actual_internal_limited_faces': np.flatnonzero(flow < np.abs(q)*dt_s),
            'actual_boundary_limited_faces': np.flatnonzero(out < np.maximum(bq,0)*dt_s),
            'semantics': 'frozen linear ramp exact proposed NET transfers; direction/crest/donor limited actual stocks not exact linear trajectory'}
    return result


def save_checkpoint(path, state):
    """Save complete evolving state, including absolute tidal phase and ledgers."""
    np.savez_compressed(path, **vars(state))


def load_checkpoint(path):
    """Load an existing checkpoint; no source preparation or simulation occurs."""
    with np.load(path, allow_pickle=False) as saved:
        return State(**{name: (saved[name].copy() if saved[name].ndim else float(saved[name]))
                        for name in State.__dataclass_fields__ if name in saved})
