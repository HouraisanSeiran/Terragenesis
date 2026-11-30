"""Broaden low-gradient valleys and incise tributary valleys on the finite game DEM."""
import numpy as np
from scipy import ndimage

from . import world_graph_hydrology as graph
from .plate_relief import nearest

ALGORITHM = 'river-valley-relief-v1'


def _ramp(a):
    t = np.clip(a, 0., 1.)
    return t * t * (3. - 2. * t)


def shape_valleys(bed, ocean, protected, mountain, mesh, outlets, *, periodic_x, rift_depth=0.):
    """Use provisional bed routing; the caller must then recompute lakes and rivers.

    Widths describe groups of resolved lowland cells on the game overview, not
    bankfull channel widths or a model of deposition. All cuts are on dry land.
    """
    spacing = float(mesh.spacing_m)
    if spacing > 60_000.:
        return bed, None  # a cross-valley section is unresolved on this grid
    dry = (bed > 0.) & ~ocean & ~protected & ~outlets
    fixed = ~dry | (rift_depth > 100.)
    filled, rec, _, area = graph.route_area(bed, outlets, mesh)
    heights = np.asarray(bed, dtype=np.float64).ravel()
    target = np.maximum(rec, 0)
    dz = mesh.node_z_m - mesh.node_z_m[target]
    dx = graph.wrap_dx(mesh, mesh.node_x_m - mesh.node_x_m[target])
    slope = ((heights - heights[target]) / np.maximum(np.hypot(dx, dz), 1.)).reshape(bed.shape)
    area = (area / 1.e6).reshape(bed.shape)
    ordinary = dry & (rec.reshape(bed.shape) >= 0) & ((filled - heights).reshape(bed.shape) < 2.)
    mode = ('nearest', 'wrap') if periodic_x else 'nearest'
    filwin = max(3, min(19, 2*int(86_000. / spacing) + 1))
    local_relief = ndimage.maximum_filter(np.where(dry, bed, -np.inf), filwin, mode=mode) - \
        ndimage.minimum_filter(np.where(dry, bed, np.inf), filwin, mode=mode)
    local_relief = np.where(dry, np.maximum(local_relief, 0.), 0.)
    coast = ~ocean
    if ocean.any():
        coast_distance = nearest(ocean)[0] if periodic_x else ndimage.distance_transform_edt(~ocean)
        coast = _ramp((coast_distance - 1.) / 2.)

    # In the mountains cut narrower transverse tributary valleys. Strength
    # increases with local relief, drainage area and downstream gradient and
    # fades on divides. The main crests and their along-strike paths stay put.
    ravine = ordinary & mountain & ~fixed & (area > max(900., 3.*(spacing / 1000.)**2))
    flank = _ramp((local_relief - 500.) / 950.)
    valley_cut = np.where(ravine, 410. * flank * coast * _ramp(slope / .0075) *
        _ramp(np.log10(np.maximum(area, 1.) / 1_700.) / 1.25), 0.)
    taper = ndimage.gaussian_filter(valley_cut, max(.58, min(3., 18_000. / spacing)), mode=mode)
    valley_cut = np.maximum(.72*valley_cut, 1.12*taper) * mountain * flank

    # Large tributaries and trunks seed open valley floors. Their existing
    # profile is the floor reference; bank shelves stay above it. Variable
    # width and relief gating keep the floor out of confined or high terrain.
    trunk = ordinary & ~fixed & (area >= 35_000.)
    gentle = trunk & (slope >= -1.e-8) & (slope < .0038) & (local_relief < 830.) & (bed < 2_050.)
    plain_cut = np.zeros(bed.shape)
    if gentle.any():
        distance, src = nearest(gentle) if periodic_x else ndimage.distance_transform_edt(~gentle, return_indices=True)
        src = tuple(src)
        room = _ramp((830. - local_relief[src]) / 630.)
        widen = 65_000. + 87_000. * _ramp(np.log10(area[src] / 35_000.) / 1.5)
        radius = widen * (.59 + .41 * room)
        influence = _ramp(1. - distance * spacing / radius)
        height = bed - bed[src]
        side = np.minimum(distance * spacing / 80_000., 2.)
        target_shelf = 24. + 36. * side
        # Low terraces blend into valley sides at different elevations. Do not
        # shave high interfluves simply because their plan distance is small.
        available = np.maximum(height - target_shelf, 0.)
        above_valley = 1. - _ramp((height - 470.) / 340.)
        plain_cut = np.minimum(available, 385.) * 1.4 * influence * above_valley * coast
        plain_cut *= (.50 + .50*room) * (1. - _ramp((local_relief - 750.) / 510.))
        # Stop at the sloping shelf; do not flatten the actual river network.
        plain_cut = np.minimum(plain_cut, available)
        plain_cut[trunk] = 0.

    cut = np.minimum(np.maximum(valley_cut, plain_cut), np.maximum(bed - 1., 0.))
    cut[fixed] = 0.
    record = dict(algorithm=ALGORITHM, provisional_plain_reaches=int(gentle.sum()),
        shelf_cells_lowered_over_15_m=int(np.count_nonzero((plain_cut > 15.) & ~fixed)),
        mountain_cells_incised_over_15_m=int(np.count_nonzero((valley_cut > 15.) & ~fixed)),
        max_lowering_m=float(cut.max()), changed_cells=int(np.count_nonzero(cut > 0.)))
    return bed - cut, record
