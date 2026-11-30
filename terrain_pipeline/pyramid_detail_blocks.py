"""Opt-in S3b detail candidates; no production terrain entry imports this module.

FFT noise and drainage have a shared-domain dependency. Separate tile solves
are deliberately not claimed to have identical overlaps.
"""
from dataclasses import dataclass
import hashlib

import numpy as np
from numba import njit

VERSION = "s3b-detail-blocks-r11"


@dataclass(frozen=True)
class DetailParameters:
    spacing_m: int
    model_time: float
    noise_seed: int
    steps: int = 8
    talus_degrees: float = 22.0
    channel_area_m2: float = 1e7


def register_parameters(spacing_m, minimum_active_k, world_seed=20260903):
    """Freeze S3b time and seed before running; D=U=0, front >=3 cells."""
    if spacing_m not in (480, 240) or not np.isfinite(minimum_active_k) or minimum_active_k <= 0:
        raise ValueError("Expected 480/240 m and a positive finite minimum K")
    seed = int.from_bytes(hashlib.sha256(
        f"{world_seed}|P1b9|S3b-{spacing_m}".encode()).digest()[:8], "little")
    return DetailParameters(spacing_m, 3*spacing_m/(minimum_active_k*1e6**.45), seed)


def spectral_deficit_noise(upsampled, reference, parameters):
    """Round-nine 16 isotropic bands, wavelengths 2–8 new cells."""
    up = np.asarray(upsampled, dtype=float)
    ref = np.asarray(reference, dtype=float)
    if up.ndim != 2 or up.shape != ref.shape or not np.isfinite(up).all() or not np.isfinite(ref).all():
        raise ValueError("Finite reference and upsampled grids must have matching shapes")
    dx = parameters.spacing_m
    f = np.hypot(np.fft.fftfreq(up.shape[0], d=dx)[:, None],
                 np.fft.rfftfreq(up.shape[1], d=dx)[None, :])
    power = abs(np.fft.rfft2(up-up.mean()))**2/up.size**2
    rpower = abs(np.fft.rfft2(ref-ref.mean()))**2/ref.size**2
    rng = np.random.default_rng(parameters.noise_seed)
    phase = np.exp(1j*np.angle(np.fft.rfft2(rng.normal(size=up.shape))))
    added = np.zeros_like(phase)
    records = []
    edges = np.geomspace(1/(8*dx), 1/(2*dx), 17)
    for lo, hi in zip(edges[:-1], edges[1:]):
        mask = (f >= lo) & (f < hi)
        rp = float(rpower[mask].mean()) if mask.any() else 0.
        bp = float(power[mask].mean()) if mask.any() else 0.
        gap = max(0., rp-bp)
        added[mask] = phase[mask]*np.sqrt(gap)*up.size
        records.append(dict(wavelength_m=[1/hi, 1/lo], reference_power=rp,
                            upsampled_power=bp, added_power=gap))
    return np.fft.irfft2(added, s=up.shape), records


@njit(cache=True)
def _repair(bed, receiver, order, fixed):
    # order is downstream first. Fixed ancestors impose upper bounds on every
    # downstream cell before the original P1 raise-only pass is performed.
    caps = np.full(bed.size, np.float32(np.inf), dtype=np.float32)
    for i in range(bed.size):
        if fixed[i]:
            caps[i] = bed[i]
    for i in order[::-1]:
        target = receiver[i]
        if target >= 0:
            cap = np.nextafter(caps[i], np.float32(-np.inf)) if np.isfinite(caps[i]) else caps[i]
            if cap < caps[target]:
                caps[target] = cap
    for i in range(bed.size):
        if fixed[i] and bed[i] > caps[i]:
            return False
        if bed[i] > caps[i]:
            bed[i] = caps[i]
    for i in order:
        target = receiver[i]
        if target >= 0 and bed[i] <= bed[target]:
            value = np.nextafter(bed[target], np.float32(np.inf))
            if fixed[i] or value > caps[i]:
                return False
            bed[i] = value
    return True


def constrained_drainage_repair(height, receiver, downstream_first_order, fixed):
    """Strict float32 drops with immutable pins, or explicit infeasibility.

    Works on a fixed acyclic receiver graph; the caller must reroute and audit
    the final stored bed too. Inputs are never changed on failure.
    """
    before = np.asarray(height, dtype=np.float32)
    r = np.asarray(receiver)
    order = np.asarray(downstream_first_order)
    pins = np.asarray(fixed, dtype=bool)
    n = before.size
    if (pins.shape != before.shape or r.shape != (n,) or order.shape != (n,)
            or r.dtype.kind not in 'iu' or order.dtype.kind not in 'iu'
            or not np.isfinite(before).all() or np.any(r < -1) or np.any(r >= n)
            or not np.array_equal(np.sort(order), np.arange(n))):
        raise ValueError("Invalid finite bed, mask or receiver graph")
    rank = np.empty(n, dtype=np.int64)
    rank[order] = np.arange(n)
    active = np.flatnonzero(r >= 0)
    if np.any(rank[r[active]] >= rank[active]):
        raise ValueError("Receiver graph must be acyclic and order downstream first")
    result = before.copy()
    if not _repair(result.ravel(), r, order, pins.ravel()):
        raise ValueError("Immutable elevations make strict downhill routing infeasible")
    delta = result.astype(float)-before
    return result, dict(raised_cells=int((delta > 0).sum()), lowered_cells=int((delta < 0).sum()),
                       maximum_raise_m=float(delta.max(initial=0)),
                       maximum_lower_m=float(-delta.min(initial=0)),
                       rms_change_m=float(np.sqrt(np.mean(delta**2))))


def load_parent(path):
    """Read explicit NPZ: bed, land, origin (x,z), spacing_m; optional rock K."""
    with np.load(path, allow_pickle=False) as source:
        result = {name: source[name].copy() for name in ('bed', 'land', 'origin', 'spacing_m')}
        if 'rock' in source:
            result['rock'] = source['rock'].copy()
    if (result['bed'].ndim != 2 or result['land'].shape != result['bed'].shape
            or result['land'].dtype.kind != 'b' or result['origin'].shape != (2,)
            or not np.isfinite(result['bed']).all() or not np.isfinite(result['origin']).all()
            or result['spacing_m'].shape != () or int(result['spacing_m']) not in (960,480)):
        raise ValueError("Invalid explicit parent artifact")
    if 'rock' in result and (result['rock'].shape != result['bed'].shape
                            or not np.isfinite(result['rock']).all() or np.any(result['rock'] <= 0)):
        raise ValueError("Invalid parent erodibility")
    return result


def prepare_level(parent, reference, *, tile_x, tile_z, spacing_m, erodibility,
                  world_seed=20260903, mesh_workers=2):
    """Prepare one independent 500km block plus 20km halo; no terrain solve.

    Reference must already match this precise child shape and metric crop.
    Returned plan includes all spectral amplitudes before integration.
    """
    from .pyramid_tile_grid import GridWindow
    from .pyramid_terrain_levels import sample_level, raster_perimeter
    from .pyramid_erosion import _build_level_mesh, _LevelRouting
    from .drainage import accumulate_flow
    parent_dx = int(parent['spacing_m'])
    if parent_dx != spacing_m*2:
        raise ValueError("Each S3b level must halve its explicit parent spacing")
    window = GridWindow.from_bounds(spacing_m, (
        tile_x*500000-20000, tile_z*500000-20000,
        (tile_x+1)*500000+20000, (tile_z+1)*500000+20000))
    origin = window.first_xz_m
    last = (origin[0]+(window.shape[1]-1)*spacing_m,
            origin[1]+(window.shape[0]-1)*spacing_m)
    parent_last = np.asarray(parent['origin']) + (np.asarray(parent['bed'].shape[::-1])-1)*parent_dx
    if np.any(np.asarray(origin) < parent['origin']) or np.any(np.asarray(last) > parent_last):
        raise ValueError("Parent must cover the entire child halo; edge extrapolation prohibited")
    args = (parent['origin'], parent_dx, origin, spacing_m, window.shape)
    up = sample_level(parent['bed'], *args)
    land = sample_level(parent['land'], *args)
    kfield = np.asarray(erodibility, dtype=float)
    if kfield.shape != parent['bed'].shape or not np.isfinite(kfield).all() or np.any(kfield <= 0):
        raise ValueError("Explicit positive parent-grid erodibility is required")
    k = sample_level(kfield, *args)
    exits = ~land | raster_perimeter(window.shape)
    mesh = _build_level_mesh(window.shape, spacing_m, origin, world_seed, mesh_workers=mesh_workers)
    routing = _LevelRouting(mesh, exits, None)
    receiver, order = routing.route(up)
    area = accumulate_flow(receiver, order, np.full(up.size, spacing_m**2)).reshape(up.shape)
    fixed = exits | ((area >= 1e7) & land)
    if not np.any(land & ~fixed):
        raise ValueError("No active cells for S3b time registration")
    parameters = register_parameters(spacing_m, float(k[land & ~fixed].min()), world_seed)
    noise, bands = spectral_deficit_noise(up, reference, parameters)
    initial = up + noise
    initial[fixed] = up[fixed]
    return dict(initial=initial, upsampled=up, land=land, fixed=fixed, exits=exits,
                erodibility=k, parameters=parameters, bands=bands, mesh=mesh,
                routing=routing, origin=np.asarray(origin), window=window)


def solve_prepared_level(plan, *, stage_sink=None):
    """Run the registered S3b solver and report final stored-precision gates.

    Caller must persist parameters and bands before calling, and schedule this
    memory-heavy operation centrally. No retry or parameter selection occurs.
    """
    from .pyramid_direct_transient import integrate
    from .pyramid_talus_candidate import relax_surface
    p = plan['parameters']
    up = plan['upsampled']
    raw, receiver, order, area, info = integrate(
        plan['initial'], np.zeros_like(up), plan['erodibility'], plan['mesh'], plan['exits'],
        age=p.model_time, steps=p.steps, diffusion_coefficient=0, fixed_height=plan['fixed'])
    if info.get('steps_completed', 0) != p.steps:
        raise RuntimeError("S3b integration did not finish its registered steps")
    if stage_sink is not None:
        stage_sink('after-integration', raw)
    transport = {}
    relax_surface(raw, plan['fixed'], np.ones(up.shape), p.spacing_m,
                  talus_slope=np.tan(np.deg2rad(p.talus_degrees)), talus_steps=p.steps,
                  channel_sink_mask=(area >= p.channel_area_m2) & plan['land'], transport_report=transport)
    receiver, order = plan['routing'].route(raw.astype(np.float32).astype(float))
    if stage_sink is not None:
        stage_sink('before-repair', raw)
    bed, repair = constrained_drainage_repair(raw, receiver, order, plan['fixed'])
    final_receiver, final_order = plan['routing'].route(bed.astype(float))
    donors = np.flatnonzero((final_receiver >= 0) & plan['land'].ravel())
    drops = bed.ravel()[donors]-bed.ravel()[final_receiver[donors]]
    pins = up.astype(np.float32)[plan['fixed']]
    report = dict(integration=info, transport=transport, repair=repair,
                  uphill_edges=int((drops < 0).sum()), flat_edges=int((drops == 0).sum()),
                  locked_bitwise=bed[plan['fixed']].tobytes() == pins.tobytes(),
                  seam_status='unmeasured; independent neighboring block comparison required',
                  parent_longwave_status='unmeasured; block mean to960m RMS/relief-p90 <8% and P1 gates required')
    from .drainage import accumulate_flow
    final_area = accumulate_flow(final_receiver, final_order,
                                 np.full(bed.size, p.spacing_m**2)).reshape(bed.shape)
    return dict(bed=bed, floor=bed.copy(), land=plan['land'], uplift=np.zeros_like(bed),
                erodibility=plan['erodibility'], origin=plan['origin'], spacing_m=p.spacing_m,
                receiver=final_receiver, order=final_order, area=final_area,
                tracked_main_channel=(final_area >= p.channel_area_m2) & plan['land']), report



def compare_overlap(first, second):
    """Compare exact world-coordinate samples, never blend away a mismatch."""
    from .pyramid_tile_grid import GridWindow
    def window(data):
        dx = int(data['spacing_m'])
        col, row = np.rint(np.asarray(data['origin'])/dx-.5).astype(int)
        if not np.allclose(np.asarray(data['origin'])/dx-.5, (col, row), rtol=0, atol=1e-9):
            raise ValueError("Expected absolute cell-centred grid")
        return GridWindow(dx, col, row, col+data['bed'].shape[1], row+data['bed'].shape[0])
    a, b = window(first), window(second)
    overlap = a.intersection(b)
    if overlap is None:
        raise ValueError("Blocks have no shared samples")
    left = first['bed'][overlap.slices_within(a)]
    right = second['bed'][overlap.slices_within(b)]
    return dict(samples=int(left.size), unequal_samples=int(np.count_nonzero(left != right)),
                bitwise=left.tobytes() == right.tobytes(),
                maximum_difference_m=float(np.max(np.abs(left.astype(float)-right))))
