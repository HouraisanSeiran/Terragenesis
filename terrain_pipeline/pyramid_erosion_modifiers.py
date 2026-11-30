"""Optional erosion-rate modifiers for finite terrain experiments.

The legacy integrator sees exactly its original erodibility grid unless a
caller explicitly supplies runoff and/or a lithology index. The geometry of
rock zones is separate from the rate conversion.
"""
import numpy as np
from .geology import ROCK_TABLE, ROCK_POSITION, sample_lithology_points

_INDEX = np.array([rock["erodibility_index"] for rock in ROCK_TABLE])
_MIN = float(_INDEX.min())
_MAX = float(_INDEX.max())


def effective_erodibility(erodibility, *, runoff_mm=None, runoff_reference_mm=None,
                          runoff_exponent=.5, lithology_index=None, lithology_ratio=6.,
                          runoff_multiplier_bounds=None):
    """Apply spatial multipliers to K without modifying the caller's array."""
    if runoff_mm is None and lithology_index is None:
        return erodibility
    result = np.array(erodibility, dtype=float, copy=True)
    if runoff_mm is not None:
        runoff = np.asarray(runoff_mm, dtype=float)
        if (runoff.shape != result.shape or not np.isfinite(runoff).all()
                or np.any(runoff < 0) or runoff_reference_mm is None
                or not np.isfinite(runoff_reference_mm) or runoff_reference_mm <= 0
                or not np.isfinite(runoff_exponent) or runoff_exponent <= 0):
            raise ValueError("Invalid runoff field or reference")
        multiplier = (runoff / runoff_reference_mm) ** runoff_exponent
        if runoff_multiplier_bounds is not None:
            low, high = runoff_multiplier_bounds
            if not np.isfinite([low, high]).all() or not 0 < low <= high:
                raise ValueError("Invalid runoff multiplier bounds")
            np.clip(multiplier, low, high, out=multiplier)
        result *= multiplier
    if lithology_index is not None:
        rock = np.asarray(lithology_index, dtype=float)
        if (rock.shape != result.shape or not np.isfinite(rock).all()
                or np.any(rock < _MIN) or np.any(rock > _MAX)
                or not np.isfinite(lithology_ratio) or lithology_ratio < 1.):
            raise ValueError("Invalid lithology field or contrast")
        result *= lithology_ratio ** ((rock - _MIN) / (_MAX - _MIN) - .5)
    return result


def isotropic_rock_indices(x_m, z_m, *, world_seed):
    """Use the existing TG rock-distribution rule in absolute coordinates."""
    return sample_lithology_points(x_m, z_m, world_seed=world_seed)["rock_index"]


def _intervals(axis, low, high, forward_rng, backward_rng):
    """Generate seed-fixed variable-width intervals over a signed metric axis."""
    # Fixed absolute phase origin, not the requested tile edge.
    left = min(0., float(axis.min()))
    right = max(0., float(axis.max()))
    forward = [0.]
    while forward[-1] <= right:
        forward.append(forward[-1] + forward_rng.uniform(low, high))
    backward = [0.]
    while backward[-1] >= left:
        backward.append(backward[-1] - backward_rng.uniform(low, high))
    # Parity indexed relative to the interval starting at zero.
    boundaries = np.array(backward[:0:-1] + forward)
    return np.searchsorted(boundaries, axis, side="right") - len(backward)


def striped_rock_indices(x_m, z_m, orogen, strike_xz, *, world_seed,
                         width_km=(5.,20.), crosscut_spacing_km=(60.,150.),
                         crosscut_width_km=7.5, background=None):
    """Hard/soft strips parallel to the supplied P2 strike and crosscut gaps.

    Finite candidate: the caller supplies a belt coordinate system and mask.
    Absolute coordinates determine phase; no new rock attributes are invented.
    """
    x, z = np.broadcast_arrays(np.asarray(x_m, float), np.asarray(z_m, float))
    strike = np.asarray(strike_xz, float)
    if strike.shape != (2,) or not np.isfinite(strike).all() or not np.linalg.norm(strike):
        raise ValueError("Invalid strike")
    strike /= np.linalg.norm(strike)
    mask = np.asarray(orogen, bool)
    if mask.shape != x.shape:
        raise ValueError("Orogen mask must match coordinates")
    along = (x*strike[0]+z*strike[1])/1000
    across = (x*strike[1]-z*strike[0])/1000
    rng_forward = np.random.default_rng(np.random.SeedSequence([world_seed, 19, 2, 1]))
    rng_backward = np.random.default_rng(np.random.SeedSequence([world_seed, 19, 2, 2]))
    # Generate from a stable absolute anchor in this seed-fixed finite region.
    bands = _intervals(across, *width_km, rng_forward, rng_backward)
    # Crosscuts use an independent stream, and distances to fixed segment centres.
    cross_rng = np.random.default_rng(np.random.SeedSequence([world_seed, 19, 3, 1]))
    cross_negative_rng = np.random.default_rng(np.random.SeedSequence([world_seed, 19, 3, 2]))
    centers=[0.]
    while centers[-1] < max(0.,float(along.max()))+crosscut_spacing_km[1]:
        centers.append(centers[-1]+cross_rng.uniform(*crosscut_spacing_km))
    neg=[0.]
    while neg[-1] > min(0.,float(along.min()))-crosscut_spacing_km[1]:
        neg.append(neg[-1]-cross_negative_rng.uniform(*crosscut_spacing_km))
    centers=np.array(neg[:0:-1]+centers)
    i=np.searchsorted(centers,along).clip(1,len(centers)-1)
    cross=np.minimum(np.abs(along-centers[i]),np.abs(along-centers[i-1])) <= crosscut_width_km/2
    result=(isotropic_rock_indices(x,z,world_seed=world_seed) if background is None
            else np.array(background,copy=True))
    hard=int(_INDEX.argmin());soft=int(_INDEX.argmax())
    result[mask]=np.where((bands[mask]%2==0)&~cross[mask],hard,soft)
    return result


def rock_erodibility_indices(rock_indices):
    """Convert TG rock identifiers to its table's erosion indices."""
    return _INDEX[np.asarray(rock_indices)]
