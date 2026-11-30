"""Front-relative lithology field; opt-in and evaluated in fixed world coordinates."""
import hashlib
import math

import numpy as np
from scipy.special import ndtri

from .analytic_uplift_relief import value_noise
from .pyramid_erosion_modifiers import rock_erodibility_indices
from .geology import ROCK_POSITION


def _unit(seed, purpose, index):
    digest = hashlib.sha256(f"{seed}|r20|{purpose}|{index}".encode()).digest()
    return (int.from_bytes(digest[:8], "little") >> 11) / 2**53


def _smooth(t):
    t = np.clip(t, 0, 1)
    return t*t*(3-2*t)


def front_lithology(x_m, z_m, signed_distance_m, along_m, belt_weight, background_rock,
                    *, world_seed, front_x_m=None, front_z_m=None):
    """Return continuous erosion index and geometry diagnostics on a supplied front.

    Signed distance is positive on the foreland side. Along coordinates are
    fixed arclength on the same frozen front. Belt weight is zero outside the
    thrust/fold domain. No candidate field is used unless explicitly called.
    """
    x, z, distance, along, weight = np.broadcast_arrays(
        x_m, z_m, signed_distance_m, along_m, belt_weight)
    km = 1000.
    seed = int(world_seed)
    # Positive/negative widths each have a stable front-anchored sequence.
    spacing = 7000.
    for sign in (-1, 1):
        anchors = [0.]
        limit = max(0., float(np.max(sign*distance))) + 80000.
        k = 1
        while anchors[-1] < limit:
            v = np.clip(_unit(seed,"width",sign*k),1e-7,1-1e-7)
            width = np.clip(spacing*np.exp(.52*ndtri(v)),3000.,20000.)
            anchors.append(anchors[-1]+width)
            k += 1
        if sign < 0:
            negative = -np.array(anchors[:0:-1])
        else:
            positive = np.array(anchors)
    bounds = np.r_[negative, positive]
    # Fixed world-coordinate field. Width varies along the front, with local
    # convergence/divergence of bands through offset and lognormal modulation.
    fx = x if front_x_m is None else front_x_m
    fz = z if front_z_m is None else front_z_m
    cross_scale = 1+.25*value_noise(fx,fz,80000.,seed,"r20-width")
    coordinate = distance/cross_scale
    n = np.searchsorted(bounds, coordinate).clip(1, len(bounds)-1)-1
    local_width = (bounds[n+1]-bounds[n])*cross_scale
    local_width = np.clip(local_width,3000.,20000.)
    warp = (.40*value_noise(x,z,80000.,seed,"r20-warp-80")
          + .35*value_noise(x,z,40000.,seed,"r20-warp-40")
          + .25*value_noise(x,z,20000.,seed,"r20-warp-20"))
    offset = 0.4*local_width*warp
    # Faults have finite cross-front support, skew, irregular traces, taper,
    # and a local one-sided displacement. Faults cannot span the entire belt.
    start=0.
    centers=[]
    i=0
    while start <= float(np.max(along))+150000.:
        start += 60000.+90000.*_unit(seed,"fault-gap",i)
        centers.append(start)
        i+=1
    fault = np.zeros(x.shape)
    slip = np.zeros(x.shape)
    for i,center in enumerate(centers):
        d0 = -25000.+40000.*_unit(seed,"fault-center",i)
        half = 8500.+13000.*_unit(seed,"fault-length",i)
        slope = math.tan(math.radians(50.*_unit(seed,"fault-angle",i)-25.))
        w = 2500.+2500.*_unit(seed,"fault-width",i)
        trace = along-center-slope*(distance-d0)-2300.*value_noise(x,z,24000.,seed,f"r20-fault-{i}")
        tip = _smooth((half-np.abs(distance-d0))/(half*.38))
        fault = np.maximum(fault,tip*_smooth(1.-np.abs(trace)/w))
        flank = _smooth(trace/2000.)*_smooth((24000.-trace)/10000.)
        throw = 1000.+7000.*_unit(seed,"fault-slip",i)
        slip += (-1 if i%2 else 1)*throw*tip*flank
    warped = (distance+offset+slip)/cross_scale
    n = np.searchsorted(bounds, warped).clip(1,len(bounds)-1)-1
    mid = (bounds[n]+bounds[n+1])/2
    phase = np.abs((warped-mid)/(bounds[n+1]-bounds[n]))*2.
    # Taper selected hard swaths to zero and stagger the tips. At the
    # widest necks, adjacent hard swaths may connect across the soft separator.
    envelope = value_noise(x,z,57000.,seed,"r20-tip") + .26*value_noise(x,z,31000.,seed,"r20-stepover")
    half_width = np.clip(.80+.93*envelope,0.,1.55)
    hard = _smooth((half_width-phase)*2.5)*_smooth(half_width*3.)
    hard *= (n-len(negative))%2==0
    merge = _smooth((envelope-.59)/.36)*_smooth((phase-.40)/.60)
    hard = np.maximum(hard,.84*merge)
    hard *= 1.-fault
    strongest = rock_erodibility_indices(np.array(ROCK_POSITION["quartzite"]))
    weakest = rock_erodibility_indices(np.array(ROCK_POSITION["shale"]))
    patch = rock_erodibility_indices(background_rock)
    index = patch+weight*(weakest+(strongest-weakest)*hard-patch)
    # Preserve precise table bounds through interpolation.
    index = np.clip(index, strongest, weakest)
    return index, hard, fault, slip
