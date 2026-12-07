"""Soft, muted palette and small display helpers shared by the regional atlas and the world map.

Display only. Colours are declared cartographic choices (warm paper family, low saturation), not data.
"""
import numpy as np
from scipy import ndimage as nd

# --- water -----------------------------------------------------------------------------------------
VEIL_COLOUR = (240, 232, 216)       # paper tone mixed in lightly over the finished map
SEA_SHALLOW = (184, 207, 205)     # pale grey-teal along the coast
SEA_MID = (160, 188, 196)
SEA_DEEP = (134, 163, 179)        # open sea, calm grey-blue
LAKE = (164, 194, 200)
COAST_INK = (96, 112, 114)        # fine, low-contrast shore line
SURF = (232, 238, 232)            # faint foam / sand-bar light just off the shore
RIVER = (112, 152, 172)
RIVER_CASE = (92, 126, 142)

# --- land ground (open land; trees are drawn on top) ---------------------------------------------------
# moisture ramp 0..1 (annual rain 250 mm .. 1300 mm): dry gold-tan -> sage -> soft meadow green
GRASS_RAMP = ((0.0, (216, 198, 148)), (0.35, (200, 196, 140)), (0.65, (176, 188, 130)), (1.0, (150, 176, 124)))
SHRUB = (178, 172, 130)           # dry scrub / semi-desert wash
TUNDRA = (176, 176, 150)
ALPINE_MEADOW = (182, 176, 140)
ROCK = (190, 175, 154)            # bare ground and scree, warm grey
ROCK_HIGH = (196, 190, 182)
SNOW = (238, 237, 232)
ICE = (222, 230, 232)
ICE_DEEP = (204, 218, 226)
WETLAND = (128, 156, 136)
HILL_TAN = (204, 188, 152)        # dry foothills tint (world map)

# hypsometric tint for the world map: (metres, rgb)
HYPSO = ((0, (170, 184, 140)), (150, (184, 192, 142)), (400, (202, 198, 146)), (800, (208, 190, 144)),
         (1400, (200, 176, 136)), (2200, (188, 164, 132)), (3200, (176, 160, 144)), (4200, (200, 194, 186)),
         (5200, (238, 236, 232)))


def ramp(x, stops):
    """Piecewise-linear colour ramp; x any shape, returns x.shape + (3,)."""
    x = np.asarray(x, np.float64)
    xs = [s[0] for s in stops]
    out = np.empty(x.shape + (3,))
    for ch in range(3):
        out[..., ch] = np.interp(x, xs, [s[1][ch] for s in stops])
    return out


def smoothstep(a, b, x):
    t = np.clip((x - a) / (b - a), 0.0, 1.0)
    return t * t * (3.0 - 2.0 * t)


def hillshade(h, mpp, zf=6.0, azimuths=((315.0, 0.6), (20.0, 0.25), (255.0, 0.15)), alt_deg=42.0):
    """Soft multi-direction hillshade, ~1.0 on flat ground (normalised by the flat-ground value)."""
    gz, gx = np.gradient(h.astype(np.float64), mpp)    # z grows southwards (row direction), x eastwards
    alt = np.radians(alt_deg)
    out = np.zeros(h.shape)
    wsum = 0.0
    for az, w in azimuths:
        a = np.radians(az)
        le, ls = np.sin(a) * np.cos(alt), -np.cos(a) * np.cos(alt)   # horizontal part of the unit vector to the light
        num = -zf * (gx * le + gz * ls) + np.sin(alt)
        out += w * num / np.sqrt(1.0 + (zf * gx) ** 2 + (zf * gz) ** 2)
        wsum += w
    return out / wsum / np.sin(alt)


def shade_mult(light, strength=0.85, lo=0.72, hi=1.08):
    """Light -> per-channel multiplier: shadows slightly cool and warm-dark, lit slopes barely brighter."""
    f = np.clip(1.0 + strength * (light - 1.0), lo, hi)
    return np.stack([f, f ** 0.96, f ** 0.88], axis=-1)


def smooth_field(shape, seed, cells, octaves=((1.0, 0.6), (0.4, 0.3), (0.16, 0.1))):
    """Unit-variance smooth noise: octave (scale factor, weight). Wide fields are made on a coarser grid and
    interpolated (same look, several times faster)."""
    rng = np.random.default_rng(seed)
    out = np.zeros(shape)
    for k, w in octaves:
        c = max(cells * k, 0.5)
        f = 4 if c >= 16 else (2 if c >= 7 else 1)
        if f == 1:
            n = nd.gaussian_filter(rng.standard_normal(shape), c, mode="wrap")
        else:
            small = (-(-shape[0] // f) + 2, -(-shape[1] // f) + 2)
            n = nd.gaussian_filter(rng.standard_normal(small), c / f, mode="wrap")
            n = nd.zoom(n, f, order=1)[:shape[0], :shape[1]]
        out += w * n / (n.std() + 1e-12)
    return out / (np.sqrt(sum(w * w for _, w in octaves)) + 1e-12)
