"""Display-only vegetation for a mountain region: approximate climate -> TG biome -> forest density -> crown texture.

Nothing here is written back to terrain data. The climate is a declared display approximation
(lapse rate, sea distance, Smith-Barstad orographic precipitation), not a TG world-climate run.
"""
import os
import sys
from dataclasses import dataclass
from pathlib import Path

import numpy as np
from PIL import Image, ImageDraw
from scipy import ndimage as nd

sys.path.insert(0, str(Path(__file__).resolve().parents[2]))      # repository root: terrain_pipeline
from terrain_pipeline.climate_classification import biome_from_climate_and_terrain  # noqa: E402
from terrain_pipeline.pyramid_runoff_downscale import (SmithBarstadParameters,  # noqa: E402
                                                       orographic_anomaly_mm_h)


@dataclass(frozen=True)
class ClimateAssumption:
    sea_level_mean_c: float = 15.0       # annual mean at sea level (mid-latitude display assumption)
    amplitude_coast_c: float = 8.0       # half range warmest-coldest at the coast
    amplitude_inland_c: float = 14.0     # half range far inland
    lapse_c_per_m: float = 0.0065
    rain_coast_mm: float = 1100.0
    rain_inland_mm: float = 380.0
    rain_decay_km: float = 450.0
    wind_u: float = 7.0                  # from north-west (sea side) toward south-east
    wind_v: float = 7.0
    oro_gain: float = 0.55               # log-precip response per orographic std
    # Mass-elevation (Massenerhebung) effect: broad high plateaus are warmer than free air at the same
    # height. Declared display rule: +1.5 C per km of 50 km-smoothed elevation above 1000 m, at most +5 C.
    mass_c_per_km: float = 1.5
    mass_cap_c: float = 5.0
    mass_smooth_km: float = 50.0


def climate(bed, land, sp, c=ClimateAssumption()):
    ocean = ~land
    dist_km = nd.distance_transform_edt(land) * sp / 1000.0
    cont = np.clip(dist_km / 500.0, 0.0, 1.0)
    h = np.maximum(bed, 0.0)
    tmean = c.sea_level_mean_c - c.lapse_c_per_m * h - 1.5 * cont
    broad = nd.gaussian_filter(h, c.mass_smooth_km * 1000.0 / sp)
    tmean = tmean + np.clip((broad - 1000.0) / 1000.0 * c.mass_c_per_km, 0.0, c.mass_cap_c)
    amp = c.amplitude_coast_c + (c.amplitude_inland_c - c.amplitude_coast_c) * cont
    months = np.arange(12)[:, None, None]
    temp = tmean[None] - amp[None] * np.cos(2 * np.pi * (months - 0.5) / 12.0)  # coldest mid/late January (seasonal lag)
    smooth_h = nd.gaussian_filter(h, 2.0)
    params = SmithBarstadParameters(uplift_sensitivity_kg_m3=0.004, moist_layer_height_m=2500.0,
                                    moist_buoyancy_frequency_s=0.005, conversion_time_s=1000.0, fallout_time_s=1000.0)
    halo = 96
    oro = orographic_anomaly_mm_h(smooth_h, sp, wind_u_m_s=c.wind_u, wind_v_m_s=c.wind_v, parameters=params,
                                  boundary="reflect", halo_cells=halo)
    oro = oro / (np.std(oro[land]) + 1e-9)
    base = c.rain_inland_mm + (c.rain_coast_mm - c.rain_inland_mm) * np.exp(-dist_km / c.rain_decay_km)
    annual = base * np.exp(c.oro_gain * np.clip(oro, -2.5, 3.0))
    season = 1.0 + 0.35 * np.cos(2 * np.pi * (months - 6) / 12.0)
    rain = annual[None] / 12.0 * season / season.mean()
    return temp, rain, annual, tmean, dist_km


def slope_deg(bed, sp):
    gz, gx = np.gradient(bed.astype(np.float64), sp)
    return np.degrees(np.arctan(np.hypot(gx, gz)))


def smooth_noise(shape, seed, cells):
    rng = np.random.default_rng(seed)
    out = np.zeros(shape)
    for k, w in ((cells, 0.6), (cells / 2.5, 0.3), (cells / 6.0, 0.1)):
        n = nd.gaussian_filter(rng.standard_normal(shape), k)
        out += w * n / (n.std() + 1e-12)
    return out


def warped_noise(shape, seed, cells):
    """smooth_noise sampled through a smooth displacement field: elongated, irregular patches."""
    base = smooth_noise(shape, seed, cells)
    wz = smooth_noise(shape, seed + 1, cells * 1.6) * cells * 1.4
    wx = smooth_noise(shape, seed + 2, cells * 1.6) * cells * 1.4
    Z, X = np.mgrid[0:shape[0], 0:shape[1]].astype(np.float64)
    return nd.map_coordinates(base, [Z + wz, X + wx], order=1, mode="reflect")


def _z(a, mask):
    a = np.asarray(a, np.float64)
    return (a - a[mask].mean()) / (a[mask].std() + 1e-9)


FOREST_BASE = {1: 1.0, 2: 0.85, 7: 1.0, 8: 0.8, 9: 1.0, 10: 0.9, 6: 0.45, 3: 0.22}
CONIFER_SHARE = {10: 0.95, 9: 0.6, 8: 0.35, 7: 0.12, 6: 0.25, 1: 0.0, 2: 0.0, 3: 0.0}


def vegetation(bed, land, lake, area_m2, sp, seed=20260903, c=ClimateAssumption(), edge_lo=0.32, edge_hi=0.58):
    temp, rain, annual, tmean, dist_km = climate(bed, land, sp, c)
    sl = slope_deg(bed, sp)
    res = biome_from_climate_and_terrain(temp, rain, np.maximum(bed, 0.0), sp, ocean_mask=~land, slope_deg=sl)
    biome = np.asarray(res["arrays"]["biome_id"]).astype(int)
    warm = temp.max(axis=0)
    dens = np.zeros(bed.shape)
    con = np.zeros(bed.shape)
    for b, v in FOREST_BASE.items():
        dens[biome == b] = v
        con[biome == b] = CONIFER_SHARE[b]
    # soft treeline from warmest-month temperature, sparse on steep rock
    dens *= np.clip((warm - 10.0) / 3.0, 0.0, 1.0) ** 0.7
    dens *= np.clip((38.0 - sl) / 14.0, 0.0, 1.0)
    # riparian galleries in dry country along larger rivers
    river = (area_m2 >= 150e6) & land & ~lake
    near = nd.distance_transform_edt(~river) * sp
    wet = np.clip(np.log10(np.maximum(area_m2, 1.0) / 150e6 + 1.0), 0, 1)
    gallery = np.exp(-(near / 2500.0) ** 2) * 0.85
    dry = np.isin(biome, (3, 4, 5, 6))
    dens = np.where(dry, np.maximum(dens, gallery * (1.0 - 0.6 * (biome == 4))), dens)
    del wet
    # Clearings: no longer round noise blobs. Openness follows terrain (ridges and interfluves, sunny
    # south-facing slopes, locally drier ground) and avoids river corridors; a domain-warped noise
    # breaks the outlines so openings are elongated and ragged rather than circular.
    gz, gx = np.gradient(bed.astype(np.float64), sp)
    openness = 0.55 * warped_noise(bed.shape, seed + 11, 12000.0 / sp)
    openness += 0.40 * _z(bed - nd.gaussian_filter(bed.astype(np.float64), 8000.0 / sp), land)
    openness += 0.25 * _z(np.clip(-gz, -0.2, 0.2), land)          # south-facing (descends toward +z = south)
    openness += 0.25 * _z(-(np.log(annual) - nd.gaussian_filter(np.log(annual), 25000.0 / sp)), land)
    stream = (area_m2 >= 50e6) & land & ~lake
    riverside = np.exp(-((nd.distance_transform_edt(~stream) * sp) / 3000.0) ** 2)
    openness -= 0.6 * riverside
    n = -openness / (np.std(openness[land]) + 1e-9)
    dens *= np.clip(0.75 + 0.55 * n, 0.0, 1.0)
    # Closed stands: outside savanna / dry scrub, woodland is either dense or absent; only a short
    # edge band (about 1-3 km) thins from dense to sparse instead of scattered crowns across the slope.
    open_wood = np.isin(biome, (3, 6))
    ds = nd.gaussian_filter(dens, 1.2)
    t = np.clip((ds - edge_lo) / (edge_hi - edge_lo), 0.0, 1.0)
    closed = t * t * (3.0 - 2.0 * t)
    # drop tiny isolated stands (< ~8 km²) so the plateau has no stray specks
    lab, nlab = nd.label(closed > 0.05)
    if nlab:
        size = nd.sum(np.ones_like(closed), lab, index=np.arange(1, nlab + 1))
        tiny = np.zeros(nlab + 1, bool)
        tiny[1:] = size * (sp / 1000.0) ** 2 < 8.0
        closed = np.where(tiny[lab], 0.0, closed)
    dens = np.where(open_wood, dens, closed)
    # more conifer high up and on cold aspects
    north = np.clip(gz * 8.0, -0.3, 0.3)  # z is south: a slope rising southward (dz > 0) faces north
    con = np.clip(con + np.clip((bed - 1200.0) / 1600.0, 0, 0.6) + north, 0.0, 1.0)
    dens[~land | lake] = 0.0
    shares = tree_shares(tmean, annual, bed, gz, sl, land, lake, area_m2, sp, seed)
    return dict(biome=biome, density=np.clip(dens, 0, 1), conifer=con, shares=shares,
                annual_mm=annual, tmean=tmean, slope=sl, riverside=riverside,
                land=land & ~lake, bed=bed, temp_month=temp.astype(np.float32))


def _sig(x):
    return 1.0 / (1.0 + np.exp(-x))


# Display tree groups. Each: crown colour, highlight, forest-floor wash, crown shape, size factor.
TREE_TYPES = (
    dict(name="spruce-fir", crown=(58, 92, 70), hl=(84, 118, 90), floor=(48, 78, 60), shape="cone", size=0.85),
    dict(name="pine", crown=(98, 122, 70), hl=(130, 150, 92), floor=(92, 106, 64), shape="cone", size=0.95),
    dict(name="broadleaf", crown=(104, 142, 70), hl=(136, 166, 92), floor=(84, 112, 58), shape="round", size=1.0),
    dict(name="birch-aspen", crown=(140, 166, 86), hl=(170, 190, 112), floor=(118, 136, 76), shape="round", size=0.8),
    dict(name="evergreen-broadleaf", crown=(62, 118, 60), hl=(90, 146, 80), floor=(50, 92, 52), shape="round", size=1.1),
    dict(name="riparian", crown=(104, 140, 92), hl=(150, 178, 118), floor=(88, 114, 78), shape="round", size=0.95),
)


def tree_shares(tmean, annual, bed, gz, sl, land, lake, area_m2, sp, seed):
    """Soft share of each display tree group per cell (sums to 1): climate + aspect + moisture + river
    proximity give the suitability, a warped noise per group makes stands (5–15 km) instead of an even mix."""
    T = tmean
    north = _z(np.clip(gz, -0.2, 0.2), land)
    south = -north
    wet = _z(np.log(annual) - nd.gaussian_filter(np.log(annual), 25000.0 / sp), land)
    ridge = _z(bed - nd.gaussian_filter(bed.astype(np.float64), 8000.0 / sp), land)
    steep = np.clip((sl - 12.0) / 15.0, 0, 1)
    big = (area_m2 >= 300e6) & land & ~lake
    riparian = np.exp(-((nd.distance_transform_edt(~(big | lake)) * sp) / 2500.0) ** 2) * (bed < 1200)
    s = np.stack([
        2.2 * _sig((7.0 - T) / 1.2) + 0.5 * north + 0.3 * wet,                               # spruce-fir
        1.4 * _sig((T - 3.5) / 1.5) * _sig((13.5 - T) / 2.0) + 0.6 * south - 0.5 * wet
        + 0.4 * ridge + 0.6 * steep,                                                           # pine
        2.2 * _sig((T - 6.5) / 1.2) * _sig((16.0 - T) / 1.5) + 0.3 * wet - 0.25 * ridge,      # broadleaf
        1.2 * _sig((5.5 - T) / 1.5) + 0.35,                                                   # birch-aspen
        2.4 * _sig((T - 15.5) / 1.0) + 0.4 * wet,                                             # evergreen broadleaf
        3.0 * riparian - 0.9,                                                                 # riparian
    ])
    for k in range(s.shape[0]):
        s[k] += 0.75 * warped_noise(bed.shape, seed + 500 + k, 9000.0 / sp)
    s -= s.max(axis=0, keepdims=True)
    e = np.exp(s / 0.45)
    return e / e.sum(axis=0, keepdims=True)


def _sample(field, view, W, H, order=1):
    """Cell field -> output pixel grid (pixel centre -> fractional cell index)."""
    ys = view.z0 + (np.arange(H) + 0.5) * view.nz / H - 0.5
    xs = view.x0 + (np.arange(W) + 0.5) * view.nx / W - 0.5
    Y, X = np.meshgrid(ys, xs, indexing="ij")
    return nd.map_coordinates(field.astype(np.float64), [Y, X], order=order, mode="nearest")


GROUND = {  # tundra keeps its own tint (rgb, alpha); ice (12) is drawn by the glacier rule instead
    11: ((176, 174, 150), 0.30),
}
ROCK = (172, 164, 152)            # bare high ground (replaces the atlas hypsometric white where there is no ice)
ICE = (220, 233, 242)             # glacier surface: bluish, distinct from matte seasonal snow
ICE_DEEP = (196, 218, 236)        # glacier tongue / valley ice
MORAINE = (128, 124, 120)
WET_GROUND = (112, 98, 80)        # soaked soil at a melting snow edge
MELT_RIVULET = "#80b0cc"          # spring snowmelt streams
GLACIAL_STREAM = "#96ccce"        # milky glacier meltwater
# Open land (meadow, steppe, savanna floor): continuous moisture ramp instead of per-biome blocks.
# Annual precipitation (display climate) 250 mm -> dry gold, ~650 mm -> sage, 1300 mm -> fresh green.
GRASS_RAMP = ((0.0, (220, 198, 128)), (0.5, (196, 192, 118)), (1.0, (150, 182, 102)))
GRASS_ALPHA = 0.62
WETLAND = ((116, 150, 120), 0.38)
SNOW = (241, 243, 246)

# Season -> month index (display climate is northern mid-latitude: month 0 = January is coldest).
SEASONS = {"spring": 3, "summer": 6, "autumn": 9, "winter": 0}
SEASON_NAMES = {"spring": "spring", "summer": "summer", "autumn": "autumn", "winter": "winter"}
DECIDUOUS = (2, 3, 5)                   # broadleaf, birch-aspen, riparian
# Grass by season: (moisture shift, blend toward colour, blend weight)
GRASS_SEASON = {"spring": (+0.25, (160, 190, 104), 0.25), "summer": (0.0, None, 0.0),
                "autumn": (-0.35, (204, 176, 112), 0.35), "winter": (-0.5, (186, 176, 146), 0.55)}
# Autumn palettes per deciduous group (several hues per group, picked per crown)
AUTUMN = {2: ((190, 120, 48), (204, 150, 56), (168, 78, 42), (150, 128, 60)),
          3: ((222, 186, 64), (232, 202, 88)),
          5: ((188, 176, 84), (170, 160, 80))}
BARE = (128, 112, 96)                   # leafless deciduous crown (twigs)
HIGH = (70, 96, 82)                     # high-montane tint (cooler grey-green, not blue)


def _ground_light(bed, view, W, H):
    bpx = _sample(bed, view, W, H)
    gz, gx = np.gradient(bpx, view.mpp)
    zf, alt = 6.0, np.radians(45.0)
    num = zf * (gx + gz) * np.cos(alt) / np.sqrt(2.0) + np.sin(alt)
    return num / np.sqrt(1.0 + (zf * gx) ** 2 + (zf * gz) ** 2) / np.sin(alt)


def _ramp(x, stops):
    out = np.zeros(x.shape + (3,))
    xs = [s[0] for s in stops]
    for ch in range(3):
        out[..., ch] = np.interp(x, xs, [s[1][ch] for s in stops])
    return out


# (full-cover temperature, no-cover temperature) per season: autumn needs fresh cold snow, spring snowpack lingers
SNOW_T = {"autumn": (-5.0, 1.0), "winter": (-3.0, 1.0), "spring": (-8.0, -1.0), "summer": (-6.0, -2.0)}


def snow_fraction(t_month_c, season="winter"):
    """Ground snow cover from the month's mean temperature (display rule), see SNOW_T."""
    full, none = SNOW_T[season]
    return np.clip((none - t_month_c) / (none - full), 0.0, 1.0)


def snow_cover(veg, season, seed, sp):
    """Cell fraction of seasonal snow: month temperature, less on dry ground (little snowfall), steep rock sheds."""
    tm = veg["temp_month"][SEASONS[season]]
    dryf = np.clip(veg["annual_mm"] / 600.0, 0.3, 1.0)
    patch = np.clip(0.75 + 0.5 * warped_noise(tm.shape, seed + 700, 6000.0 / sp), 0, 1)
    cov = snow_fraction(tm, season) * veg["land"] * np.clip((45.0 - veg["slope"]) / 20.0, 0.3, 1)
    return np.clip(cov * (dryf + (1 - dryf) * patch), 0, 1)


def glaciers(veg, rec, order, sp, shape):
    """Display glacier rule: accumulation zone where the warmest month stays below ~0 C with enough snowfall
    on slopes that hold ice; tongues follow the D8 flow downslope while upstream ice area is large and the
    warmest month is below ~+5 C. Returns ice fraction, upstream ice area (km2) and flow-streak segments."""
    warm = veg["temp_month"].max(axis=0).astype(np.float64)
    acc = np.clip((0.5 - warm) / 2.5, 0, 1) * np.clip(veg["annual_mm"] / 500.0, 0.3, 1) \
        * np.clip((32.0 - veg["slope"]) / 10.0, 0, 1) * veg["land"]
    src = (acc > 0.5).ravel()
    up = np.where(src, sp * sp / 1e6, 0.0)
    for i in order[::-1]:
        j = rec[i]
        if j >= 0:
            up[j] += up[i]
    up = up.reshape(shape)
    tongue = (up >= 15.0) & (warm < 5.0) & (veg["slope"] < 30.0) & veg["land"]
    wide = nd.binary_dilation(tongue & (up >= 120.0))
    ice = np.maximum(nd.gaussian_filter(acc, 0.6), (tongue | (wide & (warm < 5.0))).astype(np.float64))
    streak = np.flatnonzero(((tongue & (up >= 40.0)) | ((acc > 0.7) & (up >= 40.0))).ravel())
    segs = [(i, rec[i]) for i in streak if rec[i] >= 0]
    return dict(ice=np.clip(ice, 0, 1), up_ice_km2=up, streaks=segs)


def _rasterize_rivers(rivers, W, H, ss, colour):
    """Rivers as an RGBA layer at ss scale plus a channel mask (pixel grid) for wide channels."""
    lay = Image.new("RGBA", (W * ss, H * ss), (0, 0, 0, 0))
    msk = Image.new("L", (W * ss, H * ss), 0)
    dl, dm = ImageDraw.Draw(lay), ImageDraw.Draw(msk)
    rgba = tuple(int(colour[i:i + 2], 16) for i in (1, 3, 5)) + (240,)
    for pts, ws in rivers:
        for k in range(len(pts) - 1):
            w = 0.5 * (ws[k] + ws[k + 1])
            seg = [(pts[k][0] * ss, pts[k][1] * ss), (pts[k + 1][0] * ss, pts[k + 1][1] * ss)]
            wpx = max(1, int(round(w * ss)))
            dl.line(seg, fill=rgba, width=wpx)
            r = w * ss / 2
            dl.ellipse((seg[1][0] - r, seg[1][1] - r, seg[1][0] + r, seg[1][1] + r), fill=rgba)
            # every drawn river is wider than a crown symbol, so no crown sits on the channel; crowns on the
            # banks still overhang its edges, which reads as a river running under the woodland
            dm.line(seg, fill=255, width=max(1, int(round((w + 1.0) * ss))))
    mask = np.asarray(msk.resize((W, H), Image.BILINEAR)) > 100
    return lay, mask


def cells_to_px(view, W, H, flat_ids, shape):
    iz, ix = np.divmod(np.asarray(flat_ids), shape[1])
    y = (iz - view.z0 + 0.5) * H / view.nz - 0.5
    x = (ix - view.x0 + 0.5) * W / view.nx - 0.5
    return x, y


def _segments_layer(segs_px, W, H, ss, colour, width_px, alpha=230):
    lay = Image.new("RGBA", (W * ss, H * ss), (0, 0, 0, 0))
    dr = ImageDraw.Draw(lay)
    rgba = (tuple(int(colour[i:i + 2], 16) for i in (1, 3, 5)) if isinstance(colour, str) else tuple(colour)) + (alpha,)
    wpx = max(1, int(round(width_px * ss)))
    for x0, y0, x1, y1 in segs_px:
        dr.line([(x0 * ss, y0 * ss), (x1 * ss, y1 * ss)], fill=rgba, width=wpx)
    return lay


def paint(map_rgb, veg, bed, view, sp, *, seed=20260903, spacing_px=1.45, radius_px=1.25, ss=3,
          season="summer", rivers=None, river_colour="#3f7f9c", glacier=None, rivulets=None, landuse=None):
    """Ground tints, rivers, forest floor, then crowns on top (rivers run under the canopy).

    rivers: list of (points_px (N,2), widths_px (N,)) in map pixel coordinates.
    glacier: output of glaciers(); rivulets: (segments_px [(x0,y0,x1,y1)], colour) seasonal melt streams.
    landuse: reserved for the civilisation layer (fields, settlements, roads); not drawn yet.
    Returns (uint8 image, crown count)."""
    H, W = map_rgb.shape[:2]
    month = SEASONS[season]
    out = map_rgb.astype(np.float64)
    for b, (col, a) in GROUND.items():
        frac = nd.gaussian_filter((veg["biome"] == b).astype(np.float64), 0.9)
        if frac.max() <= 0:
            continue
        m = np.clip(_sample(frac, view, W, H), 0, 1)[..., None] * a
        out = out * (1 - m) + np.array(col) * m
    # open land: grass colour from moisture and season, fading out on tundra/ice and bare high ground
    grassy = (~np.isin(veg["biome"], (11, 12)) & veg["land"]).astype(np.float64)
    grassy *= np.clip((38.0 - veg["slope"]) / 14.0, 0, 1)
    grassy *= np.clip((veg["tmean"] + 1.0) / 5.0, 0, 1)            # cold high ground: thin, pale cover
    grassy *= np.clip((3800.0 - veg["bed"]) / 1800.0, 0.35, 1)
    moist = np.clip((np.log(np.maximum(veg["annual_mm"], 1.0)) - np.log(250.0)) / (np.log(1300.0) - np.log(250.0)), 0, 1)
    shift, tint, tw = GRASS_SEASON[season]
    gcol = _ramp(np.clip(_sample(moist, view, W, H) + shift, 0, 1), GRASS_RAMP)
    if tint is not None:
        gcol = gcol * (1 - tw) + np.array(tint) * tw
    gpx = np.clip(_sample(nd.gaussian_filter(grassy, 0.8), view, W, H), 0, 1)[..., None] * GRASS_ALPHA
    out = out * (1 - gpx) + gcol * gpx
    # wet meadows / marsh along big rivers on flat lowland
    flat = np.clip((3.0 - veg["slope"]) / 2.0, 0, 1)
    wl = np.clip(_sample(nd.gaussian_filter(veg["riverside"] * flat * grassy, 0.8), view, W, H), 0, 1)[..., None] * WETLAND[1]
    out = out * (1 - wl) + np.array(WETLAND[0]) * wl
    glight = np.clip(_ground_light(bed, view, W, H), 0.55, 1.2)
    # bare high ground: neutral rock/scree instead of the atlas hypsometric white (ice is drawn separately)
    ice_cell = glacier["ice"] if glacier is not None else np.zeros(bed.shape)
    rock = np.clip((bed - 3400.0) / 900.0, 0, 1) * veg["land"] * (1 - ice_cell)
    ra = np.clip(_sample(nd.gaussian_filter(rock, 0.7), view, W, H), 0, 1)[..., None] * 0.75
    out = out * (1 - ra) + np.array(ROCK) * ra
    # glaciers: bluish ice, deeper blue in valley tongues, crisp edge
    if glacier is not None:
        ice = np.clip(_sample(nd.gaussian_filter(ice_cell, 1.0), view, W, H, order=3), 0, 1)
        ice = ice + 0.12 * smooth_noise((H, W), seed + 720, 1.8)      # irregular ice margin below cell size
        deep = np.clip(_sample(np.clip(np.log10(np.maximum(glacier["up_ice_km2"], 1.0)) / 2.5, 0, 1), view, W, H), 0, 1)
        icol = np.array(ICE) * (1 - deep[..., None]) + np.array(ICE_DEEP) * deep[..., None]
        ia = np.clip((ice - 0.38) / 0.12, 0, 1)[..., None] * 0.92
        icol = icol * (0.78 + 0.22 * glight)[..., None]
        out = out * (1 - ia) + icol * ia
    # seasonal snow as patches (not a translucent veil): it survives longest on north slopes and high spots;
    # at a melting edge the ground is dark and wet
    cov_cell = snow_cover(veg, season, seed, sp)
    cov = np.clip(_sample(nd.gaussian_filter(cov_cell, 0.7), view, W, H), 0, 1)
    gzc, _ = np.gradient(bed.astype(np.float64), sp)
    rel = bed - nd.gaussian_filter(bed.astype(np.float64), 6000.0 / sp)
    bias = np.clip(0.35 * _z(np.clip(gzc, -0.2, 0.2), veg["land"]) + 0.25 * _z(rel, veg["land"]), -2, 2)
    from scipy.special import ndtr
    u = ndtr(smooth_noise((H, W), seed + 710, max(1.5, 1200.0 / view.mpp)))
    s = cov + 0.12 * _sample(bias, view, W, H) - u
    snow = np.where(cov > 0.97, 1.0, np.clip(s / 0.06 + 0.5, 0, 1) * (cov > 0.02))
    if season == "spring":
        wet = np.clip(4.0 * cov * (1 - cov), 0, 1)[..., None] * (1 - snow[..., None]) * 0.45
        out = out * (1 - wet) + np.array(WET_GROUND) * wet
    scol = np.array(SNOW) * np.clip(0.74 + 0.26 * glight, 0, 1.04)[..., None]   # terrain still reads under snow
    out = out * (1 - 0.92 * snow[..., None]) + scol * 0.92 * snow[..., None]

    dens = np.clip(_sample(veg["density"], view, W, H), 0, 1)
    # ragged stand edges at pixel scale (only where density is intermediate)
    hf = smooth_noise((H, W), seed + 303, 2.5)
    dens = np.clip(dens + 1.8 * hf * dens * (1.0 - dens), 0, 1)
    shares = veg["shares"]
    # terrain light for crowns (same NW light as the atlas)
    bpx = _sample(bed, view, W, H)
    mpp = view.mpp
    gz, gx = np.gradient(bpx, mpp)
    alt = np.radians(45.0)
    zf = 6.0
    # pixel grid: x right (east), y down (south); light from upper-left (north-west)
    num = zf * (gx + gz) * np.cos(alt) / np.sqrt(2.0) + np.sin(alt)
    light = num / np.sqrt(1.0 + (zf * gx) ** 2 + (zf * gz) ** 2)
    light = np.clip(light / np.sin(alt), 0.45, 1.25)
    # forest floor: wash so gaps between crowns read as woodland, not paper. Leafless deciduous
    # stands let the (possibly snowy) ground through, so their floor wash is thinner.
    leafy = np.ones(bed.shape)
    t_cell = veg["temp_month"][month]
    bare_cell = np.clip((6.0 - t_cell) / 3.0, 0, 1) if season in ("winter", "spring", "autumn") else np.zeros(bed.shape)
    decid_share = shares[list(DECIDUOUS)].sum(axis=0)
    leafy -= 0.7 * decid_share * bare_cell
    floor = nd.gaussian_filter(dens, 1.0)
    floor_cell = np.tensordot(np.array([tt["floor"] for tt in TREE_TYPES], float).T, shares, axes=1)  # (3, nz, nx)
    floor_col = np.stack([_sample(floor_cell[ch], view, W, H) for ch in range(3)], axis=-1)
    floor_col *= (0.92 + 0.16 * (1.0 - floor))[..., None]
    a = (0.62 * np.clip(floor * 1.4, 0, 1) * _sample(leafy, view, W, H) * (1 - 0.6 * snow))[..., None]
    out = out * (1 - a) + floor_col * light[..., None] * a
    base = Image.fromarray(np.clip(out, 0, 255).astype(np.uint8)).resize((W * ss, H * ss), Image.BILINEAR).convert("RGBA")
    gap = np.zeros((H, W), bool)
    if glacier is not None and glacier["streaks"]:
        a_, b_ = zip(*glacier["streaks"])
        x0, y0 = cells_to_px(view, W, H, a_, bed.shape)
        x1, y1 = cells_to_px(view, W, H, b_, bed.shape)
        base = Image.alpha_composite(base, _segments_layer(list(zip(x0, y0, x1, y1)), W, H, ss, MORAINE, 0.3, 70))
    if rivulets:
        segs, colour = rivulets
        base = Image.alpha_composite(base, _segments_layer(segs, W, H, ss, colour, 0.45, 210))
    if rivers:
        rl, gap = _rasterize_rivers(rivers, W, H, ss, river_colour)
        base = Image.alpha_composite(base, rl)

    # open land texture: grass tufts everywhere on open ground, shrubs and the odd lone tree where it is moist
    # enough, sagebrush-like grey dots where dry. Keeps flat clearings and steppe from reading as blank paper.
    openl = (gpx[..., 0] / GRASS_ALPHA) * (1.0 - np.clip(dens * 1.6, 0, 1)) * (1.0 - snow) * ~gap
    moist_px = np.clip(_sample(moist, view, W, H), 0, 1)
    tex = Image.new("RGBA", (W * ss, H * ss), (0, 0, 0, 0))
    dt = ImageDraw.Draw(tex)
    rt = np.random.default_rng(seed + 909)
    ty, tx = np.mgrid[0:H:1.1, 0:W:1.1]
    ty = (ty.ravel() + rt.uniform(-0.5, 0.5, ty.size) * 1.1).clip(0, H - 1)
    tx = (tx.ravel() + rt.uniform(-0.5, 0.5, tx.size) * 1.1).clip(0, W - 1)
    jy, jx = ty.astype(int), tx.astype(int)
    o = openl[jy, jx]
    u = rt.random(ty.size)
    mo = moist_px[jy, jx]
    tuft = u < 0.55 * o
    shrub = (u >= 0.55 * o) & (u < 0.55 * o + 0.05 * o * (0.3 + mo))
    lone = (u >= 0.55 * o + 0.05 * o * (0.3 + mo)) & (u < 0.55 * o + 0.05 * o * (0.3 + mo) + 0.012 * o * mo)
    gc = gcol[jy, jx]
    for k in np.flatnonzero(tuft):
        x, y = tx[k] * ss, ty[k] * ss
        c = tuple(int(v) for v in np.clip(gc[k] * rt.uniform(0.78, 0.9), 0, 255)) + (150,)
        dt.line([(x - 0.35 * ss, y + 0.25 * ss), (x, y - 0.3 * ss), (x + 0.35 * ss, y + 0.25 * ss)], fill=c, width=1)
    for k in np.flatnonzero(shrub):
        x, y, r = tx[k] * ss, ty[k] * ss, 0.42 * ss
        c = (96, 112, 70, 220) if mo[k] > 0.35 else (138, 140, 112, 210)
        dt.ellipse((x - r, y - r, x + r, y + r), fill=c)
    for k in np.flatnonzero(lone):
        x, y, r = tx[k] * ss, ty[k] * ss, 0.9 * ss
        dt.ellipse((x - r + 0.4 * r, y - r + 0.5 * r, x + r + 0.4 * r, y + r + 0.5 * r), fill=(24, 38, 26, 130))
        dt.ellipse((x - r, y - r, x + r, y + r), fill=(98, 128, 66, 255))
        dt.ellipse((x - 0.7 * r, y - 0.75 * r, x + 0.15 * r, y + 0.1 * r), fill=(146, 166, 96, 210))
    base = Image.alpha_composite(base, tex)
    # landuse (civilisation layer, later): fields would replace the grass texture inside their polygons
    # (crop-row hatching by crop type and season), settlements and roads are drawn after the crowns.

    layer = Image.new("RGBA", (W * ss, H * ss), (0, 0, 0, 0))
    dr = ImageDraw.Draw(layer)
    rng = np.random.default_rng(seed + 101)
    gy, gx2 = np.mgrid[0:H:spacing_px, 0:W:spacing_px]
    py = gy.ravel() + rng.uniform(-0.45, 0.45, gy.size) * spacing_px
    px = gx2.ravel() + rng.uniform(-0.45, 0.45, gy.size) * spacing_px
    ok = (px >= 0) & (px < W) & (py >= 0) & (py < H)
    py, px = py[ok], px[ok]
    iy, ix = py.astype(int), px.astype(int)
    keep = (rng.random(py.size) < dens[iy, ix] ** 0.8) & ~gap[iy, ix]
    py, px, iy, ix = py[keep], px[keep], iy[keep], ix[keep]
    order = np.argsort(py, kind="stable")
    py, px, iy, ix = py[order], px[order], iy[order], ix[order]
    # tree group per crown from the cell shares; stand edges get more pioneer birch/aspen
    cz = view.z0 + (py + 0.5) * view.nz / H - 0.5
    cx = view.x0 + (px + 0.5) * view.nx / W - 0.5
    sh = np.stack([nd.map_coordinates(shares[k], [cz, cx], order=1, mode="nearest") for k in range(len(TREE_TYPES))])
    dd = dens[iy, ix]
    sh[3] += 0.45 * 4.0 * dd * (1.0 - dd)
    sh /= sh.sum(axis=0, keepdims=True)
    kind = (rng.random(py.size)[None] > np.cumsum(sh, axis=0)).sum(axis=0).clip(0, len(TREE_TYPES) - 1)
    size = np.array([tt["size"] for tt in TREE_TYPES])[kind]
    cone = np.array([tt["shape"] == "cone" for tt in TREE_TYPES])[kind]
    crown = np.array([tt["crown"] for tt in TREE_TYPES], float)[kind]
    hlc = np.array([tt["hl"] for tt in TREE_TYPES], float)[kind]
    # altitude: above ~1300 m crowns get cooler/bluer and smaller toward the treeline (krummholz)
    zc = bpx[iy, ix]
    hi = np.clip((zc - 1300.0) / 1600.0, 0, 1)
    crown = crown * (1 - 0.45 * hi[:, None]) + np.array(HIGH) * 0.45 * hi[:, None]
    hlc = hlc * (1 - 0.3 * hi[:, None]) + np.array(HIGH) * 1.3 * 0.3 * hi[:, None]
    size = size * (1.0 - 0.35 * hi)
    # season state per crown from the month temperature at the crown
    tc = nd.map_coordinates(t_cell.astype(np.float64), [cz, cx], order=1, mode="nearest")
    sc = snow_fraction(tc, season)
    decid = np.isin(kind, DECIDUOUS)
    bare = np.zeros(py.size, bool)
    u = rng.random(py.size)
    if season in ("winter", "autumn", "spring"):
        bare = decid & (u < np.clip((6.0 - tc) / 3.0, 0, 1))
    if season == "autumn":
        turning = decid & ~bare & (u < np.clip((15.0 - tc) / 5.0, 0, 1) + 0.1)
        pick = rng.integers(0, 4, py.size)
        for g, pal in AUTUMN.items():
            sel = turning & (kind == g)
            if sel.any():
                pc = np.array(pal, float)[pick[sel] % len(pal)]
                crown[sel] = pc
                hlc[sel] = np.minimum(255, pc * 1.22)
    if season == "spring":
        fresh = decid & ~bare & (tc < 13.0)
        crown[fresh] = np.minimum(255, crown[fresh] * 1.12 + np.array((6, 14, 0)))
        hlc[fresh] = np.minimum(255, hlc[fresh] * 1.12)
    crown[bare] = BARE
    hlc[bare] = np.array(BARE) * 1.2
    rr = radius_px * rng.uniform(0.8, 1.2, py.size) * size * np.where(bare, 0.8, 1.0)
    dshade = 1.03 - 0.08 * dd  # dense canopy reads darker, open stands lighter
    tone = rng.uniform(-1, 1, py.size)
    lt = 1.0 + 0.6 * (np.clip(light[iy, ix], 0.6, 1.2) - 1.0)   # softer terrain light on crowns
    # stand-scale tone (~4-6 km patches): older darker stands vs younger lighter ones
    stand = smooth_noise((H, W), seed + 202, max(2.0, 4500.0 / view.mpp))
    stand = np.clip(stand, -2, 2)[iy, ix]
    snowcap = cone & ~bare & (rng.random(py.size) < 0.6 * sc)
    for k in range(py.size):
        x, y, r = px[k] * ss, py[k] * ss, rr[k] * ss
        f = lt[k] * dshade[k] * (1.0 + 0.04 * tone[k] + 0.06 * stand[k])
        col = tuple(int(min(255, v * f)) for v in crown[k])
        hl = tuple(int(min(255, v * min(f, 1.15))) for v in hlc[k])
        if bare[k]:  # leafless: thin twig crown, ground shows through
            dr.ellipse((x - r, y - r, x + r, y + r), fill=col + (150,))
            continue
        dr.ellipse((x - r + 0.4 * r, y - r + 0.5 * r, x + r + 0.4 * r, y + r + 0.5 * r), fill=(34, 50, 34, 85))
        if cone[k]:
            dr.polygon([(x, y - 1.25 * r), (x + r, y + 0.8 * r), (x - r, y + 0.8 * r)], fill=col + (255,))
            if snowcap[k]:
                dr.polygon([(x, y - 1.25 * r), (x + 0.4 * r, y - 0.35 * r), (x - 0.4 * r, y - 0.35 * r)], fill=SNOW + (210,))
            else:
                dr.polygon([(x - 0.15 * r, y - 1.0 * r), (x - 0.65 * r, y + 0.35 * r), (x + 0.05 * r, y + 0.2 * r)], fill=hl + (120,))
        else:
            dr.ellipse((x - r, y - r, x + r, y + r), fill=col + (255,))
            if snowcap[k]:
                dr.ellipse((x - 0.7 * r, y - 0.85 * r, x + 0.4 * r, y - 0.05 * r), fill=SNOW + (225,))
            else:
                dr.ellipse((x - 0.75 * r, y - 0.8 * r, x + 0.15 * r, y + 0.1 * r), fill=hl + (115,))
    base = Image.alpha_composite(base, layer).convert("RGB").resize((W, H), Image.LANCZOS)
    return np.asarray(base), int(py.size)
