"""Soft display painter for a mountain region (replaces the per-crown stamping of vegetation.paint).

Display only; no terrain data is changed. Pipeline at output pixel scale:
  sea / lake with shelf gradient -> ground colour from continuous fields (moisture, temperature, elevation,
  slope; biome tints are smoothed, so no colour seams) -> soft hillshade -> rock, ice, seasonal snow ->
  forest floor wash -> rivers (alpha layers) -> canopy as a splatted height field (crowns of varied size,
  clumped, bilinear splats + gaussian kernels, shaded from the same light) -> river gap/overhang -> finish.
Vectorised: no per-crown Python loop, so cost is a handful of gaussian filters.
"""
import os
import time

import numpy as np
from PIL import Image, ImageDraw
from scipy import ndimage as nd

import soft_palette as sp_
import vegetation as vg
from soft_palette import smoothstep

_TIMING = bool(os.environ.get('SOFT_TIMING'))
_t0 = [0.0]


def _tick(label):
    if _TIMING:
        now = time.perf_counter()
        print('  [soft] %-10s %.1fs' % (label, now - _t0[0]), flush=True)
        _t0[0] = now


LIGHT_STRENGTH = 0.50
VEIL = 0.0                  # no fog: softness comes from hue and saturation, not from a veil
SATURATION = 1.05
CONTRAST = 1.07
MIN_LAKE_CELLS = 60         # lakes from this many cells (about 55 km2) are filled
SMALL_LAKE_CELLS = 20       # 20..59 cells: thin outline with a faint fill; smaller pits are not drawn


def _s(field, view, W, H, order=1):
    return vg._sample(field, view, W, H, order=order).astype(np.float32)


def _blend(out, col, a):
    """out (H,W,3) float32 in place: out = out*(1-a) + col*a ; a (H,W) or (H,W,1)."""
    if a.ndim == 2:
        a = a[..., None]
    col = np.asarray(col, np.float32)
    out *= (1.0 - a)
    out += col * a


def _line_alpha(segs, widths, W, H, ss):
    """Antialiased alpha of line segments: segs [(x0,y0,x1,y1)], widths px (scalar or per-seg)."""
    img = Image.new("L", (W * ss, H * ss), 0)
    d = ImageDraw.Draw(img)
    for k, (x0, y0, x1, y1) in enumerate(segs):
        w = widths if np.isscalar(widths) else widths[k]
        wpx = max(1, int(round(w * ss)))
        d.line([(x0 * ss, y0 * ss), (x1 * ss, y1 * ss)], fill=255, width=wpx)
        if wpx > 2:
            r = wpx / 2.0
            d.ellipse((x1 * ss - r, y1 * ss - r, x1 * ss + r, y1 * ss + r), fill=255)
    return np.asarray(img.resize((W, H), Image.BOX), np.float32) / 255.0


def river_alpha(rivers, W, H, ss=3):
    """Core and casing alpha of the river network (casing is ~1 px wider) plus a channel mask for tree gaps."""
    img = Image.new("L", (W * ss, H * ss), 0)
    cas = Image.new("L", (W * ss, H * ss), 0)
    d, dc = ImageDraw.Draw(img), ImageDraw.Draw(cas)
    for pts, ws in rivers:
        for k in range(len(pts) - 1):
            w = 0.5 * (ws[k] + ws[k + 1])
            seg = [(pts[k][0] * ss, pts[k][1] * ss), (pts[k + 1][0] * ss, pts[k + 1][1] * ss)]
            wpx = max(1, int(round(w * ss)))
            d.line(seg, fill=255, width=wpx)
            wc = max(1, int(round((w + 1.1) * ss)))
            dc.line(seg, fill=255, width=wc)
            if wpx > 2:
                r = wpx / 2.0
                d.ellipse((seg[1][0] - r, seg[1][1] - r, seg[1][0] + r, seg[1][1] + r), fill=255)
                rc = wc / 2.0
                dc.ellipse((seg[1][0] - rc, seg[1][1] - rc, seg[1][0] + rc, seg[1][1] + rc), fill=255)
    core = np.asarray(img.resize((W, H), Image.BOX), np.float32) / 255.0
    case = np.asarray(cas.resize((W, H), Image.BOX), np.float32) / 255.0
    return core, case


# --- canopy ------------------------------------------------------------------------------------------------
SOFT_TREES = (   # crown, highlight, forest floor; muted, a little greyer than the original groups
    dict(crown=(86, 112, 100), floor=(84, 106, 92), shape="cone", size=0.85),          # spruce-fir
    dict(crown=(132, 140, 100), floor=(120, 128, 94), shape="cone", size=0.95),        # pine
    dict(crown=(140, 158, 108), floor=(122, 140, 94), shape="round", size=1.0),        # broadleaf
    dict(crown=(170, 182, 130), floor=(142, 154, 110), shape="round", size=0.8),       # birch-aspen
    dict(crown=(98, 130, 102), floor=(88, 112, 88), shape="round", size=1.1),          # evergreen broadleaf
    dict(crown=(132, 154, 124), floor=(112, 132, 106), shape="round", size=0.95),      # riparian
)
HIGH = (104, 120, 108)
BARE = (150, 136, 120)
SHRUB_MOIST = (122, 134, 98)
SHRUB_DRY = (156, 150, 122)
AUTUMN = {2: ((196, 138, 74), (206, 160, 82), (180, 108, 70), (164, 140, 84)),
          3: ((222, 196, 100), (230, 208, 124)),
          5: ((188, 178, 104), (176, 168, 100))}
SNOWCROWN = (238, 238, 236)


def _splat(py, px, H, W, quantities):
    """Bilinear splat of per-point quantities onto (H,W) grids with bincount. quantities: list of arrays."""
    y0 = np.floor(py).astype(np.int64)
    x0 = np.floor(px).astype(np.int64)
    fy, fx = py - y0, px - x0
    outs = [np.zeros(H * W, np.float64) for _ in quantities]
    for dy, dx, w in ((0, 0, (1 - fy) * (1 - fx)), (0, 1, (1 - fy) * fx), (1, 0, fy * (1 - fx)), (1, 1, fy * fx)):
        yy, xx = y0 + dy, x0 + dx
        ok = (yy >= 0) & (yy < H) & (xx >= 0) & (xx < W)
        idx = yy[ok] * W + xx[ok]
        for o, q in zip(outs, quantities):
            o += np.bincount(idx, weights=(w * q)[ok], minlength=H * W)
    return [o.reshape(H, W).astype(np.float32) for o in outs]


def canopy(dens, shares, view, W, H, bpx, gap, light, season, veg, snow_px, seed, spacing_px, radius_px, moist_px,
           open_px, wet_px):
    """Return (colour (H,W,3) float32, occupancy (H,W) float32 0..1, relative height field)."""
    rng = np.random.default_rng(seed + 101)
    sc_px = W / 2400.0
    g = spacing_px * max(0.8, sc_px) if sc_px < 1.0 else spacing_px
    gy, gx = np.mgrid[0:H:g, 0:W:g]
    py = (gy.ravel() + rng.uniform(-0.5, 0.5, gy.size) * g).astype(np.float32)
    px = (gx.ravel() + rng.uniform(-0.5, 0.5, gy.size) * g).astype(np.float32)
    ok = (px >= 0) & (px < W - 1) & (py >= 0) & (py < H - 1)
    py, px = py[ok], px[ok]
    iy, ix = py.astype(int), px.astype(int)
    d = dens[iy, ix]
    # clumping: crowns gather in groves (~12 px) with finer gaps (~4 px) between them
    clump = sp_.smooth_field((H, W), seed + 12, 11.0 * max(sc_px, 0.5), octaves=((1.0, 0.65), (0.35, 0.35)))
    cl = clump[iy, ix]
    p_forest = np.clip(d, 0, 1) ** 0.85 * np.clip(0.76 + 0.50 * cl, 0.22, 1.20)
    # woodland edge: scattered pioneer shrubs and single trees where the stand thins out
    edge = 4.0 * np.clip(d, 0, 1) * (1.0 - np.clip(d, 0, 1))
    mo = moist_px[iy, ix]
    opn = open_px[iy, ix]
    p_shrub = (0.30 * edge + 0.10 * opn * (0.25 + 0.5 * (1 - mo))) * np.clip(0.55 + 0.7 * cl, 0.0, 1.4)
    u = rng.random(py.size).astype(np.float32)
    free = ~gap[iy, ix]
    tree = (u < p_forest) & free
    shrub = ~tree & (u < p_forest + p_shrub) & free & (snow_px[iy, ix] < 0.7)
    sel = tree | shrub
    py, px, iy, ix, tree, shrub, cl, mo, d = (a[sel] for a in (py, px, iy, ix, tree, shrub, cl, mo, d))
    n = py.size
    _tick('cand')
    # tree group from the cell shares; stand edges get more pioneer birch/aspen
    cz = view.z0 + (py + 0.5) * view.nz / H - 0.5
    cx = view.x0 + (px + 0.5) * view.nx / W - 0.5
    sh = np.stack([nd.map_coordinates(shares[k], [cz, cx], order=1, mode="nearest") for k in range(len(SOFT_TREES))])
    sh[3] += 0.45 * 4.0 * d * (1.0 - d)
    sh /= sh.sum(axis=0, keepdims=True)
    kind = (rng.random(n)[None] > np.cumsum(sh, axis=0)).sum(axis=0).clip(0, len(SOFT_TREES) - 1)
    size = np.array([t["size"] for t in SOFT_TREES])[kind]
    cone = np.array([t["shape"] == "cone" for t in SOFT_TREES])[kind]
    crown = np.array([t["crown"] for t in SOFT_TREES], np.float32)[kind]
    zc = bpx[iy, ix]
    hi = np.clip((zc - 1300.0) / 1600.0, 0, 1)
    crown = crown * (1 - 0.40 * hi[:, None]) + np.array(HIGH, np.float32) * 0.40 * hi[:, None]
    size = size * (1.0 - 0.35 * hi)
    # season state
    t_cell = veg["temp_month"][vg.SEASONS[season]].astype(np.float64)
    tc = nd.map_coordinates(t_cell, [cz, cx], order=1, mode="nearest")
    scv = vg.snow_fraction(tc, season)
    decid = np.isin(kind, vg.DECIDUOUS) & tree
    u2 = rng.random(n)
    bare = np.zeros(n, bool)
    if season in ("winter", "autumn", "spring"):
        bare = decid & (u2 < np.clip((6.0 - tc) / 3.0, 0, 1))
    if season == "autumn":
        turning = decid & ~bare & (u2 < np.clip((15.0 - tc) / 5.0, 0, 1) + 0.1)
        pick = rng.integers(0, 4, n)
        for gk, pal in AUTUMN.items():
            s_ = turning & (kind == gk)
            if s_.any():
                crown[s_] = np.array(pal, np.float32)[pick[s_] % len(pal)]
    if season == "spring":
        fresh = decid & ~bare & (tc < 13.0)
        crown[fresh] = np.minimum(255, crown[fresh] * 1.08 + np.array((8, 12, 0)))
    crown[bare] = BARE
    # shrubs: small, olive (moist) or grey-tan (dry)
    shr_col = np.array(SHRUB_DRY, np.float32) * (1 - mo[:, None]) + np.array(SHRUB_MOIST, np.float32) * mo[:, None]
    crown[shrub] = shr_col[shrub]
    # per-crown tone: group-level jitter, brighter on the lit side handled by the height-field shading
    tone = rng.normal(0, 1, n).astype(np.float32)
    stand = np.clip(sp_.smooth_field((H, W), seed + 202, max(2.0, 36.0 * max(sc_px, 0.5))), -2, 2)[iy, ix]
    crown *= (1.0 + 0.050 * tone + 0.075 * stand)[:, None]
    crown += rng.normal(0, 3.5, (n, 3)).astype(np.float32)
    snowcap = cone & ~bare & tree & (rng.random(n) < 0.7 * scv)
    crown[snowcap] = crown[snowcap] * 0.45 + np.array(SNOWCROWN, np.float32) * 0.55
    # crown size (px) and height amplitude
    rr = radius_px * np.clip(sc_px, 0.75, 1.0) * size * np.exp(rng.normal(0, 0.26, n)).astype(np.float32)
    rr = np.where(shrub, rr * 0.55, rr)
    rr = np.where(bare, rr * 0.8, rr)
    amp = rr * np.where(shrub, 0.55, np.where(bare, 0.55, 1.0)) * (0.85 + 0.3 * rng.random(n).astype(np.float32))
    amp = np.where(cone & tree, amp * 1.1, amp)
    _tick('attrs')
    # three kernel widths
    ref = radius_px * np.clip(sc_px, 0.75, 1.0)
    bins = np.where(rr < 0.82 * ref, 0, np.where(rr < 1.18 * ref, 1, 2))
    sig = np.array([0.45, 0.65, 0.9], np.float32) * ref / 1.25
    sig = np.maximum(sig, 0.5)
    C = np.zeros((H, W), np.float32)
    for b in range(3):
        m = bins == b
        if not m.any():
            continue
        imp, = _splat(py[m], px[m], H, W, [amp[m]])
        C += nd.gaussian_filter(imp, float(sig[b]), mode="constant", truncate=3.0) * (2 * np.pi * sig[b] ** 2)
        del imp
    _tick('height')
    w = amp
    qs = [w] + [w * crown[:, c] for c in range(3)]
    sw, sr, sg, sb = _splat(py, px, H, W, qs)
    kc = 0.95 * ref / 1.25 + 0.2
    sw = nd.gaussian_filter(sw, kc, truncate=3.0)
    col = np.empty((H, W, 3), np.float32)
    for c, a in enumerate((sr, sg, sb)):
        col[..., c] = nd.gaussian_filter(a, kc, truncate=3.0) / (sw + 1e-6)
    # fallback tone where no crown contributes: forest floor
    fl = np.tensordot(np.array([t["floor"] for t in SOFT_TREES], np.float32).T, shares, axes=1)
    for c in range(3):
        fc = _s(fl[c], view, W, H)
        col[..., c] = np.where(sw > 1e-3, col[..., c], fc)
    _tick('colour')
    cref = max(np.percentile(C[dens > 0.8], 60), 1e-3) if (dens > 0.8).sum() > 100 else max(float(C.max()) * 0.5, 1e-3)
    Cn = C / cref
    occ = 1.0 - np.exp(-2.8 * Cn)
    # shading of the height field from the NW light (same side as the terrain light)
    Cs = nd.gaussian_filter(C, 0.6)
    gz, gx = np.gradient(Cs)
    lit = (gx + gz) * 0.7071 / cref * 1.6                      # + toward the lit (north-west) face
    tone_c = 1.0 + 0.21 * np.tanh(lit) + 0.10 * np.clip(Cn - 1.0, -1.0, 1.0)
    # darker in the gaps of closed canopy, lighter on crown tops
    tone_c *= 0.84 + 0.16 * np.clip(Cn / 1.1, 0, 1.0)
    # stand cores darker, stand edges lighter
    dd = nd.gaussian_filter(dens.astype(np.float32), 3.0 * max(sc_px, 0.6))
    core = smoothstep(0.55, 0.95, dd)
    edge = 4.0 * np.clip(dd, 0, 1) * (1.0 - np.clip(dd, 0, 1))
    tone_c *= 1.0 - 0.09 * core + 0.07 * edge
    col *= tone_c[..., None]
    return col, np.clip(occ, 0, 1).astype(np.float32), Cn


def finish(rgb):
    """Gentle global finish: a touch more colour and mid-tone contrast (so elevation stays readable), then a
    light warm veil that lifts the blacks."""
    lum = rgb @ np.array([0.299, 0.587, 0.114], np.float32)
    rgb = lum[..., None] + (rgb - lum[..., None]) * SATURATION
    rgb = 138.0 + (rgb - 138.0) * CONTRAST
    return rgb * (1.0 - VEIL) + np.array(sp_.VEIL_COLOUR, np.float32) * VEIL


def paint(map_rgb, veg, bed, view, sp, *, seed=20260903, spacing_px=1.45, radius_px=1.25, ss=3, season="summer",
          rivers=None, river_colour=None, glacier=None, rivulets=None, landuse=None, land=None, lake=None):
    """Same contract as vegetation.paint; returns (uint8 image, crown count). land/lake are cell masks."""
    H, W = map_rgb.shape[:2]
    _t0[0] = time.perf_counter()
    month = vg.SEASONS[season]
    land = (veg["land"] | (lake if lake is not None else False)) if land is None else land
    lake = np.zeros(bed.shape, bool) if lake is None else (lake & land)
    S = lambda f, o=1: _s(f, view, W, H, o)
    mpp = view.mpp
    # ---- coast / water masks at pixel scale
    landf = S(nd.gaussian_filter(land.astype(np.float32), 0.9), 3)
    a_land = smoothstep(0.40, 0.60, landf)
    d_sea = S(nd.distance_transform_edt(~land) * sp / 1000.0, 1)      # km from the shore (sea side)
    lab, nlab = nd.label(lake & land)
    sz = np.bincount(lab.ravel())
    lakem = (sz[lab] >= MIN_LAKE_CELLS) & (lab > 0)
    smallm = (sz[lab] >= SMALL_LAKE_CELLS) & (sz[lab] < MIN_LAKE_CELLS) & (lab > 0)
    smallf = S(nd.gaussian_filter(smallm.astype(np.float32), 0.9), 3)
    a_small = smoothstep(0.40, 0.60, smallf) * a_land
    lakef = S(nd.gaussian_filter(lakem.astype(np.float32), 0.9), 3)
    a_lake = smoothstep(0.40, 0.60, lakef) * a_land
    d_lake = S(nd.distance_transform_edt(lakem) * sp / 1000.0, 1)
    _tick('coast')
    # ---- ground colour from continuous fields
    out = np.zeros((H, W, 3), np.float32)
    hsm = nd.gaussian_filter(bed.astype(np.float32), 1.2)
    bpx = S(hsm, 3)
    moist_c = np.clip((np.log(np.maximum(veg["annual_mm"], 1.0)) - np.log(250.0)) / (np.log(1300.0) - np.log(250.0)), 0, 1)
    moist = np.clip(S(nd.gaussian_filter(moist_c, 1.0), 1), 0, 1)
    shift, tint, tw = vg.GRASS_SEASON[season]
    gcol = sp_.ramp(np.clip(moist + shift, 0, 1), sp_.GRASS_RAMP).astype(np.float32)
    if tint is not None:
        gcol = gcol * (1 - tw * 0.8) + np.array(tint, np.float32) * (tw * 0.8)
    out[:] = gcol
    # biome tints (smoothed fractions -> no seams)
    for b, col, a in ((3, (212, 192, 118), 0.30), (4, (216, 198, 160), 0.45), (5, (192, 186, 136), 0.30),
                      (6, (176, 174, 128), 0.30), (1, (138, 170, 120), 0.20), (2, (156, 176, 118), 0.18),
                      (11, sp_.TUNDRA, 0.45)):
        frac = (veg["biome"] == b).astype(np.float32)
        if not frac.any():
            continue
        _blend(out, col, np.clip(S(nd.gaussian_filter(frac, 2.0), 1), 0, 1) * a)
    tm = S(nd.gaussian_filter(veg["tmean"].astype(np.float32), 1.0), 1)
    cold = smoothstep(4.0, -2.0, tm)
    _blend(out, sp_.ALPINE_MEADOW, cold * 0.55)
    # elevation reads as a warm tan: foothills and uplands drift from meadow green toward dry tan
    mtn = smoothstep(1200.0, 2500.0, bpx)                      # calm factor: less texture on uplands
    hyp = smoothstep(800.0, 2700.0, bpx) * 0.62
    _blend(out, sp_.HILL_TAN, hyp * (1.0 - cold * 0.5))
    # wet ground near rivers / lakes on flat low land
    flat = np.clip((3.0 - veg["slope"]) / 2.0, 0, 1)
    wl = np.clip(S(nd.gaussian_filter(veg["riverside"] * flat, 1.0), 1), 0, 1)
    grassy_px = S(nd.gaussian_filter(((veg["biome"] != 11) & (veg["biome"] != 12) & veg["land"]).astype(np.float32), 0.8), 1)
    _blend(out, sp_.WETLAND, wl * 0.30 * grassy_px)
    # soft patchiness of open ground (large patches + fine grain), stronger where it is open
    sc_px = W / 2400.0
    n1 = sp_.smooth_field((H, W), seed + 31, 22.0 * max(sc_px, 0.5)).astype(np.float32)
    n2 = sp_.smooth_field((H, W), seed + 32, 5.0 * max(sc_px, 0.5)).astype(np.float32)
    n3 = np.random.default_rng(seed + 33).standard_normal((H, W)).astype(np.float32)
    n3 = nd.gaussian_filter(n3, 0.8) * 2.2
    calm = 1.0 - 0.75 * mtn
    out *= (1.0 + calm * (0.040 * n1 + 0.022 * n2 + 0.012 * n3))[..., None]
    # warm-hue breathing: slightly yellower/greener patches
    out[..., 1] *= (1.0 + 0.018 * calm * n1)
    out[..., 2] *= (1.0 - 0.020 * calm * n1)
    _tick('ground')
    # ---- rock: steep ground and high bare ground
    ice_cell = glacier["ice"] if glacier is not None else np.zeros(bed.shape)
    slope_s = S(nd.gaussian_filter(veg["slope"].astype(np.float32), 0.8), 1)
    rock = np.maximum(smoothstep(24.0, 48.0, slope_s) * 0.75, smoothstep(3300.0, 4400.0, bpx) * 0.85)
    rock = np.maximum(rock, S(nd.gaussian_filter(smoothstep(-3.0, -8.0, veg["tmean"]).astype(np.float32), 1.0), 1) * 0.6)
    rock *= (1.0 - S(ice_cell.astype(np.float32), 1) * 0.9)
    rock_col = np.array(sp_.ROCK, np.float32) * (1 - smoothstep(3200.0, 5000.0, bpx))[..., None] \
        + np.array(sp_.ROCK_HIGH, np.float32) * smoothstep(3200.0, 5000.0, bpx)[..., None]
    rock_col = rock_col * (1.0 + 0.02 * n2[..., None])
    rk = (rock * (1.0 + 0.04 * n2)).clip(0, 1)
    out = out * (1 - rk[..., None]) + rock_col * rk[..., None]
    _tick('rock')
    # ---- lighting
    zf = 6.0
    light = sp_.hillshade(bpx, mpp, zf=zf)
    mult_ground = sp_.shade_mult(light, LIGHT_STRENGTH).astype(np.float32)
    _tick('light')
    # ---- glaciers (blue-grey ice, deeper in tongues) and seasonal snow patches, both shaded by the terrain
    gl_a = np.zeros((H, W), np.float32)
    if glacier is not None:
        ice = np.clip(S(nd.gaussian_filter(ice_cell.astype(np.float32), 1.0), 3), 0, 1)
        ice = ice + 0.10 * sp_.smooth_field((H, W), seed + 720, 1.8).astype(np.float32)
        deep = np.clip(S(np.clip(np.log10(np.maximum(glacier["up_ice_km2"], 1.0)) / 2.5, 0, 1).astype(np.float32), 1), 0, 1)
        gl_a = np.clip((ice - 0.36) / 0.22, 0, 1) ** 1.2 * 0.90
        icol = np.array(sp_.ICE, np.float32) * (1 - deep[..., None]) + np.array(sp_.ICE_DEEP, np.float32) * deep[..., None]
        out = out * (1 - gl_a[..., None]) + icol * gl_a[..., None]
    cov_cell = vg.snow_cover(veg, season, seed, sp)
    cov = np.clip(S(nd.gaussian_filter(cov_cell.astype(np.float32), 0.8), 1), 0, 1)
    gzc, _ = np.gradient(bed.astype(np.float64), sp)
    rel = bed - nd.gaussian_filter(bed.astype(np.float64), 6000.0 / sp)
    bias = np.clip(0.35 * vg._z(np.clip(gzc, -0.2, 0.2), veg["land"]) + 0.25 * vg._z(rel, veg["land"]), -2, 2)
    from scipy.special import ndtr
    u = ndtr(vg.smooth_noise((H, W), seed + 710, max(1.5, 1200.0 / mpp))).astype(np.float32)
    s = cov + 0.12 * S(bias.astype(np.float32), 1) - u
    snow = np.where(cov > 0.97, 1.0, np.clip(s / 0.10 + 0.5, 0, 1) * (cov > 0.02)).astype(np.float32)
    snow = smoothstep(0.0, 1.0, snow).astype(np.float32)
    if season == "spring":
        wetg = (np.clip(4.0 * cov * (1 - cov), 0, 1) * (1 - snow) * 0.40).astype(np.float32)
        _blend(out, (122, 108, 90), wetg)
    out *= mult_ground
    snow_col = np.array(sp_.SNOW, np.float32)[None, None, :] * np.clip(0.80 + 0.20 * light, 0.6, 1.04)[..., None]
    out = out * (1 - 0.80 * snow[..., None]) + snow_col * mult_ground * 0.80 * snow[..., None]
    _tick('snow')
    # ---- forest floor wash (gaps between crowns read as woodland)
    dens = np.clip(S(veg["density"], 1), 0, 1)
    hf = vg.smooth_noise((H, W), seed + 303, 2.5).astype(np.float32)
    dens = np.clip(dens + 1.4 * hf * dens * (1.0 - dens), 0, 1)
    leafy = np.ones(bed.shape)
    bare_cell = np.clip((6.0 - veg["temp_month"][month]) / 3.0, 0, 1) if season in ("winter", "spring", "autumn") else np.zeros(bed.shape)
    leafy -= 0.7 * veg["shares"][list(vg.DECIDUOUS)].sum(axis=0) * bare_cell
    shares = veg["shares"]
    floor = nd.gaussian_filter(dens, 1.4)
    fl = np.tensordot(np.array([t["floor"] for t in SOFT_TREES], np.float32).T, shares, axes=1)
    floor_col = np.stack([S(fl[ch], 1) for ch in range(3)], axis=-1)
    a = (0.50 * np.clip(floor * 1.3, 0, 1) * S(leafy, 1) * (1 - 0.6 * snow))
    fcol = floor_col * sp_.shade_mult(light, 0.6)
    out = out * (1 - a[..., None]) + fcol * a[..., None]
    _tick('floor')
    # ---- sea and lakes (replace everything outside the coast), shelf gradient + faint shore light
    shelf = sp_.ramp(np.clip(d_sea, 0, None), ((0, sp_.SEA_SHALLOW), (3.0, sp_.SEA_SHALLOW), (14.0, sp_.SEA_MID), (60.0, sp_.SEA_DEEP))).astype(np.float32)
    sea_n = sp_.smooth_field((H, W), seed + 41, 60.0 * max(sc_px, 0.5)).astype(np.float32)
    shelf *= (1.0 + 0.006 * sea_n)[..., None]
    _blend(shelf, sp_.SURF, np.clip(1.0 - d_sea / 1.6, 0, 1) * 0.30)
    lake_col = sp_.ramp(np.clip(d_lake, 0, None), ((0, sp_.SEA_SHALLOW), (1.5, sp_.LAKE), (8.0, sp_.SEA_MID))).astype(np.float32)
    water = shelf
    _blend(out, lake_col, a_lake)
    _blend(out, sp_.LAKE, a_small * 0.30)
    # rivulets / glacier streaks under the canopy
    if glacier is not None and glacier["streaks"]:
        a_, b_ = zip(*glacier["streaks"])
        x0, y0 = vg.cells_to_px(view, W, H, a_, bed.shape)
        x1, y1 = vg.cells_to_px(view, W, H, b_, bed.shape)
        al = _line_alpha(list(zip(x0, y0, x1, y1)), 0.30, W, H, ss) * 0.28
        _blend(out, (132, 128, 124), al)
    if rivulets:
        segs, colour = rivulets
        col = tuple(int(colour[i:i + 2], 16) for i in (1, 3, 5)) if isinstance(colour, str) else colour
        col = tuple(int(0.6 * c + 0.4 * 200) for c in col)   # softened
        _blend(out, col, _line_alpha(segs, 0.45, W, H, ss) * 0.75)
    _tick('water')
    # rivers: soft casing + muted core
    gap = np.zeros((H, W), bool)
    core = case = None
    if rivers:
        core, case = river_alpha(rivers, W, H, ss)
        gap = core > 0.25
        _blend(out, sp_.RIVER_CASE, case * 0.42 * (1 - a_lake))
        _blend(out, sp_.RIVER, core * 0.92 * (1 - a_lake))
        gap = nd.binary_dilation(gap, iterations=1) if gap.any() else gap
    _tick('rivers')
    # ---- canopy
    moist_px = np.clip(moist, 0, 1)
    open_px = (grassy_px * (1.0 - np.clip(dens * 1.6, 0, 1)) * (1.0 - snow) * (1 - rk)).astype(np.float32)
    open_px *= (1 - a_lake) * (1.0 - mtn)                      # no open-land shrub speckle on uplands
    gap_all = gap | (a_lake > 0.2)
    col, occ, Cn = canopy(dens, shares, view, W, H, bpx, gap_all, light, season, veg, snow, seed, spacing_px, radius_px,
                          moist_px, open_px, wl)
    _tick('canopy')
    lt = sp_.shade_mult(light, 0.42).astype(np.float32)
    col *= lt
    # tint of crowns that carry snow in the field behind them: snow on the ground dims occupancy contrast
    alpha_c = np.clip(occ * 0.97, 0, 1)
    out = out * (1 - alpha_c[..., None]) + col * alpha_c[..., None]
    n_cr = int((Cn > 0.5).sum())
    # ---- coast: sea fills the rest, fine shore ink
    rgb = out * a_land[..., None] + water * (1 - a_land[..., None])
    edge = np.clip(1.0 - np.abs(landf - 0.5) / 0.14, 0, 1)
    ink = np.clip(1.0 - np.abs(landf - 0.5) / 0.10, 0, 1) * 0.45
    _blend(rgb, sp_.COAST_INK, ink)
    lk_edge = np.clip(1.0 - np.abs(lakef - 0.5) / 0.10, 0, 1) * 0.30 * a_land
    _blend(rgb, sp_.COAST_INK, lk_edge)
    sm_edge = np.clip(1.0 - np.abs(smallf - 0.5) / 0.08, 0, 1) * 0.40 * a_land
    _blend(rgb, sp_.COAST_INK, sm_edge)
    del edge
    rgb = finish(rgb)
    _tick('finish')
    img = np.clip(rgb, 0, 255).astype(np.uint8)
    return img, n_cr
