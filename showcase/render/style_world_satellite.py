"""Satellite-like render of a Flash world map (display only; the .npz files are read, never written).

Inputs: ``world-map.npz`` (land, landform, coarse P2 height on 20 km cells) and ``world-extras.npz`` written by
``tools/terrain_showcase/flash_runner.py`` (land mask at 5 km with the windows' coast rule, and the planning-layer
climate on the 40 km grid: precipitation, temperature, PET, runoff).

What is data and what is decoration:

- coast: data (the same coast rule the 960 m windows use, evaluated at 5 km);
- land cover colour: from the climate data (aridity P/PET and temperature, with an elevation lapse correction);
- large rivers: routed on the 20 km heights, discharge from the climate runoff; only the largest few systems are
  drawn (like the Nile or the Yangtze on an atlas). The 20 km route is smoothed for drawing;
- relief texture finer than 20 km and the patchiness of the land cover: decoration (seeded noise scaled by the
  coarse height), so the picture does not look like an upsampled 20 km raster. The real detail is in the windows.

The picture covers exactly the map frame, north up, so a click maps to world metres like ``world-map.png``.

usage: python style_world_satellite.py world-map.npz world-extras.npz OUT.png [--width 2000] [--rivers 10]
"""
import argparse
import heapq
import sys
import time
from pathlib import Path

import numpy as np
from PIL import Image, ImageDraw
from scipy import ndimage as nd

sys.path.insert(0, str(Path(__file__).resolve().parent))
import soft_palette as sp_  # noqa: E402
from soft_palette import smoothstep  # noqa: E402

# Soft "true colour" land cover (desaturated so it sits with the rest of the atlas family).
DESERT = (216, 199, 160)
DESERT_RED = (206, 178, 138)
STEPPE = (190, 180, 132)
GRASS = (146, 158, 100)
SAVANNA = (160, 160, 104)
TEMPERATE_FOREST = (98, 120, 82)
BOREAL_FOREST = (86, 104, 82)
TROPICAL_FOREST = (72, 104, 66)
TUNDRA = (160, 158, 134)
ROCK = (150, 140, 128)
SNOW = (238, 240, 241)
SEA_SHELF = (112, 152, 166)
SEA_MID = (84, 122, 146)
SEA_DEEP = (58, 88, 120)
RIVER = (70, 110, 138)
LAKE = (92, 132, 150)


def _mix(a, b, t):
    t = t[..., None]
    return a * (1 - t) + b * t


def _col(c):
    return np.array(c, np.float32)


def _sample_grid(field, first, spacing, xs, zs, order=1):
    """Sample a regular grid (row = z) at world coordinates xs (columns) and zs (rows)."""
    cx = (xs - first[0]) / spacing
    cz = (zs - first[1]) / spacing
    Z, X = np.meshgrid(cz, cx, indexing="ij")
    return nd.map_coordinates(field.astype(np.float64), [Z, X], order=order, mode="nearest").astype(np.float32)


def _fbm(shape, seed, scale_px, octaves=5, ridged=False):
    """Seeded fractal noise in [-1, 1]-ish; ``ridged`` gives sharp crests (1 - |n|)."""
    out = np.zeros(shape, np.float32)
    amp, total = 1.0, 0.0
    rng = np.random.default_rng(seed)
    s = scale_px
    for _ in range(octaves):
        n = nd.gaussian_filter(rng.standard_normal(shape).astype(np.float32), max(s, 0.6), mode="wrap")
        n /= max(float(n.std()), 1e-6)
        if ridged:
            n = 1.0 - np.abs(n)
        out += amp * n
        total += amp
        amp *= 0.55
        s *= 0.5
    return out / total


def _land_filled(field, land, sigma=0.8):
    """Sea cells take the nearest land value (so coasts do not blend with zeros), then a light smoothing."""
    if land.any():
        idx = nd.distance_transform_edt(~land, return_distances=False, return_indices=True)
        field = field[tuple(idx)]
    return nd.gaussian_filter(field.astype(np.float64), sigma)


def _route(height, land, seed):
    """Priority-flood D8 receivers on the land cells (sea = outlets); flats broken by a gentle seeded slope."""
    n = height.shape[0]
    rng = np.random.default_rng(seed + 77)
    wiggle = (nd.gaussian_filter(rng.standard_normal(height.shape), 5.0) * 90.0
              + nd.gaussian_filter(rng.standard_normal(height.shape), 1.5) * 25.0)  # metres, display only
    z = np.where(land, height + wiggle - wiggle.min() + 1.0, 0.0)
    rec = np.full(z.size, -1, np.int64)
    done = ~land.ravel().copy()
    heap = []
    flat = z.ravel()
    offs = [(-1, -1), (-1, 0), (-1, 1), (0, -1), (0, 1), (1, -1), (1, 0), (1, 1)]
    seaedge = land & (nd.binary_dilation(~land, np.ones((3, 3), bool)) | _border(land.shape))
    for i in np.flatnonzero(seaedge.ravel()):
        heapq.heappush(heap, (flat[i], i))
        done[i] = True
        r, c = divmod(i, n)
        # receiver: the lowest neighbouring sea cell (or off the map)
        best = -1
        for dr, dc in offs:
            a, b = r + dr, c + dc
            if 0 <= a < n and 0 <= b < n and not land[a, b]:
                best = a * n + b
                break
        rec[i] = best
    level = flat.copy()
    order = []
    while heap:
        h, i = heapq.heappop(heap)
        order.append(i)
        r, c = divmod(i, n)
        for dr, dc in offs:
            a, b = r + dr, c + dc
            if 0 <= a < n and 0 <= b < n:
                j = a * n + b
                if not done[j]:
                    done[j] = True
                    level[j] = max(flat[j], h + 1e-3)
                    rec[j] = i
                    heapq.heappush(heap, (level[j], j))
    return rec, np.array(order[::-1], np.int64)


def _border(shape):
    b = np.zeros(shape, bool)
    b[0, :] = b[-1, :] = b[:, 0] = b[:, -1] = True
    return b


def _chaikin(points, iterations=3):
    p = np.asarray(points, np.float64)
    for _ in range(iterations):
        if len(p) < 3:
            return p
        q = 0.75 * p[:-1] + 0.25 * p[1:]
        r = 0.25 * p[:-1] + 0.75 * p[1:]
        p = np.vstack([p[:1], np.column_stack([q, r]).reshape(-1, 2), p[-1:]])
    return p


def _meander(points, seed, amplitude=0.55, wavelength=2.2):
    """Bend a smoothed route sideways with a seeded smooth offset (in cells); the ends stay fixed.
    Decoration: the 20 km route only gives the course, not the bends."""
    p = np.asarray(points, np.float64)
    if len(p) < 4:
        return p
    seg = np.hypot(*np.diff(p, axis=0).T)
    s = np.concatenate([[0.0], np.cumsum(seg)])
    t = np.gradient(p, axis=0)
    t /= np.maximum(np.hypot(t[:, 0], t[:, 1]), 1e-9)[:, None]
    normal = np.column_stack([-t[:, 1], t[:, 0]])
    rng = np.random.default_rng(seed)
    knots = np.arange(0.0, s[-1] + wavelength, wavelength / 2)
    off = np.interp(s, knots, rng.standard_normal(len(knots)))
    off = nd.gaussian_filter1d(off, 2.0) * amplitude * 2.2
    taper = np.minimum(1.0, np.minimum(s, s[-1] - s) / 1.5)
    # resample densely first so the bends are smooth
    return p + normal * (off * taper)[:, None]


def rivers(height, land, runoff_mm, cell_m, seed, count):
    """Polylines (cell coordinates) and discharges of the largest ``count`` river systems."""
    n = height.shape[0]
    rec, order = _route(height, land, seed)
    volume = np.where(land, np.maximum(runoff_mm, 0.0), 0.0).ravel() / 1000.0 * cell_m * cell_m  # m3 / yr
    q = volume.copy()
    for i in order:                       # downstream order reversed = upstream first
        r = rec[i]
        if r >= 0 and land.ravel()[r]:
            q[r] += q[i]
    q /= 365.25 * 86400.0                 # m3 / s
    landf = land.ravel()
    mouths = np.flatnonzero(landf & ((rec < 0) | ~landf[np.maximum(rec, 0)]))
    if not len(mouths):
        return [], q
    top = np.sort(q[mouths])[::-1]
    k = min(count, len(top)) - 1
    threshold = max(0.45 * top[k], 0.02 * top[0], 50.0)
    river = landf & (q >= threshold)
    has_up = np.zeros(q.size, bool)
    idx = np.flatnonzero(river)
    up = rec[idx]
    ok = up >= 0
    has_up[up[ok]] = True
    heads = idx[~has_up[idx]]
    seen = np.zeros(q.size, bool)
    lines = []
    for h in heads[np.argsort(-q[heads])]:
        path = [h]
        i = h
        seen[i] = True
        while True:
            r = rec[i]
            if r < 0:
                break
            path.append(r)
            if not landf[r] or seen[r]:
                break
            seen[r] = True
            i = r
        if len(path) >= 3:
            pts = _chaikin([(p % n + 0.5, p // n + 0.5) for p in path], 2)
            lines.append((_chaikin(_meander(pts, seed + int(h)), 2), q[np.array(path[:-1])]))
    return lines, q


def render(world_npz, extras_npz, width=2000, seed=20260903, river_count=10):
    d = np.load(world_npz)
    e = np.load(extras_npz)
    frame = tuple(float(v) for v in d["frame_m"])
    x0, z0, side = frame
    W = int(width)
    mpp = side / W
    xs = x0 + (np.arange(W) + 0.5) * mpp
    zs = z0 + (np.arange(W) + 0.5) * mpp
    land20 = d["land"].astype(bool)
    n20 = land20.shape[0]
    s20 = float(d["spacing_m"])
    first20 = (x0 + s20 / 2, z0 + s20 / 2)

    # ---- land mask at pixel resolution (data: the windows' coast rule at 5 km)
    land_hi = e["land_hi"].astype(np.float32)
    landf = _sample_grid(nd.gaussian_filter(land_hi, 0.6), tuple(e["hi_first_m"]), float(e["hi_spacing_m"]), xs, zs, 1)
    a_land = smoothstep(0.40, 0.60, landf)
    land_px = a_land > 0.5

    # ---- heights: coarse P2 target (data) + seeded sub-20 km relief texture (decoration)
    has_height = "height_m" in d.files
    h20 = np.where(land20, np.maximum(d["height_m"].astype(np.float64), 0.0), 0.0) if has_height else         np.where(land20, 150.0, 0.0)
    h = np.maximum(_sample_grid(nd.gaussian_filter(h20, 0.6), first20, s20, xs, zs, 3), 0.0)
    rough = _fbm((W, W), seed + 11, 10.0, 6)
    ridged = _fbm((W, W), seed + 12, 14.0, 6, ridged=True)
    mountain = smoothstep(600.0, 2600.0, h)
    detail = (0.12 * h + 60.0) * (0.40 * rough) + mountain * (0.22 * h) * (ridged - 0.35)
    hd = np.maximum(h + detail * land_px, 0.0)
    light = sp_.hillshade(hd, mpp, zf=9.0)

    # ---- climate on the pixels (data, 40 km bilinear) with a lapse-rate correction to the pixel height
    has_climate = "precipitation_mm" in e.files
    if has_climate:
        cf, cs = tuple(e["climate_first_m"]), float(e["climate_spacing_m"])
        land40 = e["pet_mm"] > 0                   # the climate's land cells (PET and runoff are 0 at sea)
        P = _sample_grid(_land_filled(e["precipitation_mm"], land40), cf, cs, xs, zs, 1)
        T = _sample_grid(_land_filled(e["temperature_c"], land40), cf, cs, xs, zs, 1)
        PET = _sample_grid(_land_filled(e["pet_mm"], land40), cf, cs, xs, zs, 1)
    else:                                          # quick level: no climate, a neutral temperate look
        broad = _fbm((W, W), seed + 41, 120.0, 4)
        P = (700.0 * np.exp(0.5 * broad)).astype(np.float32)
        PET = np.full((W, W), 1000.0, np.float32)
        T = np.full((W, W), 16.0, np.float32)
    h40 = nd.gaussian_filter(h, 40000.0 / mpp / 2.0)
    T = T - 0.0065 * (hd - h40)
    ai = P / np.maximum(PET, 50.0)                      # aridity index
    patch = _fbm((W, W), seed + 21, 45.0, 6)            # land-cover patchiness (decoration)
    ai_p = ai * np.exp(0.22 * patch)

    dry = _mix(_col(DESERT), _col(DESERT_RED), smoothstep(-0.4, 0.8, _fbm((W, W), seed + 22, 60.0, 4)))
    dry = _mix(dry, _col(STEPPE), smoothstep(0.10, 0.25, ai_p))
    grass = _mix(_col(STEPPE), _mix(_col(GRASS), _col(SAVANNA), smoothstep(16.0, 24.0, T)), smoothstep(0.30, 0.50, ai_p))
    forest = _mix(_col(BOREAL_FOREST), _col(TEMPERATE_FOREST), smoothstep(0.0, 9.0, T))
    forest = _mix(forest, _col(TROPICAL_FOREST), smoothstep(19.0, 25.0, T) * smoothstep(1.0, 1.8, ai_p))
    rgb = _mix(dry, grass, smoothstep(0.20, 0.38, ai_p))
    rgb = _mix(rgb, forest, smoothstep(0.58, 1.0, ai_p) * (0.8 + 0.2 * smoothstep(-0.6, 0.6, patch)))
    rgb = _mix(rgb, _col(TUNDRA), smoothstep(-1.0, -7.0, T))
    rgb = _mix(rgb, _col(ROCK), smoothstep(-3.0, -9.0, T) * smoothstep(1500.0, 2600.0, hd) * 0.8)
    rgb = _mix(rgb, _col(SNOW), smoothstep(-9.0, -15.0, T) * (0.75 + 0.25 * smoothstep(0.0, 1.0, ridged)))
    rgb *= (1.0 + 0.035 * _fbm((W, W), seed + 23, 3.0, 3))[..., None]           # fine grain
    rgb *= sp_.shade_mult(light, 0.80, lo=0.62, hi=1.12)

    # ---- sea: shelf to deep water by distance from the 5 km coast and the land-form field (not bathymetry data)
    dist_km = nd.distance_transform_edt(~land_px) * mpp / 1000.0
    form = _sample_grid(d["landform"], first20, s20, xs, zs, 1)
    shelf_km = 35.0 + 60.0 * (0.5 + 0.5 * _fbm((W, W), seed + 32, 50.0, 4))   # uneven shelf width (decoration)
    deep = np.clip(np.maximum(smoothstep(0.0, 1.0, dist_km / shelf_km) * 0.55 + smoothstep(80.0, 400.0, dist_km) * 0.45,
                              np.clip(-form / max(0.3 * float(-d["landform"].min()), 1e-6), 0, 1)), 0, 1)
    sea = _mix(_col(SEA_SHELF), _col(SEA_MID), smoothstep(0.0, 0.45, deep))
    sea = _mix(sea, _col(SEA_DEEP), smoothstep(0.45, 1.0, deep))
    sea *= (1.0 + 0.02 * _fbm((W, W), seed + 31, 40.0, 3))[..., None]
    out = rgb * a_land[..., None] + sea * (1 - a_land[..., None])

    # ---- large rivers (routed on the 20 km heights, discharge from the climate runoff)
    lines = []
    if river_count > 0 and has_height and has_climate:
        runoff20 = _sample_grid(e["runoff_mm"], cf, cs, first20[0] + np.arange(n20) * s20,
                                first20[1] + np.arange(n20) * s20, 1)
        lines, _ = rivers(h20, land20, runoff20, s20, seed, river_count)
    if lines:
        ss = 2
        layer = Image.new("L", (W * ss, W * ss), 0)
        draw = ImageDraw.Draw(layer)
        qmax = max(float(q.max()) for _, q in lines)
        k = W / n20 * ss
        for pts, q in lines:
            p = pts * k
            # width grows downstream with discharge
            qs = np.interp(np.linspace(0, len(q) - 1, len(p)), np.arange(len(q)), q)
            for a in range(len(p) - 1):
                w = (1.3 + 4.2 * np.sqrt(qs[a] / qmax)) * ss * W / 2000.0
                draw.line([tuple(p[a]), tuple(p[a + 1])], fill=255, width=max(1, int(round(w))), joint="curve")
        alpha = np.asarray(layer.resize((W, W), Image.LANCZOS), np.float32) / 255.0
        alpha *= smoothstep(0.35, 0.65, landf) * 0.92
        out = _mix(out, _col(RIVER), alpha)

    # coast line, very fine
    ink = np.clip(1.0 - np.abs(landf - 0.5) / 0.12, 0, 1) * 0.25
    out = _mix(out, _col((70, 92, 100)), ink)
    return np.clip(out, 0, 255).astype(np.uint8), len(lines)


def main(argv=None):
    ap = argparse.ArgumentParser()
    ap.add_argument("npz", type=Path)
    ap.add_argument("extras", type=Path)
    ap.add_argument("out", type=Path)
    ap.add_argument("--width", type=int, default=2000)
    ap.add_argument("--seed", type=int, default=20260903)
    ap.add_argument("--rivers", type=int, default=10, help="number of river systems to draw (0 = none)")
    a = ap.parse_args(argv)
    t0 = time.perf_counter()
    img, nlines = render(a.npz, a.extras, a.width, a.seed, a.rivers)
    a.out.parent.mkdir(parents=True, exist_ok=True)
    Image.fromarray(img).save(a.out)
    print("satellite world map %dx%d, %d river lines, in %.1fs" % (img.shape[1], img.shape[0], nlines,
                                                                   time.perf_counter() - t0), flush=True)


if __name__ == "__main__":
    main()
