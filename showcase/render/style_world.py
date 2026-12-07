"""Soft styled render of a Flash world-map.npz (land, landform, optional coarse height_m).

Same palette family as the regional atlas (soft_palette): hypsometric tint, light multi-direction hillshade,
muted sea with a shelf gradient and a faint shore glow. The picture covers exactly the map frame (no border),
so a click on it maps to world metres exactly like the plain world-map.png.
Display only; the .npz is read, never written.

usage: python tools/mountain_region_atlas/style_world.py world-map.npz OUT.png [--width 1500]
"""
import argparse
import sys
import time
from pathlib import Path

import numpy as np
from PIL import Image
from scipy import ndimage as nd

sys.path.insert(0, str(Path(__file__).resolve().parent))
import soft_palette as sp_  # noqa: E402
from soft_palette import smoothstep  # noqa: E402

LOW_GREENS = ((0.0, (168, 186, 138)), (0.5, (184, 194, 142)), (1.0, (200, 198, 146)))


def _sample(field, n, W, order=3):
    """Cell grid (n x n, pixel-centre convention) -> W x W image."""
    c = (np.arange(W) + 0.5) * n / W - 0.5
    Y, X = np.meshgrid(c, c, indexing="ij")
    return nd.map_coordinates(field.astype(np.float64), [Y, X], order=order, mode="nearest").astype(np.float32)


def render(npz, width=1500, seed=20260903):
    d = np.load(npz)
    land = d["land"].astype(bool)
    form = d["landform"].astype(np.float64)
    height = d["height_m"].astype(np.float64) if "height_m" in d.files else None
    n = land.shape[0]
    spacing = float(d["spacing_m"])
    W = int(width)
    mpp = spacing * n / W
    sc = W / 1000.0
    # coast: smooth the cell mask a little (isolated cells vanish, coasts lose the grid look), antialiased edge
    landf = _sample(nd.gaussian_filter(land.astype(np.float32), 0.65), n, W, 3)
    a_land = smoothstep(0.42, 0.58, landf)
    # ---- land colour
    if height is not None:
        h = np.maximum(height, 0.0)
        h = np.where(land, h, 0.0)
        hs = _sample(nd.gaussian_filter(h, 0.7), n, W, 3)
        vmax = max(float(np.percentile(height[land], 99.5)) if land.any() else 1.0, 1500.0)
        # compress so lowlands keep some tone variation and tall mountains still reach the snow end
        hv = hs
    else:
        t = np.clip(form / max(float(form[land].max()) if land.any() else 1.0, 1e-6), 0, 1)
        hs = _sample(nd.gaussian_filter(np.where(land, t, 0.0), 0.7), n, W, 3) * 1500.0
        hv = hs
        vmax = 1500.0
    land_rgb = sp_.ramp(hv, sp_.HYPSO).astype(np.float32)
    # gentle broad tone drift (greener / drier) so wide lowlands do not read as one flat colour
    n1 = sp_.smooth_field((W, W), seed + 1, 55.0 * sc).astype(np.float32)
    n2 = sp_.smooth_field((W, W), seed + 2, 12.0 * sc).astype(np.float32)
    low = 1.0 - smoothstep(250.0, 900.0, hv)
    tone = (0.5 + 0.5 * np.tanh(n1 * 1.2))                    # 0 drier .. 1 greener
    drier = np.array((206, 192, 146), np.float32)
    greener = np.array((160, 182, 134), np.float32)
    drift = drier * (1 - tone[..., None]) + greener * tone[..., None]
    land_rgb = land_rgb * (1 - 0.55 * low[..., None]) + drift * (0.55 * low[..., None])
    land_rgb *= (1.0 + 0.030 * n2)[..., None]
    # light: soft multi-direction hillshade; vertical exaggeration scales with the cell size (20-50 km cells)
    zf = 3.0 * spacing / 1000.0 * 0.5 if height is not None else 2.0
    light = sp_.hillshade(hs, mpp, zf=min(max(zf, 6.0), 40.0))
    land_rgb *= sp_.shade_mult(light, 0.62)
    # snow on the very high ground, soft edge
    snow = smoothstep(3500.0, 4300.0, hv) * 0.85
    land_rgb = land_rgb * (1 - snow[..., None]) + np.array(sp_.SNOW, np.float32) * snow[..., None] * \
        np.clip(0.82 + 0.18 * light, 0.6, 1.04)[..., None]
    # ---- sea: shelf gradient from the land-form field (flat sea floor far from land) plus distance to the shore
    depth = np.clip(-form / max(0.25 * float(-form.min()), 1e-6), 0, 1) ** 0.7
    dsea = nd.distance_transform_edt(~land) * spacing / 1000.0                    # km
    shelf = np.maximum(depth, smoothstep(0.0, 400.0, dsea) * 0.85)
    shelf_px = _sample(nd.gaussian_filter(shelf, 0.8), n, W, 3)
    d_px = _sample(dsea, n, W, 1)
    sea = sp_.ramp(shelf_px, ((0.0, sp_.SEA_SHALLOW), (0.45, sp_.SEA_MID), (1.0, sp_.SEA_DEEP))).astype(np.float32)
    sea *= (1.0 + 0.008 * sp_.smooth_field((W, W), seed + 3, 70.0 * sc))[..., None].astype(np.float32)
    glow = np.clip(1.0 - d_px / 45.0, 0, 1) ** 1.6 * 0.30                          # faint pale rim off the shore
    sea = sea * (1 - glow[..., None]) + np.array(sp_.SURF, np.float32) * glow[..., None]
    rgb = land_rgb * a_land[..., None] + sea * (1 - a_land[..., None])
    ink = np.clip(1.0 - np.abs(landf - 0.5) / 0.09, 0, 1) * 0.40
    rgb = rgb * (1 - ink[..., None]) + np.array(sp_.COAST_INK, np.float32) * ink[..., None]
    rgb = rgb * (1.0 - 0.03) + np.array(sp_.VEIL_COLOUR, np.float32) * 0.03
    return np.clip(rgb, 0, 255).astype(np.uint8)


def main(argv=None):
    ap = argparse.ArgumentParser()
    ap.add_argument("npz", type=Path)
    ap.add_argument("out", type=Path)
    ap.add_argument("--width", type=int, default=1500)
    a = ap.parse_args(argv)
    t0 = time.perf_counter()
    img = render(a.npz, a.width)
    a.out.parent.mkdir(parents=True, exist_ok=True)
    Image.fromarray(img).save(a.out)
    print("styled world map %dx%d in %.1fs" % (img.shape[1], img.shape[0], time.perf_counter() - t0), flush=True)


if __name__ == "__main__":
    main()
