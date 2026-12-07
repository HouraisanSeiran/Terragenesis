"""Soft styled picture of a ``mountain_region.npz`` (display only; the .npz is read, never written).

What is drawn:

- ground colour, forest canopy, snow and glaciers from a declared display climate (``vegetation.py``:
  lapse rate, distance to the sea, orographic precipitation) mapped to biomes with
  ``terrain_pipeline.climate_classification``;
- rivers: drainage recomputed here by priority-flood D8 on ``bed_m``; channels with more than
  ``--river-km2`` of catchment are drawn, widths from the channel width law of ``terrain_pipeline.lake``
  on mean discharge (exaggerated x2 for the map);
- lakes: ``lake_id`` marks closed basins left after breach repair, not water. Each basin is filled from
  its lowest point up to ``--lake-ratio`` of its catchment area (``--lakes all`` fills every basin).

The picture covers exactly the window, north up (row 0 = the window's first z row), one pixel per
``window / width`` metres, so it can be used as a 3-D texture as is.

usage: python render_region.py mountain-region.npz OUT.png [--width 1300] [--season summer] [--seed N]
"""
import argparse
import heapq
import math
import sys
import time
from dataclasses import dataclass
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1]))      # repository root: terrain_pipeline
sys.path.insert(0, str(HERE))

import soft_paint  # noqa: E402
import vegetation as vg  # noqa: E402

D8 = [(-1, -1), (-1, 0), (-1, 1), (0, -1), (0, 1), (1, -1), (1, 0), (1, 1)]
# Channel width law W = W_ref (Q/Q_ref)^0.5 (1 + 1.5 h_bed)(0.5 + 1.5 (1 - h_bank)), the hydraulic-geometry
# rule of the repository's river code (terrain_pipeline.lake.channel_width_from_lithology_m), with its reference
# values and a uniform mid hardness (h = 0.5) because a window has no lithology field. Q is the mean discharge.
REF_Q_M3_S, REF_W_M, MIN_W_M, MAX_W_M, WIDTH_EXPONENT = 27.77777777777778, 45.0, 30.0, 3000.0, 0.5
LATERAL = (1.0 + 1.5 * 0.5) * (0.5 + 1.5 * (1.0 - 0.5))
RIVER_EXAGGERATION = 2.0      # cartographic widening of the physical width
RIVER_PX = (0.6, 5.0)         # display width clamp, map pixels


@dataclass(frozen=True)
class View:
    """Pixel geometry of the picture over the cell grid (the whole window)."""
    z0: int
    x0: int
    nz: int
    nx: int
    width: int
    spacing: float

    @property
    def mpp(self):
        return self.nx * self.spacing / self.width

    @property
    def height(self):
        return int(round(self.nz * self.spacing / self.mpp))


def flow(bed, ocean):
    """Priority flood from the sea and the window edges; receiver = the cell that reached it."""
    nz, nx = bed.shape
    flat = bed.ravel().astype(np.float64)
    rec = np.full(nz * nx, -1, np.int64)
    seen = np.zeros(nz * nx, bool)
    edge = np.zeros((nz, nx), bool)
    edge[0, :] = edge[-1, :] = edge[:, 0] = edge[:, -1] = True
    heap = []
    for i in np.flatnonzero((edge | ocean).ravel()):
        seen[i] = True
        heap.append((flat[i], i))
    heapq.heapify(heap)
    order = []
    while heap:
        h, i = heapq.heappop(heap)
        order.append(i)
        r, c = divmod(i, nx)
        for dr, dc in D8:
            rr, cc = r + dr, c + dc
            if 0 <= rr < nz and 0 <= cc < nx:
                j = rr * nx + cc
                if not seen[j]:
                    seen[j] = True
                    rec[j] = i
                    heapq.heappush(heap, (max(flat[j], h), j))
    return rec, np.asarray(order, np.int64)


def accumulate(rec, order, weight):
    acc = weight.ravel().astype(np.float64).copy()
    for i in order[::-1]:
        j = rec[i]
        if j >= 0:
            acc[j] += acc[i]
    return acc


def water_in_basins(lake_id, bed, area, spacing, ratio, min_depth_m=4.0, min_cells=3):
    """Fill each closed basin from its lowest point until the lake covers ``ratio`` of its catchment."""
    ids = lake_id.ravel()
    sel = np.flatnonzero(ids > 0)
    out = np.zeros(ids.size, bool)
    if not len(sel):
        return out.reshape(lake_id.shape)
    cell = spacing * spacing
    order = sel[np.lexsort((bed.ravel()[sel], ids[sel]))]
    cuts = np.flatnonzero(np.diff(ids[order])) + 1
    for group in np.split(order, cuts):
        k = min(len(group), int(ratio * float(area.ravel()[group].max()) / cell))
        if k < min_cells:
            continue
        z = bed.ravel()[group]
        if z[k - 1] - z[0] < min_depth_m:
            continue
        out[group[:k]] = True
    return out.reshape(lake_id.shape)


def chaikin(points, iterations=2):
    p = np.asarray(points, float)
    for _ in range(iterations):
        if len(p) < 3:
            break
        q = 0.75 * p[:-1] + 0.25 * p[1:]
        r = 0.25 * p[:-1] + 0.75 * p[1:]
        mid = np.empty((2 * len(q), 2))
        mid[0::2], mid[1::2] = q, r
        p = np.vstack((p[:1], mid, p[-1:]))
    return p


def river_paths(rec, area, shape, threshold_m2, ocean):
    """Channel cells above the threshold, split at heads and confluences; lists of flat cell ids."""
    riv = (area >= threshold_m2) & ~ocean.ravel()
    up = np.zeros(area.size, np.int32)
    for i in np.flatnonzero(riv):
        j = rec[i]
        if j >= 0 and riv[j]:
            up[j] += 1
    paths = []
    for s in np.flatnonzero(riv & (up != 1)):
        pts, i = [s], s
        while True:
            j = rec[i]
            if j < 0:
                break
            pts.append(j)
            if not riv[j] or up[j] != 1:
                break
            i = j
        if len(pts) > 1:
            paths.append(pts)
    return paths


def mean_runoff_mm(annual_mm, tmean_c):
    """Display approximation of mean annual runoff: Fu/Budyko (omega 2.6) with a crude temperature PET."""
    pet = np.clip(300.0 + 45.0 * tmean_c, 150.0, 1400.0)
    phi = pet / np.maximum(annual_mm, 1.0)
    et_ratio = 1.0 + phi - (1.0 + phi ** 2.6) ** (1.0 / 2.6)
    return np.maximum(annual_mm * (1.0 - et_ratio), 0.0)


def river_polylines(paths, rec, order, land, sp, veg, view, melt=None):
    """Pixel polylines with per-vertex widths from the channel width law on mean discharge."""
    from scipy.ndimage import maximum_filter
    runoff_m_s = mean_runoff_mm(veg["annual_mm"], veg["tmean"]) / 1000.0 / (8766.0 * 3600.0)
    q = accumulate(rec, order, np.where(land, sp * sp * runoff_m_s, 0.0))       # mean discharge, m3/s
    q = maximum_filter(q.reshape(land.shape), size=3)
    boost = None
    if melt is not None:
        # spring: the melting share of the upstream area widens the channel (display, up to +80 %)
        m = accumulate(rec, order, np.where(land, melt, 0.0))
        a = accumulate(rec, order, land.astype(np.float64))
        boost = maximum_filter((m / np.maximum(a, 1.0)).reshape(land.shape), size=3)
    W, H = view.width, view.height
    out = []
    for cells in paths:
        iz, ix = np.divmod(np.asarray(cells), land.shape[1])
        qq = np.maximum(q[iz, ix], 1e-9)
        wm = np.clip(REF_W_M * (qq / REF_Q_M3_S) ** WIDTH_EXPONENT * LATERAL, MIN_W_M, MAX_W_M)
        if boost is not None:
            wm = wm * (1.0 + 0.8 * boost[iz, ix])
        px = np.column_stack(((ix + 0.5) * W / view.nx - 0.5, (iz + 0.5) * H / view.nz - 0.5))
        smooth = chaikin(px)
        ws = np.interp(np.linspace(0, 1, len(smooth)), np.linspace(0, 1, len(px)),
                       np.clip(RIVER_EXAGGERATION * wm / view.mpp, *RIVER_PX))
        out.append((smooth, ws))
    return out


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("npz", type=Path)
    ap.add_argument("out", type=Path)
    ap.add_argument("--width", type=int, default=1300)
    ap.add_argument("--season", choices=("spring", "summer", "autumn", "winter"), default="summer")
    ap.add_argument("--seed", type=int, default=20260903)
    ap.add_argument("--river-km2", type=float, default=300.0)
    ap.add_argument("--lakes", choices=("balance", "all", "none"), default="balance")
    ap.add_argument("--lake-ratio", type=float, default=0.05)
    a = ap.parse_args(argv)
    t0 = time.perf_counter()
    d = np.load(a.npz)
    bed = d["bed_m"].astype(np.float32)
    land = d["land"].astype(bool)
    sp = float(d["spacing_m"])
    ocean = ~land
    rec, order = flow(bed, ocean)
    area = accumulate(rec, order, np.where(land, sp * sp, 0.0))
    if a.lakes == "all":
        lake = d["lake_id"] > 0
    elif a.lakes == "balance":
        lake = water_in_basins(d["lake_id"], bed, area.reshape(bed.shape), sp, a.lake_ratio)
    else:
        lake = np.zeros(bed.shape, bool)
    print("flow and lakes %.1fs, lakes %.2f%% of the window" % (time.perf_counter() - t0, 100 * lake.mean()),
          flush=True)
    view = View(0, 0, bed.shape[0], bed.shape[1], int(a.width), sp)
    veg = vg.vegetation(bed, land, lake, area.reshape(bed.shape), sp, seed=a.seed)
    gl = vg.glaciers(veg, rec, order, sp, bed.shape)
    melt = rivulets = None
    small = (area >= 40e6) & (area < a.river_km2 * 1e6) & land.ravel() & ~lake.ravel()
    if a.season == "spring":
        melt = np.clip(vg.snow_cover(veg, "winter", a.seed, sp) - vg.snow_cover(veg, "spring", a.seed, sp), 0, 1)
        src, colour = small & (melt.ravel() > 0.3), vg.MELT_RIVULET
    elif a.season == "summer":
        src, colour = small & (gl["up_ice_km2"].ravel() >= 2.0) & (gl["ice"].ravel() < 0.5), vg.GLACIAL_STREAM
    else:
        src, colour = np.zeros(area.shape, bool), None
    ids = np.flatnonzero(src)
    ids = ids[rec[ids] >= 0]
    if ids.size:
        x0, y0 = vg.cells_to_px(view, view.width, view.height, ids, bed.shape)
        x1, y1 = vg.cells_to_px(view, view.width, view.height, rec[ids], bed.shape)
        rivulets = (list(zip(x0, y0, x1, y1)), colour)
    paths = river_paths(rec, area, bed.shape, a.river_km2 * 1e6, ocean)
    rivers = river_polylines(paths, rec, order, land, sp, veg, view, melt=melt)
    print("vegetation, glaciers, %d river paths %.1fs" % (len(paths), time.perf_counter() - t0), flush=True)
    blank = np.zeros((view.height, view.width, 3), np.uint8)
    img, ncrowns = soft_paint.paint(blank, veg, bed, view, sp, seed=a.seed, spacing_px=1.8, radius_px=1.55,
                                    season=a.season, rivers=rivers, glacier=gl, rivulets=rivulets, land=land,
                                    lake=lake)
    from PIL import Image
    a.out.parent.mkdir(parents=True, exist_ok=True)
    Image.fromarray(np.asarray(img, dtype=np.uint8)[..., :3]).save(a.out)
    print("crowns %d, done %.1fs -> %s" % (ncrowns, time.perf_counter() - t0, a.out), flush=True)


if __name__ == "__main__":
    main()
