"""P2 revision candidate: smooth bicubic crustal thickening, fractal foreland
foothill belt, irregular curved/branching thrust strips, oblique secondary
strips, and irregular domes/isolated massifs, paired with damped log-space
isostatic feedback.
"""
from dataclasses import dataclass
import math
import numpy as np
from scipy.ndimage import distance_transform_edt, gaussian_filter, map_coordinates

from .pyramid_orogen_network import tectonic_orogen_network, PLATE_WARP
from .analytic_uplift_relief import value_noise
from .world_config import derive_subseed

CUTOFF_M = 100_000.0
SIGMA_M = CUTOFF_M * np.sqrt(2.0 * np.log(2.0)) / (2.0 * np.pi)

MIN_MAIN_LEN_M = 50_000.0
MAX_MAIN_LEN_M = 400_000.0
BASIN_UPLIFT_SHARE = 0.14

FEEDBACK_H0_M = 500.0
FEEDBACK_DAMPING = 0.5
FEEDBACK_LOG_MIN = float(np.log(0.5))
FEEDBACK_LOG_MAX = float(np.log(2.0))

# Smoothstep transition over 35-40 km crustal thickness (no hard 35.1 km cliff).
CRUST_BASE_KM = 35.0
CRUST_TRANSITION_KM = 5.0
# Anti-staircase smoothing on the 24 km coarse plate grid (~1.25 cells = 30 km).
COARSE_SMOOTH_CELLS = 1.25


@dataclass(frozen=True)
class PolyStrip:
    points: np.ndarray
    width_m: float
    spacing_m: float
    length_m: float
    taper_m: float
    amplitude: float
    strike_dev_deg: float
    kind: str  # "main", "splay", "secondary", "foreland"
    belt: int = -1
    row: int = -1
    fast_subduction: bool = False


def _smoothstep(value):
    u = np.clip(value, 0.0, 1.0)
    return u * u * (3.0 - 2.0 * u)


def _bicubic_sample_warped(coarse_grid, first_xz_m, cell_m, origin, shape, dx, world_seed,
                           *, warp_layers, clamp_min=None, clamp_max=None):
    """Sample a 24 km grid onto the regional grid with bicubic interpolation and optional fractal warp."""
    nz, nx = shape
    x_vec = origin[0] + np.arange(nx, dtype=np.float64) * dx
    out = np.empty(shape, dtype=np.float32)
    src = np.asarray(coarse_grid, dtype=np.float64)
    for row in range(0, nz, 64):
        stop = min(row + 64, nz)
        z_vec = origin[1] + np.arange(row, stop, dtype=np.float64) * dx
        xx, zz = np.meshgrid(x_vec, z_vec)
        xw, zw = xx, zz
        if warp_layers:
            xw = xx.copy()
            zw = zz.copy()
            for idx, (wl, amp) in enumerate(warp_layers):
                xw += amp * value_noise(xx, zz, wl, world_seed, f"p2-crust-warp-x-{idx}")
                zw += amp * value_noise(xx, zz, wl, world_seed, f"p2-crust-warp-z-{idx}")
        gx = (xw - first_xz_m[0]) / cell_m
        gz = (zw - first_xz_m[1]) / cell_m
        sampled = map_coordinates(src, (gz, gx), order=3, mode="nearest", prefilter=True)
        if clamp_min is not None:
            np.maximum(sampled, clamp_min, out=sampled)
        if clamp_max is not None:
            np.minimum(sampled, clamp_max, out=sampled)
        out[row:stop] = sampled.astype(np.float32)
    return out


def _subdivide_polyline(points, max_length_m, gap_m):
    arc = np.r_[0.0, np.cumsum(np.linalg.norm(np.diff(points, axis=0), axis=1))]
    total = float(arc[-1])
    if total <= max_length_m:
        return [(points, total)]
    count = int(np.ceil(total / max_length_m))
    use_gap = min(gap_m, 0.05 * total / count)
    piece = (total - (count - 1) * use_gap) / count
    out = []
    for k in range(count):
        a = k * (piece + use_gap)
        b = min(a + piece, total)
        q = np.linspace(a, b, max(4, int((b - a) / 6_000.0) + 1))
        sub = np.column_stack([np.interp(q, arc, points[:, j]) for j in range(2)])
        sub_len = float(np.linalg.norm(np.diff(sub, axis=0), axis=1).sum())
        out.append((sub, sub_len))
    return out


def _heading_deviation_deg(centre, base_tangent):
    """Mean absolute heading deviation (degrees) of curved strip from belt tangent."""
    d = np.diff(centre, axis=0)
    n = np.linalg.norm(d, axis=1)
    ok = n > 1e-6
    if not ok.any():
        return 0.0
    t_strip = d[ok] / n[ok, None]
    t_base = base_tangent[:-1][ok]
    dots = np.clip(np.abs(np.sum(t_strip * t_base, axis=1)), 0.0, 1.0)
    return float(np.degrees(np.mean(np.arccos(dots))))


def _main_and_splay_strips(net, seed):
    """Curved, irregular main thrust strips (±15-25 deg strike deviation) plus end splays/bridges."""
    fast = set(net.get("fast_subduction_belt_ids", []))
    offsets = net["belt_offsets"]
    for belt, (a, b) in enumerate(zip(offsets[:-1], offsets[1:])):
        xy = net["belt_xz_m"][a:b]
        if len(xy) < 2:
            continue
        s = np.r_[0.0, np.cumsum(np.linalg.norm(np.diff(xy, axis=0), axis=1))]
        if s[-1] < 100_000.0:
            continue
        rng = np.random.default_rng([seed, belt, 1581])
        width = float(np.median(net["belt_half_width_m"][a:b]))
        gap = float(rng.uniform(70_000.0, 125_000.0))
        rows = 2 if belt in fast else int(np.clip(round(2.0 * width / gap), 2, 10))
        row_offsets = (np.arange(rows) - (rows - 1) / 2.0) * gap

        def sample(q):
            return np.column_stack([np.interp(q, s, xy[:, j]) for j in range(2)])

        for i, cross in enumerate(row_offsets):
            raw = []
            along = -float(rng.uniform(0.0, 170_000.0))
            while along < s[-1]:
                length = float(rng.uniform(110_000.0, 380_000.0))
                stop = min(along + length, s[-1])
                start = max(along, 0.0)
                if stop > start:
                    raw.append([start, stop])
                along += length + float(rng.uniform(10_000.0, 32_000.0))
            cleaned = []
            for idx, (start, stop) in enumerate(raw):
                if (stop - start) < MIN_MAIN_LEN_M:
                    if cleaned and (stop - cleaned[-1][0]) <= MAX_MAIN_LEN_M:
                        cleaned[-1][1] = stop
                    elif (not cleaned and idx + 1 < len(raw)
                          and (raw[idx + 1][1] - start) <= MAX_MAIN_LEN_M):
                        raw[idx + 1][0] = start
                else:
                    cleaned.append([start, stop])

            for start, stop in cleaned:
                span = stop - start
                ss = np.linspace(start, stop, max(6, int(span / 7_000.0) + 1))
                tangent = sample(np.minimum(ss + 45_000.0, s[-1])) - sample(np.maximum(ss - 45_000.0, 0.0))
                norm = np.linalg.norm(tangent, axis=1)
                tangent /= np.maximum(norm[:, None], 1.0)
                normal = np.column_stack((-tangent[:, 1], tangent[:, 0]))

                # Independent low-frequency bend + oblique strike tilt targeting +-15..25 deg.
                u = np.linspace(0.0, 1.0, len(ss))
                target_deg = float(rng.uniform(15.0, 25.0))
                sign = float(rng.choice([-1.0, 1.0]))
                # Combine linear oblique tilt with a low-frequency sinuous bow.
                tilt_rad = math.radians(sign * target_deg * float(rng.uniform(0.65, 0.90)))
                bow_amp = span * math.tan(math.radians(target_deg * float(rng.uniform(0.35, 0.65)))) / math.pi
                phase1 = float(rng.uniform(0.0, 2.0 * math.pi))
                phase2 = float(rng.uniform(0.0, 2.0 * math.pi))
                bend = (
                    (ss - 0.5 * (start + stop)) * math.tan(tilt_rad)
                    + bow_amp * np.sin(math.pi * u + phase1)
                    + 0.35 * bow_amp * np.sin(2.0 * math.pi * u + phase2)
                )
                # Keep lateral drift bounded so rows don't wander outside the belt.
                bend = np.clip(bend, -0.85 * gap, 0.85 * gap)
                stagger = float(rng.uniform(-16_000.0, 16_000.0))
                centre = sample(ss) + normal * (cross + stagger + bend)[:, None]

                actual_w = float(rng.uniform(20_000.0, 60_000.0))
                split_gap = float(rng.uniform(10_000.0, 24_000.0))
                dev_deg = _heading_deviation_deg(centre, tangent)

                for sub_pts, sub_len in _subdivide_polyline(centre, MAX_MAIN_LEN_M, split_gap):
                    if sub_len < MIN_MAIN_LEN_M:
                        continue
                    taper_m = min(float(rng.uniform(20_000.0, 50_000.0)), 0.42 * sub_len)
                    amp = float(rng.uniform(0.85, 1.15))
                    yield PolyStrip(
                        sub_pts, actual_w, gap, sub_len, taper_m, amp, dev_deg,
                        kind="main", belt=belt, row=i, fast_subduction=(belt in fast),
                    )
                    # End bifurcations or inter-row bridging splays.
                    for end_idx in (0, -1):
                        if rng.random() > 0.55 or len(sub_pts) < 4:
                            continue
                        p0 = sub_pts[end_idx]
                        p_prev = sub_pts[1] if end_idx == 0 else sub_pts[-2]
                        out_dir = p0 - p_prev
                        dn = float(np.linalg.norm(out_dir))
                        if dn < 1e-6:
                            continue
                        out_dir /= dn
                        branch_angle = math.radians(float(rng.choice([-1.0, 1.0]) * rng.uniform(22.0, 42.0)))
                        c_a, s_a = math.cos(branch_angle), math.sin(branch_angle)
                        b_dir = np.array([out_dir[0] * c_a - out_dir[1] * s_a,
                                          out_dir[0] * s_a + out_dir[1] * c_a])
                        b_nrm = np.array([-b_dir[1], b_dir[0]])
                        b_len = float(rng.uniform(45_000.0, 115_000.0))
                        t_vals = np.linspace(0.0, b_len, max(5, int(b_len / 7_000.0) + 1))
                        curv = float(rng.uniform(-0.18, 0.18)) * b_len * np.sin(math.pi * t_vals / b_len)
                        b_pts = p0[None, :] + t_vals[:, None] * b_dir[None, :] + curv[:, None] * b_nrm[None, :]
                        b_actual_len = float(np.linalg.norm(np.diff(b_pts, axis=0), axis=1).sum())
                        b_w = float(np.clip(actual_w * rng.uniform(0.45, 0.75), 10_000.0, 32_000.0))
                        b_taper = min(float(rng.uniform(20_000.0, 40_000.0)), 0.45 * b_actual_len)
                        yield PolyStrip(
                            b_pts, b_w, gap, b_actual_len, b_taper, float(rng.uniform(0.60, 0.90)),
                            abs(math.degrees(branch_angle)), kind="splay", belt=belt, row=i,
                            fast_subduction=(belt in fast),
                        )


def _tiled_local_strips(origin, shape, dx, land, mask_weight, strike_tx, strike_tz, world_seed, *,
                        purpose, tile_m, width_range, len_range, taper_range, amp_range,
                        dev_deg_range, spawn_prob, kind, min_weight):
    """Generate world-anchored curved strips following local strike +- oblique deviation."""
    nz, nx = shape
    x0, z0 = origin
    x1 = x0 + (nx - 1) * dx
    z1 = z0 + (nz - 1) * dx
    pad = len_range[1]
    ix0 = int(math.floor((x0 - pad) / tile_m))
    iz0 = int(math.floor((z0 - pad) / tile_m))
    ix1 = int(math.floor((x1 + pad) / tile_m))
    iz1 = int(math.floor((z1 + pad) / tile_m))
    subseed = derive_subseed(world_seed, purpose)

    for iz in range(iz0, iz1 + 1):
        for ix in range(ix0, ix1 + 1):
            rng = np.random.default_rng([subseed, ix % (2**32), iz % (2**32)])
            if rng.random() > spawn_prob:
                continue
            cx = (ix + rng.uniform(0.15, 0.85)) * tile_m
            cz = (iz + rng.uniform(0.15, 0.85)) * tile_m
            col = int(round((cx - x0) / dx))
            row = int(round((cz - z0) / dx))
            if not (0 <= row < nz and 0 <= col < nx):
                continue
            if not land[row, col] or mask_weight[row, col] < min_weight:
                continue
            tx = float(strike_tx[row, col])
            tz = float(strike_tz[row, col])
            tn = math.hypot(tx, tz)
            if tn < 1e-6:
                ang = float(rng.uniform(0.0, math.pi))
                tx, tz = math.cos(ang), math.sin(ang)
            else:
                tx, tz = tx / tn, tz / tn
            dev_deg = float(rng.choice([-1.0, 1.0]) * rng.uniform(*dev_deg_range))
            rad = math.radians(dev_deg)
            ca, sa = math.cos(rad), math.sin(rad)
            dx_dir = tx * ca - tz * sa
            dz_dir = tx * sa + tz * ca
            nx_dir, nz_dir = -dz_dir, dx_dir

            length = float(rng.uniform(*len_range))
            n_pts = max(5, int(length / 6_000.0) + 1)
            t = np.linspace(-0.5 * length, 0.5 * length, n_pts)
            u = np.linspace(0.0, 1.0, n_pts)
            bow = float(rng.uniform(-0.18, 0.18)) * length * np.sin(math.pi * u)
            s_wave = float(rng.uniform(-0.08, 0.08)) * length * np.sin(2.0 * math.pi * u)
            pts = np.column_stack((
                cx + t * dx_dir + (bow + s_wave) * nx_dir,
                cz + t * dz_dir + (bow + s_wave) * nz_dir,
            ))
            actual_len = float(np.linalg.norm(np.diff(pts, axis=0), axis=1).sum())
            width = float(rng.uniform(*width_range))
            taper = min(float(rng.uniform(*taper_range)), 0.45 * actual_len)
            amp = float(rng.uniform(*amp_range))
            yield PolyStrip(
                pts, width, tile_m, actual_len, taper, amp, abs(dev_deg), kind=kind,
            )


def _raster_polystrips(strips, origin, shape, dx, support_weight, world_seed):
    """Rasterize polylines with smooth tapered ends, gentle along-strike modulation, and soft support."""
    result = np.zeros(shape, dtype=np.float32)
    records = []
    x = origin[0] + np.arange(shape[1], dtype=np.float64) * dx
    z = origin[1] + np.arange(shape[0], dtype=np.float64) * dx

    for idx, st in enumerate(strips):
        radius = 0.5 * st.width_m
        pts = st.points
        lo = pts.min(axis=0) - radius
        hi = pts.max(axis=0) + radius
        if hi[0] < x[0] or lo[0] > x[-1] or hi[1] < z[0] or lo[1] > z[-1]:
            continue
        xs = slice(*x.searchsorted([lo[0], hi[0]], side="left"))
        zs = slice(*z.searchsorted([lo[1], hi[1]], side="left"))
        if xs.start == xs.stop or zs.start == zs.stop:
            continue
        xx = x[xs][None, :]
        zz = z[zs][:, None]
        best_dist = np.full((zz.size, xx.size), np.inf, dtype=np.float32)
        best_arc = np.zeros((zz.size, xx.size), dtype=np.float32)
        arc_cum = 0.0
        for a, b in zip(pts[:-1], pts[1:]):
            v = b - a
            seg_len2 = float(v @ v)
            if seg_len2 <= 1e-6:
                continue
            seg_len = math.sqrt(seg_len2)
            t = np.clip(((xx - a[0]) * v[0] + (zz - a[1]) * v[1]) / seg_len2, 0.0, 1.0)
            d = np.hypot(xx - a[0] - v[0] * t, zz - a[1] - v[1] * t).astype(np.float32)
            better = d < best_dist
            best_dist = np.where(better, d, best_dist)
            best_arc = np.where(better, np.float32(arc_cum) + t.astype(np.float32) * np.float32(seg_len), best_arc)
            arc_cum += seg_len
        if arc_cum <= 1e-6:
            continue

        # Smooth cross-section (C1 smoothstep instead of flat top + sharp shoulder).
        cross_w = _smoothstep((1.0 - best_dist / radius) / 0.55)
        # Smoothly taper both ends over st.taper_m (20-50 km for main strips).
        taper = max(st.taper_m, dx)
        end_w = _smoothstep(best_arc / taper) * _smoothstep((arc_cum - best_arc) / taper)
        # Subtle along-strike crest undulation (saddles and culminations).
        phase = (idx * 1.61803398875) % (2.0 * math.pi)
        undul = 0.85 + 0.15 * np.sin(2.0 * math.pi * best_arc / max(arc_cum * 0.65, 40_000.0) + phase)
        band = (st.amplitude * cross_w * end_w * undul).astype(np.float32)
        band *= support_weight[zs, xs]
        if not np.any(band > 1e-3):
            continue
        np.maximum(result[zs, xs], band, out=result[zs, xs])
        records.append(dict(
            kind=st.kind,
            belt=st.belt,
            row=st.row,
            fast_subduction=st.fast_subduction,
            width_km=round(st.width_m / 1000.0, 3),
            center_spacing_km=round(st.spacing_m / 1000.0, 3),
            sampled_span_km=round(arc_cum / 1000.0, 3),
            taper_km=round(st.taper_m / 1000.0, 3),
            strike_deviation_deg=round(st.strike_dev_deg, 2),
            amplitude=round(st.amplitude, 3),
            covered_land_cells=int(np.count_nonzero(band > 0.05)),
        ))
    return result, records


def _scatter_domes_and_massifs(origin, shape, dx, land, thick_weight, dist_out_m, world_seed):
    """Irregular domes (20-80 km diameter) inside the thickened zone and foreland."""
    nz, nx = shape
    x = origin[0] + np.arange(nx, dtype=np.float64) * dx
    z = origin[1] + np.arange(nz, dtype=np.float64) * dx
    interior_domes = np.zeros(shape, dtype=np.float32)
    foreland_massifs = np.zeros(shape, dtype=np.float32)
    records = []

    configs = (
        # Inside thickened belt & intermontane basins: breaks up uniform basin ramps
        dict(role="interior_dome", tile_m=80_000.0, spawn=0.68, diam=(22_000.0, 78_000.0),
             amp=(0.45, 0.85), purpose="p2-domes-interior", target=interior_domes),
        # Foreland & outer foothills (28-185 km outside thickened core): isolated massifs >=50 km2
        dict(role="foreland_massif", tile_m=72_000.0, spawn=0.58, diam=(20_000.0, 68_000.0),
             amp=(0.38, 0.74), purpose="p2-massifs-foreland", target=foreland_massifs),
    )

    for cfg in configs:
        tile_m = cfg["tile_m"]
        pad = 0.7 * cfg["diam"][1]
        ix0 = int(math.floor((x[0] - pad) / tile_m))
        iz0 = int(math.floor((z[0] - pad) / tile_m))
        ix1 = int(math.floor((x[-1] + pad) / tile_m))
        iz1 = int(math.floor((z[-1] + pad) / tile_m))
        subseed = derive_subseed(world_seed, cfg["purpose"])
        for iz in range(iz0, iz1 + 1):
            for ix in range(ix0, ix1 + 1):
                rng = np.random.default_rng([subseed, ix % (2**32), iz % (2**32)])
                if rng.random() > cfg["spawn"]:
                    continue
                cx = (ix + rng.uniform(0.15, 0.85)) * tile_m
                cz = (iz + rng.uniform(0.15, 0.85)) * tile_m
                col = int(round((cx - x[0]) / dx))
                row = int(round((cz - z[0]) / dx))
                if not (0 <= row < nz and 0 <= col < nx) or not land[row, col]:
                    continue
                if cfg["role"] == "interior_dome":
                    if thick_weight[row, col] < 0.15:
                        continue
                else:
                    d_out = float(dist_out_m[row, col])
                    if not (28_000.0 <= d_out <= 185_000.0):
                        continue

                diam = float(rng.uniform(*cfg["diam"]))
                aspect = float(rng.uniform(1.0, 1.9))
                r_major = 0.5 * diam * math.sqrt(aspect)
                r_minor = 0.5 * diam / math.sqrt(aspect)
                theta0 = float(rng.uniform(0.0, math.pi))
                ca, sa = math.cos(theta0), math.sin(theta0)
                reach = 1.35 * r_major
                xs = slice(*x.searchsorted([cx - reach, cx + reach], side="left"))
                zs = slice(*z.searchsorted([cz - reach, cz + reach], side="left"))
                if xs.start == xs.stop or zs.start == zs.stop:
                    continue
                dx_g = x[xs][None, :] - cx
                dz_g = z[zs][:, None] - cz
                xr = dx_g * ca + dz_g * sa
                zr = -dx_g * sa + dz_g * ca
                ang = np.arctan2(zr, xr)
                p2 = float(rng.uniform(0.0, 2.0 * math.pi))
                p3 = float(rng.uniform(0.0, 2.0 * math.pi))
                p4 = float(rng.uniform(0.0, 2.0 * math.pi))
                a2 = float(rng.uniform(0.06, 0.18))
                a3 = float(rng.uniform(0.05, 0.16))
                a4 = float(rng.uniform(0.03, 0.10))
                irreg = 1.0 + a2 * np.cos(2.0 * ang + p2) + a3 * np.sin(3.0 * ang + p3) + a4 * np.cos(4.0 * ang + p4)
                r_norm = np.hypot(xr / max(r_major, 1.0), zr / max(r_minor, 1.0)) / np.maximum(irreg, 0.45)
                dome = _smoothstep(1.0 - r_norm)
                # Subtle internal lobe noise so domes are ragged massifs, not smooth cones.
                xx_sub, zz_sub = np.meshgrid(x[xs], z[zs])
                lobe = 0.80 + 0.25 * value_noise(xx_sub, zz_sub, max(12_000.0, 0.35 * diam), world_seed, "p2-dome-lobe")
                val = (float(rng.uniform(*cfg["amp"])) * dome * np.clip(lobe, 0.45, 1.25)).astype(np.float32)
                if cfg["role"] == "interior_dome":
                    val *= land[zs, xs] * thick_weight[zs, xs]
                else:
                    # Keep foreland massifs gently fading near coast and distinct from main core.
                    val *= land[zs, xs] * (1.0 - 0.85 * thick_weight[zs, xs])
                if not np.any(val > 0.05):
                    continue
                np.maximum(cfg["target"][zs, xs], val, out=cfg["target"][zs, xs])
                records.append(dict(
                    role=cfg["role"],
                    diameter_km=round(diam / 1000.0, 2),
                    aspect_ratio=round(aspect, 2),
                    center_km=[round(cx / 1000.0, 1), round(cz / 1000.0, 1)],
                    covered_land_cells=int(np.count_nonzero(val > 0.05)),
                ))
    return interior_domes, foreland_massifs, records


def _summarize_group(records, key_fields):
    if not records:
        return dict(count=0)
    out = dict(count=len(records))
    for k in key_fields:
        vals = [r[k] for r in records if k in r]
        if vals:
            out[k] = dict(min=round(min(vals), 2), median=round(float(np.median(vals)), 2), max=round(max(vals), 2))
    return out


def build_region_revised(seed, origin, shape, dx, historical, *, basin_uplift_share=BASIN_UPLIFT_SHARE):
    """Build P2 revision forcing fields with smooth bicubic crust, foreland belt,
    irregular curved/splayed main strips, oblique secondary strips, and domes/massifs.
    """
    if not (0.10 <= basin_uplift_share <= 0.20):
        raise ValueError("Rule 9 requires intermontane basin uplift share in [0.10, 0.20]")
    end = tuple(o + (n - 1) * dx for o, n in zip(origin, shape[::-1]))
    net, meta, field = tectonic_orogen_network(seed, (*origin, *end), plate_warp=PLATE_WARP)
    land = historical["land"].astype(bool)

    # 1. Eliminate 24 km coarse-grid staircase & hard threshold:
    #    smooth continental excess thickness slightly on 24 km grid, then bicubic sample
    #    at fractally perturbed coordinates so the mountain front has organic fractal curves.
    excess_24k = np.maximum(field.grid.thickness_km - CRUST_BASE_KM, 0.0).astype(np.float64)
    excess_24k_smooth = gaussian_filter(excess_24k, sigma=COARSE_SMOOTH_CELLS, mode="nearest")
    crust_warp = ((240_000.0, 36_000.0), (100_000.0, 16_000.0), (42_000.0, 7_000.0))
    excess_km = _bicubic_sample_warped(
        excess_24k_smooth, field.first_xz_m, field.cell_m, origin, shape, dx, seed,
        warp_layers=crust_warp, clamp_min=0.0,
    )
    thickness_km = np.where(land, CRUST_BASE_KM + excess_km, 7.0).astype(np.float32)
    isostasy_m = (excess_km * 150.0 * land).astype(np.float32)

    mantle_m = _bicubic_sample_warped(
        field.grid.mantle_uplift_m, field.first_xz_m, field.cell_m, origin, shape, dx, seed,
        warp_layers=None, clamp_min=0.0,
    ) * land
    hotspot_m = _bicubic_sample_warped(
        field.grid.hotspot_uplift_m, field.first_xz_m, field.cell_m, origin, shape, dx, seed,
        warp_layers=None, clamp_min=0.0,
    ) * land
    rift_m = _bicubic_sample_warped(
        field.grid.rift_m, field.first_xz_m, field.cell_m, origin, shape, dx, seed,
        warp_layers=None, clamp_max=0.0,
    ) * land
    hard_cap = _bicubic_sample_warped(
        field.grid.hard_cap, field.first_xz_m, field.cell_m, origin, shape, dx, seed,
        warp_layers=None, clamp_min=0.0, clamp_max=1.0,
    ) * land

    # Smooth transition over 35-40 km (no hard crust > 35.1 cut anywhere).
    thick_weight = _smoothstep((thickness_km - CRUST_BASE_KM) / CRUST_TRANSITION_KM).astype(np.float32) * land
    thick_drive = (np.clip(excess_km / 10.0, 0.0, 1.8) * _smoothstep(excess_km / 4.0)).astype(np.float32) * land

    # 2. Foreland 30-80 km transition belt with fractal mountain-front perturbation.
    core_mask = (thickness_km >= (CRUST_BASE_KM + 2.5)) & land
    dist_out_m = distance_transform_edt(~core_mask, sampling=dx).astype(np.float32)
    x_vec = origin[0] + np.arange(shape[1], dtype=np.float64) * dx
    foreland_width_m = np.empty(shape, dtype=np.float32)
    front_warp_m = np.empty(shape, dtype=np.float32)
    rock = np.empty(shape, dtype=np.float32)
    for row in range(0, shape[0], 64):
        stop = min(row + 64, shape[0])
        z_vec = origin[1] + np.arange(row, stop, dtype=np.float64) * dx
        xx, zz = np.meshgrid(x_vec, z_vec)
        foreland_width_m[row:stop] = np.clip(
            55_000.0 + 25_000.0 * value_noise(xx, zz, 180_000.0, seed, "p2-foreland-width"),
            30_000.0, 80_000.0,
        )
        front_warp_m[row:stop] = (
            14_000.0 * value_noise(xx, zz, 90_000.0, seed, "p2-front-warp-1")
            + 7_000.0 * value_noise(xx, zz, 40_000.0, seed, "p2-front-warp-2")
            + 3_000.0 * value_noise(xx, zz, 18_000.0, seed, "p2-front-warp-3")
        )
        rock[row:stop] = np.exp(
            0.35 * value_noise(xx, zz, 24_000.0, seed, "p2-rock-1")
            + 0.15 * value_noise(xx, zz, 9_000.0, seed, "p2-rock-2")
        )
    rock *= (1.0 - 0.55 * hard_cap)
    dist_eff = np.maximum(dist_out_m + front_warp_m, 0.0)
    foreland_env = (_smoothstep(1.0 - dist_eff / foreland_width_m) * (1.0 - thick_weight) * land).astype(np.float32)

    # Local orogenic strike tangent from 60 km smoothed excess thickness gradient.
    smooth_ex = gaussian_filter(excess_km, sigma=60_000.0 / dx, mode="nearest")
    gz_ex, gx_ex = np.gradient(smooth_ex, dx)
    # Strike is perpendicular to gradient: (-gz, gx)
    strike_tx = -gz_ex
    strike_tz = gx_ex

    # 3a. Irregular curved main strips + end bifurcations/splays (tapered 20-50 km).
    main_and_splay_list = list(_main_and_splay_strips(net, seed))
    main_list = [s for s in main_and_splay_list if s.kind == "main"]
    splay_list = [s for s in main_and_splay_list if s.kind == "splay"]
    main_raster, main_recs = _raster_polystrips(main_list, origin, shape, dx, thick_weight, seed)
    splay_raster, splay_recs = _raster_polystrips(splay_list, origin, shape, dx, thick_weight, seed)
    primary_strips = np.maximum(main_raster, splay_raster)

    # 3b. Oblique secondary strips (width 5-15 km, spacing 20-40 km, 30-60% uplift).
    secondary_list = list(_tiled_local_strips(
        origin, shape, dx, land, thick_weight, strike_tx, strike_tz, seed,
        purpose="p2-secondary-strips", tile_m=30_000.0,
        width_range=(5_000.0, 15_000.0), len_range=(45_000.0, 145_000.0),
        taper_range=(15_000.0, 35_000.0), amp_range=(0.30, 0.60),
        dev_deg_range=(20.0, 52.0), spawn_prob=0.58, kind="secondary", min_weight=0.12,
    ))
    secondary_raster, secondary_recs = _raster_polystrips(secondary_list, origin, shape, dx, thick_weight, seed)

    # 2b. Foreland fold-and-thrust foothill mini-strips (short & dense inside 30-80 km foreland).
    foreland_list = list(_tiled_local_strips(
        origin, shape, dx, land, foreland_env, strike_tx, strike_tz, seed,
        purpose="p2-foreland-strips", tile_m=22_000.0,
        width_range=(5_000.0, 12_000.0), len_range=(25_000.0, 85_000.0),
        taper_range=(10_000.0, 22_000.0), amp_range=(0.25, 0.55),
        dev_deg_range=(10.0, 28.0), spawn_prob=0.70, kind="foreland", min_weight=0.10,
    ))
    foreland_raster, foreland_recs = _raster_polystrips(foreland_list, origin, shape, dx, foreland_env, seed)

    # 3c. Irregular domes (inside thickened belt) and isolated foreland massifs (diameter 20-80 km).
    interior_domes, foreland_massifs, dome_recs = _scatter_domes_and_massifs(
        origin, shape, dx, land, thick_weight, dist_out_m, seed,
    )

    # Assemble uplift smoothly (zero hard thresholds):
    # - Inside thickened zone: max(primary, secondary, interior_domes) above smooth basin floor
    # - Foreland transition belt: gentle decaying platform + dense fold-thrust foothill strips
    # - Outer foreland: isolated massifs/domes for natural foothill relief & >=50 km2 patch diversity
    # Keep lowland base + rift for floor and Rule 2/8 isostatic target.
    base = historical["floor"].copy()
    floor = np.where(land, base + rift_m, base).astype(np.float32)
    target = np.where(land, base + isostasy_m + mantle_m + hotspot_m + rift_m, base).astype(np.float32)

    orogen_pattern = np.maximum.reduce((primary_strips, secondary_raster, interior_domes))
    orogen_uplift = (basin_uplift_share + (1.0 - basin_uplift_share) * orogen_pattern) * thick_drive
    foreland_uplift = (0.04 * foreland_env + 0.52 * foreland_raster) * (0.42 + 0.58 * _smoothstep(1.0 - dist_eff / 80_000.0))
    massif_uplift = 0.56 * foreland_massifs
    uplift = (
        np.maximum.reduce((orogen_uplift, foreland_uplift, massif_uplift))
        + 0.2 * mantle_m / 1200.0
        + 0.35 * hotspot_m / 1550.0
    ) * land

    # Gentle structural relief seeded into iteration-0 initial surface so drainage routes
    # around curved strips, oblique secondary ranges, and domes instead of forming a comb.
    # The Rule 8 target surface stays pure isostasy + mantle + hotspot + rift.
    struct_seed_m = (
        380.0 * primary_strips
        + 240.0 * secondary_raster
        + 260.0 * interior_domes
        + 220.0 * foreland_raster
        + 280.0 * foreland_massifs
    ) * land
    initial = np.where(land, target + struct_seed_m, base).astype(np.float32)

    all_strips = np.clip(np.maximum.reduce((primary_strips, secondary_raster, foreland_raster)), 0.0, 1.5).astype(np.float32)
    out = dict(
        floor=floor, initial=initial, land=land, uplift=uplift.astype(np.float32), rock=rock, target=target,
        strips=all_strips, primary_strips=primary_strips.astype(np.float32),
        secondary_strips=secondary_raster.astype(np.float32),
        foreland_strips=foreland_raster.astype(np.float32),
        domes=np.maximum(interior_domes, foreland_massifs).astype(np.float32),
        foreland_env=foreland_env, thickness=thickness_km, isostasy=isostasy_m,
        mantle=mantle_m, hotspot=hotspot_m, rift=rift_m,
    )

    int_dome_recs = [d for d in dome_recs if d["role"] == "interior_dome"]
    for_massif_recs = [d for d in dome_recs if d["role"] == "foreland_massif"]
    summary = dict(
        algorithm="pyramid-p2-irregular-orogen-v1",
        network_identity=meta["identity"],
        plate_grid=dict(meta["plate_grid"], shape_zx=list(map(int, meta["plate_grid"]["shape_zx"]))),
        belt_count=len(net["belt_class"]),
        fast_subduction_ids=list(map(int, net.get("fast_subduction_belt_ids", []))),
        basin_uplift_share=float(basin_uplift_share),
        crust_interpolation="bicubic (order=3) on 30 km anti-staircase smoothed 24 km excess thickness + fractal warp",
        crust_transition_km=[CRUST_BASE_KM, CRUST_BASE_KM + CRUST_TRANSITION_KM],
        foreland_width_km_range=[30.0, 80.0],
        land_primary_strip_fraction=float(np.mean(primary_strips[land] > 0.05)),
        land_secondary_strip_fraction=float(np.mean(secondary_raster[land] > 0.05)),
        land_foreland_strip_fraction=float(np.mean(foreland_raster[land] > 0.05)),
        land_foreland_env_fraction=float(np.mean(foreland_env[land] > 0.05)),
        land_dome_fraction=float(np.mean((interior_domes[land] > 0.05) | (foreland_massifs[land] > 0.05))),
        thickened_land_fraction=float(np.mean(thick_weight[land] > 0.05)),
        crust_thickness_percentiles_km=np.percentile(thickness_km[land], [50, 90, 99]).tolist(),
        crust_isostasy_p95_m=float(np.percentile(isostasy_m[land], 95)),
        interior_mantle_max_m=float(mantle_m[land].max()),
        interior_hotspot_max_m=float(hotspot_m[land].max()),
        region_rift_min_m=float(rift_m[land].min()),
        feature_stats=dict(
            main_strips=_summarize_group(main_recs, ("width_km", "center_spacing_km", "sampled_span_km", "taper_km", "strike_deviation_deg")),
            splay_strips=_summarize_group(splay_recs, ("width_km", "sampled_span_km", "taper_km", "strike_deviation_deg")),
            secondary_strips=_summarize_group(secondary_recs, ("width_km", "center_spacing_km", "sampled_span_km", "taper_km", "strike_deviation_deg", "amplitude")),
            foreland_strips=_summarize_group(foreland_recs, ("width_km", "center_spacing_km", "sampled_span_km", "taper_km", "strike_deviation_deg", "amplitude")),
            interior_domes=_summarize_group(int_dome_recs, ("diameter_km", "aspect_ratio")),
            foreland_massifs=_summarize_group(for_massif_recs, ("diameter_km", "aspect_ratio")),
        ),
        main_strip_records=main_recs,
    )
    return out, summary


def lowpass_land(values, land, dx):
    weight = gaussian_filter(land.astype(np.float32), SIGMA_M / dx, mode="nearest")
    numerator = gaussian_filter(np.where(land, values, 0.0).astype(np.float32), SIGMA_M / dx, mode="nearest")
    return numerator / np.maximum(weight, 1e-7)


def isostatic_feedback(uplift, target, bed, land, dx, *, h0_m=FEEDBACK_H0_M, damping=FEEDBACK_DAMPING):
    """Rule 8: log-space damped ratio; clip to [ln 0.5, ln 2] BEFORE 100 km Gaussian low-pass, then exp."""
    low_target = lowpass_land(target, land, dx)
    low_bed = lowpass_land(bed, land, dx)
    residual = low_bed[land] - low_target[land]
    log_ratio = np.zeros(bed.shape, dtype=np.float32)
    num = np.maximum(low_target[land] + h0_m, 1.0)
    den = np.maximum(low_bed[land] + h0_m, 1.0)
    log_ratio[land] = damping * np.log(num / den)
    np.clip(log_ratio, FEEDBACK_LOG_MIN, FEEDBACK_LOG_MAX, out=log_ratio)
    log_ratio_low = lowpass_land(log_ratio, land, dx)
    multiplier = np.where(land, np.exp(log_ratio_low), 1.0).astype(np.float32)
    corrected = (uplift * multiplier).astype(np.float32)
    metrics = dict(
        rms_m=float(np.sqrt(np.mean(residual**2))),
        median_error_m=float(np.median(residual)),
        p90_absolute_error_m=float(np.percentile(np.abs(residual), 90)),
        relative_rms=float(np.sqrt(np.mean(residual**2)) / np.sqrt(np.mean(low_target[land]**2))),
        multiplier_p10_p50_p90=np.percentile(multiplier[land], [10, 50, 90]).tolist(),
        multiplier_min_max=[float(multiplier[land].min()), float(multiplier[land].max())],
        h0_m=float(h0_m),
        damping=float(damping),
        log_clip_bounds=[FEEDBACK_LOG_MIN, FEEDBACK_LOG_MAX],
    )
    return corrected, metrics
