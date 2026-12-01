"""Evaluate optional Terrain Diffusion detail within one registered procedural patch."""

import argparse
import json
from math import comb
from pathlib import Path
import time

import numpy as np
from scipy.ndimage import binary_erosion, distance_transform_edt, gaussian_filter

from .region_demo import write_json
from .pyramid_tile_grid import GridWindow, intersection_mean


def pchip_slopes(values):
    """Derivatives of a unit-spaced PCHIP given its interval secants."""
    if values.shape[-1] == 1:
        return np.repeat(values, 2, axis=-1)
    slopes = np.zeros((values.shape[0], values.shape[1] + 1))
    left, right = values[:, :-1], values[:, 1:]
    small = np.minimum(np.abs(left), np.abs(right))
    large = np.maximum(np.abs(left), np.abs(right))
    relative = np.divide(small, large, out=np.zeros_like(small), where=large > 0)
    same_sign = np.sign(left) == np.sign(right)
    slopes[:, 1:-1] = np.where(same_sign, np.sign(left) * small * (2 / (1 + relative)), 0.)
    for edge, first, neighbor in ((0, values[:, 0], values[:, 1]), (-1, values[:, -1], values[:, -2])):
        direction = np.sign(first)
        estimate = 1.5 * first - 0.5 * neighbor
        slopes[:, edge] = direction * np.clip(estimate * direction, 0., 3 * np.abs(first))
    return slopes


def refine_integral(values, start, stop, ratio):
    values = np.asarray(values, dtype=float)
    slopes = pchip_slopes(values)
    magnitudes = np.abs(values)
    limit = np.column_stack((magnitudes[:, 0], np.minimum(magnitudes[:, :-1], magnitudes[:, 1:]), magnitudes[:, -1]))
    slopes = np.clip(slopes, -1.25 * limit, 1.25 * limit)
    # A slope and curvature are shared at each knot. Limit both so the
    # quartic height stays on its parent's side of the waterline.
    allowance = np.minimum(np.abs(slopes), np.maximum(0., 2.5 * limit - 2 * np.abs(slopes)))
    curvature = np.zeros_like(slopes)
    curvature[:, 1:-1] = np.clip(values[:, 1:] - values[:, :-1], -4 * allowance[:, 1:-1], 4 * allowance[:, 1:-1])
    cells = values[:, start:stop]
    left = slopes[:, start:stop]
    right = slopes[:, start + 1:stop + 1]
    outer = (left, left + curvature[:, start:stop] / 4, right - curvature[:, start + 1:stop + 1] / 4, right)
    controls = [np.divide(edge, cells, out=np.zeros_like(cells), where=cells != 0) for edge in outer]
    # All five Bernstein terms have the same integral. The center control
    # makes the mean one, before restoring the signed parent elevation.
    controls.insert(2, np.maximum(0., 5 - sum(controls)))
    centers = (np.arange(ratio) + 0.5) / ratio
    offset = np.sqrt(3 / 5)
    points = centers[:, None] + np.array([-offset, 0., offset]) / (2 * ratio)
    quadrature = np.array([5., 8., 5.]) / 18
    average = sum(control[..., None] * ((comb(4, degree) * points**degree * (1 - points)**(4 - degree)) @ quadrature)
                  for degree, control in enumerate(controls))
    return (cells[..., None] * average).reshape(values.shape[0], (stop - start) * ratio)


def procedural_reference(bed, ratio, subset=None):
    """Subdivide parent integrals with one sign-preserving, patch-independent fit."""
    rows, cols = subset if subset is not None else (slice(None), slice(None))
    z0, z1, z_step = rows.indices(bed.shape[0])
    x0, x1, x_step = cols.indices(bed.shape[1])
    if z_step != 1 or x_step != 1:
        raise ValueError('Reference subsets require contiguous row and column slices')
    along_x = refine_integral(bed, x0, max(x0, x1), ratio)
    return refine_integral(along_x.T, z0, max(z0, z1), ratio).T


def grid_line_step_p95(surface, ratio):
    vertical = np.abs(np.diff(surface, axis=0))[ratio - 1::ratio]
    horizontal = np.abs(np.diff(surface, axis=1))[:, ratio - 1::ratio]
    edges = np.r_[vertical.ravel(), horizontal.ravel()]
    return float(np.percentile(edges, 95)) if edges.size else 0.


def certify_candidate(raw, bed, land, locked, maximum_detail_m=120., *, reference=None, parent_spacing_m=960.):
    """Project model high frequencies onto the parent grid and enforce unchanged coarse means."""
    raw = np.asarray(raw, dtype=float)
    if raw.ndim != 2 or raw.shape[0] != raw.shape[1] or raw.shape[0] % bed.shape[0] or not np.isfinite(raw).all():
        raise ValueError('Candidate must be a finite square raster aligned to the parent patch')
    ratio = raw.shape[0] // bed.shape[0]
    if ratio < 2 or bed.shape[0] != bed.shape[1] or bed.shape != land.shape or bed.shape != locked.shape:
        raise ValueError('Candidate and parent need one integer refinement ratio and matching masks')
    if not np.isfinite(maximum_detail_m) or maximum_detail_m <= 0:
        raise ValueError('Maximum detail must be positive and finite')
    if not np.isfinite(parent_spacing_m) or parent_spacing_m <= 0:
        raise ValueError('Parent spacing must be positive and finite')
    source = raw.reshape(bed.shape[0], ratio, bed.shape[1], ratio)
    raw_mean = source.mean(axis=(1, 3))
    reference = procedural_reference(bed, ratio) if reference is None else reference
    if reference.shape != raw.shape or not np.isfinite(reference).all():
        raise ValueError('Reference must be finite and match the model grid')
    grade = np.hypot(*np.gradient(reference, parent_spacing_m / ratio)).reshape(source.shape).mean(axis=(1, 3))
    # Use locally resolved texture from the model. Broad terrain comes from
    # the parent, and subdued slopes receive less contrast than rugged slopes.
    local = (raw - gaussian_filter(raw, ratio * 0.265625, mode='reflect')).reshape(source.shape)
    rms = np.sqrt((local**2).mean(axis=(1, 3)))
    target = np.interp(grade, [0.075, 0.34], [5., 34.])
    gain = np.clip(target / np.maximum(0.8, rms), 1., 15.)
    gain = gaussian_filter(gain.repeat(ratio, axis=0).repeat(ratio, axis=1), ratio / 4, mode='nearest')
    half_limit = maximum_detail_m / 2
    protected = locked | ~land | (bed <= maximum_detail_m)
    pinned = protected.repeat(ratio, axis=0).repeat(ratio, axis=1)
    detail = half_limit * np.tanh(local.reshape(raw.shape) * gain / half_limit)
    if pinned.any():
        transition = np.clip((distance_transform_edt(~pinned) - 0.5) / (ratio * 6 / 32), 0., 1.)
        detail *= transition**2 * (3 - 2 * transition)
    # A continuous mean correction leaves model features intact across adjoining
    # editable cells, and vanishes everywhere in a pinned cell.
    detail -= procedural_reference(detail.reshape(source.shape).mean(axis=(1, 3)), ratio)
    peak = float(np.max(np.abs(detail), initial=0))
    scale = min(1., maximum_detail_m / peak) if peak > 0 else 1.
    descending = detail < 0
    if descending.any():
        scale = min(scale, float(np.min(0.99 * np.maximum(reference[descending], 0.) / -detail[descending])))
    corrected = (reference + detail * scale).astype(np.float32)
    reference = reference.astype(np.float32)
    fine_land = land.repeat(ratio, axis=0).repeat(ratio, axis=1)
    max_detail = float(np.max(np.abs(corrected - reference)))
    coarse_error = float(np.max(np.abs(corrected.astype(float).reshape(source.shape).mean(axis=(1, 3)) - bed)))
    locked_error = int(np.count_nonzero(corrected[pinned] != reference[pinned]))
    waterline_changes = int(np.count_nonzero((corrected > 0) != (reference > 0)))
    ocean_above_datum = int(np.count_nonzero((corrected > 0) & ~fine_land))
    report = dict(raw_parent_rmse_m=float(np.sqrt(np.mean((raw_mean - bed)**2))),
                  parent_mean_max_error_m=coarse_error, maximum_applied_detail_m=max_detail,
                  applied_detail_rmse_m=float(np.sqrt(np.mean((corrected.astype(float) - reference)**2))),
                  parent_grid_line_step_p95_m=grid_line_step_p95(corrected, ratio),
                  raw_elevation_range_m=[float(raw.min()), float(raw.max())],
                  locked_cells_changed=locked_error, waterline_changed_cells=waterline_changes,
                  ocean_cells_above_datum=ocean_above_datum,
                  land_cells_below_datum=int(np.count_nonzero((corrected < 0) & fine_land)),
                  modified_cells=int(np.count_nonzero(corrected != reference)),
                  passed=coarse_error <= 0.001 and max_detail <= maximum_detail_m + 0.001
                  and locked_error == waterline_changes == ocean_above_datum == 0)
    return corrected, fine_land, report


def parent_conditioning(bed, origin_m, spacing_m, seed):
    """Make signed-metre conditioning cells with complete coverage of the parent."""
    from diffusion.geography import make_geographic_map_factory

    col, row = np.rint(np.asarray(origin_m) / spacing_m - 0.5).astype(int)
    source = GridWindow(spacing_m, col, row, col + bed.shape[1], row + bed.shape[0])
    if not np.array_equal(source.first_xz_m, origin_m):
        raise ValueError('Parent must be registered on the absolute cell-centred grid')
    x0, z0, x1, z1 = source.cell_bounds_m
    step = 7_680
    coarse = GridWindow(step, -(-x0 // step), -(-z0 // step), x1 // step, z1 // step)
    elevations = intersection_mean(np.asarray(bed, dtype=float), source, coarse)
    factory = make_geographic_map_factory(seed=seed)
    synthetic = factory.sample_raw(coarse.col_start, coarse.row_start, coarse.col_stop, coarse.row_stop)[0]
    rz, rx = np.indices(coarse.shape)
    distance = np.minimum(np.minimum(rz, coarse.shape[0] - 1 - rz), np.minimum(rx, coarse.shape[1] - 1 - rx))
    weight = np.minimum(1., distance / 2.)
    return dict(origin=np.array([coarse.row_start, coarse.col_start]),
                elevation=(synthetic * (1. - weight) + elevations * weight).astype(np.float32))


def model_candidate(model_dir, seed, origin_native, count, spacing, device, *, threads=None, conditioning=None):
    from diffusion.backend import TerrainDiffusionBackend
    from diffusion.config import GenerationConfig
    from diffusion.paths import ROOT, inside

    if not (ROOT / 'runtime/upstream.json').is_file():
        raise ValueError('Terrain Diffusion upstream is unavailable: runtime/upstream.json is missing')
    manifest = inside(model_dir) / 'manifest.json'
    if not manifest.is_file():
        raise ValueError('Terrain Diffusion model manifest is missing in the selected model directory')
    relative = None
    if conditioning is not None:
        import hashlib
        import io
        from terrain_pipeline.common_infra import publish_bytes

        buffer = io.BytesIO()
        np.savez_compressed(buffer, **conditioning)
        content = buffer.getvalue()
        relative = 'runtime/region-conditions/' + hashlib.sha256(content).hexdigest() + '.npz'
        target = inside(relative)
        target.parent.mkdir(parents=True, exist_ok=True)
        if not target.exists():
            try:
                publish_bytes(target, content)
            except FileExistsError:
                pass  # A concurrent run already published this same content hash.
    backend = TerrainDiffusionBackend(GenerationConfig(model_dir=model_dir, device=device, conditions=relative))
    started = time.perf_counter()
    try:
        if threads is not None:
            import torch

            backend.load()
            torch.set_num_threads(threads)
        elevation, _, meta = backend.generate(seed, *(int(v) for v in origin_native), count)
    finally:
        backend.close()
    if meta['native_resolution_m'] != spacing or elevation.shape != (count, count):
        raise ValueError('Upstream model returned a different resolution or extent')
    provenance = json.loads(manifest.read_text(encoding='utf-8'))
    return elevation, dict(meta, device=device, elapsed_s=time.perf_counter() - started,
                           checkpoint_revision=provenance.get('revision'), parent_conditioned=relative is not None)


def save_comparison(path, raw, detail, bed, spacing, *, reference=None):
    from matplotlib.backends.backend_agg import FigureCanvasAgg
    from matplotlib.colors import LightSource
    from matplotlib.figure import Figure

    ratio = raw.shape[0] // bed.shape[0]
    reference = procedural_reference(bed, ratio) if reference is None else reference
    figure = Figure(figsize=(11, 4), layout='constrained')
    FigureCanvasAgg(figure)
    east, north, up = LightSource(315, 40).direction
    for axis, label, array in zip(figure.subplots(1, 3),
                                  ('Procedural reference', 'Raw Terrain Diffusion', 'Constrained detail'),
                                  (reference, raw, detail)):
        dz, dx = np.gradient(np.asarray(array, dtype=float), -spacing, spacing)
        relief = np.clip((-dx * east - dz * north + up) / np.sqrt(dx**2 + dz**2 + 1), 0, 1)
        axis.imshow(relief, cmap='gray', vmin=0, vmax=1)
        axis.set_title(label)
        axis.set_axis_off()
    figure.savefig(path, dpi=150)


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--parent', required=True, type=Path, help='region.npz from region_demo')
    source = parser.add_mutually_exclusive_group(required=True)
    source.add_argument('--candidate', type=Path, help='Aligned square .npy proposal in metres')
    source.add_argument('--model-dir', help='Local model directory relative to the diffusion workspace')
    parser.add_argument('--out', required=True, type=Path)
    parser.add_argument('--col-offset', type=int, required=True)
    parser.add_argument('--row-offset', type=int, required=True)
    parser.add_argument('--parent-cells', default=4, type=int)
    parser.add_argument('--native-spacing-m', default=30, type=int)
    parser.add_argument('--device', choices=('cpu', 'cuda'), default='cuda')
    parser.add_argument('--threads', type=int, help='Override CPU worker threads during inference')
    parser.add_argument('--png', action='store_true', help='Write a comparison of raw and constrained terrain')
    parser.add_argument('--condition-on-parent', action='store_true', help='Supply parent elevation at 7680 m to the model')
    args = parser.parse_args(argv)
    cells, x, z, spacing = args.parent_cells, args.col_offset, args.row_offset, args.native_spacing_m
    if args.threads is not None and args.threads < 1:
        parser.error('threads must be positive')
    if args.condition_on_parent and (args.candidate or spacing != 30):
        parser.error('parent conditioning is supported for the 30 m model only')
    with np.load(args.parent, allow_pickle=False) as parent:
        parent_bed = parent['bed_m']
        parent_land = parent['land']
        dx = int(parent['spacing_m'])
        if (cells < 3 or min(x, z) < 0 or z + cells > parent_bed.shape[0] or x + cells > parent_bed.shape[1]
                or spacing < 1 or spacing >= dx or dx % spacing):
            parser.error('patch must fit the parent and have an integer native refinement ratio')
        subset = np.s_[z:z + cells, x:x + cells]
        bed = parent_bed[subset]
        land = parent_land[subset]
        lock = (~binary_erosion(parent_land, structure=np.ones((3, 3), bool))
                | (parent['lake_id'] > 0) | (parent['area_m2'] >= 10 * dx**2))[subset]
        lock[[0, -1], :] = True
        lock[:, [0, -1]] = True
        parent_origin = parent['origin_m']
        origin_edge = parent_origin + (np.array([x, z]) - 0.5) * dx
        seed = int(parent['world_seed'])
    scaled = origin_edge / spacing
    if not np.array_equal(np.rint(scaled), scaled):
        parser.error('patch edge is not aligned to the native model grid')
    count = cells * (dx // spacing)
    if args.out.exists() and (not args.out.is_dir() or any(args.out.iterdir())):
        parser.error('output directory must be new or empty')
    try:
        if args.model_dir:
            conditioning = parent_conditioning(parent_bed, parent_origin, dx, seed) if args.condition_on_parent else None
            raw, meta = model_candidate(args.model_dir, seed, tuple(scaled.astype(int)), count, spacing, args.device,
                                        threads=args.threads, conditioning=conditioning)
        else:
            raw, meta = np.load(args.candidate, allow_pickle=False), {'backend': 'operator-supplied candidate'}
        if raw.shape != (count, count):
            raise ValueError(f'Candidate must have shape {(count, count)}')
        reference = procedural_reference(parent_bed, dx // spacing, subset)
        detail, mask, report = certify_candidate(raw, bed, land, lock, reference=reference, parent_spacing_m=dx)
    except (OSError, ValueError, RuntimeError, ImportError) as error:
        parser.exit(2, f'{error}\n')
    args.out.mkdir(parents=True, exist_ok=True)
    np.savez_compressed(args.out / 'candidate.npz', raw_bed_m=raw, bed_m=detail, land=mask, spacing_m=spacing,
                        origin_m=origin_edge + spacing / 2)
    if args.png:
        save_comparison(args.out / 'comparison.png', raw, detail, bed, spacing, reference=reference)
    write_json(args.out / 'candidate-report.json', dict(report, model=meta, world_seed=seed))
    if not report['passed']:
        parser.exit(1, 'Detail gates failed; see candidate-report.json\n')


if __name__ == '__main__':
    main()
