"""Write interoperable height data, vector contours and an offline raster viewer."""

from base64 import b64encode
import json
from pathlib import Path

from matplotlib import colormaps
from matplotlib.backends.backend_agg import FigureCanvasAgg
from matplotlib.colors import LightSource, LinearSegmentedColormap
from matplotlib.figure import Figure
import numpy as np
from PIL import Image, ImageDraw
from scipy.ndimage import zoom

from .region_tiles import slope_degrees
from .region_water import MONTH_DAYS


def export_height(out, window, bed):
    x0, _, _, z1 = window.cell_bounds_m
    header = (f'ncols {bed.shape[1]}\nnrows {bed.shape[0]}\nxllcorner {x0}\nyllcorner {-z1}\n'
              f'cellsize {window.spacing_m}\nNODATA_value -99999')
    np.savetxt(out / 'elevation.asc', bed, fmt='%.9g', header=header, comments='')
    low, high = float(bed.min()), float(bed.max())
    step = (high - low) / 65535 or 1.
    code = np.rint((bed.astype(float) - low) / step).astype(np.uint16)
    Image.fromarray(code).save(out / 'height-16.png')
    with Image.open(out / 'height-16.png') as decoded:
        error = float(np.max(np.abs(np.asarray(decoded) * step + low - bed)))
    grid = np.loadtxt(out / 'elevation.asc', skiprows=6, dtype=np.float32, ndmin=2)
    if not np.array_equal(grid, bed) or not error <= step / 2 + 1e-9:
        raise RuntimeError('Height export did not round-trip within the encoding precision')
    legend = dict(origin_m=window.first_xz_m, shape_zx=bed.shape, spacing_m=window.spacing_m,
                  offset_m=low, meters_per_code=step, maximum_round_trip_error_m=error,
                  axes='x east, z south; ASCII GIS y = -z; no geographic CRS assigned')
    (out / 'height-16.json').write_text(json.dumps(legend, indent=2), encoding='utf-8')
    return legend


def export_contours(path, window, bed):
    figure = Figure(figsize=(8, 8), layout='constrained')
    FigureCanvasAgg(figure)
    axis = figure.subplots()
    axis.set(xlabel='x (m, east)', ylabel='z (m, south)', aspect='equal')
    axis.invert_yaxis()
    count = 0
    if np.ptp(bed) > 0:
        contours = axis.contour(window.x_centers_m, window.z_centers_m, bed,
                                levels=12, linewidths=0.8, colors='#374d43')
        axis.clabel(contours, fontsize=7, fmt='%d m')
        count = sum(len(segment) >= 2 for level in contours.allsegs for segment in level)
    figure.savefig(path, format='svg')
    return count


def export_maps(out, window, bed, land, lakes, area, receiver, water, routing, *, node_positions=None, view=None,
                seam_col=None):
    legend = export_height(out, window, bed)
    count = export_contours(out / 'contours.svg', window, bed)
    scale = max(1, min(4, 1536 // max(bed.shape)))
    rendered_bed = zoom(bed, scale, order=1, mode='nearest', grid_mode=True) if scale > 1 else bed
    rendered_land = land.repeat(scale, axis=0).repeat(scale, axis=1)
    high = max(1., float(np.percentile(bed[land], 99.5))) if land.any() else 1.
    colors = LinearSegmentedColormap.from_list('relief', ['#577969', '#789472', '#aba575', '#aa8c66', '#e5ddd0'])
    spacing = window.spacing_m / scale
    shaded = LightSource(315, 45).shade(np.maximum(rendered_bed, 0), colors, blend_mode='soft', vmin=0, vmax=high,
                                       dx=spacing, dy=spacing, vert_exag=1.15)
    relief = np.rint(shaded[..., :3] * 255).astype(np.uint8)
    sea_colors = LinearSegmentedColormap.from_list('sea', ['#a7c9c2', '#74a6a8', '#527d94', '#365973'])
    sea = np.clip(np.sqrt(np.maximum(-rendered_bed, 0) / 2200), 0, 1)
    relief[~rendered_land] = sea_colors(sea[~rendered_land], bytes=True)[..., :3]
    view = window if view is None else view
    rows, columns = view.slices_within(window)
    render_box = (columns.start * scale, rows.start * scale, columns.stop * scale, rows.stop * scale)
    Image.fromarray(relief).crop(render_box).save(out / 'relief.png')
    water_image = Image.fromarray(relief.copy())
    wet = np.zeros_like(land)
    labeled = lakes > 0
    wet[labeled] = bed[labeled] < water['lake_stage_m'][-1, lakes[labeled] - 1]
    draw = ImageDraw.Draw(water_image)
    cols = bed.shape[1]
    x0, z0, _, _ = window.cell_bounds_m
    if node_positions is None:
        X, Z = np.meshgrid(window.x_centers_m, window.z_centers_m)
        node_positions = X.ravel(), Z.ravel()
    node_x, node_z = node_positions

    def pixel(index):
        return int((node_x[index] - x0) / spacing), int((node_z[index] - z0) / spacing)

    area_cells = area.ravel() / window.spacing_m**2
    for donor in np.flatnonzero((area_cells >= 24) & land.ravel() & (receiver >= 0)):
        target = receiver[donor]
        width = min(scale, max(1, int(np.log2(area_cells[donor] / 24)) + 1))
        draw.line((pixel(donor), pixel(target)), fill='#346888', width=width)
    for row, col in np.argwhere(wet):
        draw.rectangle((int(col * scale), int(row * scale), int((col + 1) * scale - 1), int((row + 1) * scale - 1)),
                       fill='#4c9db5')
    if routing['main_donor'] is not None:
        first, second = routing['main_donor'], routing['main_receiver']
        draw.line((pixel(first), pixel(second)), fill='#ffe196', width=max(1, scale // 2))
    water_image.crop(render_box).save(out / 'rivers-lakes.png')

    rain = water['annual_rain_mm']
    minimum, maximum = float(rain.min()), float(rain.max())
    image = colormaps['viridis']((rain - minimum) / (maximum - minimum or 1.), bytes=True)[..., :3].copy()
    image[~land] = (143, 177, 185)
    Image.fromarray(image[rows, columns]).save(out / 'annual-rain.png')
    slope = slope_degrees(bed, window.spacing_m)
    discharge = np.average(water['monthly_discharge_m3_s'], axis=0, weights=MONTH_DAYS).ravel()
    target = water['hydraulic_receiver'].ravel().copy()
    inactive = target == -2
    target[inactive] = water['representative'].ravel()[inactive]
    discharge[inactive] = discharge[target[inactive]]
    layers = {label: 'data:image/png;base64,' + b64encode((out / name).read_bytes()).decode('ascii')
              for label, name in (('地形', 'relief.png'), ('河流与湖泊', 'rivers-lakes.png'), ('年降水', 'annual-rain.png'))}
    sub = rows, columns
    data = dict(origin=view.first_xz_m, shape=view.shape, spacing=window.spacing_m, layers=layers,
                height=bed[sub].round(2).ravel().tolist(), slope=slope[sub].round(2).ravel().tolist(),
                discharge=discharge.reshape(window.shape)[sub].round(4).ravel().tolist(), rain=rain[sub].round(1).ravel().tolist(),
                receiver=target.reshape(window.shape)[sub].ravel().tolist(), wet=wet[sub].ravel().tolist(),
                land=land[sub].ravel().tolist(), lake=(lakes[sub] > 0).ravel().tolist(), receiver_cols=cols,
                receiver_origin=window.first_xz_m,
                split_column=seam_col - view.col_start if seam_col is not None and view.col_start < seam_col < view.col_stop else None)
    template = Path(__file__).with_name('region_preview.html').read_text(encoding='utf-8')
    (out / 'preview.html').write_text(template.replace('__REGION_DATA__', json.dumps(data, ensure_ascii=False,
                                                                                     allow_nan=False)), encoding='utf-8')
    return dict(height=legend, contour_lines=count, wet_lake_cells=int(wet.sum()), relief_pixels_per_cell=scale,
                map_bounds_m=view.cell_bounds_m,
                map_layers=list(layers), rain_range_mm=(minimum, maximum))
