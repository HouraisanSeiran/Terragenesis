"""Fixed measurement grids for generated beds and real DEM references."""

from __future__ import annotations

from contextlib import ExitStack
from math import ceil, floor
from operator import index
from pathlib import Path
from xml.etree import ElementTree as ET

import numpy as np


def block_mean_grid(elevation_m, factor, *, land_mask=None):
    """Average complete blocks from the first cell edge, ignoring nonfinite bed.

    A block with no valid samples has NaN bed and is not land. A strict
    majority of the valid samples must be land when a land mask is supplied.
    """
    factor = index(factor)
    bed = np.asarray(elevation_m)
    if bed.ndim != 2 or factor < 1 or min(bed.shape) < factor:
        raise ValueError("need a 2D bed with at least one complete block")
    mask = None if land_mask is None else np.asarray(land_mask, dtype=bool)
    if mask is not None and mask.shape != bed.shape:
        raise ValueError("land mask shape must match bed")
    rows, cols = (size // factor for size in bed.shape)

    def blocks(grid):
        return grid[:rows * factor, :cols * factor].reshape(rows, factor, cols, factor)

    source = blocks(bed)
    valid = np.isfinite(source)
    count = valid.sum(axis=(1, 3))
    total = source.sum(axis=(1, 3), where=valid, dtype=np.float64)
    mean = np.full((rows, cols), np.nan, dtype=np.float32)
    np.divide(total, count, where=count > 0, out=mean)
    land = None if mask is None else ((blocks(mask) & valid).sum(axis=(1, 3)) * 2 > count)
    return mean, land


def _srtm_mosaic(paths, tiles):
    """Describe co-registered tiles virtually, then let GDAL average the mosaic."""
    reference = tiles[0]
    dx, dy = reference.transform.a, -reference.transform.e
    west = min(tile.bounds.left for tile in tiles)
    north = max(tile.bounds.top for tile in tiles)
    offsets = []
    for tile in tiles:
        xoff = (tile.bounds.left - west) / dx
        yoff = (north - tile.bounds.top) / dy
        transform = tile.transform
        if (tile.crs != reference.crs or transform.b != 0 or transform.d != 0
                or not np.allclose((transform.a, -transform.e), (dx, dy), rtol=1e-10, atol=0)
                or not np.allclose((xoff, yoff), (round(xoff), round(yoff)), rtol=0, atol=1e-5)):
            raise ValueError("SRTM tiles must share one unrotated source pixel grid")
        offsets.append((round(xoff), round(yoff)))
    width = max(xoff + tile.width for (xoff, _), tile in zip(offsets, tiles))
    height = max(yoff + tile.height for (_, yoff), tile in zip(offsets, tiles))
    vrt = ET.Element("VRTDataset", rasterXSize=str(width), rasterYSize=str(height))
    ET.SubElement(vrt, "SRS").text = reference.crs.to_wkt()
    ET.SubElement(vrt, "GeoTransform").text = f"{west},{dx},0,{north},0,{-dy}"
    for band_number in (1, 2):
        band = ET.SubElement(vrt, "VRTRasterBand", dataType="Float32", band=str(band_number))
        ET.SubElement(band, "NoDataValue").text = "nan"
        for path, tile, (xoff, yoff) in zip(paths, tiles, offsets):
            source = ET.SubElement(band, "ComplexSource")
            ET.SubElement(source, "SourceFilename", relativeToVRT="0").text = path.as_posix()
            ET.SubElement(source, "SourceBand").text = "1"
            size = {"xSize": str(tile.width), "ySize": str(tile.height)}
            ET.SubElement(source, "SrcRect", xOff="0", yOff="0", **size)
            ET.SubElement(source, "DstRect", xOff=str(xoff), yOff=str(yoff), **size)
            if tile.nodata is not None:
                ET.SubElement(source, "NODATA").text = str(tile.nodata)
            if band_number == 2:
                ET.SubElement(source, "LUT").text = "-1:1,0:0,1:1"
    return ET.tostring(vrt, encoding="utf-8")


def read_srtm_grid(paths, spacing_m, *, include_detail=False):
    """Average CIAT SRTM tiles onto one regional equal-area pixel grid.

    The 960 m and 1920 m grids share outer edges on the projected 1920 m lattice. The
    output is north-up, with south-positive z and origin at the first center.
    """
    import rasterio
    from rasterio.io import MemoryFile
    from rasterio.transform import from_origin
    from rasterio.vrt import WarpedVRT
    from rasterio.warp import Resampling, transform_bounds

    if spacing_m not in (960, 1920) and not (spacing_m in (240, 480) and include_detail):
        raise ValueError("measurement grid spacing must be 960 m or 1920 m")
    paths = sorted({Path(path).resolve() for path in paths})
    if not paths:
        raise ValueError("at least one SRTM tile is required")
    with rasterio.Env(GDAL_CACHEMAX=64 * 1024**2), ExitStack() as stack:
        tiles = [stack.enter_context(rasterio.open(path)) for path in paths]
        if any(tile.crs is None or tile.crs.to_epsg() != 4326 or tile.transform.a <= 0
               or tile.transform.e >= 0 for tile in tiles):
            raise ValueError("SRTM tiles must be north-up EPSG:4326 rasters")
        vrt = stack.enter_context(MemoryFile(_srtm_mosaic(paths, tiles), ext=".vrt"))
        source = stack.enter_context(vrt.open())
        west, south, east, north = source.bounds
        lon, lat = (west + east) / 2, (south + north) / 2
        crs = rasterio.crs.CRS.from_proj4(
            f"+proj=laea +lat_0={lat} +lon_0={lon} +datum=WGS84 +units=m +no_defs"
        )
        left, bottom, right, top = transform_bounds(source.crs, crs, *source.bounds, densify_pts=100)
        outer_grid_spacing = 1920
        left, bottom = (floor(value / outer_grid_spacing) * outer_grid_spacing for value in (left, bottom))
        right, top = (ceil(value / outer_grid_spacing) * outer_grid_spacing for value in (right, top))
        grid = stack.enter_context(WarpedVRT(
            source, crs=crs, transform=from_origin(left, top, spacing_m, spacing_m),
            width=int((right - left) / spacing_m), height=int((top - bottom) / spacing_m),
            dtype="float32", nodata=np.nan, resampling=Resampling.average, warp_mem_limit=128,
        ))
        bed = grid.read(1)
        land = (grid.read(2) > 0.5) & np.isfinite(bed)
    return bed, land, {
        "spacing_m": spacing_m,
        "origin_x_m": left + spacing_m / 2,
        "origin_z_m": -top + spacing_m / 2,
        "projected_bounds_m": [left, bottom, right, top],
        "crs": crs.to_wkt(),
        "source_paths": [str(path) for path in paths],
        "land_rule": "strict majority of valid SRTM elevations are nonzero; zero is a water proxy",
        "resampling": "GDAL average of the source mosaic; missing samples excluded",
    }


def _weighted_quantiles(values, weights, quantiles):
    order = np.argsort(values)
    cumulative = np.cumsum(weights[order])
    return values[order[np.searchsorted(cumulative, np.asarray(quantiles) * cumulative[-1])]]


def measure_etopo_global(path):
    """Measure broad hypsometry; each geographic cell is weighted by area."""
    import rasterio

    south, north = -56, 60
    with rasterio.open(path) as source:
        grid = source.transform
        if (source.crs is None or not source.crs.is_geographic or grid.b or grid.d
                or grid.a <= 0 or grid.e >= 0):
            raise ValueError("ETOPO must be a north-up geographic raster")
        row_edges = grid.f + grid.e * np.arange(source.height + 1)
        row_edges = np.sin(np.deg2rad(np.clip(row_edges, south, north)))
        row_weights = row_edges[:-1] - row_edges[1:]
        bed = source.read(1, masked=True)
        source_spacing_deg = [grid.a, -grid.e]
    valid = ~np.ma.getmaskarray(bed) & np.isfinite(bed.data) & (row_weights[:, None] > 0)
    if not valid.any():
        raise ValueError("ETOPO has no valid pixels in the latitude band")
    weights = np.broadcast_to(row_weights[:, None], bed.shape)
    land = valid & (bed.data > 0)
    total_area = weights[valid].sum()
    quantiles = (0.1, 0.5, 0.9)
    land_elevation = None
    if land.any():
        land_elevation = dict(zip(("p10", "p50", "p90"), map(float, _weighted_quantiles(
            bed.data[land], weights[land], quantiles,
        ))))
    return {
        "source_path": str(Path(path).resolve()),
        "latitude_bounds_deg": [south, north],
        "source_spacing_deg": source_spacing_deg,
        "area_weighting": "spherical cell area clipped to latitude bounds",
        "land_rule": "positive bed elevation",
        "land_fraction": float(weights[land].sum() / total_area),
        "land_elevation_m": land_elevation,
        "bed_elevation_m": dict(zip(("p10", "p50", "p90"), map(float, _weighted_quantiles(
            bed.data[valid], weights[valid], quantiles,
        )))),
    }
