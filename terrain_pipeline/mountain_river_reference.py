"""Offline HydroRIVERS climate density and Amazon morphology reference."""

from __future__ import annotations

import argparse
import hashlib
import json
from pathlib import Path

import numpy as np

VERSION = "hydrorivers-climate-reference-v1"
EARTH_RADIUS_KM = 6371.00718  # WGS 84 authalic radius
CLASSES = ("hyper_arid", "arid", "semi_arid", "dry_subhumid", "humid")
P_OVER_PET_BOUNDARIES = (0.05, 0.20, 0.50, 0.65)
DISCHARGE_THRESHOLD_M3_S = 5.0
AMAZON_MOUTH_BOUNDS = (-54.0, -4.0, -46.0, 1.0)
FIELDS = ("HYRIV_ID", "NEXT_DOWN", "MAIN_RIV", "DIS_AV_CMS", "UPLAND_SKM")


def amazon_obidos_width_evidence():
    """Field measurements at one inland main-stem cross section."""
    observations = (
        ("1963-07-16", 2290, 216_000),
        ("1963-11-20/21", 2260, 72_500),
        ("1964-08-09", 2280, 165_000),
    )
    return {
        "source": "USGS Circular 552 (1968), Table 2, p. 5",
        "doi": "https://doi.org/10.3133/cir552",
        "location": "Amazon River at Óbidos, Brazil",
        "interpretation": "Three concurrent field measurements at the inland narrows; "
                          "not a basin-wide distribution or an estuary width.",
        "observations": [
            {"date": date, "width_m": width, "discharge_m3_s": discharge,
             "width_coefficient_m_per_sqrt_m3_s": width / np.sqrt(discharge)}
            for date, width, discharge in observations
        ],
    }


def _identity(path):
    digest = hashlib.sha256()
    with Path(path).open("rb") as stream:
        for block in iter(lambda: stream.read(1024 * 1024), b""):
            digest.update(block)
    return {"path": str(Path(path).resolve()), "sha256": digest.hexdigest()}


def _distance_km(a, b):
    lon1, lat1 = np.radians(a.T)
    lon2, lat2 = np.radians(b.T)
    haversine = np.sin((lat2 - lat1) / 2) ** 2
    haversine += np.cos(lat1) * np.cos(lat2) * np.sin((lon2 - lon1) / 2) ** 2
    return 2 * EARTH_RADIUS_KM * np.arcsin(np.sqrt(np.clip(haversine, 0, 1)))


def _cell_area_km2(transform, height):
    """Area of each longitude/latitude cell in a row on the authalic sphere."""
    edges = np.radians(transform.f + transform.e * np.arange(height + 1))
    return EARTH_RADIUS_KM**2 * np.radians(transform.a) * -np.diff(np.sin(edges))


def _land_shapes(land_shp, continent):
    import shapefile

    with shapefile.Reader(str(land_shp), encoding="utf-8") as reader:
        return [
            item.shape.__geo_interface__
            for item in reader.iterShapeRecords(fields=["CONTINENT"])
            if item.record["CONTINENT"] == continent
        ]


def _climate_classes(dataset, land_shapes, scale):
    from rasterio.features import bounds, rasterize
    from rasterio.windows import Window

    if not land_shapes:
        raise ValueError("continent has no land polygons")
    transform = dataset.transform
    if dataset.crs is None or dataset.crs.to_epsg() != 4326 or transform.a <= 0 or transform.e >= 0 or transform.b or transform.d:
        raise ValueError("aridity raster must use a regular, north-up EPSG:4326 grid")
    left, bottom, right, top = np.asarray([bounds(s) for s in land_shapes]).T
    north = max(dataset.bounds.bottom, min(dataset.bounds.top, top.max()))
    south = max(dataset.bounds.bottom, min(dataset.bounds.top, bottom.min()))
    west = max(dataset.bounds.left, min(dataset.bounds.right, left.min()))
    east = max(dataset.bounds.left, min(dataset.bounds.right, right.max()))
    start_col, start_row = (~transform) @ (west, north)
    end_col, end_row = (~transform) @ (east, south)
    row0, col0 = max(0, int(np.floor(start_row))), max(0, int(np.floor(start_col)))
    height = min(dataset.height, int(np.ceil(end_row))) - row0
    width = min(dataset.width, int(np.ceil(end_col))) - col0
    if min(height, width) <= 0:
        raise ValueError("land polygons do not intersect the aridity raster")

    classes = np.zeros((height, width), np.uint8)
    continent_transform = dataset.window_transform(Window(col0, row0, width, height))
    row_area = _cell_area_km2(continent_transform, height)
    area_km2 = np.zeros(len(CLASSES) + 1)
    for row in range(0, height, 128):
        window = Window(col0, row0 + row, width, min(128, height - row))
        _, window_south, _, window_north = dataset.window_bounds(window)
        local_shapes = [
            shape for shape, shape_bottom, shape_top in zip(land_shapes, bottom, top, strict=True)
            if shape_bottom <= window_north and shape_top >= window_south
        ]
        if not local_shapes:
            continue
        land = rasterize(
            local_shapes, out_shape=(int(window.height), width),
            transform=dataset.window_transform(window), dtype="uint8",
        ).astype(bool)
        values = dataset.read(1, window=window, masked=True)
        valid = land & ~np.ma.getmaskarray(values) & np.isfinite(values.data) & (values.data >= 0)
        tile = classes[row : row + int(window.height)]
        tile[valid] = np.searchsorted(P_OVER_PET_BOUNDARIES, values.data[valid] * scale, side="right") + 1
        for index in range(1, len(CLASSES) + 1):
            area_km2[index] += np.dot(np.count_nonzero(tile == index, axis=1), row_area[row : row + len(tile)])
        area_km2[0] += np.dot(np.count_nonzero(land & ~valid, axis=1), row_area[row : row + len(tile)])
    return classes, continent_transform, area_km2


def _length_by_class(starts, ends, classes, transform):
    """Split line segments at all raster boundaries; index 0 is unclassified."""
    starts = np.asarray(starts)
    ends = np.asarray(ends)
    inverse = ~transform
    offsets = np.array([inverse.c, inverse.f])
    scales = np.array([inverse.a, inverse.e])
    start_pixels = starts * scales + offsets
    end_pixels = ends * scales + offsets
    # Each HydroRIVERS vertex step normally crosses at most one edge per axis.
    # Longer segments use the same calculation in pieces bounded to one pixel.
    pieces = np.maximum(1, np.ceil(np.max(np.abs(end_pixels - start_pixels), axis=1)).astype(int))
    if np.any(pieces > 1):
        runs = np.repeat(np.arange(len(starts)), pieces)
        steps = np.arange(len(runs)) - np.repeat(np.cumsum(pieces) - pieces, pieces)
        vectors = (ends - starts)[runs] / pieces[runs, None]
        starts = starts[runs] + vectors * steps[:, None]
        ends = starts + vectors
        start_pixels = starts * scales + offsets
        end_pixels = ends * scales + offsets

    delta = end_pixels - start_pixels
    first_grid_edge = np.floor(np.minimum(start_pixels, end_pixels)) + 1
    fractions = np.ones_like(delta)
    np.divide(first_grid_edge - start_pixels, delta, out=fractions, where=delta != 0)
    fractions[(fractions < 0) | (fractions > 1)] = 1
    fractions.sort(axis=1)
    stops = np.column_stack((np.zeros(len(starts)), fractions, np.ones(len(starts))))
    span = np.diff(stops, axis=1)
    mid = (stops[:, :-1] + stops[:, 1:]) / 2
    cells = np.floor(start_pixels[:, None, :] + mid[:, :, None] * delta[:, None, :]).astype(int)
    cols, rows = cells.transpose(2, 0, 1)
    valid = (rows >= 0) & (rows < classes.shape[0]) & (cols >= 0) & (cols < classes.shape[1])
    indices = np.zeros(rows.shape, np.uint8)
    indices[valid] = classes[rows[valid], cols[valid]]
    weights = span * _distance_km(starts, ends)[:, None]
    return np.bincount(indices.ravel(), weights=weights.ravel(), minlength=len(CLASSES) + 1)


def _shape_lines(shape):
    if shape.shapeType != 3 or not shape.parts or len(shape.points) < 2:
        raise ValueError(f"expected HydroRIVERS PolyLine at record {shape.oid}")
    points = np.asarray(shape.points)
    return tuple(np.split(points, shape.parts[1:]))


def _amazon_network(reader):
    """Select the dominant terminal lower-Amazon reach and trace principal stem upstream."""
    west, south, east, north = AMAZON_MOUTH_BOUNDS
    candidates = []
    for row in reader.iterRecords(fields=["NEXT_DOWN", "DIS_AV_CMS", "UPLAND_SKM", "HYRIV_ID", "MAIN_RIV"]):
        if row["NEXT_DOWN"] or row["DIS_AV_CMS"] < 50_000:
            continue
        xmin, ymin, xmax, ymax = reader.shape(row.oid).bbox
        if xmin <= east and xmax >= west and ymin <= north and ymax >= south:
            candidates.append(row)
    if not candidates:
        raise ValueError("no HydroRIVERS Amazon-scale terminal reach in the expected mouth window")
    outlet = max(candidates, key=lambda row: (row["UPLAND_SKM"], row["HYRIV_ID"]))
    main_id = outlet["MAIN_RIV"]
    top_upstream = {}
    for row in reader.iterRecords(fields=["MAIN_RIV", "HYRIV_ID", "NEXT_DOWN", "UPLAND_SKM"]):
        downstream = row["NEXT_DOWN"]
        if row["MAIN_RIV"] != main_id or not downstream:
            continue
        key = (row["UPLAND_SKM"], row["HYRIV_ID"])
        if downstream not in top_upstream or key > top_upstream[downstream]:
            top_upstream[downstream] = key
    stem = {outlet["HYRIV_ID"]}
    reach_id = outlet["HYRIV_ID"]
    while reach_id in top_upstream:
        reach_id = top_upstream[reach_id][1]
        if reach_id in stem:
            raise ValueError("cycle in Amazon main stem")
        stem.add(reach_id)
    return outlet, stem


def _scan_rivers(shp, classes, transform, *, amazon=False):
    import shapefile
    from rasterio.crs import CRS

    if CRS.from_wkt(Path(shp).with_suffix(".prj").read_text(encoding="utf-8")).to_epsg() != 4326:
        raise ValueError("HydroRIVERS must be in EPSG:4326")

    length_km = np.zeros(len(CLASSES) + 1)
    starts, ends = [], []
    segment_count = 0
    reach_count = 0
    sinuosity = []
    with shapefile.Reader(str(shp)) as reader:
        if amazon:
            outlet, mainstem = _amazon_network(reader)
        for row in reader.iterRecords(fields=["DIS_AV_CMS", "MAIN_RIV", "HYRIV_ID"]):
            if row["DIS_AV_CMS"] < DISCHARGE_THRESHOLD_M3_S:
                continue
            reach_count += 1
            lines = _shape_lines(reader.shape(row.oid))
            for line in lines:
                starts.append(line[:-1])
                ends.append(line[1:])
                segment_count += len(line) - 1
            if segment_count >= 64_000:
                length_km += _length_by_class(np.concatenate(starts), np.concatenate(ends), classes, transform)
                starts, ends, segment_count = [], [], 0
            if not amazon or row["MAIN_RIV"] != outlet["MAIN_RIV"] or row["HYRIV_ID"] in mainstem:
                continue
            if len(lines) == 1:
                line = lines[0]
                chord_km = _distance_km(line[:1], line[-1:])[0]
                if chord_km > 0:
                    path_km = _distance_km(line[:-1], line[1:]).sum()
                    sinuosity.append(max(1.0, path_km / chord_km))
        if starts:
            length_km += _length_by_class(np.concatenate(starts), np.concatenate(ends), classes, transform)
    result = {"qualifying_reach_count": reach_count, "unclassified_length_km": float(length_km[0])}
    if amazon:
        if not sinuosity:
            raise ValueError("no Amazon tributary reaches with nonzero chord")
        p10, median, p90 = np.percentile(sinuosity, [10, 50, 90])
        result["amazon"] = {
            "outlet": {
                "hyriv_id": outlet["HYRIV_ID"],
                "main_riv": outlet["MAIN_RIV"],
                "discharge_m3_s": outlet["DIS_AV_CMS"],
                "upstream_area_km2": outlet["UPLAND_SKM"],
                "source": "HydroRIVERS v1.0 DIS_AV_CMS, downscaled WaterGAP 1971–2000 mean; "
                          "dominant modeled terminal reach, not a sum over distributaries",
            },
            "mainstem_reach_count": len(mainstem),
            "tributary_sinuosity": {"count": len(sinuosity), "p10": p10, "median": median, "p90": p90},
        }
    return result, length_km


def _density_rows(area, length):
    return {
        name: {
            "classified_land_area_km2": float(area[i]),
            "qualifying_river_length_km": float(length[i]),
            "drainage_density_km_per_km2": float(length[i] / area[i]) if area[i] else None,
        }
        for i, name in enumerate(CLASSES, start=1)
    }


def measure_hydrorivers_reference(
    *, south_america_shp, africa_shp, aridity_tif, land_shp, aridity_source, aridity_scale=1.0,
    published_width_evidence=None,
):
    """Return JSON-compatible statistics; AI is annual P/PET after scale is applied."""
    import rasterio

    if not np.isfinite(aridity_scale) or aridity_scale <= 0:
        raise ValueError("aridity scale must be positive and finite")
    report = {
        "version": VERSION,
        "discharge_threshold_m3_s": DISCHARGE_THRESHOLD_M3_S,
        "aridity": {"source": aridity_source, "definition": "annual precipitation / annual potential ET",
                    "scale_multiplier": aridity_scale, "class_boundaries": P_OVER_PET_BOUNDARIES,
                    "class_edge_convention": "lower inclusive and upper exclusive"},
        "methods": {
            "density": "sum of HydroRIVERS centerline length split at pixel boundaries / classified continental land area",
            "land_area": "Natural Earth land polygon pixel-center mask; authalic cell area; excludes climate nodata",
            "tributary_sinuosity": "unweighted per-reach centerline length / endpoint distance, Q >= 5 m3/s; "
                                   "excludes main stem (largest immediate upstream area at every junction), "
                                   "multipart and zero-chord reaches; centerlines derived from 15 arc-second DEM",
        },
        "continents": {},
        "sources": {"aridity": _identity(aridity_tif), "aridity_land": _identity(land_shp),
                    "aridity_land_dbf": _identity(Path(land_shp).with_suffix(".dbf"))},
    }
    total_area = np.zeros(len(CLASSES) + 1)
    total_length = np.zeros(len(CLASSES) + 1)
    with rasterio.Env(GDAL_CACHEMAX=32 * 1024 * 1024), rasterio.open(aridity_tif) as dataset:
        report["aridity"]["raster_spacing_arcminutes"] = [dataset.transform.a * 60, -dataset.transform.e * 60]
        report["aridity"]["raster_tags"] = dataset.tags()
        for continent, shp in (("South America", south_america_shp), ("Africa", africa_shp)):
            source_key = continent.lower().replace(" ", "_")
            report["sources"][source_key] = {
                ext: _identity(Path(shp).with_suffix(f".{ext}")) for ext in ("shp", "shx", "dbf", "prj")
            }
            classes, transform, area = _climate_classes(dataset, _land_shapes(land_shp, continent), aridity_scale)
            result, length = _scan_rivers(shp, classes, transform, amazon=continent == "South America")
            del classes
            if "amazon" in result:
                report["amazon"] = result.pop("amazon")
                report["amazon"]["published_mainstem_width"] = (
                    amazon_obidos_width_evidence() if published_width_evidence is None else published_width_evidence
                )
            result["density_by_aridity"] = _density_rows(area, length)
            result["unclassified_land_area_km2"] = float(area[0])
            report["continents"][source_key] = result
            total_area += area
            total_length += length
    report["combined_density_by_aridity"] = _density_rows(total_area, total_length)
    return report


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--south-america-shp", type=Path, required=True)
    parser.add_argument("--africa-shp", type=Path, required=True)
    parser.add_argument("--aridity-tif", type=Path, required=True)
    parser.add_argument("--aridity-source", required=True)
    parser.add_argument("--aridity-scale", type=float, default=1.0)
    parser.add_argument("--land-shp", type=Path, required=True)
    parser.add_argument("--width-evidence-json", type=Path)
    parser.add_argument("--output", type=Path, required=True)
    options = vars(parser.parse_args())
    output = options.pop("output")
    width_json = options.pop("width_evidence_json")
    if width_json:
        options["published_width_evidence"] = json.loads(width_json.read_text(encoding="utf-8"))
    report = measure_hydrorivers_reference(**options)
    temporary = output.with_suffix(output.suffix + ".tmp")
    temporary.write_text(json.dumps(report, indent=2, allow_nan=False) + "\n", encoding="utf-8")
    temporary.replace(output)


if __name__ == "__main__":
    main()
