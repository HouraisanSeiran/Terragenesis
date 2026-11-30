"""Verified frozen world-product arrays for headless Terragenesis consumers.

Shared with Weave's map adapter so generation and presentation enforce the same
saved source identity, file digests, units and environment-parent bindings.
"""
import copy
import hashlib
import json
import re
import sys
from pathlib import Path
from types import SimpleNamespace
import numpy as np

from terrain_pipeline.common_infra import file_sha256 as _file_sha256
from terrain_pipeline.common_infra import receiver_first_order

class TerrainSourceError(ValueError):
    pass

UNKNOWN = 0
ts = sys.modules[__name__]
STANDARD_LAYERS = {
    "status": "1", "elevation_m": "m", "water_surface_m": "m",
    "drainage_area_m2": "m2", "discharge_m3_s": "m3/s",
    "temperature_c": "degC", "precipitation_mm_yr": "mm/yr", "biome": "1",
    "rock_index": "1", "bed_hardness": "1", "permeability_m2": "m2",
    "erosion_m": "m", "deposition_m": "m", "soil_water_mm": "mm",
    "snow_swe_mm": "mm", "cover_fraction": "1",
    "groundwater_storage_m3":"m3", "groundwater_head_m":"m", "groundwater_recharge_m3":"m3",
    "groundwater_baseflow_m3":"m3", "ground_ice_m":"m", "soil_temperature_c":"degC",
    "infiltration_factor":"1", "absorbed_shortwave_j_m2":"J/m2", "geothermal_input_j_m2":"J/m2",
    "actual_et_energy_j_m2":"J/m2", "biomass_carbon_kg":"kg", "soil_salt_kg":"kg",
    "soil_nutrient_kg":"kg", "soil_organic_carbon_kg":"kg", "root_cohesion_pa":"Pa",
    "manning_n":"s/m^(1/3)", "plant_stress_factor":"1", "habitat_suitability":"1",
    "habitat_population_individuals":"individuals", "soil_salinity_kg_m3":"kg/m3",
    "geothermal_heat_w_m2":"W/m2", "sea_temperature_c":"degC", "sea_air_temperature_feedback_c":"degC",
    "native_committed_bed_change_m":"m",
    "glacier_ice_volume_m3":"m3", "glacier_coverage_fraction":"1", "glacier_ice_thickness_m":"m",
    "glacier_ice_surface_m":"m", "glacier_simulated_fraction":"1", "glacier_melt_mean_m3_s":"m3/s",
    "coastal_water_volume_m3":"m3", "coastal_salt_kg":"kg",
    "coastal_salinity_kg_m3":"kg/m3",
}

def _canon(obj):
    return json.dumps(obj, sort_keys=True, separators=(",", ":"), allow_nan=False)


def _pairs(pairs):
    result = {}
    for key, value in pairs:
        if key in result:
            raise TerrainSourceError(f"Duplicate JSON key: {key}")
        result[key] = value
    return result


def _json(text):
    return json.loads(text, object_pairs_hook=_pairs)


def _require(condition, message):
    if not condition:
        raise TerrainSourceError(message)


def _hex(value):
    return isinstance(value, str) and re.fullmatch(r"[0-9a-fA-F]{64}", value) is not None


def _shape(value):
    _require(isinstance(value, (list, tuple)) and len(value) == 2 and all(type(n) is int and n > 0 for n in value), "Invalid shape_zx")
    return tuple(value)


def _identity(manifest, excluded, expected):
    identity = hashlib.sha256(_canon({k: v for k, v in manifest.items() if k not in excluded}).encode()).hexdigest()
    _require(_hex(manifest.get("identity")) and manifest["identity"] == identity, "Manifest identity mismatch")
    _require(expected is None or expected == identity, "Expected identity mismatch")
    return identity


def _file(path, name, expected):
    ts._require(isinstance(name, str), "Invalid product filename")
    root = Path(path).resolve()
    target = (root / name).resolve()
    ts._require(target.is_relative_to(root), f"File outside product: {name!r}")
    ts._require(ts._hex(expected) and ts._file_sha256(target) == expected, f"File hash mismatch: {name}")
    return target


def _array(path, name, expected, shape, dtype):
    array = np.load(_file(path, name, expected), mmap_mode="r", allow_pickle=False)
    ts._require(array.shape == shape and array.dtype == np.dtype(dtype) and array.flags.c_contiguous, f"Invalid array shape/dtype/order: {name}")
    return array


def load_product(path, *, expected_identity=None):
    path = Path(path)
    manifest = ts._json((path / "manifest.json").read_text(encoding="utf-8"))
    ts._identity(manifest, {"identity", "source_path"}, expected_identity)
    process = manifest.get('world_processes')
    if process is not None:
        saved = ts._json(_file(path, process['file'], process['sha256']).read_text(encoding='utf-8'))
        metadata = saved['metadata']
        ts._require(metadata == process['metadata'], 'World process metadata binding differs')
        ts._require(metadata['world_seed'] == manifest['world_seed'], 'World process seed binding differs')
        ts._require(metadata['first_xz_m'] == manifest['grid']['first_sample_xz_m'] and
                    metadata['spacing_m'] == manifest['grid']['spacing_m'], 'World process coordinate binding differs')
    ts._require(manifest["ready"] is True, "Product is not ready")
    for key in ("producer", "algorithm_version", "lineage", "world_seed", "subseed_method", "subseeds", "declared_generated", "limitations", "vectors"):
        ts._require(key in manifest, f"Missing manifest field: {key}")
    grid_spec = manifest["grid"]
    ts._require(grid_spec["axes"] == "X east, Z south; arrays [z,x]" and grid_spec["length_unit"] == "m" and grid_spec["sea_level_m"] == 0, "Invalid world-map axes/unit/sea level")
    ts._require(grid_spec["semantics"] in ("cell-centre", "native-sample"), "Invalid grid semantics")
    shape = ts._shape(grid_spec["shape_zx"])
    layers = manifest["layers"]
    ts._require(isinstance(layers, dict) and {"status", "elevation_m"} <= layers.keys(), "Missing required layers")
    arrays, metadata = {}, {}
    for name, spec in layers.items():
        # Unknown future fields/layers are ignored, never exposed as standard layers.
        if name not in STANDARD_LAYERS:
            continue
        for key in ("file", "sha256", "dtype", "unit", "meaning", "nodata"):
            ts._require(key in spec, f"Missing {name} field: {key}")
        ts._require(spec["unit"] == STANDARD_LAYERS[name], f"Invalid unit for {name}")
        array = _array(path, spec["file"], spec["sha256"], shape, spec["dtype"])
        if spec.get('process_identity') is not None:
            ts._require(process is not None and spec['process_identity']==saved['identity'],
                        'Environment layer belongs to another process revision')
            ts._require(name in saved['arrays'],'Environment field missing from bound process')
            p_spec=saved['arrays'][name]
            p_value=np.load(_file((path/process['file']).parent,p_spec['file'],p_spec['sha256']),mmap_mode='r',allow_pickle=False)
            ts._require(np.array_equal(array,np.asarray(p_value,dtype=array.dtype),equal_nan=True),
                        'Environment field differs from bound process arrays')
        if name == "status":
            ts._require(array.dtype.kind in "ui", "Status must be integer")
            mapping = manifest.get("status_codes")
            if mapping:
                ts._require(isinstance(mapping, dict), "status_codes must map source integer strings to standard integers")
                converted = np.full(shape, ts.UNKNOWN, dtype=np.uint8)
                covered = np.zeros(shape, dtype=bool)
                for old, new in mapping.items():
                    ts._require(type(new) is int and 0 <= new <= 5, "Invalid status mapping")
                    match = array == int(old)
                    converted[match] = new
                    covered |= match
                ts._require(np.all(covered), "Unmapped status value")
                array = converted
            else:
                ts._require(array.dtype == np.dtype("uint8") and np.all(array <= 5), "Invalid status codes/dtype")
        elif name in ("biome", "rock_index"):
            ts._require(array.dtype.kind in "ui", "biome must use integer categories")
        else:
            ts._require(array.dtype.kind == "f", f"{name} must be floating point")
            if spec["nodata"] is not None:
                array = np.where(array == spec["nodata"], np.nan, array)
        if name == "discharge_m3_s":
            ts._require(bool(spec.get("scenario")), "Discharge requires scenario")
        if name in ("temperature_c", "precipitation_mm_yr", "biome"):
            ts._require(bool(spec.get("source")) and "approximation" in spec, f"{name} requires source and approximation")
        array.flags.writeable = False
        arrays[name], metadata[name] = array, copy.deepcopy(spec)
    info = SimpleNamespace(identity=manifest['identity'], schema=manifest['schema'],
        producer=manifest['producer'], world_seed=manifest['world_seed'],
        algorithm_version=manifest['algorithm_version'], spacing_m=grid_spec['spacing_m'],
        first_sample_xz_m=tuple(grid_spec['first_sample_xz_m']), shape_zx=tuple(shape))
    return manifest, arrays, info


def topological_order(receiver):
    """Kahn sort, then reverse: TG accumulate_graph requires receiver before donor."""
    raw = np.asarray(receiver)
    if raw.dtype.kind not in 'iu':
        raise ValueError('Integer receiver required')
    rec = raw.astype(np.int64).ravel()
    if np.any(rec < -1) or np.any(rec >= rec.size):
        raise ValueError('Receiver index outside source grid')
    return receiver_first_order(rec, cycle_message='Receiver cycle; refusing to reconstruct drainage')

