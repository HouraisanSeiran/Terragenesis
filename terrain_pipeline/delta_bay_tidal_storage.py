"""Finite native-cell bay storage over the shared tidal exchange kernel.

This water-only scenario has no momentum, sediment input, erosion or settling.
Raster row increases with Z and column with X; origin_xz_m is the outer corner
of cell [0, 0]. Only declared D4 mouth faces communicate with the sea.
"""
from __future__ import annotations

from dataclasses import asdict, dataclass, replace
import hashlib
import io
import json
from pathlib import Path
import tempfile

import numpy as np
from scipy.ndimage import binary_propagation

from terrain_pipeline.large_delta_tidal_dynamics import (
    Geometry, State, load_checkpoint as _load_state,
    save_checkpoint as _save_state, step as _step,
)
from terrain_pipeline.surface_rivers.metric_sediment import MaterialParameters


ALGORITHM = "native-finite-bay-tidal-storage-v1"
CHECKPOINT_SCHEMA = "native-finite-bay-checkpoint-v1"
_WATER_ONLY = MaterialParameters(
    porosity=.4, sediment_erodibility_m_s_pa=0.,
    rock_erodibility_m_s_pa=0., settling_velocity_m_s=0.,
    provenance="fixed geological bed; water-only tidal storage scenario",
)


def _finite(value, name, *, positive=False, nonnegative=False):
    if isinstance(value, (bool, np.bool_)):
        raise ValueError(name + " must be a finite number")
    result = float(value)
    if not np.isfinite(result) or (positive and result <= 0) or (nonnegative and result < 0):
        raise ValueError(name + " outside its finite physical range")
    return result


def _readonly(value, dtype=None):
    result = np.array(value, dtype=dtype, copy=True)
    result.setflags(write=False)
    return result


def _json(value):
    return json.dumps(value, sort_keys=True, separators=(",", ":"), allow_nan=False)


def _hash_array(array):
    value = np.ascontiguousarray(array)
    digest = hashlib.sha256()
    digest.update(str(value.dtype).encode("ascii"))
    digest.update(_json(value.shape).encode("ascii"))
    digest.update(value.tobytes())
    return digest.hexdigest()


@dataclass(frozen=True)
class TideForcing:
    """Declared uncalibrated sinusoid; phase is radians at absolute time zero."""

    mean_stage_m: float
    amplitude_m: float
    period_s: float
    phase_rad: float = 0.

    def __post_init__(self):
        for name in ("mean_stage_m", "amplitude_m", "period_s", "phase_rad"):
            object.__setattr__(self, name, _finite(
                getattr(self, name), name, positive=name == "period_s",
                nonnegative=name == "amplitude_m"))

    def stage(self, time_s):
        time_s = np.asarray(time_s, dtype=float)
        if not np.isfinite(time_s).all():
            raise ValueError("time_s must be finite")
        return self.mean_stage_m + self.amplitude_m * np.sin(
            2 * np.pi * time_s / self.period_s + self.phase_rad)


@dataclass(frozen=True)
class PreparedBay:
    geometry: Geometry
    shape: tuple[int, int]
    node_rc: np.ndarray
    node_xz_m: np.ndarray
    node_index: np.ndarray
    domain: np.ndarray
    explicit_open_faces: np.ndarray
    boundary_crest_m: np.ndarray
    initially_connected: np.ndarray
    initial_water_m3: np.ndarray
    spacing_m: float
    origin_xz_m: tuple[float, float]
    initial_sea_stage_m: float
    source_identity_json: str
    identity_sha256: str
    identity_json: str

    def native_field(self, values, fill=np.nan):
        """Project node values without thresholding or redistributing water."""
        values = np.asarray(values)
        if values.shape != (len(self.node_rc),):
            raise ValueError("node field shape mismatch")
        result = np.full(self.shape, fill, dtype=np.result_type(values.dtype, type(fill)))
        result[self.domain] = values
        return result


@dataclass
class BayRun:
    state: State
    forcing: TideForcing
    cadence_s: float
    start_time_s: float
    completed_steps: int
    initial_storage_m3: float
    internal_positive_m3: np.ndarray
    internal_negative_m3: np.ndarray
    boundary_in_m3: np.ndarray
    boundary_out_m3: np.ndarray
    minimum_water_m3: np.ndarray
    maximum_water_m3: np.ndarray
    minimum_storage_m3: float
    maximum_storage_m3: float
    bay_identity_sha256: str


def prepare_bay(bed_m, valid, domain, explicit_open_faces, owner_exclusion,
                spacing_m, initial_sea_stage_m, source_identity, *,
                origin_xz_m=(0., 0.), internal_conductance_m2_s=1.,
                boundary_conductance_m2_s=1., coast_roughness=None):
    """Prepare immutable D4 geometry from an actual saved native raster.

    Each mouth row is [row, col, outside_row, outside_col]. Both endpoints
    must be valid raster cells, with only the first inside domain. Domain
    must exclude all cells owned by another process. Held geological solids
    remain with the source product; the active kernel solid stocks are zero.
    """
    bed = np.asarray(bed_m, dtype=float)
    valid = np.asarray(valid, dtype=bool)
    domain = np.asarray(domain, dtype=bool)
    exclusion = np.asarray(owner_exclusion, dtype=bool)
    if bed.ndim != 2 or any(a.shape != bed.shape for a in (valid, domain, exclusion)):
        raise ValueError("bed, valid, domain and owner_exclusion must share a 2D shape")
    if not domain.any() or np.any(domain & ~valid) or np.any(domain & exclusion):
        raise ValueError("domain must be nonempty, valid and owner-exclusive")
    if not np.isfinite(bed[valid]).all():
        raise ValueError("valid bed must be finite")
    spacing = _finite(spacing_m, "spacing_m", positive=True)
    stage = _finite(initial_sea_stage_m, "initial_sea_stage_m")
    origin = np.asarray(origin_xz_m, dtype=float)
    if origin.shape != (2,) or not np.isfinite(origin).all():
        raise ValueError("origin_xz_m must contain finite X and Z")
    internal_k = _finite(internal_conductance_m2_s, "internal_conductance_m2_s", positive=True)
    boundary_k = _finite(boundary_conductance_m2_s, "boundary_conductance_m2_s", positive=True)
    if coast_roughness is not None:
        coast_roughness = _finite(coast_roughness, "coast_roughness", positive=True)
    if source_identity is None or source_identity == "" or source_identity == {}:
        raise ValueError("source_identity must be explicit")
    source_json = _json(source_identity)
    raw_faces = np.asarray(explicit_open_faces)
    if raw_faces.ndim != 2 or raw_faces.shape[1] != 4 or not len(raw_faces):
        raise ValueError("explicit_open_faces must be a nonempty N by 4 array")
    if not np.issubdtype(raw_faces.dtype, np.number) or not np.isfinite(raw_faces).all():
        raise ValueError("open faces must be finite integer raster indices")
    faces = raw_faces.astype(np.int64)
    if not np.array_equal(raw_faces, faces):
        raise ValueError("open faces must use integer raster indices")
    inside, outside = faces[:, :2], faces[:, 2:]
    if (np.any(faces < 0) or np.any(faces[:, [0, 2]] >= bed.shape[0])
            or np.any(faces[:, [1, 3]] >= bed.shape[1])):
        raise ValueError("open-face endpoints must be within the source raster")
    if np.any(np.abs(inside - outside).sum(axis=1) != 1):
        raise ValueError("open faces must be native D4 neighbours")
    ir, ic = inside.T
    er, ec = outside.T
    if (not np.all(domain[ir, ic]) or np.any(domain[er, ec])
            or not np.all(valid[er, ec])):
        raise ValueError("open faces require valid inside and outside-domain endpoints")
    if len(np.unique(faces, axis=0)) != len(faces):
        raise ValueError("duplicate open face")

    rc = np.argwhere(domain)
    index = np.full(bed.shape, -1, dtype=np.int64)
    index[domain] = np.arange(len(rc))
    left, right = [], []
    for first, second in ((index[:, :-1], index[:, 1:]), (index[:-1, :], index[1:, :])):
        common = (first >= 0) & (second >= 0)
        left.append(first[common])
        right.append(second[common])
    left, right = np.concatenate(left), np.concatenate(right)
    boundary = index[ir, ic]
    crest = np.maximum(bed[ir, ic], bed[er, ec])
    seeds = np.zeros(bed.shape, dtype=bool)
    mouth_wet = crest < stage
    seeds[ir[mouth_wet], ic[mouth_wet]] = True
    connected = binary_propagation(seeds, mask=domain & (bed < stage))
    area = np.full(len(rc), spacing ** 2)
    initial = np.where(connected[domain], np.maximum(stage - bed[domain], 0.) * area, 0.)
    geometry = Geometry(
        _readonly(area), _readonly(bed[domain]), _readonly(left), _readonly(right),
        _readonly(np.full(len(left), internal_k)), _readonly(boundary),
        _readonly(np.full(len(boundary), boundary_k)),
        coast_faces=None if coast_roughness is None else _readonly(np.arange(len(left))),
        coast_width_m=None if coast_roughness is None else _readonly(np.full(len(left), spacing)),
        coast_distance_m=spacing, coast_roughness=.04 if coast_roughness is None else coast_roughness,
    )
    identity = {
        "algorithm": ALGORITHM, "source_identity": json.loads(source_json),
        "bed": _hash_array(np.where(valid, bed, 0.)), "valid": _hash_array(valid),
        "domain": _hash_array(domain), "owner_exclusion": _hash_array(exclusion),
        "open_faces": _hash_array(faces), "spacing_m": spacing,
        "origin_xz_m": origin.tolist(), "initial_sea_stage_m": stage,
        "initial_rule": "D4 explicit-mouth-connected bed below initial sea stage only",
        "internal_conductance_m2_s": internal_k, "boundary_conductance_m2_s": boundary_k,
        "coast_roughness": coast_roughness, "material": asdict(_WATER_ONLY),
    }
    identity_sha = hashlib.sha256(_json(identity).encode("utf8")).hexdigest()
    xz = origin + (rc[:, ::-1] + .5) * spacing
    return PreparedBay(
        geometry, bed.shape, _readonly(rc), _readonly(xz), _readonly(index),
        _readonly(domain), _readonly(faces), _readonly(crest), _readonly(connected),
        _readonly(initial), spacing, tuple(origin), stage, source_json, identity_sha, _json(identity),
    )


def start_bay(bay, forcing, cadence_s, start_time_s=0.):
    """Create a fresh run; its initial water is the prepared connected stock."""
    if not isinstance(forcing, TideForcing):
        raise ValueError("forcing must be a TideForcing")
    cadence = _finite(cadence_s, "cadence_s", positive=True)
    time = _finite(start_time_s, "start_time_s")
    water = bay.initial_water_m3.copy()
    state = State(time, water, np.zeros_like(water), np.zeros_like(water))
    total = float(water.sum())
    return BayRun(state, forcing, cadence, time, 0, total,
                  np.zeros(len(bay.geometry.left)), np.zeros(len(bay.geometry.left)),
                  np.zeros(len(bay.geometry.boundary_cell)), np.zeros(len(bay.geometry.boundary_cell)),
                  water.copy(), water.copy(), total, total, bay.identity_sha256)


def water_stage(bay, run):
    """Exact native-cell V(H) inverse, including a dry cell's bed stage."""
    return bay.geometry.floor_m + run.state.water_m3 / bay.geometry.area_m2


def _runtime_geometry(bay, stage, sea, dt):
    """Encode any higher outside-mouth sill in the kernel boundary secant.

    The kernel's boundary crest is the inside floor. This secant uses only
    head above the actual two-cell sill. A shared upper-sill withdrawal cap
    prevents multiple mouth faces from draining the same below-sill stock.
    Internal exchange remains entirely in the shared kernel.
    """
    g = bay.geometry
    bc, crest = g.boundary_cell, bay.boundary_crest_m
    higher_outside_sill = crest > g.floor_m[bc]
    if not higher_outside_sill.any():
        return g
    head = stage[bc] - sea
    wet_head = np.maximum(stage[bc], crest) - np.maximum(sea, crest)
    conductance = np.divide(g.boundary_conductance_m2_s * wet_head, head,
                            out=np.zeros_like(head), where=head != 0.)
    outgoing = (wet_head > 0.) & higher_outside_sill
    # A proportional donor allocation across all outgoing mouth demands is
    # safe for mixed sill heights and does not suppress a separate low mouth.
    demand = np.bincount(bc, weights=np.maximum(conductance * head, 0.) * dt,
                         minlength=len(stage))
    available = np.maximum(stage[bc] - crest, 0.) * g.area_m2[bc]
    share = np.divide(available, demand[bc], out=np.ones_like(available), where=demand[bc] > 0.)
    conductance[outgoing] *= np.minimum(share[outgoing], 1.)
    return replace(g, boundary_conductance_m2_s=conductance)


def advance(bay, run, steps=1):
    """Advance whole fixed-cadence steps using sea stage at each midpoint."""
    if type(steps) is not int or steps < 0:
        raise ValueError("steps must be a nonnegative integer")
    if run.bay_identity_sha256 != bay.identity_sha256:
        raise ValueError("bay geometry/source identity mismatch")
    result = None
    for _ in range(steps):
        stage = water_stage(bay, run)
        sea = float(run.forcing.stage(run.state.time_s + run.cadence_s / 2))
        geometry = _runtime_geometry(bay, stage, sea, run.cadence_s)

        def crest_available(donor, crest):
            return np.maximum(stage[donor] - crest, 0.) * geometry.area_m2[donor]

        result = _step(
            geometry, run.state, run.cadence_s, sea, 0, 0., 0.,
            material=_WATER_ONLY, stage_override=stage,
            storage_area=geometry.area_m2, crest_available=crest_available,
        )
        internal, boundary = result["internal_water_m3"], result["boundary_water_m3"]
        run.internal_positive_m3 += np.maximum(internal, 0.)
        run.internal_negative_m3 += np.maximum(-internal, 0.)
        run.boundary_in_m3 += np.maximum(-boundary, 0.)
        run.boundary_out_m3 += np.maximum(boundary, 0.)
        np.minimum(run.minimum_water_m3, run.state.water_m3, out=run.minimum_water_m3)
        np.maximum(run.maximum_water_m3, run.state.water_m3, out=run.maximum_water_m3)
        total = float(run.state.water_m3.sum())
        run.minimum_storage_m3 = min(run.minimum_storage_m3, total)
        run.maximum_storage_m3 = max(run.maximum_storage_m3, total)
        run.completed_steps += 1
    return result


def run_until(bay, run, end_time_s):
    """Advance to an absolute end time on this run's declared cadence."""
    end = _finite(end_time_s, "end_time_s")
    count = (end - run.state.time_s) / run.cadence_s
    if count < 0 or not np.isclose(count, round(count), rtol=0., atol=1e-8):
        raise ValueError("end time must be a future whole-cadence boundary")
    return advance(bay, run, int(round(count)))


_RUN_ARRAYS = ("internal_positive_m3", "internal_negative_m3", "boundary_in_m3",
               "boundary_out_m3", "minimum_water_m3", "maximum_water_m3")
_RUN_SCALARS = ("start_time_s", "completed_steps", "initial_storage_m3",
                "minimum_storage_m3", "maximum_storage_m3")


def save_checkpoint(path, bay, run):
    """Atomically save the complete shared State plus bay continuation ledgers."""
    if bay.identity_sha256 != run.bay_identity_sha256:
        raise ValueError("bay geometry/source identity mismatch")
    buffer = io.BytesIO()
    _save_state(buffer, run.state)
    buffer.seek(0)
    with np.load(buffer, allow_pickle=False) as saved:
        payload = {name: saved[name].copy() for name in saved.files}
    metadata = {
        "schema": CHECKPOINT_SCHEMA, "bay_identity_sha256": bay.identity_sha256,
        "geometry_identity": json.loads(bay.identity_json),
        "forcing": asdict(run.forcing), "cadence_s": run.cadence_s,
        **{name: getattr(run, name) for name in _RUN_SCALARS},
    }
    payload["bay_metadata_json"] = np.array(_json(metadata))
    payload.update({"bay_" + name: getattr(run, name) for name in _RUN_ARRAYS})
    path = Path(path)
    temporary = None
    try:
        with tempfile.NamedTemporaryFile(dir=path.parent, suffix=".npz", delete=False) as stream:
            temporary = Path(stream.name)
            np.savez_compressed(stream, **payload)
        temporary.replace(path)
    finally:
        if temporary is not None and temporary.exists():
            temporary.unlink()


def load_checkpoint(path, bay, forcing, cadence_s):
    """Cold restore, rejecting changed geometry, source, forcing or cadence."""
    cadence = _finite(cadence_s, "cadence_s", positive=True)
    with np.load(path, allow_pickle=False) as saved:
        metadata = json.loads(str(saved["bay_metadata_json"]))
        if (metadata["schema"] != CHECKPOINT_SCHEMA
                or metadata["bay_identity_sha256"] != bay.identity_sha256
                or metadata["geometry_identity"] != json.loads(bay.identity_json)):
            raise ValueError("checkpoint geometry/source identity mismatch")
        if metadata["forcing"] != asdict(forcing) or metadata["cadence_s"] != cadence:
            raise ValueError("checkpoint forcing/cadence identity mismatch")
        if any(name not in saved for name in State.__dataclass_fields__):
            raise ValueError("checkpoint must contain every shared State field")
        arrays = {name: saved["bay_" + name].copy() for name in _RUN_ARRAYS}
    state = _load_state(path)
    for name, value in vars(state).items():
        if not np.isfinite(value).all():
            raise ValueError("checkpoint contains a nonfinite State field: " + name)
    run = BayRun(state=state, forcing=forcing, cadence_s=cadence,
                 bay_identity_sha256=bay.identity_sha256, **arrays,
                 **{name: metadata[name] for name in _RUN_SCALARS})
    expected = start_bay(bay, forcing, cadence, run.start_time_s)
    for name in _RUN_ARRAYS:
        value = getattr(run, name)
        if value.shape != getattr(expected, name).shape or not np.isfinite(value).all() or np.any(value < 0):
            raise ValueError("checkpoint accumulator shape/range mismatch: " + name)
    for name in ("water_m3", "bed_solid_m3", "mobile_solid_m3"):
        value = getattr(state, name)
        if value.shape != bay.initial_water_m3.shape or not np.isfinite(value).all() or np.any(value < 0):
            raise ValueError("checkpoint stock shape/range mismatch: " + name)
    if (np.any(state.bed_solid_m3) or np.any(state.mobile_solid_m3)
            or state.source_water_m3 != 0. or state.source_solid_m3 != 0.
            or state.wave_bed_transfer_m3 != 0. or state.sea_solid_out_m3 != 0.):
        raise ValueError("checkpoint is not a fixed-bed zero-source water scenario")
    if (type(run.completed_steps) is not int or run.completed_steps < 0
            or not np.isclose(state.time_s, run.start_time_s + run.completed_steps * cadence,
                              rtol=1e-12, atol=1e-8)
            or run.initial_storage_m3 != expected.initial_storage_m3):
        raise ValueError("checkpoint clock/initial storage mismatch")
    return run
