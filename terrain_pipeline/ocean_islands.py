"""Explicitly prepared ocean landforms on a finite, immutable plate background.

Coordinates are metres, X east / Z south; ages are uncalibrated offline steps.
This is a geometric game-terrain model, not a magma or coral-growth simulation.
"""

import hashlib
import importlib.util
import sys
from functools import lru_cache
import json
import math
import os
import tempfile
import zipfile
from dataclasses import asdict, dataclass, replace
from pathlib import Path
from types import MappingProxyType

import numpy as np
from scipy import ndimage

from .common_infra import WORLD_SEED, array_sha256_raw, canonical_json, strict_json

__all__ = [
    "ALGORITHM", "SCHEMA", "SOURCE_FIELDS", "LAYOUT_POLICIES", "ABSOLUTE_LAYOUT", "CLUSTERED_LAYOUT",
    "OceanIslandConfig", "OceanIslandFeature", "PlateOceanSource", "FrozenOceanIslands",
    "OceanIslandRaster", "prepare_ocean_islands", "save_product", "load_product", "load_historical_product",
    "compose_surface", "connected_ocean", "rasterize", "sample_td_condition",
]


LEGACY_ALGORITHM = "ocean-islands-absolute-slots-v1"
CURVED_ALGORITHM = "ocean-islands-curved-valleys-v2"
METRIC_ALGORITHM = "ocean-islands-metric-detail-smooth-seabed-v3"
VOLCANIC_ALGORITHM = "ocean-islands-volcanic-stages-v4"
EDIFICE_ALGORITHM = "ocean-islands-volcanic-edifices-v5"
FORMATION_ALGORITHM = "ocean-islands-activity-formation-v6"
SPATIAL_ALGORITHM = "ocean-islands-spatial-motion-formation-v7"
ROTATED_ALGORITHM = "ocean-islands-rotated-chain-formation-v8"
DIVERSE_ALGORITHM = "ocean-islands-diverse-landforms-v9"
COASTAL_ALGORITHM = "ocean-islands-coastal-morphology-v10"
ALGORITHM = "ocean-islands-reef-sand-cays-v11"
HISTORICAL_ALGORITHMS = (
    LEGACY_ALGORITHM, CURVED_ALGORITHM, METRIC_ALGORITHM, VOLCANIC_ALGORITHM,
    EDIFICE_ALGORITHM, FORMATION_ALGORITHM, SPATIAL_ALGORITHM, ROTATED_ALGORITHM, DIVERSE_ALGORITHM, COASTAL_ALGORITHM,
)
LAYOUT_RANDOM_DOMAIN = LEGACY_ALGORITHM
VALLEY_RANDOM_DOMAIN = "ocean-island-curved-valley-paths-v2"
DETAIL_RANDOM_DOMAIN = "ocean-island-metric-detail-v3"
# Layout policies are identity-bearing placement rules on top of the same
# volcanic-edifice geometry; they are not extra shape algorithms.
ABSOLUTE_LAYOUT = "absolute-slots-v1"
CLUSTERED_LAYOUT = "clustered-provinces-v1"
LAYOUT_POLICIES = (ABSOLUTE_LAYOUT, CLUSTERED_LAYOUT)
PROVINCE_RANDOM_DOMAIN = "ocean-island-province-layout-v1"
PROVINCE_FIELDS = ("province_count", "province_radius_m", "province_hotspots", "isolated_hotspot_count")
# Minimum centre spacing between two admitted provinces, as a multiple of
# province_radius_m. Provinces are circular provinces of interest, not land
# discs: only hotspots inside them carry land, the rest stays open ocean.
PROVINCE_CENTRE_SEPARATION = 2.4
# Province centre lattice supports the hotspot stencil within one province.
# A province is admitted only when its whole fixed disc sample is ocean and
# sufficiently deep; provinces are never stretched to cross land to make count.
PROVINCE_DEEP_OCEAN_M = -200.0
PROVINCE_MIN_DEEP_FRACTION = .9
PROVINCE_MAX_MEAN_ELEVATION_M = -600.0
PROVINCE_MIN_OCEAN_CONFIDENCE = .999
# Land is confined to hotspot chains; the rest of a province stays open ocean.
MAX_PROVINCE_CHAINS = 30
MAX_ISOLATED_CHAINS = 3
SCHEMA = "ocean-islands-frozen-v1"
SOURCE_FIELDS = ("elevation_m", "plate_id", "continental_fraction", "ocean_connected", "velocities_m_per_step")
MAX_SOURCE_CELLS = 262144
MAX_ARCHIVE_BYTES = 536870912
# manifest_json is a NumPy unicode scalar (4 bytes per character). Large finite worlds carry
# thousands of chain records (a 20000x12000 km world: ~17.6M characters, ~70 MB), so the
# manifest is bounded by the whole-archive budget instead of a separate, smaller cap.
MAX_MANIFEST_BYTES = MAX_ARCHIVE_BYTES
# Queries run in row-major batches of at most this many points. A batch is then a thin strip
# whose bounding box excludes most features of a large world, so _query_direct can skip them;
# every value is still computed per point exactly as before.
CULL_BATCH_POINTS = 32768


def _identity(record):
    return hashlib.sha256(canonical_json(record).encode()).hexdigest()


def _frozen_array(value):
    value = np.ascontiguousarray(value)
    return np.frombuffer(value.tobytes(), dtype=value.dtype).reshape(value.shape)


def _summary(value):
    return {"shape": list(value.shape), "dtype": value.dtype.str, "sha256": array_sha256_raw(value)}


def _unit(seed, purpose, *keys):
    digest = hashlib.sha256(canonical_json([LAYOUT_RANDOM_DOMAIN, seed, purpose, *keys]).encode()).digest()
    return int.from_bytes(digest[:8], "big") / 2**64


def _province_unit(seed, purpose, *keys):
    """Independent random purpose domain for province placement only."""
    digest = hashlib.sha256(canonical_json([PROVINCE_RANDOM_DOMAIN, seed, purpose, *keys]).encode()).digest()
    return int.from_bytes(digest[:8], "big") / 2**64


def _inside(bounds, x, z):
    return bounds[0] <= x < bounds[2] and bounds[1] <= z < bounds[3]


def _archive(path):
    path = Path(path)
    if not path.is_file() or path.stat().st_size > MAX_ARCHIVE_BYTES:
        raise ValueError("source archive missing or exceeds byte budget")
    with zipfile.ZipFile(path) as archive:
        members = archive.infolist()
        if len(members) != len({item.filename for item in members}):
            raise ValueError("duplicate archive members")
        if sum(item.file_size for item in members) > MAX_ARCHIVE_BYTES:
            raise ValueError("expanded archive exceeds byte budget")
    with np.load(path, allow_pickle=False) as archive:
        raw = archive["manifest_json"]
        if raw.shape != () or raw.dtype.kind != "U":
            raise ValueError("invalid manifest encoding")
        if raw.nbytes > MAX_MANIFEST_BYTES:
            raise ValueError(f"manifest is {raw.nbytes} bytes; budget is {MAX_MANIFEST_BYTES} bytes")
        manifest = strict_json(str(raw))
        if not isinstance(manifest, dict):
            raise ValueError("manifest must be a JSON object")
        arrays = {key: archive[key] for key in archive.files if key != "manifest_json"}
    return manifest, arrays


# Spatial motion, finite activity and composite mountain bodies.
MOTION_RANDOM_DOMAIN = "ocean-island-spatial-motion-v7"
MAX_MOTION_NODES = 256
MAX_INTEGRATION_STEPS = 128
MOTION_FIELDS = ("motion_nodes", "motion_scale_m", "motion_rotation_rad")


def normalize_motion_nodes(nodes, max_speed):
    if not isinstance(nodes, (tuple, list)) or len(nodes) > MAX_MOTION_NODES:
        raise ValueError("motion_nodes exceeds node budget or is not a sequence")
    result = []
    for row in nodes:
        if (not isinstance(row, (tuple, list)) or len(row) != 5 or type(row[0]) is not int or row[0] < 0
                or any(type(v) not in (int, float) or not math.isfinite(v) for v in row[1:])):
            raise ValueError("motion node must be [plate_id,x_m,z_m,vx_m_per_step,vz_m_per_step]")
        if math.hypot(row[3], row[4]) > max_speed:
            raise ValueError("motion node speed exceeds max_speed_m_per_step")
        result.append((row[0], *(float(v) for v in row[1:])))
    if len({r[:3] for r in result}) != len(result):
        raise ValueError("duplicate motion node position on one plate")
    return tuple(sorted(result))


def same_plate_segment(source, hx, hz, vx, vz, age, plate_id):
    """Check every crossed finite-source grid interval, even a narrow diagonal."""
    spacing = source.grid["spacing_m"]
    nz, nx = source.grid["shape_zx"]
    xmin, zmin, _, _ = source.bounds_m
    times = [np.array([0., age])]
    for start, velocity, origin, count in ((hx, vx, xmin, nx), (hz, vz, zmin, nz)):
        if velocity == 0:
            continue
        crossings = (origin + np.arange(1, count)*spacing-start)/velocity
        times.append(crossings[(crossings > 0) & (crossings < age)])
    breaks = np.unique(np.concatenate(times))
    probes = np.concatenate(([0., age], (breaks[:-1]+breaks[1:])*.5))
    ix = np.clip(np.floor((hx+vx*probes-xmin)/spacing).astype(np.int64), 0, nx-1)
    iz = np.clip(np.floor((hz+vz*probes-zmin)/spacing).astype(np.int64), 0, nz-1)
    return bool(np.all(source.plate_id[iz, ix] == plate_id))


def _motion_unit(seed, plate, ix, iz):
    digest = hashlib.sha256(canonical_json([MOTION_RANDOM_DOMAIN, seed, plate, ix, iz]).encode()).digest()
    return 2*int.from_bytes(digest[:8], "big")/2**64-1


def _quintic(t):
    return t*t*t*(t*(t*6-15)+10)


class SpatialPlateMotion:
    """Sample v(x,z,plate_id), retaining only nodes actually used by preparation."""

    def __init__(self, source, config):
        self.source, self.config = source, config
        self._explicit = {}
        self._used = {}
        self._angles = {}
        self._trajectory_points = 0
        self._fixed_bytes = 4*sum(getattr(source,name).nbytes for name in
                                  ("elevation_m","plate_id","continental_fraction","ocean_connected","velocities_m_per_step"))
        for row in config.motion_nodes:
            plate, x, z, vx, vz = row
            if plate >= len(source.velocities_m_per_step) or not self._inside(x, z):
                raise ValueError("motion node outside finite source or plate inventory")
            if self._plate(x, z) != plate:
                raise ValueError("motion node position is not on its declared plate")
            self._explicit.setdefault(plate, []).append(row)
            self._used[("explicit", plate, x, z)] = self._record(row, "explicit")
        self._check_budget()

    def _check_budget(self, extra_nodes=0, extra_points=0):
        # Conservative Python records/cache reservation, in addition to the
        # existing source/network/query budgets checked by ocean_islands.
        required = (self._fixed_bytes + (len(self._used)+extra_nodes)*1536
                    + (len(self._angles)+4)*128 + (self._trajectory_points+extra_points)*384)
        if required > self.config.max_working_bytes:
            raise ValueError("motion nodes/trajectories exceed working-memory budget")

    def _inside(self, x, z):
        xmin,zmin,xmax,zmax = self.source.bounds_m
        return xmin <= x < xmax and zmin <= z < zmax

    def _plate(self, x, z):
        spacing = self.source.grid["spacing_m"]
        ix = int((x-self.source.grid["origin_x_m"])/spacing)
        iz = int((z-self.source.grid["origin_z_m"])/spacing)
        return int(self.source.plate_id[iz, ix])

    @staticmethod
    def _record(row, kind):
        return dict(zip(("plate_id","x_m","z_m","vx_m_per_step","vz_m_per_step"),row), kind=kind)

    def max_speed(self, plate):
        if plate in self._explicit:
            return max(math.hypot(r[3],r[4]) for r in self._explicit[plate])
        speed = math.hypot(*self.source.velocities_m_per_step[plate])
        if speed > self.config.max_speed_m_per_step:
            raise ValueError("source plate speed exceeds declared dependency bound")
        return speed

    def _rotation(self, plate, x, z):
        gx,gz = x/self.config.motion_scale_m,z/self.config.motion_scale_m
        ix,iz = math.floor(gx),math.floor(gz)
        fx,fz = _quintic(gx-ix),_quintic(gz-iz)
        corners = []
        for dz,dx in ((0,0),(0,1),(1,0),(1,1)):
            key = plate,ix+dx,iz+dz
            if key not in self._angles:
                self._angles[key] = _motion_unit(self.config.world_seed,*key)
            corners.append(self._angles[key])
        value = (1-fz)*((1-fx)*corners[0]+fx*corners[1])+fz*((1-fx)*corners[2]+fx*corners[3])
        return self.config.motion_rotation_rad*value

    def _default_node(self, ix, iz):
        plate = int(self.source.plate_id[iz,ix])
        key = "default",plate,ix,iz
        if key not in self._used:
            self._check_budget(extra_nodes=1)
            g = self.source.grid
            x,z = g["origin_x_m"]+(ix+.5)*g["spacing_m"],g["origin_z_m"]+(iz+.5)*g["spacing_m"]
            angle = self._rotation(plate,x,z)
            vx,vz = self.source.velocities_m_per_step[plate]
            row = (plate,x,z,float(vx*math.cos(angle)-vz*math.sin(angle)),float(vx*math.sin(angle)+vz*math.cos(angle)))
            self._used[key] = self._record(row,"default")
        return self._used[key]

    def velocity(self, x_m, z_m, plate_id):
        """Return one local vector; vectors from another plate never contribute."""
        x,z,plate = float(x_m),float(z_m),int(plate_id)
        if not math.isfinite(x) or not math.isfinite(z) or not self._inside(x,z) or self._plate(x,z) != plate:
            raise ValueError("motion sample outside its finite plate domain")
        explicit = self._explicit.get(plate)
        if explicit:
            vectors = np.asarray([r[3:] for r in explicit])
            if np.all(vectors == vectors[0]):
                return tuple(vectors[0])
            distances = np.array([(x-r[1])**2+(z-r[2])**2 for r in explicit])
            if np.any(distances == 0):
                return tuple(vectors[np.argmin(distances)])
            weights = np.min(distances)/distances
            return tuple(np.sum(weights[:,None]*vectors,axis=0)/np.sum(weights))
        g = self.source.grid
        spacing = g["spacing_m"]
        ix,iz = int((x-g["origin_x_m"])/spacing),int((z-g["origin_z_m"])/spacing)
        nz,nx = g["shape_zx"]
        vx,vz,total = 0.,0.,0.
        # Seven cells per axis contain the whole compact radius-2.5 stencil.
        for jz in range(max(0,iz-3),min(nz,iz+4)):
            for jx in range(max(0,ix-3),min(nx,ix+4)):
                if self.source.plate_id[jz,jx] != plate:
                    continue
                dx=(g["origin_x_m"]+(jx+.5)*spacing-x)/spacing
                dz=(g["origin_z_m"]+(jz+.5)*spacing-z)/spacing
                distance2=(dx*dx+dz*dz)/2.5**2
                if distance2 >= 1:
                    continue
                weight=(1-distance2)**3
                node=self._default_node(jx,jz)
                vx += weight*node["vx_m_per_step"]
                vz += weight*node["vz_m_per_step"]
                total += weight
        # The source cell containing this same-plate point always contributes.
        return vx/total,vz/total

    def integrate(self, x, z, plate, max_age_steps, max_arc_length_m):
        """Fixed 128-step midpoint RK2 with segment/arc checks before acceptance."""
        dt=max_age_steps/MAX_INTEGRATION_STEPS
        self._check_budget(extra_points=1)
        self._trajectory_points += 1
        points=[[0.,float(x),float(z),0.]]
        reason="maximum bounded integration age"
        for i in range(MAX_INTEGRATION_STEPS):
            vx,vz=self.velocity(x,z,plate)
            mx,mz=x+.5*dt*vx,z+.5*dt*vz
            if not self._inside(mx,mz):
                reason="trajectory leaves finite source"
                break
            if not same_plate_segment(self.source,x,z,mx-x,mz-z,1.,plate):
                reason="first foreign plate crossed"
                break
            vx,vz=self.velocity(mx,mz,plate)
            nx,nz=x+dt*vx,z+dt*vz
            if not self._inside(nx,nz):
                reason="trajectory leaves finite source"
                break
            if not same_plate_segment(self.source,x,z,nx-x,nz-z,1.,plate):
                reason="first foreign plate crossed"
                break
            arc=points[-1][3]+math.hypot(nx-x,nz-z)
            if arc > max_arc_length_m:
                reason="maximum chain arc length"
                break
            self._check_budget(extra_points=1)
            self._trajectory_points += 1
            points.append([(i+1)*dt,float(nx),float(nz),float(arc)])
            x,z=nx,nz
        return {"point_fields":["age_steps","x_m","z_m","arc_length_m"], "points":points,
                "termination":reason,"integration":"fixed 128-step midpoint RK2; linear interpolation between accepted points",
                "reference_velocity_m_per_step":self.source.velocities_m_per_step[plate].tolist()}

    def manifest(self):
        return {"random_domain":MOTION_RANDOM_DOMAIN,"semantics":"static procedural spatial displacement field; no reconstructed plate-motion history",
                "node_units":"X east, Z south, metres; vector metres per uncalibrated offline step",
                "default_nodes":"frozen source cell centres; source reference velocity rotated by seeded absolute-coordinate quintic direction controls",
                "default_interpolation":"compact radius 2.5 source cells, normalized (1-r^2)^3; same-plate nodes only",
                "explicit_interpolation":"inverse squared distance within declared plate; exact at nodes; equal vectors stay constant",
                "motion_scale_m":self.config.motion_scale_m,"motion_rotation_rad":self.config.motion_rotation_rad,
                "boundary_sampling":"relative vectors sampled at adjacent source-cell centres on their own plates",
                "max_integration_steps":MAX_INTEGRATION_STEPS,"max_explicit_nodes":MAX_MOTION_NODES,
                "nodes":[self._used[k] for k in sorted(self._used)]}


def sample_trajectory(trajectory, age_steps):
    points=np.asarray(trajectory["points"])
    if age_steps > points[-1,0]:
        return None
    return float(np.interp(age_steps,points[:,0],points[:,1])),float(np.interp(age_steps,points[:,0],points[:,2]))


def chain_rotation_angle(world_seed, chain_id, limit_rad):
    """Independent static presentation rotation; never changes the field itself."""
    digest=hashlib.sha256(canonical_json(["ocean-island-chain-rotation-v8",world_seed,chain_id]).encode()).digest()
    return limit_rad*(2*int.from_bytes(digest[:8],"big")/2**64-1)


def rotate_trajectory(source, trajectory, hotspot_x, hotspot_z, plate_id, angle_rad):
    """Rigidly rotate about the fixed origin and accept only a valid prefix."""
    cosine,sine=math.cos(angle_rad),math.sin(angle_rad)
    original=trajectory["points"]
    points=[]
    reason=trajectory["termination"]
    xmin,zmin,xmax,zmax=source.bounds_m
    for row in original:
        age,x,z,arc=row
        if angle_rad != 0:
            dx,dz=x-hotspot_x,z-hotspot_z
            x,z=hotspot_x+cosine*dx-sine*dz,hotspot_z+sine*dx+cosine*dz
        if not xmin <= x < xmax or not zmin <= z < zmax:
            reason="rotated trajectory leaves finite source"
            break
        if points:
            px,pz=points[-1][1:3]
            if not same_plate_segment(source,px,pz,x-px,z-pz,1.,plate_id):
                reason="rotated trajectory first foreign plate crossed"
                break
        points.append([age,float(x),float(z),arc])
    return dict(trajectory, points=points, termination=reason,
                rotation_angle_rad=angle_rad, rotation_origin_m=[hotspot_x,hotspot_z],
                unrotated_points=original, unrotated_termination=trajectory["termination"],
                rotation_semantics="one static rigid rotation after spatial-field integration; no chronology")

ACTIVITY_RANDOM_DOMAIN = "ocean-island-activity-formation-v6"


def _activity_unit(seed, purpose, *keys):
    digest = hashlib.sha256(canonical_json([ACTIVITY_RANDOM_DOMAIN, seed, purpose, *keys]).encode()).digest()
    return int.from_bytes(digest[:8], "big") / 2**64


def activity_events(seed, chain, slots, max_age_steps, *, static=False, count=None):
    """Return at most slots unequal episodes separated by positive hiatuses."""
    count = 1 if static else (max(3, slots - 2 + int(3*_activity_unit(seed, "count", chain))) if count is None else count)
    durations = [.2 + 1.6*_activity_unit(seed, "duration", chain, i) for i in range(count)]
    gaps = [.18 + 1.8*_activity_unit(seed, "hiatus", chain, i) for i in range(count-1)]
    # Ages are episode midpoints; every complete active interval and hiatus
    # lies within the declared age bound, including a static one-field source.
    starts = [0.]
    for i, gap in enumerate(gaps):
        starts.append(starts[-1] + durations[i] + gap)
    scale = .94*max_age_steps/(starts[-1] + durations[-1])
    result = []
    for i, duration in enumerate(durations):
        intensity = .35 + 1.7*_activity_unit(seed, "intensity", chain, i)
        angle = 2*math.pi*_activity_unit(seed, "vent-direction", chain, i)
        radius = math.sqrt(_activity_unit(seed, "vent-offset", chain, i))
        result.append({"age_steps": (starts[i]+.5*duration)*scale,
                       "start_age_steps": starts[i]*scale, "end_age_steps": (starts[i]+duration)*scale,
                       "duration_steps": duration*scale, "relative_duration": duration,
                       "intensity": intensity, "relative_volume": duration*intensity,
                       "hiatus_after_steps": gaps[i]*scale if i < len(gaps) else 0.,
                       "offset_x": radius*math.cos(angle), "offset_z": radius*math.sin(angle)})
    return result


def _formation_kernel(radius):
    value = np.clip(1 - np.asarray(radius)**2, 0., 1.)
    return value**3


def formation_uplift(feature, along, across, radius):
    """Union of unequal compact vent mountains over one continuous seafloor base.

    No contribution extends outside the feature support. The maximum union
    bounds overlapping bodies rather than summing them into a new land bridge.
    """
    seed = feature.subseed
    amplitude = max(0., feature.peak_elevation_m-feature.base_elevation_m)
    if feature.outline_shape in ("embayed", "curved", "crescent"):
        distance = _coastal_body_distance(feature, along, across)
        # Sea intersects distance=1 on the reference seabed. The continuation
        # below sea joins the real bed continuously inside the fixed support.
        peak = feature.peak_elevation_m
        depth = -feature.base_elevation_m
        body = np.where(distance <= 1., depth+peak*(1-distance**2),
                        depth*np.exp(-2*peak/depth*np.maximum(0., distance-1)))
        body *= _smooth((1-radius)/.25)
        pedestal = min(.45*amplitude, -.92*feature.base_elevation_m)*_formation_kernel(radius)
        return np.maximum(pedestal, body)
    if feature.landform_role == "solitary" or feature.chain_id.startswith("hotspot:"):
        # A solitary edifice shares one summit: shoulders may change its outline,
        # but do not scatter separate vent bodies into a miniature island chain.
        width = .52 + .12*_activity_unit(seed, "solitary-width")
        aspect = .68 + .24*_activity_unit(seed, "solitary-aspect")
        summit = _formation_kernel(np.hypot(along/width, across/(width*aspect)))
        return amplitude*(.45*_formation_kernel(radius)+.55*summit)
    count = 2 + int(3*_activity_unit(seed, "body-count"))
    summit = np.zeros_like(radius)
    for i in range(count):
        offset_along = 0. if i == 0 else -.36 + .72*_activity_unit(seed, "body-along", i)
        offset_across = 0. if i == 0 else -.24 + .48*_activity_unit(seed, "body-across", i)
        width = .30 + .16*_activity_unit(seed, "body-width", i)
        aspect = .48 + .46*_activity_unit(seed, "body-aspect", i)
        strength = 1. if i == 0 else .48 + .50*_activity_unit(seed, "body-volume", i)
        body = strength*_formation_kernel(np.hypot((along-offset_along)/width,
                                         (across-offset_across)/(width*aspect)))
        summit = np.maximum(summit, body)
    pedestal = _formation_kernel(radius)
    # The shared base carries submerged saddles; each local vent adds a distinct
    # summit. All bodies and the base reach zero continuously inside unit radius.
    return amplitude*(.45*pedestal + .55*summit)


def _coastal_body_distance(feature, along, across):
    """Seeded continuous body coordinates; distance=1 is the reference coast."""
    seed = feature.subseed
    phase = 2*math.pi*_activity_unit(seed, "coast-phase")
    if feature.outline_shape == "embayed":
        angle = np.arctan2(across/feature.axis_ratio, along)
        # Unequal broad headlands and bays, rather than evenly spaced teeth.
        bay_angle = np.arctan2(np.sin(angle-phase), np.cos(angle-phase))
        width = .24*(1+.22*np.sin(3*angle+phase)+.12*np.sin(5*angle-.7*phase)
                     -.32*np.exp(-(bay_angle/.42)**2))
        return np.hypot(along, across/feature.axis_ratio)/width
    if feature.outline_shape == "curved":
        bend = .055*np.sin(2.4*along/.28)
        width = .09*(1+.18*np.tanh(3*along/.28))
        return np.hypot(along/.28, (across-bend)/width)
    # The activity anchor is on the back of the arc, not in its wet bay.
    # Independent arm extents and changing thickness avoid a symmetric C.
    arc_radius = .22
    angle = np.mod(np.arctan2(across, along-arc_radius), 2*math.pi)
    start = .85+.35*_activity_unit(seed, "crescent-start")
    end = 5.05+.40*_activity_unit(seed, "crescent-end")
    radial = np.abs(np.hypot(along-arc_radius, across)-arc_radius)
    width = .085*(1+.22*np.tanh(across/.12+.6*math.sin(phase)))
    distance = radial/width
    endpoints = [np.hypot(along-arc_radius-arc_radius*math.cos(a), across-arc_radius*math.sin(a))
                 /width for a in (start, end)]
    return np.where((angle >= start)&(angle <= end), distance, np.minimum(*endpoints))

# Static volcanic morphology.
VOLCANO_STAGES = ("young", "mature", "caldera", "eroded")




def volcano_authority(radius_local):
    """Own edifice and apron, fading C1 into the existing submarine base."""
    return _smooth((.55 - np.asarray(radius_local)) / .19)


def _geometry(feature):
    """Fixed purpose-separated parameters, independent of samples and stage."""
    digest = hashlib.sha256(f"ocean-island-volcanic-edifices-v5:{feature.subseed}".encode()).digest()
    return np.frombuffer(digest, dtype=np.uint8).astype(float)/255.


def _cone(distance, radius):
    return np.maximum(0., 1 - (distance/radius)**1.15)**1.45


def _cell_hash(ix, iz, seed, purpose):
    salt = int.from_bytes(hashlib.sha256(f"volcanic-lava-v5:{seed}:{purpose}".encode()).digest()[:8], "little")
    with np.errstate(over="ignore"):
        value = np.asarray(ix, dtype=np.int64).astype(np.uint64)*np.uint64(0x9E3779B185EBCA87)
        value = value ^ (np.asarray(iz, dtype=np.int64).astype(np.uint64)*np.uint64(0xC2B2AE3D27D4EB4F)) ^ np.uint64(salt)
        value ^= value >> np.uint64(30)
        value *= np.uint64(0xBF58476D1CE4E5B9)
        value ^= value >> np.uint64(27)
        value *= np.uint64(0x94D049BB133111EB)
        value ^= value >> np.uint64(31)
    return (value >> np.uint64(11)).astype(float)/2**53


def _lattice_value(x, z, seed, purpose):
    ix, iz = np.floor(x).astype(np.int64), np.floor(z).astype(np.int64)
    fx, fz = x-ix, z-iz
    fx = fx**3*(fx*(fx*6-15)+10)
    fz = fz**3*(fz*(fz*6-15)+10)
    return ((1-fz)*((1-fx)*_cell_hash(ix, iz, seed, purpose)+fx*_cell_hash(ix+1, iz, seed, purpose))
            + fz*((1-fx)*_cell_hash(ix, iz+1, seed, purpose)+fx*_cell_hash(ix+1, iz+1, seed, purpose)))*2-1


def _lava_cells(x_m, z_m, spacing_m, seed):
    """C2 compact soft Voronoi value field with a fixed 3x3 site stencil.

    Sites stay .26..74 inside their cells. The 1.25-cell compact radius is
    smaller than the 1.26 minimum distance to every omitted site, so a stencil
    replacement never introduces a nonzero weight at either side of a seam.
    """
    x, z = np.broadcast_arrays(np.asarray(x_m, float)/spacing_m, np.asarray(z_m, float)/spacing_m)
    warped_x = x + .48*_lattice_value(x/1.7, z/1.7, seed, "warp-x")
    warped_z = z + .48*_lattice_value(x/1.7, z/1.7, seed, "warp-z")
    ix, iz = np.floor(warped_x).astype(np.int64), np.floor(warped_z).astype(np.int64)
    weighted, total = np.zeros(x.shape), np.zeros(x.shape)
    for dz in (-1, 0, 1):
        for dx in (-1, 0, 1):
            sx, sz = ix+dx, iz+dz
            site_x = sx+.26+.48*_cell_hash(sx, sz, seed, "site-x")
            site_z = sz+.26+.48*_cell_hash(sx, sz, seed, "site-z")
            distance2 = (warped_x-site_x)**2+(warped_z-site_z)**2
            weight = np.maximum(0., 1-distance2/1.25**2)**4*np.exp(-distance2/.19)
            weighted += weight*(2*_cell_hash(sx, sz, seed, "thickness")-1)
            total += weight
    return weighted/total


def volcano_profile(feature, radius_local, angle_rad, *, lava_strength=1.):
    """Edifice height with bounded domain-warped lava accumulation geometry.

    Voronoi cells represent unequal overlapping accumulation thickness, never
    F2-F1 cracks. Coarse and medium flow units are distinct from generic noise.
    Zero strength is the exact pre-lava v5 profile. Summit interiors and the
    near-sea/submarine surface are masked; the eroded remnant is less affected.
    """
    profile = _edifice_profile(feature, radius_local, angle_rad)
    if lava_strength == 0:
        return profile
    radius, angle = np.broadcast_arrays(np.asarray(radius_local, float), np.asarray(angle_rad, float))
    x_m = radius*np.cos(angle)*feature.support_radius_m
    z_m = radius*np.sin(angle)*feature.support_radius_m
    # Coarse nonradial deformation changes the cone/rim outline itself, rather
    # than putting tiny stones on an otherwise exact surface of revolution.
    broad = _lava_cells(x_m, z_m, 6200., feature.subseed+2)
    broad_z = _lava_cells(x_m, z_m, 6200., feature.subseed+3)
    deformation_mask = _smooth((.42-radius)/.10)*_smooth(profile/.10)
    warp_m = lava_strength*deformation_mask*feature.support_radius_m*.008
    warped_x, warped_z = x_m+warp_m*broad, z_m+warp_m*broad_z
    warped_radius = np.hypot(warped_x, warped_z)/feature.support_radius_m
    warped_angle = np.arctan2(warped_z, warped_x)
    apron_expansion = .14*lava_strength*(.5+.5*broad)
    expanded = _edifice_profile(feature, radius, angle, apron_expansion=apron_expansion)
    deformed = _edifice_profile(feature, warped_radius, warped_angle, apron_expansion=apron_expansion)
    profile = expanded+deformation_mask*(deformed-expanded)
    coarse = .65*broad+.35*_lava_cells(x_m, z_m, 2100., feature.subseed)
    medium = _lava_cells(x_m, z_m, 720., feature.subseed+1)
    values = _geometry(feature)
    direction = 2*np.pi*values[0]
    lava_x = x_m/feature.support_radius_m*np.cos(direction)+z_m/feature.support_radius_m*np.sin(direction)
    lava_z = -x_m/feature.support_radius_m*np.sin(direction)+z_m/feature.support_radius_m*np.cos(direction)
    cone_x, cone_z = lava_x-.035*(values[4]-.5), lava_z-.035*(values[5]-.5)
    summit_distance = np.hypot(cone_x, cone_z)
    inner = {"young": .008, "mature": .065, "caldera": .030, "eroded": .065}[feature.volcano_stage]
    if feature.volcano_stage == "mature":
        summit_distance = np.minimum(summit_distance, np.hypot(cone_x-.023, cone_z+.012)+.010)
    mask = _smooth((summit_distance-inner)/.025)*_smooth((.48-radius)/.12)*_smooth(profile/.30)
    upper_weight = {"young": 1., "mature": 1., "caldera": .85, "eroded": .35}[feature.volcano_stage]
    stage_weight = 1-(1-upper_weight)*_smooth((.20-radius)/.08)
    delta = lava_strength*stage_weight*mask*(.090*coarse+.026*medium)
    return profile+delta


def _edifice_profile(feature, radius_local, angle_rad, *, apron_expansion=0.):
    """Absolute height / target peak, including a submerged joining skirt.

    Angles are relative to feature.orientation_rad. Upper cones are eccentric
    relative to the low lava apron; spatial support stays in the same island.
    Erosional changes vanish before the apron, so they cannot cut seafloor.
    """
    radius, angle = np.broadcast_arrays(np.asarray(radius_local, dtype=float),
                                        np.asarray(angle_rad, dtype=float))
    values = _geometry(feature)
    along, across = radius*np.cos(angle), radius*np.sin(angle)
    direction = 2*np.pi*values[0]
    lava_x = along*np.cos(direction) + across*np.sin(direction)
    lava_z = -along*np.sin(direction) + across*np.cos(direction)
    # A broad low lava apron with an elongated tongue and an offset second lobe.
    stretch = 1.02 + .20*values[1]
    apron_distance = np.hypot((lava_x-.028)/stretch, lava_z/(.90+.12*values[2]))/(1+apron_expansion)
    apron = .22*(1-_smooth((apron_distance-.055)/.29))
    tongue_distance = np.hypot((lava_x-.12)/(.25+.035*values[3]), (lava_z+.025)/.15)/(1+.6*apron_expansion)
    apron += .055*np.maximum(0., 1-tongue_distance**2)**2
    apron -= 2.4*_smooth((apron_distance-.30)/.34)

    centre_x = .035*(values[4]-.5)
    centre_z = .035*(values[5]-.5)
    cone_x, cone_z = lava_x-centre_x, lava_z-centre_z
    distance = np.hypot(cone_x, cone_z/(.90+.12*values[6]))
    cone_radius = .083+.014*values[7]
    stage = feature.volcano_stage
    if stage == "young":
        upper = .88*_cone(distance, cone_radius)
        crater_radius = .012+.003*values[8]
        upper -= .32*(1-_smooth(distance/crater_radius))
        upper += .055*np.exp(-((distance-crater_radius)/.0035)**2)
        return apron + upper
    if stage == "mature":
        # An older shoulder encloses an offset younger vent with a smaller pit.
        shoulder = .91*_cone(distance, cone_radius*1.50)
        shoulder -= .31*(1-_smooth((distance-.018)/.023))
        vent_distance = np.hypot(cone_x-.023, cone_z+.012)
        active = .96*_cone(vent_distance, cone_radius*.78)
        active -= .30*(1-_smooth(vent_distance/.011))
        return apron + np.maximum(shoulder, active)
    if stage == "caldera":
        # Broad basin, steep inner wall and a continuous raised annular rim.
        rim_radius = .052+.007*values[9]
        rim_distance = np.hypot(cone_x/1.08, cone_z/.93)
        outer = .66*(1-_smooth((rim_distance-rim_radius)/.070))
        basin = .53*(1-_smooth((rim_distance-rim_radius*.70)/(rim_radius*.30)))
        rim = .075*np.exp(-((rim_distance-rim_radius)/.007)**2)
        return apron + outer - basin + rim
    if stage == "eroded":
        # One broad amphitheatre opening to the low slope. Cartesian distances
        # and the outward widening mouth avoid radial slots or enclosed pits.
        upper = .67*_cone(distance, cone_radius*1.22)
        collapse_direction = 2*np.pi*values[10]
        outward = cone_x*np.cos(collapse_direction)+cone_z*np.sin(collapse_direction)
        lateral = -cone_x*np.sin(collapse_direction)+cone_z*np.cos(collapse_direction)
        bend = .012*np.sin(np.clip(outward/.10, -1, 1)*2)
        width = .027+.27*np.maximum(0., outward)
        mouth = np.exp(-((lateral-bend)/width)**4)
        head = _smooth((outward+.022)/.038)
        collapse = .62*head*mouth*_smooth((.135-distance)/.045)
        upper *= 1-collapse
        remnant = .075*np.exp(-((cone_x+.032)/.020)**2-((cone_z-.022)/.027)**2)
        return apron + upper + remnant
    raise ValueError("volcano_profile requires a special volcanic stage")

# Frozen source, configuration and authoritative feature records.
@dataclass(frozen=True, slots=True, init=False)
class PlateOceanSource:
    """Validated finite source. Origin is the lower corner, samples are cell centres.

    ``identity`` is the original plate product identity; ``world_seed`` retains
    its true seed even when the island configuration uses a newer seed.
    """

    grid: object
    identity: str
    world_seed: int
    source_kind: str
    elevation_m: np.ndarray
    plate_id: np.ndarray
    continental_fraction: np.ndarray
    ocean_connected: np.ndarray
    velocities_m_per_step: np.ndarray
    _provenance_json: str

    def __init__(self, grid, arrays, identity, world_seed, source_kind="declared-test-source", provenance=None):
        if set(grid) != {"origin_x_m", "origin_z_m", "spacing_m", "shape_zx"}:
            raise ValueError("invalid source grid")
        shape = tuple(grid["shape_zx"])
        if (len(shape) != 2 or any(type(v) is not int or v < 2 for v in shape)
                or math.prod(shape) > MAX_SOURCE_CELLS):
            raise ValueError("source grid exceeds cell budget or is invalid")
        if any(type(grid[k]) not in (int, float) or not math.isfinite(grid[k]) for k in ("origin_x_m", "origin_z_m", "spacing_m")) or grid["spacing_m"] <= 0:
            raise ValueError("invalid source coordinates")
        if type(world_seed) is not int or not 0 <= world_seed < 2**63:
            raise ValueError("invalid source world seed")
        if not isinstance(identity, str) or len(identity) != 64 or any(c not in "0123456789abcdef" for c in identity):
            raise ValueError("invalid source identity")
        if set(arrays) != set(SOURCE_FIELDS):
            raise ValueError("missing or unexpected source fields")
        for name in SOURCE_FIELDS:
            value = np.asarray(arrays[name])
            if name == "velocities_m_per_step":
                valid = value.ndim == 2 and value.shape[1] == 2 and 1 <= len(value) <= 4096 and value.dtype.kind == "f"
            else:
                valid = value.shape == shape and value.dtype.kind in "fiu" and name not in ("plate_id", "ocean_connected")
                if name == "plate_id":
                    valid = value.shape == shape and value.dtype.kind in "iu"
                if name == "ocean_connected":
                    valid = value.shape == shape and value.dtype == np.dtype(bool)
            if not valid or not np.isfinite(value).all():
                raise ValueError("invalid source field: " + name)
            object.__setattr__(self, name, _frozen_array(value))
        if np.any((self.plate_id < 0) | (self.plate_id >= len(self.velocities_m_per_step))):
            raise ValueError("source plate index outside velocity table")
        if np.any((self.continental_fraction < 0) | (self.continental_fraction > 1)):
            raise ValueError("source continental fraction outside [0,1]")
        if np.any(self.ocean_connected & (self.elevation_m >= 0)):
            raise ValueError("source ocean includes land")
        clean_grid = dict(grid, shape_zx=shape)
        endpoints = (grid["origin_x_m"], grid["origin_z_m"], grid["origin_x_m"] + shape[1] * grid["spacing_m"], grid["origin_z_m"] + shape[0] * grid["spacing_m"])
        if any(not math.isfinite(v) or abs(v) > 1e12 for v in endpoints):
            raise ValueError("source coordinate precision/domain bound exceeded")
        if endpoints[2] <= endpoints[0] or endpoints[3] <= endpoints[1] or grid["spacing_m"] < max(1., *(abs(v) for v in endpoints)) * np.finfo(float).eps * 16:
            raise ValueError("source spacing is below absolute-coordinate precision")
        object.__setattr__(self, "grid", MappingProxyType(clean_grid))
        object.__setattr__(self, "identity", identity)
        object.__setattr__(self, "world_seed", world_seed)
        object.__setattr__(self, "source_kind", source_kind)
        object.__setattr__(self, "_provenance_json", canonical_json(provenance or {}))

    @property
    def bounds_m(self):
        g = self.grid
        return (g["origin_x_m"], g["origin_z_m"], g["origin_x_m"] + g["spacing_m"] * g["shape_zx"][1], g["origin_z_m"] + g["spacing_m"] * g["shape_zx"][0])

    @property
    def sea_level_m(self):
        return 0.0

    @classmethod
    def _from_validated(cls, manifest, arrays, kind):
        config = manifest["config"]
        grid = {"origin_x_m": config["origin_x_m"], "origin_z_m": config["origin_z_m"], "spacing_m": config["cell_size_m"], "shape_zx": config["shape"]}
        return cls(grid, {name: arrays["final/" + name] for name in SOURCE_FIELDS}, manifest["identity"], config["world_seed"], kind, manifest)

    @classmethod
    def from_product(cls, frozen):
        from .tectonic import FrozenTectonicProduct

        if not isinstance(frozen, FrozenTectonicProduct):
            raise TypeError("expected FrozenTectonicProduct")
        checked = FrozenTectonicProduct(frozen.manifest, frozen.arrays)
        return cls._from_validated(checked.manifest, checked.arrays, "tectonic-frozen")

    @classmethod
    def from_npz(cls, path, expected_identity=None):
        manifest, arrays = _archive(path)
        if manifest.get("schema") == "dream-world-skeleton-plate-v1":
            payload = dict(manifest)
            identity = payload.pop("identity", None)
            if identity != _identity(payload):
                raise ValueError("source manifest identity mismatch")
            if set(arrays) != set(manifest["arrays"]):
                raise ValueError("source array inventory mismatch")
            for key, value in arrays.items():
                expected = manifest["arrays"][key]
                if (expected != {"shape": list(value.shape), "dtype": str(value.dtype), "sha256": array_sha256_raw(value)} or not np.isfinite(value).all()):
                    raise ValueError("source array SHA/shape/dtype mismatch: " + key)
            source = cls._from_validated(manifest, arrays, "dream-skeleton")
        else:
            from .tectonic import FrozenTectonicProduct

            source = cls.from_product(FrozenTectonicProduct(manifest, arrays))
        if expected_identity is not None and source.identity != expected_identity:
            raise ValueError("unexpected source identity")
        return source

    def sample(self, x_m, z_m):
        x, z = np.broadcast_arrays(np.asarray(x_m, dtype=float), np.asarray(z_m, dtype=float))
        xmin, zmin, xmax, zmax = self.bounds_m
        if (not np.isfinite(x).all() or not np.isfinite(z).all() or np.any((x < xmin) | (x >= xmax) | (z < zmin) | (z >= zmax))):
            raise ValueError("query outside finite source domain or nonfinite")
        spacing = self.grid["spacing_m"]
        nz, nx = self.grid["shape_zx"]
        gx = np.clip((x - xmin) / spacing - .5, 0, nx - 1)
        gz = np.clip((z - zmin) / spacing - .5, 0, nz - 1)
        ix, iz = np.floor(gx).astype(np.int64), np.floor(gz).astype(np.int64)
        jx, jz = np.minimum(ix + 1, nx - 1), np.minimum(iz + 1, nz - 1)
        fx, fz = gx - ix, gz - iz
        result = {}
        for name in SOURCE_FIELDS[:-1]:
            field = getattr(self, name)
            if name in ("plate_id", "ocean_connected"):
                value = field[np.floor(gz + .5).astype(np.int64), np.floor(gx + .5).astype(np.int64)]
            else:
                value = (1 - fz) * ((1 - fx) * field[iz, ix] + fx * field[iz, jx]) + fz * ((1 - fx) * field[jz, ix] + fx * field[jz, jx])
            result[name] = np.array(value)
        # The continuous confidence avoids a nearest-ocean discontinuity at coasts.
        field = self.ocean_connected
        result["ocean_confidence"] = (1 - fz) * ((1 - fx) * field[iz, ix] + fx * field[iz, jx]) + fz * ((1 - fx) * field[jz, ix] + fx * field[jz, jx])
        return result


@dataclass(frozen=True, slots=True)
class OceanIslandConfig:
    world_seed: int = WORLD_SEED
    world_type: str = "balanced"
    density: str = "medium"
    hotspot_count: int | None = None
    arcs: bool = True
    ridge: bool = True
    atolls: bool = False
    warm_water_scenario: bool = False
    candidate_cell_m: float = 160000.0
    min_hotspot_spacing_m: float = 110000.0
    stages: int = 7
    max_age_steps: float = 80.0
    max_chain_length_m: float = 300000.0
    max_support_radius_m: float = 90000.0
    max_speed_m_per_step: float = 20000.0
    boundary_spacing_m: float = 65000.0
    arc_offset_m: float = 45000.0
    max_candidates: int = 100000
    max_boundary_segments: int = 100000
    max_features: int = 10000
    max_local_features: int = 64
    max_source_cells: int = MAX_SOURCE_CELLS
    max_query_points: int = 4194304
    max_working_bytes: int = 268435456
    valley_strength: float = 1.0
    detail_strength: float = 1.0
    seabed_join_softness_m: float = 320.0
    volcanic_fraction: float = .2
    volcanic_lava_strength: float = 1.
    # Placement policy. ``absolute-slots-v1`` is the untouched default; these
    # fields are excluded from the config record under it, so old products keep
    # their exact identity. Province values are metres and chain counts.
    layout_policy: str = ABSOLUTE_LAYOUT
    province_count: int = 5
    province_radius_m: float = 600000.0
    province_hotspots: int = 6
    isolated_hotspot_count: int = 3
    motion_nodes: tuple = ()
    motion_scale_m: float = 180000.
    motion_rotation_rad: float = .65
    chain_rotation_rad: float = math.pi
    singleton_fraction: float = .25
    chain_min_length_fraction: float = .12
    # Game-track island region pre-filter (off by default; excluded from the config record when off, so
    # every existing product keeps its identity). A hotspot or arc candidate is kept only where its
    # distance to continental land is at most region_coast_km times a smooth seeded noise in [0,1]
    # (wavelength region_noise_km): islands gather off coasts in irregular groups, and candidates
    # outside the region skip all of their chain work.
    region_prefilter: bool = False
    region_coast_km: float = 2000.0
    region_noise_km: float = 1500.0

    def __post_init__(self):
        for name in ("singleton_fraction", "chain_min_length_fraction"):
            value = getattr(self, name)
            if type(value) not in (int, float) or not math.isfinite(value) or not 0 <= value <= 1:
                raise ValueError(name + " must be finite in [0,1]")
        if self.chain_min_length_fraction == 0:
            raise ValueError("chain_min_length_fraction must be positive")
        if type(self.chain_rotation_rad) not in (int, float) or not math.isfinite(self.chain_rotation_rad) or not 0 <= self.chain_rotation_rad <= math.pi:
            raise ValueError("chain_rotation_rad must be finite in [0,pi] radians")
        if type(self.motion_scale_m) not in (int, float) or not math.isfinite(self.motion_scale_m) or not 1000 <= self.motion_scale_m <= 5e6:
            raise ValueError("motion_scale_m must be finite in [1000,5000000] metres")
        if type(self.motion_rotation_rad) not in (int, float) or not math.isfinite(self.motion_rotation_rad) or not 0 <= self.motion_rotation_rad <= math.pi:
            raise ValueError("motion_rotation_rad must be finite in [0,pi] radians")
        if type(self.volcanic_lava_strength) not in (int, float) or not math.isfinite(self.volcanic_lava_strength) or not 0 <= self.volcanic_lava_strength <= 2:
            raise ValueError("volcanic_lava_strength must be finite in [0,2]")
        if type(self.volcanic_fraction) not in (int, float) or not math.isfinite(self.volcanic_fraction) or not 0 <= self.volcanic_fraction <= 1:
            raise ValueError("volcanic_fraction must be finite in [0,1]")
        if type(self.world_seed) is not int or not 0 <= self.world_seed < 2**63:
            raise ValueError("world_seed must be an integer in [0,2**63)")
        if self.world_type not in ("balanced", "archipelago", "continental", "oceanic", "waterworld", "islands", "multi-continent", "pangaea", "two-continents", "inland-sea") or self.density not in ("none", "low", "medium", "high"):
            raise ValueError("unsupported world_type or density")
        for name in ("arcs", "ridge", "atolls", "warm_water_scenario"):
            if type(getattr(self, name)) is not bool:
                raise ValueError(name + " must be boolean")
        if self.atolls and not self.warm_water_scenario:
            raise ValueError("atolls require an explicitly declared warm_water_scenario")
        if self.hotspot_count is not None and (type(self.hotspot_count) is not int or not 0 <= self.hotspot_count <= 10000):
            raise ValueError("invalid finite hotspot_count")
        for name in ("candidate_cell_m", "min_hotspot_spacing_m", "max_age_steps", "max_chain_length_m", "max_support_radius_m", "max_speed_m_per_step", "boundary_spacing_m", "arc_offset_m"):
            value = getattr(self, name)
            if type(value) not in (float, int) or not math.isfinite(value) or value <= 0:
                raise ValueError(name + " must be finite and positive")
        object.__setattr__(self, "motion_nodes", normalize_motion_nodes(self.motion_nodes, self.max_speed_m_per_step))
        for name, upper in (("stages", 16), ("max_candidates", 1000000), ("max_boundary_segments", 1000000), ("max_features", 20000), ("max_local_features", 512), ("max_source_cells", MAX_SOURCE_CELLS), ("max_query_points", 8388608), ("max_working_bytes", 1073741824)):
            value = getattr(self, name)
            if type(value) is not int or not 1 <= value <= upper:
                raise ValueError(name + " outside budget range")
        if self.stages < 3 or self.max_support_radius_m > 200000 or self.max_chain_length_m > 1000000 or self.max_age_steps > 10000 or self.max_speed_m_per_step > 100000:
            raise ValueError("stage, support, age, speed or chain hard limit exceeded")
        if not 1 <= self.candidate_cell_m <= 1e9 or self.boundary_spacing_m > 1e6 or self.arc_offset_m > 1e6:
            raise ValueError("candidate cell, boundary spacing or arc offset outside coordinate budget")
        if self.min_hotspot_spacing_m > 4 * self.candidate_cell_m:
            raise ValueError("hotspot neighbour stencil exceeds fixed five-cell halo")
        if type(self.valley_strength) not in (int, float) or not math.isfinite(self.valley_strength) or not 0 <= self.valley_strength <= 2:
            raise ValueError("valley_strength must be finite in [0,2]")
        if type(self.detail_strength) not in (int, float) or not math.isfinite(self.detail_strength) or not 0 <= self.detail_strength <= 2:
            raise ValueError("detail_strength must be finite in [0,2]")
        if type(self.seabed_join_softness_m) not in (int, float) or not math.isfinite(self.seabed_join_softness_m) or not 0 <= self.seabed_join_softness_m <= 320:
            raise ValueError("seabed_join_softness_m must be finite in [0,320]")
        if self.layout_policy not in LAYOUT_POLICIES:
            raise ValueError("unsupported layout_policy")
        if type(self.region_prefilter) is not bool:
            raise ValueError("region_prefilter must be a bool")
        for name, low, high in (("region_coast_km", 50., 5000.), ("region_noise_km", 100., 20000.)):
            value = getattr(self, name)
            if type(value) not in (int, float) or not math.isfinite(value) or not low <= value <= high:
                raise ValueError(f"{name} must be finite in [{low:g},{high:g}]")
        for name, upper in (("province_count", 256), ("province_hotspots", 256), ("isolated_hotspot_count", 256)):
            value = getattr(self, name)
            if type(value) is not int or not 1 <= value <= upper:
                raise ValueError(name + " outside province budget range")
        if (type(self.province_radius_m) not in (int, float) or not math.isfinite(self.province_radius_m)
                or not 1e3 <= self.province_radius_m <= 5e6):
            raise ValueError("province_radius_m must be finite in [1000,5000000] metres")
        if self.layout_policy == CLUSTERED_LAYOUT:
            # Chain counts are hard caps, never a silent truncation: a request that
            # asks for more chains than the fixed budget is rejected up front.
            if self.province_count * self.province_hotspots > MAX_PROVINCE_CHAINS:
                raise ValueError("province_count*province_hotspots exceeds the province chain budget")
            if self.isolated_hotspot_count > MAX_ISOLATED_CHAINS:
                raise ValueError("isolated_hotspot_count exceeds the isolated chain budget")
            if self.hotspot_count is not None:
                raise ValueError("hotspot_count is not part of the clustered layout; use province_hotspots")


@dataclass(frozen=True, slots=True)
class OceanIslandFeature:
    feature_id: str
    chain_id: str
    kind: str
    center_x_m: float
    center_z_m: float
    support_radius_m: float
    peak_elevation_m: float
    base_elevation_m: float
    stage: int
    age_steps: float
    plate_id: int
    boundary_id: str | None
    boundary_kind: str | None
    basis: str
    subseed: int
    orientation_rad: float
    axis_ratio: float
    hotspot_x_m: float
    hotspot_z_m: float
    velocity_x_m_per_step: float
    velocity_z_m_per_step: float
    source_identity: str
    parameter_identity: str
    algorithm: str = ALGORITHM
    declared_generated: bool = True
    volcano_stage: str = "none"
    boundary_anchor_x_m: float | None = None
    boundary_anchor_z_m: float | None = None
    boundary_normal_x: float | None = None
    boundary_normal_z: float | None = None
    boundary_tangent_x: float | None = None
    boundary_tangent_z: float | None = None
    upper_plate_id: int | None = None
    boundary_relative_velocity_m_per_step: float | None = None
    landform_role: str = "chain"
    outline_shape: str = "compact"


def _config_record(config, algorithm):
    if algorithm != ALGORITHM:
        raise ValueError("historical configuration requires the frozen reader")
    record = asdict(config)
    if config.volcanic_lava_strength == 0:
        record.pop("volcanic_lava_strength")
    if config.layout_policy != CLUSTERED_LAYOUT:
        record.pop("layout_policy")
        for name in PROVINCE_FIELDS:
            record.pop(name)
    if not config.region_prefilter:
        for name in REGION_FIELDS:
            record.pop(name)
    return record


REGION_FIELDS = ("region_prefilter", "region_coast_km", "region_noise_km")
_REGION_DISTANCE_CACHE = {}


def _continent_distance_km(source):
    """Distance in km from each source cell to the nearest continental (>= 0 m) cell; the plate source is
    a torus, so the distance wraps in both directions."""
    cached = _REGION_DISTANCE_CACHE.get(source.identity)
    if cached is None:
        land = np.asarray(source.elevation_m) >= 0
        nz, nx = land.shape
        pz, px = nz // 2, nx // 2
        wide = np.pad(~land, ((pz, pz), (px, px)), mode="wrap")
        dist = ndimage.distance_transform_edt(wide)[pz:pz+nz, px:px+nx] * source.grid["spacing_m"] / 1000.
        _REGION_DISTANCE_CACHE.clear()
        cached = _REGION_DISTANCE_CACHE[source.identity] = dist
    return cached


def _in_island_region(source, config, x, z):
    """Game-track pre-filter: inside the noisy coastal island region (see OceanIslandConfig.region_*)."""
    dist = _continent_distance_km(source)
    g = source.grid
    nz, nx = dist.shape
    ix = min(nx - 1, max(0, int((x - g["origin_x_m"]) // g["spacing_m"])))
    iz = min(nz - 1, max(0, int((z - g["origin_z_m"]) // g["spacing_m"])))
    wavelength = config.region_noise_km * 1000.
    noise = .5 + .5 * float(_lattice_value(np.array(x / wavelength), np.array(z / wavelength),
                                           config.world_seed, "island-region"))
    return float(dist[iz, ix]) <= config.region_coast_km * noise

@dataclass(frozen=True, slots=True)
class OceanIslandValleyPath:
    """Bounded normalized-local polyline; branches join an exact parent node.

    Points rotate by feature.orientation_rad and scale by support_radius_m.
    Path derivation uses only the immutable feature subseed and this v2 domain.
    """
    path_id: str
    parent_path_id: str | None
    join_parent_node: int | None
    points_local: tuple
    half_widths_local: tuple
    depth_fraction: float


@dataclass(frozen=True, slots=True)
class OceanIslandValleyDomain:
    feature_id: str
    estimated_emerged_area_m2: float
    equivalent_emerged_diameter_m: float
    estimated_exposed_relief_m: float
    activation: float


_VALLEY_DOMAIN_CACHE = {}


def _valley_domains(source, features, detail_strength=1., volcanic_lava_strength=1.):
    """Per-feature valley activation. One prepare run constructs, saves and reloads the same product
    several times; the result depends only on the source content, the features and the two strengths,
    so it is computed once per process for that exact key."""
    key = (source.identity, tuple(features), float(detail_strength), float(volcanic_lava_strength))
    cached = _VALLEY_DOMAIN_CACHE.get(key)
    if cached is None:
        cached = _valley_domains_uncached(source, features, detail_strength, volcanic_lava_strength)
        _VALLEY_DOMAIN_CACHE.clear()          # keep only the latest product
        _VALLEY_DOMAIN_CACHE[key] = cached
    return dict(cached)


def _valley_domains_uncached(source, features, detail_strength=1., volcanic_lava_strength=1.):
    result = {}
    angles = (np.arange(48) + .5) * 2 * math.pi / 48
    radial_edges = np.linspace(0., 1., 97)
    radii = (radial_edges[:-1] + radial_edges[1:]) * .5
    normalized_area = np.pi / 48 * np.diff(radial_edges**2)[:, None]
    bounds = source.bounds_m
    for feature in features:
        area, relief = 0., 0.
        if feature.kind != "atoll" and feature.peak_elevation_m > 0:
            r = feature.support_radius_m
            x = feature.center_x_m + r * radii[:, None] * np.cos(angles)[None, :]
            z = feature.center_z_m + r * radii[:, None] * np.sin(angles)[None, :]
            valid = (x >= bounds[0]) & (x < bounds[2]) & (z >= bounds[1]) & (z < bounds[3])
            if np.any(valid):
                fields = source.sample(x[valid], z[valid])
                weight = _feature_weight(feature, _coastal_weight(fields))
                uncut, _ = _shape(feature, x[valid], z[valid], fields["elevation_m"], valley_strength=0.,
                                  surface_weight=weight, detail_strength=detail_strength, volcanic_lava_strength=volcanic_lava_strength)
                height = fields["elevation_m"] + weight * uncut
                emerged = (fields["elevation_m"] < 0) & (height >= 0) & (weight > 0)
                area = float(np.sum(np.broadcast_to(normalized_area * r*r, x.shape)[valid][emerged]))
                if np.any(emerged):
                    relief = max(0., float(np.max(height[emerged])))
                # Include the exact centre in the summit estimate (its area is
                # zero); polar quadrature's first finite ring can miss a peak.
                center = source.sample(feature.center_x_m, feature.center_z_m)
                center_weight = _feature_weight(feature, _coastal_weight(center))
                center_up = _shape(feature, np.array(feature.center_x_m), np.array(feature.center_z_m), center["elevation_m"], valley_strength=0.,
                                   surface_weight=center_weight, detail_strength=detail_strength, volcanic_lava_strength=volcanic_lava_strength)[0]
                if center["elevation_m"] < 0:
                    relief = max(relief, float(center["elevation_m"] + center_up * center_weight))
        diameter = 2 * math.sqrt(area / math.pi)
        activation = float(_smooth((diameter - 20000.) / 20000.) * _smooth((relief - 600.) / 900.))
        result[feature.feature_id] = OceanIslandValleyDomain(feature.feature_id, area, diameter, relief, activation)
    return result


def _valley_unit(feature, purpose, *keys):
    digest = hashlib.sha256(canonical_json([VALLEY_RANDOM_DOMAIN, feature.subseed, purpose, *keys]).encode()).digest()
    return int.from_bytes(digest[:8], "big") / 2**64


def valley_paths(feature):
    """Reconstruct at most 15 fixed seven-node curves, with no growing cache.

    This is a declared geometric drainage proxy, not flow routing. Main valleys
    follow different lengths and bends from separate heads around the summit;
    two tributaries merge into each main valley at distinct mid-slope nodes.
    """
    if not isinstance(feature, OceanIslandFeature):
        raise TypeError("expected OceanIslandFeature")
    if feature.kind == 'atoll' or feature.peak_elevation_m <= 0:
        return ()
    count = 3 + int(3 * _valley_unit(feature, "main-count"))
    # Irregular cumulative gaps, rather than sectors with equal angle spacing.
    gaps = np.array([.4 + 1.3 * _valley_unit(feature, "main-angle-gap", i) for i in range(count)])
    angles = 2 * math.pi * np.r_[0., np.cumsum(gaps[:-1])] / gaps.sum()
    angles += 2 * math.pi * _valley_unit(feature, "network-orientation")
    paths = []
    for index, angle in enumerate(angles):
        head = .025 + .03 * _valley_unit(feature, "head-radius", index)
        end = .17 + .065 * _valley_unit(feature, "outlet-radius", index)
        radial = np.linspace(head, end, 7)
        phase = _valley_unit(feature, "bend-sign", index) * 2 - 1
        bend = (.22 + .3 * _valley_unit(feature, "bend-size", index)) * (1 if phase >= 0 else -1)
        t = np.linspace(0, 1, 7)
        curved_angle = angle + bend * t + .11 * np.sin(np.pi * t) * (2 * _valley_unit(feature, "head-bend", index) - 1)
        offset = np.array([.025 * (2 * _valley_unit(feature, "head-x", index) - 1), .025 * (2 * _valley_unit(feature, "head-z", index) - 1)])
        points = np.column_stack((radial * np.cos(curved_angle), radial * np.sin(curved_angle))) + offset
        widths = (.006 + .007 * _valley_unit(feature, "width", index)) * (.55 + .7 * t)
        path_id = f"main:{index}"
        paths.append(OceanIslandValleyPath(path_id, None, None, tuple(map(tuple, points.tolist())), tuple(widths.tolist()), .75 + .25 * _valley_unit(feature, "depth", index)))
        for branch in range(2):
            node = 2 + branch
            join = points[node]
            join_radius = float(np.linalg.norm(join))
            join_angle = math.atan2(join[1], join[0])
            sign = -1 if branch == 0 else 1
            head_angle = join_angle + sign * (.32 + .36 * _valley_unit(feature, "tributary-angle", index, branch))
            head_radius = join_radius * (.38 + .16 * _valley_unit(feature, "tributary-length", index, branch))
            branch_head = head_radius * np.array([math.cos(head_angle), math.sin(head_angle)])
            chord = join - branch_head
            perpendicular = np.array([-chord[1], chord[0]])
            control = (branch_head + join) / 2 + perpendicular * (.22 + .18 * _valley_unit(feature, "tributary-bend", index, branch)) * sign
            branch_points = ((1-t)**2)[:, None] * branch_head + (2*t*(1-t))[:, None] * control + (t*t)[:, None] * join
            # Endpoint joins the exact node, avoiding numerical drift at a fork.
            branch_points[-1] = join
            branch_widths = widths[node] * (.43 + .57 * t)
            paths.append(OceanIslandValleyPath(f"branch:{index}:{branch}", path_id, node,
                         tuple(map(tuple, branch_points.tolist())), tuple(branch_widths.tolist()),
                         .5 + .2 * _valley_unit(feature, "tributary-depth", index, branch)))
    return tuple(paths)


def _valley_storage_bound(features):
    # Conservative Python-object estimate: each point owns two float objects,
    # tuple references, a width value and path bookkeeping. The derived tuple
    # is fixed once per frozen product, never an expanding point-query cache.
    eligible = sum(feature.kind != "atoll" and feature.peak_elevation_m > 0 for feature in features)
    return eligible * 15 * 7 * 192


def _valley_incision(feature, along, across, uncut_height, strength, paths=None):
    result = np.zeros(along.shape)
    if strength == 0 or feature.peak_elevation_m <= 0:
        return result
    active = uncut_height > 0
    if not np.any(active):
        return result
    qx, qz = along[active], across[active]
    influence = np.zeros(qx.shape)
    for path in valley_paths(feature) if paths is None else paths:
        points = path.points_local
        nsegments = len(points) - 1
        for index in range(nsegments):
            ax, az = points[index]
            bx, bz = points[index + 1]
            vx, vz = bx - ax, bz - az
            width_a, width_b = path.half_widths_local[index:index + 2]
            max_width = max(width_a, width_b)
            selected = ((qx > min(ax, bx) - max_width) & (qx < max(ax, bx) + max_width)
                        & (qz > min(az, bz) - max_width) & (qz < max(az, bz) + max_width))
            if not np.any(selected):
                continue
            fraction = np.clip(((qx[selected] - ax) * vx + (qz[selected] - az) * vz) / (vx*vx + vz*vz), 0., 1.)
            distance = np.hypot(qx[selected] - ax - fraction * vx, qz[selected] - az - fraction * vz)
            width = width_a + (width_b - width_a) * fraction
            progress = (index + fraction) / nsegments
            taper = _smooth(progress / .2)
            if path.parent_path_id is None:
                taper *= _smooth((1 - progress) / .25)
            depth = path.depth_fraction * taper * _kernel(distance / width)
            influence[selected] = np.maximum(influence[selected], depth)
    # A subaerial incision cannot scale with the several-km submarine pedestal.
    # It is bounded by exposed summit relief, horizontal slope scale, and local
    # positive height; smoothly zero at sea level and never cuts seabed rays.
    cap = min(240., .16 * max(0., feature.peak_elevation_m), .004 * feature.support_radius_m)
    local_cap = np.minimum(cap * _smooth(uncut_height[active] / max(50., .2 * feature.peak_elevation_m)), .3 * uncut_height[active])
    result[active] = strength * local_cap * influence
    return result


def _check_source_budget(source, config):
    cells = math.prod(source.grid["shape_zx"])
    source_bytes = sum(getattr(source, name).nbytes for name in SOURCE_FIELDS)
    if cells > config.max_source_cells or source_bytes * 4 > config.max_working_bytes:
        raise ValueError("source/working memory budget exceeded")
    if float(np.max(np.linalg.norm(source.velocities_m_per_step, axis=1))) > config.max_speed_m_per_step:
        raise ValueError("source velocity exceeds configured bound")
    return cells, source_bytes


def _check_overlap_budget(features, config):
    # Conservative bin support counts include square-circle false positives.
    overlap = {}
    bin_size = config.max_support_radius_m
    for feature in features:
        r = feature.support_radius_m
        for bz in range(math.floor((feature.center_z_m - r) / bin_size), math.floor((feature.center_z_m + r) / bin_size) + 1):
            for bx in range(math.floor((feature.center_x_m - r) / bin_size), math.floor((feature.center_x_m + r) / bin_size) + 1):
                key = (bx, bz)
                overlap[key] = overlap.get(key, 0) + 1
                if overlap[key] > config.max_local_features:
                    raise ValueError("local overlapping support budget exceeded")
    return max(overlap.values(), default=0)


def _dependencies(source, config):
    spacing = source.grid["spacing_m"]
    halo_cells = math.ceil(config.min_hotspot_spacing_m / config.candidate_cell_m) + 1
    halo_m = math.sqrt(2) * (halo_cells + 1) * config.candidate_cell_m
    local_boundary_radius = max(3 * spacing, config.boundary_spacing_m)
    interpolation = math.sqrt(2) * spacing
    hotspot = config.max_chain_length_m + config.max_support_radius_m + halo_m + interpolation
    boundary = config.arc_offset_m + config.max_support_radius_m + local_boundary_radius + interpolation
    record = {
        "hotspot_trajectory_m": config.max_chain_length_m,
        "feature_support_m": config.max_support_radius_m,
        "source_interpolation_m": interpolation,
        "hotspot_competition_distance_m": config.min_hotspot_spacing_m,
        "hotspot_hash_stencil_halo_cells": halo_cells,
        "hotspot_hash_stencil_radius_bound_m": halo_m,
        "boundary_pca_and_thinning_m": local_boundary_radius,
        "arc_offset_m": config.arc_offset_m,
        "conservative_geometry_and_hash_radius_m": max(hotspot, boundary),
        "hotspot_selection_scope": "entire finite source priority ranking" if config.hotspot_count is not None else "absolute cell threshold and fixed neighbour priorities",
        "finite_count_global_dependency": config.hotspot_count is not None,
        "preparation_scope": "whole finite frozen source; no per-window preparation API",
    }
    if config.layout_policy == CLUSTERED_LAYOUT:
        # Province placement reads the whole finite source once. The declared
        # local dependency is one province footprint plus one chain trajectory.
        record["layout_policy"] = CLUSTERED_LAYOUT
        record["province_centre_separation_m"] = PROVINCE_CENTRE_SEPARATION * config.province_radius_m
        record["province_footprint_m"] = config.province_radius_m
        record["province_selection_scope"] = "whole finite source absolute province lattice; global priority ranking; no per-window preparation"
        record["hotspot_selection_scope"] = "province-local absolute lattice inside admitted provinces plus global isolated priority"
        record["finite_count_global_dependency"] = True
        record["conservative_geometry_and_hash_radius_m"] = max(hotspot, boundary, config.province_radius_m + config.max_chain_length_m)
    record["motion_node_source_radius_m"] = 2.5*spacing
    record["motion_direction_hash_radius_m"] = 2.5*spacing+math.sqrt(2)*config.motion_scale_m
    record["motion_integration_steps"] = 128
    record["conservative_geometry_and_hash_radius_m"] = max(
        record["conservative_geometry_and_hash_radius_m"],
        config.max_chain_length_m+config.max_support_radius_m+record["motion_direction_hash_radius_m"])
    return record


def _validate_boundary_record(feature, source, config):
    fields = (feature.boundary_anchor_x_m, feature.boundary_anchor_z_m, feature.boundary_normal_x, feature.boundary_normal_z,
              feature.boundary_tangent_x, feature.boundary_tangent_z, feature.boundary_relative_velocity_m_per_step)
    if feature.kind not in ("arc", "ridge"):
        if feature.boundary_id is not None or feature.boundary_kind is not None or feature.upper_plate_id is not None or any(value is not None for value in fields):
            raise ValueError("non-boundary feature has boundary fields")
        return
    if (any(type(value) not in (int, float) or not math.isfinite(value) for value in fields)
            or not isinstance(feature.boundary_id, str) or not feature.boundary_id.startswith("face:")):
        raise ValueError("invalid boundary provenance")
    normal = np.array([feature.boundary_normal_x, feature.boundary_normal_z])
    tangent = np.array([feature.boundary_tangent_x, feature.boundary_tangent_z])
    if abs(np.linalg.norm(normal) - 1) > 1e-9 or abs(np.linalg.norm(tangent) - 1) > 1e-9 or abs(np.dot(normal, tangent)) > 1e-9:
        raise ValueError("invalid boundary tangent/normal")
    if not _inside(source.bounds_m, feature.boundary_anchor_x_m, feature.boundary_anchor_z_m):
        raise ValueError("boundary anchor outside finite source")
    if feature.kind == "arc":
        delta = np.array([feature.center_x_m - feature.boundary_anchor_x_m, feature.center_z_m - feature.boundary_anchor_z_m])
        if (feature.boundary_kind != "convergent" or feature.boundary_relative_velocity_m_per_step >= -5
                or type(feature.upper_plate_id) is not int or feature.upper_plate_id != feature.plate_id
                or not np.allclose(delta, normal * config.arc_offset_m, rtol=0, atol=1e-7)):
            raise ValueError("invalid overriding-side arc record")
    elif (feature.boundary_kind != "divergent" or feature.boundary_relative_velocity_m_per_step <= 5 or feature.upper_plate_id is not None
          or feature.center_x_m != feature.boundary_anchor_x_m or feature.center_z_m != feature.boundary_anchor_z_m):
        raise ValueError("invalid divergent ridge record")


def _smooth(value):
    value = np.clip(value, 0., 1.)
    return value * value * (3 - 2 * value)


def _kernel(radius):
    radius = np.clip(radius, 0., 1.)
    return (1 - radius)**4 * (1 + 4 * radius)


def _coastal_weight(fields):
    return (_smooth((-fields["elevation_m"] - 30) / 900) * _smooth((.45 - fields["continental_fraction"]) / .35) * _smooth(fields["ocean_confidence"]))


def _feature_weight(feature, coastal_weight):
    # A qualified reef platform has an absolute -35m lagoon / +5..11m rim.
    # Multiplying its several-kilometre uplift by even 0.95 would drown that rim.
    # Saturate inside the same >=.88 suitability used to admit the platform;
    # outside that envelope the full seabed/reef transition remains continuous.
    return _smooth(coastal_weight / .88) if feature.kind == "atoll" else coastal_weight


def _metric_noise(x, z, spacing_m, seed, purpose):
    """Bounded C2 lattice value noise in absolute metric coordinates, no cache."""
    gx, gz = np.asarray(x, dtype=float) / spacing_m, np.asarray(z, dtype=float) / spacing_m
    ix, iz = np.floor(gx).astype(np.int64), np.floor(gz).astype(np.int64)
    fx, fz = gx - ix, gz - iz
    fx = fx**3 * (fx * (fx * 6 - 15) + 10)
    fz = fz**3 * (fz * (fz * 6 - 15) + 10)
    salt = int.from_bytes(hashlib.sha256(canonical_json([DETAIL_RANDOM_DOMAIN, seed, purpose]).encode()).digest()[:8], "little")
    def corner(dx, dz):
        # uint64 modular arithmetic intentionally wraps; scalar numpy versions
        # otherwise warn even though this is the specified hash operation.
        with np.errstate(over="ignore"):
            value = (ix + dx).astype(np.uint64) * np.uint64(0x9E3779B185EBCA87) ^ (iz + dz).astype(np.uint64) * np.uint64(0xC2B2AE3D27D4EB4F) ^ np.uint64(salt)
            value ^= value >> np.uint64(30)
            value *= np.uint64(0xBF58476D1CE4E5B9)
            value ^= value >> np.uint64(27)
            value *= np.uint64(0x94D049BB133111EB)
            value ^= value >> np.uint64(31)
        return (value >> np.uint64(11)).astype(float) * (2. / 2**53) - 1.
    return (1-fz)*((1-fx)*corner(0,0)+fx*corner(1,0)) + fz*((1-fx)*corner(0,1)+fx*corner(1,1))


def _query_batch_size(point_count, feature_count, fixed_bytes, max_working_bytes):
    """Bound contributor stacks, sort/projection temporaries and output arrays.

    Count all catalog rows: an arbitrary scattered batch need not share the
    per-location overlap bound. The 192-byte row allowance covers both cut and
    uncut stacks plus the sorted active-set solve, with 512 bytes/point for
    source interpolation, shape evaluation and chunk/result handoff.
    """
    available = max_working_bytes - fixed_bytes - 224 * point_count
    per_point = 512 + 192 * max(1, feature_count)
    if available < per_point:
        raise ValueError("query exceeds combined source/output/temporary working-memory budget; split into tiles")
    return min(16384, max(1, point_count), available // per_point)


def _smooth_seabed_envelope(heights, base, softness_m, reef_mask=None):
    """One global simplex quadratic smooth-max, never pairwise accumulation.

    h are nonnegative already coast-weighted uplifts. Coexistence and the
    conservative p16 height bound are C1 away from an inactive all-zero field.
    tau shrinks continuously; S itself is used, not an interpolation with max.
    """
    maximum = np.array(np.max(heights, axis=0))
    if softness_m == 0 or heights.shape[0] < 2:
        return maximum
    total = np.sum(heights, axis=0)
    norm2 = np.sqrt(np.sum(heights**2, axis=0))
    coexist = np.maximum(0., total - norm2)
    # Scaling avoids overflow in the p16 conservative smooth upper bound.
    scale = np.maximum(maximum, 1.)
    upper = base + scale * np.sum((heights / scale)**16, axis=0)**(1/16)
    tau = softness_m * _smooth(coexist / 640.) * _smooth((-30. - upper) / 200.)
    if reef_mask is not None:
        tau *= (1 - reef_mask)
    selected = tau > 1e-10
    result = maximum.copy()
    if not np.any(selected):
        return result
    h = np.sort(heights[:, selected], axis=0)[::-1]
    t = tau[selected]
    # Centre heights to avoid cancellation; sparse simplex projection gives
    # the active set exactly after sorting all bounded local contributors.
    shifted = h - h[0]
    rank = np.arange(1, len(h)+1, dtype=float)[:, None]
    threshold = (np.cumsum(shifted, axis=0) - t) / rank
    active = shifted > threshold
    rho = np.sum(active, axis=0) - 1
    lam = threshold[rho, np.arange(h.shape[1])]
    p = np.maximum((shifted-lam)/t, 0.)
    correction = np.sum(p * shifted, axis=0) + .5*t*(1-np.sum(p*p,axis=0))
    result[selected] += correction
    return result


def _reef_cay_layout(feature):
    """Unequal disjoint angular slots on one crescent; dimensions in radians/R."""
    seed = feature.subseed
    count = 3+int(5*_activity_unit(seed, "reef-cay-count"))
    opening = .62+.18*_activity_unit(seed, "reef-opening")
    start, end = opening+.22, 2*math.pi-opening-.22
    arc_span = end-start
    weights = [.7+.8*_activity_unit(seed, "reef-cay-slot", i) for i in range(count)]
    total = sum(weights)
    records = []
    for i, weight in enumerate(weights):
        span = arc_span*weight/total
        center = start+span*(.40+.20*_activity_unit(seed, "reef-cay-position", i))
        records.append(dict(angle_rad=center,
            half_length_rad=span*(.26+.15*_activity_unit(seed, "reef-cay-length", i)),
            half_width_fraction=.024+.016*_activity_unit(seed, "reef-cay-width", i),
            radial_offset_fraction=.012*(_activity_unit(seed, "reef-cay-offset", i)-.5),
            peak_elevation_m=min(6., feature.peak_elevation_m)*( .35+.65*_activity_unit(seed, "reef-cay-height", i))))
        start += span
    return tuple(records)


def _shape(feature, x, z, base, *, valley_strength=1., paths=None, surface_weight=1., return_uncut=False, detail_strength=1., volcanic_lava_strength=1.):
    if feature.algorithm != ALGORITHM:
        raise ValueError("historical shapes require the frozen reader")
    dx = (x - feature.center_x_m) / feature.support_radius_m
    dz = (z - feature.center_z_m) / feature.support_radius_m
    radius = np.hypot(dx, dz)
    angle = np.arctan2(dz, dx) - feature.orientation_rad
    if feature.kind == "atoll":
        ring_radius = .235 * (1 + .09 * np.sin(3 * angle + feature.orientation_rad) + .035 * np.sin(7 * angle))
        platform = _smooth((1 - radius) / .7)
        height = base + np.maximum(0, -35 - base) * platform
        if feature.outline_shape == "reef_crescent":
            width = .034*(1+.24*np.sin(angle+.6))
            opening = .62+.18*_activity_unit(feature.subseed, "reef-opening")
            opening_angle = np.abs(np.arctan2(np.sin(angle), np.cos(angle)))
            submerged_rim = _kernel(np.abs(radius-ring_radius)/width)*_smooth((opening_angle-opening)/.28)
            # The connected reef crest remains at or below -4m. Separate low
            # cays replace the emergent strip; no summation can bridge gaps.
            reef_uplift = 31.*submerged_rim
            for cay in _reef_cay_layout(feature):
                delta = np.arctan2(np.sin(angle-cay["angle_rad"]), np.cos(angle-cay["angle_rad"]))
                distance = np.hypot(delta/cay["half_length_rad"],
                    (radius-ring_radius-cay["radial_offset_fraction"])/cay["half_width_fraction"])
                body = (35.+cay["peak_elevation_m"])*_smooth((1-distance)/.75)
                reef_uplift = np.maximum(reef_uplift, body)
            height += reef_uplift
        else:
            height += (feature.peak_elevation_m+35)*_kernel(np.abs(radius-ring_radius)/.047)
        lagoon = radius < ring_radius - .047
        uplift = np.maximum(0, height - base)
        return (uplift, lagoon, uplift) if return_uncut else (uplift, lagoon)
    along, across = radius * np.cos(angle), radius * np.sin(angle)
    uplift = formation_uplift(feature, along, across, radius)
    collapse = .08 * max(0., feature.peak_elevation_m) * _kernel(np.hypot(along - .025, across + .012) / .085)
    if feature.volcano_stage != 'none':
        authority = volcano_authority(radius)
        profile = volcano_profile(feature, radius, angle, lava_strength=volcanic_lava_strength)
        target = np.maximum(0., feature.peak_elevation_m * profile - base)
        uplift = (1 - authority) * np.maximum(0., uplift - collapse) + authority * target
        collapse = np.zeros_like(radius)
    if detail_strength > 0 and feature.peak_elevation_m > 0:
        actual_weight = np.broadcast_to(np.asarray(surface_weight, dtype=float), np.shape(uplift))
        height = base + np.maximum(0., uplift-collapse) * actual_weight
        selected = height > 0
        if np.any(selected):
            detail = sum(weight * _metric_noise(np.asarray(x)[selected], np.asarray(z)[selected], spacing, feature.subseed, "surface")
                         for spacing, weight in ((700., .5), (240., .32), (80., .18)))
            amplitude_m = np.minimum(min(30., .025*feature.peak_elevation_m), .12*np.maximum(0., height[selected]))
            delta = detail_strength * amplitude_m * _smooth(height[selected]/100.) * detail
            addition = np.zeros_like(uplift)
            addition[selected] = np.divide(delta, actual_weight[selected], out=np.zeros_like(delta), where=actual_weight[selected]>0)
            uplift += addition
    if feature.volcano_stage != 'none':
        # The v5 edifice already contains its local erosion geometry. Ordinary
        # island drainage paths would recut the intact low lava apron.
        valleys = np.zeros_like(radius)
    else:
        actual_weight = np.broadcast_to(np.asarray(surface_weight, dtype=float), np.shape(uplift))
        actual_uncut_height = base + np.maximum(0., uplift - collapse) * actual_weight
        actual_cut = _valley_incision(feature, along, across, actual_uncut_height, valley_strength, paths)
        # Query applies this weight after shape composition. Convert the limited
        # final metre incision to raw uplift units, preserving the depth cap.
        valleys = np.divide(actual_cut, actual_weight, out=np.zeros_like(actual_cut), where=actual_weight > 0)
    result = (np.maximum(0., uplift - valleys - collapse), np.zeros(radius.shape, dtype=bool))
    return (*result, np.maximum(0., uplift - collapse)) if return_uncut else result


@dataclass(frozen=True, slots=True, init=False)
class FrozenOceanIslands:
    source: PlateOceanSource
    features: tuple
    config: OceanIslandConfig
    _manifest_json: str
    _valley_networks: object
    _valley_domains: object
    _algorithm: str

    def __init__(self, source, config, features, manifest):
        if not isinstance(source, PlateOceanSource) or not isinstance(config, OceanIslandConfig):
            raise TypeError("expected validated source and config")
        if not isinstance(manifest, dict) or manifest.get("algorithm") != ALGORITHM:
            raise ValueError("unsupported shape algorithm")
        algorithm = manifest["algorithm"]
        features = tuple(features)
        if not all(isinstance(feature, OceanIslandFeature) for feature in features):
            raise ValueError("invalid feature record")
        if len(features) > config.max_features or len({f.feature_id for f in features}) != len(features):
            raise ValueError("feature budget or duplicate ID")
        if tuple(sorted(features, key=lambda f: f.feature_id)) != features:
            raise ValueError("feature inventory must be sorted by stable ID")
        for feature in features:
            if feature.landform_role not in ("chain", "solitary"):
                raise ValueError("invalid landform role")
            if feature.outline_shape not in ("compact", "embayed", "curved", "crescent", "reef_crescent"):
                raise ValueError("invalid island outline shape")
            if ((feature.outline_shape == "reef_crescent" and feature.kind != "atoll")
                    or (feature.kind == "atoll" and feature.outline_shape not in ("compact", "reef_crescent"))
                    or (feature.outline_shape in ("embayed", "curved", "crescent") and
                        (feature.peak_elevation_m <= 0 or feature.volcano_stage != "none"))):
                raise ValueError("outline shape incompatible with island kind/stage")
            if feature.volcano_stage not in ('none', *VOLCANO_STAGES) or (feature.volcano_stage != 'none' and (feature.kind not in ('hotspot', 'arc') or feature.peak_elevation_m <= 0)):
                raise ValueError("invalid volcanic morphology stage")
            record = asdict(feature)
            canonical_json(record)
            numeric_fields = ("center_x_m", "center_z_m", "support_radius_m", "peak_elevation_m", "base_elevation_m", "age_steps", "orientation_rad", "axis_ratio", "hotspot_x_m", "hotspot_z_m", "velocity_x_m_per_step", "velocity_z_m_per_step")
            if (any(type(record[name]) not in (float, int) or not math.isfinite(record[name]) for name in numeric_fields)
                    or any(type(record[name]) is not int for name in ("plate_id", "stage", "subseed"))
                    or any(not isinstance(record[name], str) or not record[name] for name in ("feature_id", "chain_id", "basis"))
                    or type(feature.declared_generated) is not bool):
                raise ValueError("invalid feature field types")
            if (feature.kind not in ("hotspot", "seamount", "arc", "ridge", "atoll") or feature.algorithm != algorithm or not feature.declared_generated
                    or feature.source_identity != source.identity or feature.parameter_identity != _identity(_config_record(config, algorithm))
                    or not 0 < feature.support_radius_m <= config.max_support_radius_m or not _inside(source.bounds_m, feature.center_x_m, feature.center_z_m)
                    or not 0 <= feature.plate_id < len(source.velocities_m_per_step) or not 0 <= feature.stage < config.stages
                    or not 0 <= feature.age_steps <= config.max_age_steps or not .5 <= feature.axis_ratio <= 1):
                raise ValueError("feature outside generation contract")
            if feature.kind == "atoll" and not (config.atolls and config.warm_water_scenario):
                raise ValueError("atoll without warm scenario")
            _validate_boundary_record(feature, source, config)
        cells, source_bytes = _check_source_budget(source, config)
        if _valley_storage_bound(features) + source_bytes * 4 > config.max_working_bytes:
            raise ValueError("fixed valley network exceeds working-memory budget")
        local_support_count = _check_overlap_budget(features, config)
        if not isinstance(manifest, dict) or not isinstance(manifest.get("preparation"), dict):
            raise ValueError("invalid preparation record")
        preparation = manifest["preparation"]
        if preparation:
            if (preparation.get("source_cells") != cells or preparation.get("source_bytes") != source_bytes
                    or preparation.get("feature_count") != len(features) or preparation.get("max_local_support_count") != local_support_count
                    or preparation.get("dependencies") != _dependencies(source, config)):
                raise ValueError("preparation budget/dependency record mismatch")
        domains = _valley_domains(source, features, config.detail_strength, config.volcanic_lava_strength)
        expected = _manifest(source, config, features, manifest.get("preparation", {}), algorithm=algorithm, valley_domains=domains)
        if manifest != expected:
            raise ValueError("island manifest/content identity mismatch")
        object.__setattr__(self, "source", source)
        object.__setattr__(self, "config", config)
        object.__setattr__(self, "features", features)
        object.__setattr__(self, "_manifest_json", canonical_json(manifest))
        object.__setattr__(self, "_algorithm", algorithm)
        object.__setattr__(self, "_valley_domains", MappingProxyType(domains))
        object.__setattr__(self, "_valley_networks", MappingProxyType({feature.feature_id: valley_paths(feature) if domains and domains[feature.feature_id].activation > 0 else () for feature in features}))

    @property
    def manifest(self):
        return json.loads(self._manifest_json)

    @property
    def identity(self):
        return self.manifest["identity"]

    @property
    def valley_domains(self):
        """Read-only, fixed single-feature estimates; paths may remain inactive."""
        return self._valley_domains

    def query(self, x_m, z_m):
        x, z = np.broadcast_arrays(np.asarray(x_m, dtype=float), np.asarray(z_m, dtype=float))
        if x.size > self.config.max_query_points or x.size * 224 > self.config.max_working_bytes:
            raise ValueError("query exceeds point/working-memory budget; split into tiles")
        fixed_bytes = 4 * sum(getattr(self.source, key).nbytes for key in SOURCE_FIELDS) + _valley_storage_bound(self.features)
        batch_size = min(CULL_BATCH_POINTS, _query_batch_size(x.size, len(self.features), fixed_bytes, self.config.max_working_bytes))
        if x.size > batch_size:
            # Scattered points can touch every catalog feature even when the
            # local overlap bound is small. Budget against the full catalog.
            result = None
            for start in range(0, x.size, batch_size):
                stop = min(x.size, start+batch_size)
                chunk = self._query_direct(x.flat[start:stop], z.flat[start:stop])
                if result is None:
                    result = {key: np.empty(x.size, dtype=value.dtype) for key,value in chunk.items()}
                for key,value in chunk.items():
                    result[key][start:stop] = value
            return {key: value.reshape(x.shape) for key,value in result.items()}
        return self._query_direct(x, z)

    def _nearby_features(self, x, z):
        """Features whose support box can touch these points; the rest select nothing in any loop below.

        Every loop selects with |x-cx|<k*r, |z-cz|<k*r or a radius below k*r for k<=1, so a feature whose
        r-box misses the batch bounding box contributes nothing. The test is non-strict, never culling a
        feature that could select a point; skipping it is therefore exact, not an approximation.
        """
        if x.size == 0:
            return self.features
        x0, x1, z0, z1 = float(np.min(x)), float(np.max(x)), float(np.min(z)), float(np.max(z))
        return tuple(f for f in self.features
                     if f.center_x_m - f.support_radius_m <= x1 and f.center_x_m + f.support_radius_m >= x0
                     and f.center_z_m - f.support_radius_m <= z1 and f.center_z_m + f.support_radius_m >= z0)

    def _query_direct(self, x, z):
        features = self._nearby_features(x, z)
        fields = self.source.sample(x, z)
        base = np.asarray(fields["elevation_m"], dtype=float)
        relief = np.zeros(x.shape)
        track_uncut = bool(self._valley_domains)
        uncut_relief = np.zeros(x.shape) if track_uncut else None
        protection_weight = np.zeros(x.shape)
        lagoon = np.zeros(x.shape, dtype=bool)
        weight = _coastal_weight(fields)
        contributions, uncut_contributions = [], []
        reef_mask = np.zeros(x.shape)
        for feature in features:
            r = feature.support_radius_m
            selected = (np.abs(x - feature.center_x_m) < r) & (np.abs(z - feature.center_z_m) < r)
            if not np.any(selected):
                continue
            feature_weight = _feature_weight(feature, weight[selected])
            activation = self._valley_domains[feature.feature_id].activation if track_uncut else 1.
            shaped = _shape(feature, x[selected], z[selected], base[selected], valley_strength=self.config.valley_strength * activation,
                            paths=self._valley_networks[feature.feature_id], surface_weight=feature_weight, return_uncut=track_uncut,
                            detail_strength=self.config.detail_strength, volcanic_lava_strength=self.config.volcanic_lava_strength)
            upl, wet_hole = shaped[:2]
            radius = np.hypot(x[selected] - feature.center_x_m, z[selected] - feature.center_z_m) / r
            envelope = _smooth((1 - radius) / .35) * feature_weight
            relief[selected] = np.maximum(relief[selected], upl * feature_weight)
            if track_uncut:
                uncut_relief[selected] = np.maximum(uncut_relief[selected], shaped[2] * feature_weight)
            if self.config.seabed_join_softness_m > 0:
                item = np.zeros(x.shape)
                item[selected] = upl * feature_weight
                contributions.append(item)
                item_uncut = np.zeros(x.shape)
                item_uncut[selected] = shaped[2] * feature_weight
                uncut_contributions.append(item_uncut)
                if feature.kind == "atoll":
                    reef_mask[selected] = np.maximum(reef_mask[selected], envelope)
            protection_weight[selected] = np.maximum(protection_weight[selected], envelope)
            lagoon[selected] |= wet_hole
        if contributions:
            relief = _smooth_seabed_envelope(np.asarray(contributions), base, self.config.seabed_join_softness_m, reef_mask)
            uncut_relief = _smooth_seabed_envelope(np.asarray(uncut_contributions), base, self.config.seabed_join_softness_m, reef_mask)
        # A special cone owns its bounded summit beneath overlapping platforms.
        for feature in features:
            if feature.volcano_stage == "none":
                continue
            r = feature.support_radius_m
            limit = .55
            selected = (np.abs(x-feature.center_x_m) < limit*r) & (np.abs(z-feature.center_z_m) < limit*r)
            if not np.any(selected):
                continue
            shaped = _shape(feature, x[selected], z[selected], base[selected], valley_strength=0., surface_weight=weight[selected], return_uncut=True, detail_strength=self.config.detail_strength, volcanic_lava_strength=self.config.volcanic_lava_strength)
            radius = np.hypot(x[selected]-feature.center_x_m, z[selected]-feature.center_z_m)/r
            authority_fn = volcano_authority
            authority = authority_fn(radius)
            target = shaped[0]*weight[selected]
            relief[selected] -= authority*np.maximum(0., relief[selected]-target)
            if track_uncut:
                uncut_relief[selected] -= authority*np.maximum(0., uncut_relief[selected]-target)
        # Atoll interiors have authority over the associated old volcanic platform
        # and overlapping vents; their submerged lagoon cannot be max-filled.
        for feature in features:
            if feature.kind != "atoll":
                continue
            r = feature.support_radius_m
            selected = (np.abs(x - feature.center_x_m) < .6 * r) & (np.abs(z - feature.center_z_m) < .6 * r)
            if np.any(selected):
                upl, wet_hole = _shape(feature, x[selected], z[selected], base[selected])
                old = relief[selected]
                radius = np.hypot(x[selected] - feature.center_x_m, z[selected] - feature.center_z_m) / r
                authority = _smooth((.6 - radius) / .3)
                target = upl * _feature_weight(feature, weight[selected])
                # Reef and lagoon both own this declared scenario. Restore
                # its rim if an overlapping special cone lowered it first.
                old += authority * (target - old)
                relief[selected] = old
                if track_uncut:
                    old_uncut = uncut_relief[selected]
                    old_uncut += authority * (target - old_uncut)
                    uncut_relief[selected] = old_uncut
        if track_uncut:
            uncut_height = base + uncut_relief
            # Lagoon authority can submerge an otherwise exposed overlapping
            # volcano. Final composition still never incises submerged terrain.
            cut = np.maximum(0., uncut_relief - relief) * _smooth(uncut_height / 100.)
            cut = np.minimum(cut, .3 * np.maximum(0., uncut_height))
            relief = uncut_relief - cut
        elevation = base + relief
        protected = protection_weight > 0
        result = {"base_elevation_m": base.copy(), "elevation_m": elevation, "relief_m": relief, "land": elevation >= 0, "protected": protected, "protection_weight": protection_weight, "lagoon": lagoon & protected & (elevation < 0)}
        volcano_weight = np.zeros(x.shape)
        for feature in features:
            if feature.volcano_stage != "none":
                radius = np.hypot(x-feature.center_x_m, z-feature.center_z_m)/feature.support_radius_m
                limit = .55
                selected = radius < limit
                if np.any(selected):
                    uplift, _ = _shape(feature, x[selected], z[selected], base[selected], valley_strength=0., surface_weight=weight[selected], detail_strength=self.config.detail_strength, volcanic_lava_strength=self.config.volcanic_lava_strength)
                    own_height = base[selected] + uplift*weight[selected]
                    authority_fn = volcano_authority
                    local = authority_fn(radius[selected])*weight[selected]*_smooth(own_height/80.)
                    volcano_weight[selected] = np.maximum(volcano_weight[selected], local)
        volcano_weight *= _smooth(elevation/80.)
        volcano_weight = np.asarray(np.where((base >= 0) | (elevation <= 0) | lagoon, 0., volcano_weight))
        result["volcano_weight"] = volcano_weight
        return result


def _manifest(source, config, features, preparation, *, algorithm=ALGORITHM, valley_domains=None):
    if algorithm != ALGORITHM:
        raise ValueError("historical manifests require the frozen reader")
    manifest = {
        "schema": SCHEMA, "algorithm": algorithm, "config": _config_record(config, algorithm),
        "source": {"identity": source.identity, "world_seed": source.world_seed, "kind": source.source_kind,
                   "grid": dict(source.grid), "original_manifest": json.loads(source._provenance_json)},
        "arrays": {name: _summary(getattr(source, name)) for name in SOURCE_FIELDS},
        "features": [asdict(feature) for feature in features], "preparation": preparation,
        "coordinates": "X east, Z south; metres; cell-centre source; half-open finite bounds; clamp interpolation",
        "age_unit": "uncalibrated offline-step", "composition": "max uplift; smooth coast protection; atoll lagoon authority",
        "reef_coast_rule": "absolute platform inside admitted coastal suitability>=0.88; smoothstep fade below that threshold; no uplift on original land",
        "peak_elevation_semantics": "target absolute summit before caldera, valleys, coastal fade and max composition; raster maximum may differ",
        "limitations": ["Finite source only; no periodic query or implicit preparation", "Arc polarity is a deterministic composition/plate-ID approximation, not a resolved slab", "Warm-water atolls are declared geometry, not coral ecology", "No magma/material conservation simulation", "Density controls candidates; no window quantile or sea-level adjustment"],
    }
    if config.layout_policy == CLUSTERED_LAYOUT:
        # Placement is described separately from the v5 shape geometry: the same
        # volcanic-edifice algorithm runs on a sparse clustered hotspot inventory.
        manifest["layout_model"] = {
            "policy": CLUSTERED_LAYOUT, "geometry_algorithm": algorithm,
            "random_domain": PROVINCE_RANDOM_DOMAIN, "legacy_random_domain": LAYOUT_RANDOM_DOMAIN,
            "province_selection": "absolute province-centre lattice with pitch 2.4*province_radius_m; whole finite source priority ranking; a province is admitted only if its fixed disc sample is >=90% deeper than -200m, mean<=-600m and coastal suitability>=0.88 everywhere; a province is never stretched across land to reach province_count",
            "province_spacing": "admitted province centres at least 2.4*province_radius_m apart; the ocean between provinces carries no island geometry",
            "hotspot_selection": "province_hotspots origins per province from a province-local absolute lattice with min_hotspot_spacing_m rejection; the rest of the province disc stays ocean",
            "isolated_chains": "isolated_hotspot_count lone chains selected from the same absolute lattice outside all admitted province discs",
            "chain_budget": "at most 30 province chains + 3 isolated chains",
            "chain_identity": "chain_id embeds the stable province lattice cell and hotspot lattice cell; independent of query windows and of candidate iteration order",
            "chain_shape": "longer chains: exponential age decay with irregular stage spacing; endpoints pinned so max_age_steps and max_chain_length_m still bound every chain",
            "trajectory": "shared v5 emitter: constant plate velocity from the hotspot origin, stop at the first foreign plate or the source edge",
            "scope": "province admission is a finite-source whole-domain operation; no claim of window-invariant generation without the frozen source",
            "sea_level": "no sea-level adjustment; ocean fraction is whatever the frozen source plus these features gives",
        }
    valley_domains = _valley_domains(source, features, config.detail_strength, config.volcanic_lava_strength) if valley_domains is None else valley_domains
    manifest["valley_model"] = {
        "random_domain": VALLEY_RANDOM_DOMAIN, "layout_random_domain": LAYOUT_RANDOM_DOMAIN,
        "geometry": "3..5 irregular curved main paths, two curved tributaries/main; fixed seven-node local polylines; exact parent-node joins",
        "derivation": "SHA256([domain, feature.subseed, purpose, slot]); independent of valley_strength and query order",
        "limits": "at most15 paths x6 segments per feature; only positive uncut height; max cut strength*min(240m,0.16*peak,0.004*radius,0.3*local_height)",
        "semantics": "bounded geometric valley incision, not water routing or erosion simulation; submarine platforms unchanged",
        "fixed_network_storage_upper_bound_bytes": _valley_storage_bound(features),
        "activation": "game morphology gate: diameter<=20km off,20..40km smoothstep; exposed relief<=600m off,600..1500m smoothstep; multiply both and valley_strength",
        "domain_estimation": "fixed48 angles x96 radial midpoint annuli (4608 points/feature), exact annular area weights inside support; source base/coast weight and uncut single-feature surface; only newly emerged original seabed; exact centre also sampled for relief; independent of request grid",
        "domains": [asdict(value) for value in valley_domains.values()],
    }
    manifest["composition"] = "global simplex quadratic smooth-max on submerged overlapping supports; continuous coast protection; atoll lagoon authority"
    manifest["metric_detail"] = {"random_domain": DETAIL_RANDOM_DOMAIN, "layout_random_domain": LAYOUT_RANDOM_DOMAIN,
        "contour_spacing_m": [20000.,8000.,3000.], "contour_max_radial_fraction": .09*config.detail_strength,
        "surface_spacing_m": [700.,240.,80.], "surface_amplitude": "strength*min(30m,.025*peak,.12*local positive height), sea-level fade100m; no atoll surface noise",
        "interpolation": "absolute metric lattice, SHA256 purpose seed, fixed uint64 corner mixing, quintic C2 value interpolation"}
    manifest["seabed_join"] = {"formula": "max p>=0,sum(p)=1 [p dot h + tau/2*(1-dot(p,p))]; all contributors in one solve",
        "tau_max_m": config.seabed_join_softness_m, "global_uplift_bound_m": config.seabed_join_softness_m/2,
        "coexistence": "smoothstep((sum(h)-sqrt(sum(h²)))/640m)",
        "depth_gate": "tau*=smoothstep((-30m-(base+L16(h)))/200m); max surface>=-30m strictly unchanged by join",
        "reef_gate": "tau*=1-max continuous atoll support envelope; inner reef/lagoon untouched",
        "limits": "no pairwise correction accumulation, no hard height clipping; isolated or zero supports unchanged; dynamic batches reserve source/network/output storage and 192 bytes per catalog feature per batch point, at most16384 points"}
    manifest["volcano_model"] = {"stages": list(VOLCANO_STAGES), "random_domain": "ocean-island-volcanic-stages-v4",
        "selection": "SHA256 world seed and stable feature key; exposed hotspot/arc only",
        "hotspot_phase": "stage/(stages-1); thresholds 1/6,1/3,1/2; older exposed cones eroded",
        "authority": "bounded continuous summit replacement before atoll lagoon authority; land-only protection",
        "semantics": "static game morphology scenarios; no eruption, magma or calibrated geological ages"}
    manifest["volcano_model"].update({"geometry_random_domain": "ocean-island-volcanic-edifices-v5",
        "geometry": "bounded submarine base, low elongated lobed lava apron, eccentric compact upper cones; summit pits and nested vents; caldera rim and broad basin; one local outward-opening erosion amphitheatre",
        "authority": "continuous replacement full through .36 support radius, zero beyond .55; existing seabed fusion and lagoon priority retained; land-only protection",
        "derivation": "SHA256 fixed feature subseed; no query state; erosion vanishes outside upper edifice"})
    if config.volcanic_lava_strength > 0:
        manifest["volcano_model"]["ordinary_valley_policy"] = "ordinary island valley paths disabled on special v5 features; static local collapse does not extend into low apron or seabed"
        manifest["volcano_model"]["lava_geometry"] = {"random_domain": "volcanic-lava-v5", "strength": "volcanic_lava_strength; zero exactly replays the pre-lava v5 edifice", "spacing_m": [6200., 2100., 720.],
            "field": "compact soft nearest-site Voronoi with quintic domain warp; fixed 3x3 sites, seed jitter .26..74 cell, support radius1.25cell; omitted sites at least1.26cell away",
            "relief": "coarse horizontal edifice/rim deformation plus broad .090 and medium .026 target-peak accumulation; continuous summit and near-sea masks; eroded amplitude .35; no cell-boundary crack carving"}
    manifest["formation_model"] = {
        "stages": ["frozen plate motion", "intermittent volcanic activity", "bounded composite submarine edifices", "fixed 0m sea-level intersection"],
        "random_domain": "ocean-island-activity-formation-v6",
        "activity": "at most config.stages episodes; unequal durations, positive hiatuses and independent intensity; relative_duration*intensity sets relative volume",
        "motion": "constant frozen plate velocity only; episode centres offset within a finite 8km hotspot disc; no invented plate-motion history",
        "edifice": "2..4 unequal vent bodies over a broad continuous submarine base; compact union within fixed support, no additive land-bridge accumulation",
        "age": "continuous subsidence and attenuation; activity volume can make an older island larger than its neighbour",
        "coast": "continuous source seabed plus uplift, classified at fixed sea_level_m=0; no predefined coastline",
        "atolls": "optional declared warm-water geometry; nonoverlapping 0.6-radius lagoon authority domains; reef and lagoon replacement takes priority over overlapping volcanoes",
    }
    if "layout_model" in manifest:
        manifest["layout_model"].update({
            "hotspot_selection": "density scales province_hotspots: low ceil(n/3), medium ceil(2*n/3), high n; stable prefix of admitted origins",
            "chain_shape": "intermittent finite activity events with unequal volume and bounded vent offsets",
            "trajectory": "frozen constant plate velocity with finite hotspot offsets; stop at first foreign plate or source edge"})
    manifest["metric_detail"].update({"contour_spacing_m": [], "contour_max_radial_fraction": 0.,
                                      "contour_semantics": "disabled; coast comes from composite mountain bodies intersecting fixed sea level"})
    manifest["formation_model"].update({
        "stages": ["spatial plate-motion field", "intermittent volcanic activity", "bounded composite submarine edifices", "fixed 0m sea-level intersection"],
        "motion": "static spatial field from positioned same-plate displacement vectors; bounded fixed-step RK2 advection; independent finite vent offsets; no reconstructed plate-motion history"})
    if "layout_model" in manifest:
        manifest["layout_model"]["trajectory"] = "integrated local spatial velocity field; finite vent offsets; stop at first foreign plate or source edge"
    manifest["motion_model"] = {"algorithm": "same-plate-spatial-vector-field-rk2-v1",
                                "semantics": "procedural present-day spatial displacement control, not chronological plate history",
                                "record": "preparation.motion contains used positioned vectors; each chain trajectory contains accepted RK2 points"}
    manifest["formation_model"]["motion"] = "integrate static local spatial field, then apply one independent rigid chain rotation about its fixed hotspot; rotate vent offsets and tangent; no reconstructed plate-motion history"
    manifest["motion_model"]["chain_rotation"] = {"random_domain": "ocean-island-chain-rotation-v8",
        "angle": "SHA256(world_seed,stable chain_id) mapped uniformly to [-chain_rotation_rad,+chain_rotation_rad]",
        "origin": "fixed hotspot; no relocation or reroll",
        "geometry": "same rigid angle for integrated path, vent offsets and tangent/orientation; arcs retain actual boundary geometry",
        "clipping": "check every rotated segment against finite source and same plate, stop at the first failure",
        "provenance": "trajectory retains unrotated field points and the final rotated prefix; static artistic rotation, not motion history"}
    manifest["formation_model"]["diversity"] = {
        "random_domain": "ocean-island-landform-diversity-v1",
        "solitary_selection": "stable chain_id draw below singleton_fraction; province-external isolated origins are always solitary",
        "solitary_geometry": "one local activity episode over one common summit; no advected tail or separate secondary vent centres",
        "chain_length": "log-uniform per-chain target in [chain_min_length_fraction,1]*max_chain_length_m; independent lifetime fraction in [0.45,1]; fixed max values remain ceilings",
        "episode_count": "independent stable-chain intended exposed-island count of 2..4, limited by config.stages; one episode per intended island",
        "clipping": "preserve initial rotation; retain prefix before first previous centreline contact, foreign plate, source edge or emerged-footprint conflict",
        "footprint_bound": "source-cell maximum (shallowest) seabed and analytic outer bound on all vent kernels; add 2km inter-landform sea gap; submerged outer supports may overlap",
        "inventory": "chain_terminations record requested and actual length, role, and clipping reason; no forced count completion"}
    manifest["formation_model"]["coastal_morphology"] = {
        "random_domain": "coastal-outline-v1; immutable feature subseed",
        "ordinary": "compact 25%, embayed 35%, curved 20%, broad rocky crescent 20%; independent of chain role",
        "geometry": "continuous real uplift and submarine pedestal; asymmetric bays, bent long axis or open variable-width arc; fixed sea-level intersection",
        "reef": "half of admitted warm-scenario atolls use 3..7 unequal low sand cays on a submerged crescent reef; independent seeded slot spacing, length, width, radial offset and 0..6m peaks; main opening and wet inter-cay channels; no inferred climate suitability or sediment dynamics",
        "special_volcanoes": "retain their existing volcanic profiles and compact outline",
        "avoidance": "analytic outer bound includes all coastal bodies and shallowest source bed; no cross-chain emerged overlap"}
    manifest["formation_model"]["reef_cays"] = {
        feature.feature_id: list(_reef_cay_layout(feature))
        for feature in features if feature.outline_shape == "reef_crescent"}
    if "layout_model" in manifest:
        manifest["layout_model"]["trajectory"] = "integrated local field followed by independent rigid rotation about fixed hotspot; stop at first foreign plate or source edge"
    # Roundtrip gives immutable grid tuples their canonical JSON list form.
    manifest = json.loads(canonical_json(manifest))
    manifest["identity"] = _identity(manifest)
    return manifest


def _feature(source, config, parameter_id, key, chain, kind, x, z, stage, age, peak, radius, basis, boundary=None, boundary_kind=None, hotspot=None, velocity=None):
    fields = source.sample(x, z)
    if float(_coastal_weight(fields)) < .88:
        return None
    base = float(fields["elevation_m"])
    # Limit the maximum implied seabed slope; an impossible deep isolated cone
    # becomes a seamount rather than a vertical land pedestal.
    peak = min(peak, base + .28 * radius)
    if kind in ("hotspot", "atoll") and peak < 0:
        kind = "seamount"
    orientation = 2 * math.pi * _unit(config.world_seed, "shape-orientation", key)
    seed = int(_unit(config.world_seed, "shape-subseed", key) * (2**53 - 1))
    hotspot = hotspot or (x, z)
    velocity = velocity or (0., 0.)
    feature = OceanIslandFeature(key, chain, kind, float(x), float(z), float(radius), float(peak), base,
                              stage, float(age), int(fields["plate_id"]), boundary, boundary_kind, basis, seed,
                              orientation, .68 + .3 * _unit(config.world_seed, "shape-ratio", key),
                              float(hotspot[0]), float(hotspot[1]), float(velocity[0]), float(velocity[1]), source.identity, parameter_id)
    draw = _activity_unit(seed, "coastal-outline-v1")
    shape = "compact"
    if kind == "atoll":
        shape = "reef_crescent" if draw < .5 else "compact"
    elif peak > 0:
        shape = "compact" if draw < .25 else "embayed" if draw < .60 else "curved" if draw < .80 else "crescent"
    return replace(feature, outline_shape=shape)


def _hotspot_candidate(config, cx, cz):
    side = config.candidate_cell_m
    x = (cx + .18 + .64 * _unit(config.world_seed, "hotspot-x", cx, cz)) * side
    z = (cz + .18 + .64 * _unit(config.world_seed, "hotspot-z", cx, cz)) * side
    priority = _unit(config.world_seed, "hotspot-priority", cx, cz)
    return x, z, priority



def _diversity_unit(seed, purpose, chain):
    digest = hashlib.sha256(canonical_json(["ocean-island-landform-diversity-v1", seed, purpose, chain]).encode()).digest()
    return int.from_bytes(digest[:8], "big") / 2**64


def _clear_trajectory_prefix(trajectory, previous):
    """Retain only the prefix before a contact with an earlier centreline."""
    points = np.asarray(trajectory["points"], dtype=float)
    if len(points) < 2:
        return trajectory, False
    start, delta = points[:-1, 1:3], np.diff(points[:, 1:3], axis=0)
    end = start+delta
    keep = len(points)
    for old in previous:
        other = np.asarray(old["trajectory"]["points"], dtype=float)[:, 1:3]
        if len(other) < 2 or not np.any(np.diff(other, axis=0)):
            continue
        if np.any(points[:, 1:3].max(axis=0) < other.min(axis=0)) or np.any(other.max(axis=0) < points[:, 1:3].min(axis=0)):
            continue
        origin, step = other[:-1], np.diff(other, axis=0)
        r = delta[:, None, :]
        s = step[None, :, :]
        offset = origin[None, :, :]-start[:, None, :]
        cross = lambda a, b: a[..., 0]*b[..., 1]-a[..., 1]*b[..., 0]
        den = cross(r, s)
        not_parallel = np.abs(den) > 1e-6
        t = np.divide(cross(offset, s), den, out=np.zeros_like(den), where=not_parallel)
        u = np.divide(cross(offset, r), den, out=np.zeros_like(den), where=not_parallel)
        hit = not_parallel & (t >= 0) & (t <= 1) & (u >= 0) & (u <= 1)
        # Include collinear overlap and endpoint contact, not only strict crosses.
        collinear = ~not_parallel & (np.abs(cross(offset, r)) <= 1e-6)
        overlap = np.all(np.maximum(np.minimum(start, end)[:, None, :], np.minimum(origin, origin+step)[None, :, :])
                         <= np.minimum(np.maximum(start, end)[:, None, :], np.maximum(origin, origin+step)[None, :, :]), axis=-1)
        affected = np.flatnonzero(np.any(hit | (collinear & overlap), axis=1))
        if affected.size:
            keep = min(keep, int(affected[0])+1)
    if keep == len(points):
        return trajectory, False
    return dict(trajectory, points=trajectory["points"][:keep], termination="previous landform centreline contact"), True


def _land_radius_bound(source, feature):
    """Conservative emerged radius, allowing unrelated underwater skirts to join."""
    g = source.grid
    spacing = g["spacing_m"]
    radius = feature.support_radius_m
    ix0 = max(0, math.floor((feature.center_x_m-radius-g["origin_x_m"])/spacing-.5))
    iz0 = max(0, math.floor((feature.center_z_m-radius-g["origin_z_m"])/spacing-.5))
    ix1 = min(source.elevation_m.shape[1], math.ceil((feature.center_x_m+radius-g["origin_x_m"])/spacing+.5)+1)
    iz1 = min(source.elevation_m.shape[0], math.ceil((feature.center_z_m+radius-g["origin_z_m"])/spacing+.5)+1)
    base_max = float(np.max(source.elevation_m[iz0:iz1, ix0:ix1]))
    amplitude = max(0., feature.peak_elevation_m-feature.base_elevation_m)
    if feature.outline_shape in ("embayed", "curved", "crescent"):
        if base_max >= 0:
            return radius
        depth = -feature.base_elevation_m
        limit = 1.+depth/(2*feature.peak_elevation_m)*math.log(max(1., depth/-base_max))
        if feature.outline_shape == "embayed":
            high = .24*1.34*limit
        elif feature.outline_shape == "curved":
            high = .06+.28*limit
        else:
            high = .44+.085*1.22*limit
        pedestal = min(.45*amplitude, .92*depth)
        if pedestal > -base_max:
            high = max(high, math.sqrt(1-(-base_max/pedestal)**(1/3)))
        return min(1., high)*radius
    common_summit = feature.landform_role == "solitary" or feature.chain_id.startswith("hotspot:")
    offset = 0. if common_summit else math.hypot(.36, .24)
    width = .64 if common_summit else .46
    low, high = 0., 1.
    for _ in range(32):
        mid = (low+high)/2
        envelope = amplitude*(.45*float(_formation_kernel(mid))+.55*float(_formation_kernel(max(0., mid-offset)/width)))
        if base_max+envelope >= 0:
            low = mid
        else:
            high = mid
    if feature.volcano_stage != "none":
        high = max(high, .55)
    if feature.kind == "atoll":
        high = max(high, .33)
    return high*radius


def _connected_island_count(source, features, config):
    """Approximate coarse-body topology, excluding surface detail and valleys."""
    if not features:
        return 0, 0.
    xmin = max(source.bounds_m[0], min(f.center_x_m-f.support_radius_m for f in features))
    xmax = min(source.bounds_m[2], max(f.center_x_m+f.support_radius_m for f in features))
    zmin = max(source.bounds_m[1], min(f.center_z_m-f.support_radius_m for f in features))
    zmax = min(source.bounds_m[3], max(f.center_z_m+f.support_radius_m for f in features))
    spacing = max(500., math.ceil(max(xmax-xmin, zmax-zmin)/384/100)*100.)
    nx, nz = max(2, math.ceil((xmax-xmin)/spacing)), max(2, math.ceil((zmax-zmin)/spacing))
    x, z = np.meshgrid(np.linspace(xmin, np.nextafter(xmax, xmin), nx),
                       np.linspace(zmin, np.nextafter(zmax, zmin), nz))
    sampled_spacing = max(float(x[0, 1]-x[0, 0]), float(z[1, 0]-z[0, 0]))
    fields = source.sample(x, z)
    base = np.asarray(fields["elevation_m"])
    weight = _coastal_weight(fields)
    height = base.copy()
    for f in features:
        # A feature contributes nothing outside its support box (the same selection query() uses), and
        # there the max with base leaves height unchanged; evaluate the shape only inside the box.
        r = f.support_radius_m
        sel = (np.abs(x - f.center_x_m) < r) & (np.abs(z - f.center_z_m) < r)
        if not sel.any():
            continue
        w = weight[sel]
        uplift, _ = _shape(f, x[sel], z[sel], base[sel], valley_strength=0., detail_strength=0., surface_weight=w,
                           volcanic_lava_strength=config.volcanic_lava_strength)
        height[sel] = np.maximum(height[sel], base[sel]+uplift*_feature_weight(f, w))
    wet = (height > 0) & (base < 0)
    _, count = ndimage.label(wet)
    return int(count), sampled_spacing


class _Occupied(list):
    """Features already placed by earlier chains, with each emerged radius computed once and a coarse
    spatial index. Clearance and atoll-spacing tests only ask whether any placed feature is close enough;
    `near` returns a superset of the features within reach, so the answers equal a scan of the whole list."""

    def __init__(self, source, bucket_m=250_000.):
        super().__init__()
        self._source, self._bucket = source, float(bucket_m)
        self._cells, self._radius = {}, {}
        self.max_radius = self.max_support = 0.

    def _index(self, feature):
        radius = _land_radius_bound(self._source, feature)
        self._radius[id(feature)] = radius
        self.max_radius = max(self.max_radius, radius)
        self.max_support = max(self.max_support, feature.support_radius_m)
        key = (math.floor(feature.center_x_m/self._bucket), math.floor(feature.center_z_m/self._bucket))
        self._cells.setdefault(key, []).append(feature)

    def append(self, feature):
        super().append(feature)
        self._index(feature)

    def extend(self, features):
        features = list(features)
        super().extend(features)
        for feature in features:
            self._index(feature)

    def land_radius(self, feature):
        return self._radius[id(feature)]

    def near(self, x, z, reach):
        b = self._bucket
        for i in range(math.floor((x-reach)/b), math.floor((x+reach)/b)+1):
            for j in range(math.floor((z-reach)/b), math.floor((z+reach)/b)+1):
                yield from self._cells.get((i, j), ())


def _emit_hotspot_chain(source, config, parameter_id, chain, cx, cz, hx, hz, basis, motion, *, occupied=(), previous=(), solitary=False):
    """Advect activity centres through one bounded spatial same-plate field."""
    fields = source.sample(hx, hz)
    plate = int(fields["plate_id"])
    speed = motion.max_speed(plate)
    solitary = solitary or _diversity_unit(config.world_seed, "mode", chain) < config.singleton_fraction
    length_fraction = math.exp(math.log(config.chain_min_length_fraction)*(1-_diversity_unit(config.world_seed, "length", chain)))
    target_length = 0. if solitary else config.max_chain_length_m*length_fraction
    activity_radius = 0. if solitary else min(8000., .03*target_length)
    lifetime = config.max_age_steps*(.45+.55*_diversity_unit(config.world_seed, "lifetime", chain))
    max_age = lifetime if solitary else min(lifetime, (target_length-activity_radius)/max(speed, 1e-9))
    if solitary:
        trajectory = {"point_fields": ["age_steps", "x_m", "z_m", "arc_length_m"],
                      "points": [[0., hx, hz, 0.], [max_age, hx, hz, 0.]],
                      "termination": "one stationary local activity episode", "integration": "solitary edifice; no advected tail",
                      "reference_velocity_m_per_step": source.velocities_m_per_step[plate].tolist()}
    else:
        trajectory = motion.integrate(hx, hz, plate, max_age, target_length-activity_radius)
    rotation = chain_rotation_angle(config.world_seed, chain, config.chain_rotation_rad)
    trajectory = rotate_trajectory(source, trajectory, hx, hz, plate, rotation)
    trajectory, clipped = _clear_trajectory_prefix(trajectory, previous) if not solitary else (trajectory, False)
    cosine,sine = math.cos(rotation),math.sin(rotation)
    intended_count = 1 if solitary else min(config.stages, 2+int(3*_diversity_unit(config.world_seed, "island-count", chain)))
    events = activity_events(config.world_seed, chain, config.stages, max_age,
                             static=solitary or speed <= 10, count=intended_count)
    if solitary:
        # A brief independent edifice must be able to emerge on ordinary deep
        # ocean floor; its vigor is still explicit duration times intensity.
        event = dict(events[0])
        event["relative_volume"] = 1.7+1.3*_diversity_unit(config.world_seed, "solitary-volume", chain)
        event["intensity"] = event["relative_volume"]/event["relative_duration"]
        events = [event]
    features, records = [], []
    reason = "finite activity sequence exhausted"
    for stage, event in enumerate(events):
        event = dict(event)
        age = event["age_steps"]
        raw_offset_x = activity_radius * event["offset_x"]
        raw_offset_z = activity_radius * event["offset_z"]
        offset_x = cosine*raw_offset_x-sine*raw_offset_z
        offset_z = sine*raw_offset_x+cosine*raw_offset_z
        advected = sample_trajectory(trajectory, age)
        if advected is None:
            reason = trajectory["termination"]
            break
        px,pz = advected
        x,z = px+offset_x,pz+offset_z
        if not _inside(source.bounds_m, x, z):
            reason = "trajectory leaves finite source"
            break
        if not same_plate_segment(source, px, pz, offset_x, offset_z, 1., plate):
            reason = "vent offset crosses foreign plate"
            break
        raw_point = sample_trajectory(dict(trajectory, points=trajectory["unrotated_points"]), age)
        vx,vz = motion.velocity(*raw_point,plate)
        velocity = cosine*vx-sine*vz,sine*vx+cosine*vz
        fraction = age / max(max_age, 1e-9)
        if not solitary:
            target_peak = 550.+1550.*_diversity_unit(config.world_seed, f"island-peak:{stage}", chain)
            # Relative activity vigor is a geometric control. Older islands need
            # greater episode volume to remain exposed after the same subsidence.
            volume = ((target_peak+300.+3300.*fraction**1.35)/(2350.*math.exp(-.45*fraction)))**(1/.58)
            event["relative_volume"] = volume
            event["intensity"] = volume/event["relative_duration"]
        volume = event["relative_volume"]
        peak = 2350. * volume**.58 * math.exp(-.45*fraction) - 300. - 3300.*fraction**1.35
        radius = min(config.max_support_radius_m, 57000. * volume**(1/3) * (1 - .16*fraction))
        if not solitary and len(events)>1:
            neighbours = [sample_trajectory(trajectory, e["age_steps"]) for i,e in enumerate(events) if abs(i-stage)==1]
            distances = [math.hypot(px-other[0], pz-other[1]) for other in neighbours if other is not None]
            if distances:
                # Keep submarine skirts; fit the emerged common-summit body to
                # local episode spacing. Infeasible deep cones remain seamounts.
                peak = min(peak, max(250., min(distances)*.045))
                volume = ((peak+300.+3300.*fraction**1.35)/(2350.*math.exp(-.45*fraction)))**(1/.58)
                event["relative_volume"] = volume
                event["intensity"] = volume/event["relative_duration"]
                minimum_emergent_radius = (peak-float(source.sample(x,z)["elevation_m"]))/ .28+1000.
                radius = min(config.max_support_radius_m, max(minimum_emergent_radius, min(radius, min(distances)*.72)))
        key = chain + f":stage:{stage}"
        kind = "hotspot" if peak >= 0 else "seamount"
        if isinstance(occupied, _Occupied):
            placed = (*occupied.near(x, z, .6*(radius+occupied.max_support)), *features)
        else:
            placed = (*occupied, *features)
        if (config.atolls and .48 <= fraction <= .84 and _unit(config.world_seed, "atoll", cx, cz, stage) < .7
                and not any(f.kind == "atoll" and math.hypot(x-f.center_x_m, z-f.center_z_m) < .6*(radius+f.support_radius_m)
                            for f in placed)):
            kind, peak = "atoll", 5 + 6 * _unit(config.world_seed, "reef-height", cx, cz, stage)
        text = basis + "; procedural intermittent activity; integrated local spatial velocity field plus one rigid chain rotation, no reconstructed motion history"
        if kind == "atoll":
            text += "; declared warm-water shallow-platform game scenario; old-stage platform reconstructed at -35m; not coral growth"
        feature = _feature(source, config, parameter_id, key, chain, kind, x, z, stage, age, peak, radius, text,
                           hotspot=(hx, hz), velocity=tuple(velocity))
        if feature is None:
            reason = "coastal/continental/ocean-connection suitability fades"
            break
        if solitary and feature.peak_elevation_m <= 0:
            reason = "solitary edifice cannot emerge within seabed slope limit"
            break
        if speed > 10:
            feature = replace(feature, orientation_rad=math.atan2(velocity[1], velocity[0]))
        feature = replace(feature, landform_role="solitary" if solitary else "chain")
        if not solitary:
            feature = _assign_volcano_stage(feature, config)
        land_radius = _land_radius_bound(source, feature)
        if isinstance(occupied, _Occupied):
            reach = land_radius+occupied.max_radius+2000.
            conflict = next((other for other in occupied.near(feature.center_x_m, feature.center_z_m, reach)
                             if other.chain_id != chain
                             and math.hypot(feature.center_x_m-other.center_x_m, feature.center_z_m-other.center_z_m)
                             <= land_radius+occupied.land_radius(other)+2000.), None)
        else:
            conflict = next((other for other in occupied if other.chain_id != chain
                             and math.hypot(feature.center_x_m-other.center_x_m, feature.center_z_m-other.center_z_m)
                             <= land_radius+_land_radius_bound(source, other)+2000.), None)
        if conflict is not None:
            reason = "previous emerged-footprint clearance"
            clipped = True
            break
        features.append(feature)
        records.append(dict(event, feature_id=key, offset_x_m=offset_x, offset_z_m=offset_z,
                            support_radius_m=radius, peak_elevation_m=feature.peak_elevation_m,
                            trajectory_x_m=px, trajectory_z_m=pz,
                            local_velocity_m_per_step=list(velocity),
                            unrotated_trajectory_x_m=raw_point[0], unrotated_trajectory_z_m=raw_point[1],
                            unrotated_local_velocity_m_per_step=[vx,vz]))
    # A non-rendered future tail must not reserve or cross unrelated landforms.
    # Trim it at the last retained episode after layout clipping.
    if clipped:
        last_age = records[-1]["age_steps"] if records else 0.
        endpoint = sample_trajectory(trajectory, last_age)
        retained = [p for p in trajectory["points"] if p[0] < last_age]
        if endpoint is not None:
            arcs = np.asarray(trajectory["points"], dtype=float)
            arc = float(np.interp(last_age, arcs[:, 0], arcs[:, 3]))
            retained.append([last_age, endpoint[0], endpoint[1], arc])
        trajectory = dict(trajectory, points=retained or [trajectory["points"][0]], termination=reason)
    centres = np.asarray([[f.center_x_m, f.center_z_m] for f in features])
    actual_length = float(np.linalg.norm(np.diff(centres, axis=0), axis=1).sum()) if len(features)>1 else 0.
    actual_count, count_spacing = _connected_island_count(source, features, config)
    if solitary and actual_count != 1:
        features, records = [], []
        actual_count = 0
        reason = "solitary edifice is not one sampled connected land body"
        clipped = True
    return features, {"chain_id": chain, "generated_stages": len(features), "termination": reason,
                      "mode": "solitary" if solitary else "chain", "target_chain_length_m": target_length,
                      "intended_island_count": intended_count,
                      "actual_island_count": actual_count, "island_count_spacing_m": count_spacing,
                      "island_count_semantics": "approximate four-connected coarse-body exposed components on fixed <=384-square grid; surface detail and valleys disabled; spacing is maximum sampled axis step; not exact final-surface topology",
                      "actual_chain_length_m": actual_length, "trajectory_arc_length_m": trajectory["points"][-1][3],
                      "layout_clipped": clipped, "max_age_steps": max_age, "activity_radius_m": activity_radius,
                      "activity_events": records, "trajectory": trajectory}


def _hotspots(source, config, parameter_id, density, motion):
    xmin, zmin, xmax, zmax = source.bounds_m
    side = config.candidate_cell_m
    xs = range(math.floor(xmin / side), math.ceil(xmax / side))
    zs = range(math.floor(zmin / side), math.ceil(zmax / side))
    candidate_count = len(xs) * len(zs)
    if candidate_count > config.max_candidates:
        raise ValueError("hotspot candidate budget exceeded")
    accepted = []
    halo = math.ceil(config.min_hotspot_spacing_m / side) + 1
    for cz in zs:
        for cx in xs:
            x, z, score = _hotspot_candidate(config, cx, cz)
            if not _inside(source.bounds_m, x, z):
                continue
            if config.hotspot_count is None and score >= density:
                continue
            if config.region_prefilter and not _in_island_region(source, config, x, z):
                continue
            # Compare absolute candidates, including outside this finite source.
            # This fixed-neighbour priority rule does not depend on query windows.
            winner = True
            for nz in range(cz - halo, cz + halo + 1):
                for nx in range(cx - halo, cx + halo + 1):
                    if (nx, nz) == (cx, cz):
                        continue
                    ox, oz, other = _hotspot_candidate(config, nx, nz)
                    if other < score and math.hypot(ox - x, oz - z) < config.min_hotspot_spacing_m:
                        winner = False
                        break
                if not winner:
                    break
            if winner and float(_coastal_weight(source.sample(x, z))) >= .98:
                accepted.append((score, cx, cz, x, z))
    accepted.sort()
    if config.hotspot_count is not None:
        accepted = accepted[:config.hotspot_count]
    features = _Occupied(source)
    terminations = []
    for _, cx, cz, hx, hz in accepted:
        chain = f"hotspot:{config.world_seed}:{cx}:{cz}"
        emitted, termination = _emit_hotspot_chain(source, config, parameter_id, chain, cx, cz, hx, hz,
            "absolute-cell hotspot; spatial plate velocity; stop at first foreign plate", motion, occupied=features, previous=terminations)
        features.extend(emitted)
        terminations.append(termination)
    return list(features), candidate_count, len(accepted), terminations


def _province_disc_offsets():
    """Fixed normalized disc quadrature; independent of features and query grids."""
    rings = (np.arange(12) + .5) / 12
    angles = (np.arange(32) + .5) * 2 * math.pi / 32
    return ((rings[:, None] * np.cos(angles)[None, :]).reshape(-1),
            (rings[:, None] * np.sin(angles)[None, :]).reshape(-1))


def _province_candidates(source, config):
    """Absolute province-centre candidates; priority is a whole-source ranking.

    The lattice pitch is the required centre separation, so the admitted set is
    a fixed function of the finite source and the province random purpose domain
    only - never of a query window.
    """
    separation = PROVINCE_CENTRE_SEPARATION * config.province_radius_m
    xmin, zmin, xmax, zmax = source.bounds_m
    xs = range(math.floor(xmin / separation), math.ceil(xmax / separation))
    zs = range(math.floor(zmin / separation), math.ceil(zmax / separation))
    candidate_count = len(xs) * len(zs)
    if candidate_count > config.max_candidates:
        raise ValueError("province candidate budget exceeded")
    rows = []
    for cz in zs:
        for cx in xs:
            x = (cx + .12 + .76 * _province_unit(config.world_seed, "province-x", cx, cz)) * separation
            z = (cz + .12 + .76 * _province_unit(config.world_seed, "province-z", cx, cz)) * separation
            rows.append((_province_unit(config.world_seed, "province-priority", cx, cz), cx, cz, x, z))
    rows.sort()
    return rows, candidate_count


def _province_open_ocean(source, x, z, radius):
    """A province is admitted only if its whole fixed disc is deep open ocean.

    The test uses the bathymetry and ocean connectivity only. ``_coastal_weight``
    mixes continental fraction into the land-suitability gate; using it here would
    reject perfectly deep abyssal basins merely because a continent polygon is
    nearby, which is exactly the quantity the distance rule already handles.
    """
    dx, dz = _province_disc_offsets()
    fields = source.sample(x + radius * dx, z + radius * dz)
    elevation = np.asarray(fields["elevation_m"], dtype=float)
    confidence = np.asarray(fields["ocean_confidence"], dtype=float)
    fraction = np.asarray(fields["continental_fraction"], dtype=float)
    statistics = {"deep_fraction": float(np.mean(elevation <= PROVINCE_DEEP_OCEAN_M)),
                  "mean_elevation_m": float(np.mean(elevation)),
                  "max_elevation_m": float(np.max(elevation)),
                  "min_ocean_confidence": float(np.min(confidence)),
                  "max_continental_fraction": float(np.max(fraction))}
    admitted = (statistics["deep_fraction"] >= PROVINCE_MIN_DEEP_FRACTION
                and statistics["mean_elevation_m"] <= PROVINCE_MAX_MEAN_ELEVATION_M
                and statistics["max_elevation_m"] < 0
                and statistics["min_ocean_confidence"] >= PROVINCE_MIN_OCEAN_CONFIDENCE)
    return admitted, statistics


def _province_admission(source, config, rows):
    """Greedy global admission; no province is stretched across land to reach a count."""
    radius = config.province_radius_m
    xmin, zmin, xmax, zmax = source.bounds_m
    separation_sq = (PROVINCE_CENTRE_SEPARATION * radius) ** 2
    admitted, evaluated = [], 0
    for priority, cx, cz, x, z in rows:
        if len(admitted) == config.province_count:
            break
        if any((x - item["center_x_m"]) ** 2 + (z - item["center_z_m"]) ** 2 < separation_sq for item in admitted):
            continue
        if x - radius < xmin or x + radius >= xmax or z - radius < zmin or z + radius >= zmax:
            continue
        evaluated += 1
        ok, statistics = _province_open_ocean(source, x, z, radius)
        if not ok:
            continue
        admitted.append({"province_id": f"province:{config.world_seed}:{cx}:{cz}", "lattice_cell": [cx, cz],
                         "center_x_m": x, "center_z_m": z, "radius_m": radius,
                         "priority": priority, "ocean_statistics": statistics})
    return admitted, evaluated


def _province_hotspots_inside(source, config, province):
    """Few hotspot origins per province; the disc itself stays open ocean."""
    side = config.candidate_cell_m
    px, pz, radius = province["center_x_m"], province["center_z_m"], province["radius_m"]
    inner = radius - max(config.max_support_radius_m, config.min_hotspot_spacing_m)
    xs = range(math.floor((px - inner) / side), math.ceil((px + inner) / side))
    zs = range(math.floor((pz - inner) / side), math.ceil((pz + inner) / side))
    rows = []
    for cz in zs:
        for cx in xs:
            x = (cx + .18 + .64 * _province_unit(config.world_seed, "province-hotspot-x", province["province_id"], cx, cz)) * side
            z = (cz + .18 + .64 * _province_unit(config.world_seed, "province-hotspot-z", province["province_id"], cx, cz)) * side
            if math.hypot(x - px, z - pz) > inner or not _inside(source.bounds_m, x, z):
                continue
            rows.append((_province_unit(config.world_seed, "province-hotspot-priority", province["province_id"], cx, cz), cx, cz, x, z))
    rows.sort()
    accepted = []
    for score, cx, cz, x, z in rows:
        if len(accepted) == config.province_hotspots:
            break
        if any(math.hypot(x - ax, z - az) < config.min_hotspot_spacing_m for _, _, _, ax, az in accepted):
            continue
        if float(_coastal_weight(source.sample(x, z))) < .98:
            continue
        accepted.append((score, cx, cz, x, z))
    return accepted


def _isolated_origins(source, config, rows, admitted):
    """A few lone hotspot chains in the open ocean between provinces."""
    guard = 1.5 * config.province_radius_m
    limit = min(config.isolated_hotspot_count, MAX_ISOLATED_CHAINS)
    accepted = []
    for priority, cx, cz, x, z in rows:
        if len(accepted) == limit:
            break
        if not _inside(source.bounds_m, x, z):
            continue
        if any(math.hypot(x - item["center_x_m"], z - item["center_z_m"]) < guard for item in admitted):
            continue
        if any(math.hypot(x - ax, z - az) < guard for _, _, _, ax, az in accepted):
            continue
        if float(_coastal_weight(source.sample(x, z))) < .98:
            continue
        accepted.append((priority, cx, cz, x, z))
    return accepted


def _province_hotspots(source, config, parameter_id, density, motion):
    """Clustered-provinces layout: few island provinces in a large open ocean."""
    rows, candidate_count = _province_candidates(source, config)
    admitted, evaluated = _province_admission(source, config, rows)
    features, terminations, provinces_record = _Occupied(source), [], []
    chain_total = 0
    density_scale = {"none": 0., "low": 1/3, "medium": 2/3, "high": 1.}[config.density]
    per_province = max(1, math.ceil(config.province_hotspots * density_scale)) if density > 0 else 0
    for province in admitted:
        origins = _province_hotspots_inside(source, config, province)[:per_province] if density > 0 else []
        chain_ids = []
        for _, cx, cz, hx, hz in origins:
            if chain_total >= MAX_PROVINCE_CHAINS:
                break
            key = f"hotspot:{province['province_id']}:{cx}:{cz}"
            emitted, termination = _emit_hotspot_chain(source, config, parameter_id, key, cx, cz, hx, hz,
                "province hotspot: absolute lattice inside admitted open-ocean province; spatial plate velocity; stop at first foreign plate", motion, occupied=features, previous=terminations)
            features.extend(emitted)
            terminations.append(termination)
            chain_total += 1
            chain_ids.append(key)
        record = dict(province)
        record.update(hotspot_chains=len(chain_ids), chain_ids=chain_ids,
                      hotspot_origins=[[origin[3], origin[4]] for origin in origins[:len(chain_ids)]])
        provinces_record.append(record)
    isolated_origins = _isolated_origins(source, config, rows, admitted) if density > 0 else []
    isolated_origins = isolated_origins[:math.ceil(config.isolated_hotspot_count * density_scale)]
    isolated_record = []
    for _, cx, cz, hx, hz in isolated_origins:
        key = f"hotspot:isolated:{config.world_seed}:{cx}:{cz}"
        emitted, termination = _emit_hotspot_chain(source, config, parameter_id, key, cx, cz, hx, hz,
            "isolated province-lattice hotspot; one independent island", motion, occupied=features, previous=terminations, solitary=True)
        features.extend(emitted)
        terminations.append(termination)
        chain_total += 1
        isolated_record.append({"chain_id": key, "origin_x_m": hx, "origin_z_m": hz, "generated_stages": termination["generated_stages"]})
    if len(features) > config.max_features:
        raise ValueError("province feature budget exceeded")
    preparation = {"layout_policy": CLUSTERED_LAYOUT,
                   "province_candidate_slots": candidate_count, "province_candidates_evaluated": evaluated,
                   "province_lattice_separation_m": PROVINCE_CENTRE_SEPARATION * config.province_radius_m,
                   "province_selection": "whole finite source priority ranking; centre spacing and full-disc ocean admission enforced",
                   "provinces": provinces_record, "isolated_chains": isolated_record,
                   "province_chain_count": chain_total - len(isolated_record), "total_chain_count": chain_total}
    return list(features), candidate_count, min(chain_total, MAX_PROVINCE_CHAINS + MAX_ISOLATED_CHAINS), terminations, preparation


def _boundary_features(source, config, parameter_id, density, motion):
    plate = source.plate_id
    spacing = source.grid["spacing_m"]
    xmin, zmin, _, _ = source.bounds_m
    rows = []
    # Stable absolute grid-face IDs, never connected-component enumeration.
    for axis in (0, 1):
        left = plate[:-1, :] if axis == 0 else plate[:, :-1]
        right = plate[1:, :] if axis == 0 else plate[:, 1:]
        izs, ixs = np.nonzero(left != right)
        for iz, ix in zip(izs.tolist(), ixs.tolist()):
            if len(rows) >= config.max_boundary_segments:
                raise ValueError("boundary face budget exceeded")
            pa, pb = int(plate[iz, ix]), int(plate[iz + (axis == 0), ix + (axis == 1)])
            x = xmin + (ix + (.5 if axis == 0 else 1.)) * spacing
            z = zmin + (iz + (1. if axis == 0 else .5)) * spacing
            token = _identity([axis, float(x).hex(), float(z).hex(), min(pa, pb), max(pa, pb)])[:24]
            rows.append((axis, iz, ix, pa, pb, x, z, token))
    if len(rows) > config.max_boundary_segments:
        raise ValueError("boundary face budget exceeded")
    features = []
    # An absolute spatial index gives a fixed local dependency. Same-pair PCA
    # smooths stair-step grid faces into a bounded trench tangent, without
    # reconstructing whole-window components or assigning component IDs.
    local_radius = max(3 * spacing, config.boundary_spacing_m)
    bins = {}
    for index, (_, _, _, pa, pb, x, z, _) in enumerate(rows):
        key = (min(pa, pb), max(pa, pb), math.floor(x / local_radius), math.floor(z / local_radius))
        bins.setdefault(key, []).append(index)
    for axis, iz, ix, pa, pb, anchor_x, anchor_z, token in rows:
        jz, jx = iz + (axis == 0), ix + (axis == 1)
        if max(source.continental_fraction[iz, ix], source.continental_fraction[jz, jx]) >= .2 or not (source.ocean_connected[iz, ix] and source.ocean_connected[jz, jx]):
            continue
        if config.region_prefilter and not _in_island_region(source, config, anchor_x, anchor_z):
            continue
        pair = (min(pa, pb), max(pa, pb))
        bx, bz = math.floor(anchor_x / local_radius), math.floor(anchor_z / local_radius)
        neighbours = []
        for dz in (-1, 0, 1):
            for dx in (-1, 0, 1):
                for index in bins.get((*pair, bx + dx, bz + dz), ()):
                    row = rows[index]
                    if math.hypot(row[5] - anchor_x, row[6] - anchor_z) <= local_radius:
                        neighbours.append(row)
        face_normal = np.array([float(axis == 1), float(axis == 0)])
        normal = face_normal.copy()
        if len(neighbours) >= 3:
            positions = np.array([[row[5] - anchor_x, row[6] - anchor_z] for row in neighbours])
            weights = np.maximum(0., 1 - np.linalg.norm(positions, axis=1) / local_radius)**2
            centred = positions - np.average(positions, axis=0, weights=weights)
            covariance = (centred * weights[:, None]).T @ centred
            eigenvalues, eigenvectors = np.linalg.eigh(covariance)
            if eigenvalues[1] > 1e-6 and eigenvalues[0] < .7 * eigenvalues[1]:
                tangent = eigenvectors[:, 1]
                normal = np.array([-tangent[1], tangent[0]])
                if np.dot(normal, face_normal) < 0:
                    normal *= -1
        tangent = np.array([-normal[1], normal[0]])
        # Each side uses its own source-cell centre. Sampling both plate
        # IDs at the face itself would place one vector outside its plate.
        va = motion.velocity(xmin+(ix+.5)*spacing, zmin+(iz+.5)*spacing, pa)
        vb = motion.velocity(xmin+(jx+.5)*spacing, zmin+(jz+.5)*spacing, pb)
        relative = float(np.dot(np.asarray(vb)-np.asarray(va), normal))
        if abs(relative) <= 5:
            continue
        kind = "arc" if relative < 0 else "ridge"
        if (kind == "arc" and not config.arcs) or (kind == "ridge" and not config.ridge):
            continue
        x, z = anchor_x, anchor_z
        boundary = f"face:{token}"
        # Thinning uses a physical along-boundary spacing and local absolute-face
        # priorities; resolution is part of the pinned source identity.
        priority = _unit(config.world_seed, "boundary-priority", boundary)
        if priority >= density:
            continue
        # Local priority thinning preserves gaps and stable spacing along the
        # boundary. Every contender participates, independent of density.
        if any(row[7] != token and math.hypot(row[5] - anchor_x, row[6] - anchor_z) < config.boundary_spacing_m
               and _unit(config.world_seed, "boundary-priority", "face:" + row[7]) < priority for row in neighbours):
            continue
        if kind == "arc":
            # More continental material is the buoyant overriding plate; ties
            # choose lower plate ID. Both are oceanic here: declared proxy only.
            ca, cb = float(source.continental_fraction[iz, ix]), float(source.continental_fraction[jz, jx])
            side = -1 if ca > cb or (ca == cb and pa < pb) else 1
            offset = normal * side * config.arc_offset_m
            x, z = x + offset[0], z + offset[1]
            target_plate = pa if side < 0 else pb
            peak = 650 + 1050 * _unit(config.world_seed, "arc-peak", boundary)
            radius = min(config.max_support_radius_m, 34000 + 16000 * _unit(config.world_seed, "arc-radius", boundary))
            basis = f"ocean-ocean convergence {relative:.9g} m/offline-step; upper plate={target_plate}; greater continental fraction then lower plate-ID polarity proxy; normal=({normal[0]*side:g},{normal[1]*side:g}); offset={config.arc_offset_m:g}m"
        else:
            target_plate = None
            emerged = _unit(config.world_seed, "ridge-emerged", boundary) < .16
            peak = (350 + 550 * _unit(config.world_seed, "ridge-peak", boundary)) if emerged else -300 - 1200 * _unit(config.world_seed, "ridge-peak", boundary)
            radius = min(config.max_support_radius_m, 33000 + 12000 * _unit(config.world_seed, "ridge-radius", boundary))
            basis = f"ocean-ocean divergence {relative:.9g} m/offline-step; isolated ridge platform; emergent probability=0.16"
        if not _inside(source.bounds_m, x, z):
            continue
        if target_plate is not None and int(source.sample(x, z)["plate_id"]) != target_plate:
            continue
        feature = _feature(source, config, parameter_id, f"{kind}:{config.world_seed}:{token}", f"{kind}-boundary:{min(pa,pb)}:{max(pa,pb)}", kind,
                           x, z, 0, 0, peak, radius, basis, boundary, "convergent" if kind == "arc" else "divergent")
        if feature is not None:
            upper_normal = normal * side if kind == "arc" else normal
            feature = replace(feature, orientation_rad=math.atan2(tangent[1], tangent[0]),
                              boundary_anchor_x_m=float(anchor_x), boundary_anchor_z_m=float(anchor_z),
                              boundary_normal_x=float(upper_normal[0]), boundary_normal_z=float(upper_normal[1]),
                              boundary_tangent_x=float(tangent[0]), boundary_tangent_z=float(tangent[1]),
                              upper_plate_id=target_plate, boundary_relative_velocity_m_per_step=relative)
            features.append(feature)
        if len(features) > config.max_features:
            raise ValueError("boundary feature budget exceeded")
    return features, len(rows)


def _assign_volcano_stage(feature, config):
    if feature.landform_role == "solitary" or feature.kind not in ("hotspot", "arc") or feature.peak_elevation_m <= 0:
        return feature
    domain = "ocean-island-volcanic-stages-v4"
    if _unit(config.world_seed, domain, "selection", feature.feature_id) >= config.volcanic_fraction:
        return feature
    phase = feature.stage / (config.stages - 1) if feature.kind == "hotspot" else _unit(config.world_seed, domain, "arc-stage", feature.feature_id) * (2/3)
    index = min(3, int(phase * 6 + 1e-12))
    return replace(feature, volcano_stage=VOLCANO_STAGES[index], outline_shape="compact")


# Preparation and immutable product storage.
def prepare_ocean_islands(source, config=None):
    """Prepare a complete bounded inventory; query never calls this function."""
    config = config or OceanIslandConfig()
    if not isinstance(source, PlateOceanSource) or not isinstance(config, OceanIslandConfig):
        raise TypeError("expected PlateOceanSource and OceanIslandConfig")
    cells, source_bytes = _check_source_budget(source, config)
    parameter_id = _identity(_config_record(config, ALGORITHM))
    motion = SpatialPlateMotion(source, config)
    density = {"none": 0., "low": .28, "medium": .54, "high": .85}[config.density]
    density *= {"continental": .65, "balanced": 1., "archipelago": 1.15, "islands": 1.15, "oceanic": 1.05, "waterworld": 1.05,
                "multi-continent": .85, "pangaea": .65, "two-continents": .8, "inland-sea": .6}[config.world_type]
    features, candidates, hotspots, boundaries = [], 0, 0, 0
    terminations = []
    clustered = config.layout_policy == CLUSTERED_LAYOUT
    province_preparation = None
    if clustered:
        # Province admission replaces the cell-threshold rule. density="none" still
        # means "no island chains"; the province inventory is recorded anyway.
        features, candidates, hotspots, terminations, province_preparation = _province_hotspots(source, config, parameter_id, density, motion)
        if config.arcs or config.ridge:
            boundary, boundaries = _boundary_features(source, config, parameter_id, density, motion)
            features.extend(boundary)
    elif density > 0:
        features, candidates, hotspots, terminations = _hotspots(source, config, parameter_id, density, motion)
        if config.arcs or config.ridge:
            boundary, boundaries = _boundary_features(source, config, parameter_id, density, motion)
            features.extend(boundary)
    if len(features) > config.max_features:
        raise ValueError("combined feature budget exceeded")
    local_support_count = _check_overlap_budget(features, config)
    features = tuple(sorted((_assign_volcano_stage(f, config) for f in features), key=lambda f: f.feature_id))
    preparation = {"source_cells": cells, "source_bytes": source_bytes, "candidate_slots": candidates, "hotspots": hotspots,
                   "boundary_faces": boundaries, "feature_count": len(features), "max_local_support_count": local_support_count,
                   "dependencies": _dependencies(source, config), "dependency_radius_m": _dependencies(source, config)["conservative_geometry_and_hash_radius_m"],
                   "chain_terminations": terminations,
                   "cross_plate_policy": "stop integrated chain at first foreign plate; every accepted RK2 segment grid-cell interval checked", "source_domain": "finite; supports clipped at source edges", "query_cache_entries": 0}
    preparation["motion"] = motion.manifest()
    preparation["formation"] = {"activity_basis": "procedural approximation, not observed eruption or plate-motion history",
                                "sea_level_m": 0., "activity_event_count": sum(len(t["activity_events"]) for t in terminations)}
    if province_preparation is not None:
        preparation["layout"] = province_preparation
    return FrozenOceanIslands(source, config, features, _manifest(source, config, features, preparation))


def save_product(product, path):
    """Atomic no-overwrite publication, validated by a cold read before linking."""
    if not isinstance(product, FrozenOceanIslands):
        raise TypeError("expected FrozenOceanIslands")
    if product.manifest["algorithm"] != ALGORITHM:
        raise ValueError("legacy v1-v10 products are read-only; prepare a new formation product explicitly")
    path = Path(path)
    if path.exists():
        raise FileExistsError(path)
    manifest_bytes = 4 * len(canonical_json(product.manifest))   # NumPy unicode storage
    if manifest_bytes > MAX_MANIFEST_BYTES:
        raise ValueError(f"manifest would be {manifest_bytes} bytes; budget is {MAX_MANIFEST_BYTES} bytes; nothing written")
    path.parent.mkdir(parents=True, exist_ok=True)
    handle, temporary = tempfile.mkstemp(prefix=".ocean-islands-", suffix=".npz", dir=path.parent)
    try:
        with os.fdopen(handle, "wb") as stream:
            np.savez_compressed(stream, manifest_json=np.array(canonical_json(product.manifest)), **{name: getattr(product.source, name) for name in SOURCE_FIELDS})
            stream.flush()
            os.fsync(stream.fileno())
        loaded = load_product(temporary, expected_identity=product.identity)
        os.link(temporary, path)
        return loaded
    finally:
        Path(temporary).unlink(missing_ok=True)


def load_product(path, expected_identity=None):
    try:
        manifest, arrays = _archive(path)
        if manifest.get("algorithm") in HISTORICAL_ALGORITHMS:
            return load_historical_product(path, expected_identity=expected_identity)
        if manifest.get("schema") != SCHEMA or manifest.get("algorithm") != ALGORITHM:
            raise ValueError("unsupported ocean island product")
        if "valley_strength" not in manifest["config"]:
            raise ValueError("valley_strength configuration does not match algorithm version")
        if any(name not in manifest["config"] for name in ("detail_strength", "seabed_join_softness_m")):
            raise ValueError("detail configuration does not match algorithm version")
        if set(arrays) != set(SOURCE_FIELDS) or manifest["arrays"] != {name: _summary(value) for name, value in arrays.items()}:
            raise ValueError("island source array integrity mismatch")
        record = manifest["source"]
        source = PlateOceanSource(record["grid"], arrays, record["identity"], record["world_seed"], record["kind"], record["original_manifest"])
        original = record["original_manifest"]
        if original:
            payload = dict(original)
            if payload.pop("identity", None) != source.identity or _identity(payload) != source.identity:
                raise ValueError("embedded original source identity mismatch")
            original_config = original["config"]
            original_grid = {"origin_x_m": original_config["origin_x_m"], "origin_z_m": original_config["origin_z_m"],
                             "spacing_m": original_config["cell_size_m"], "shape_zx": tuple(original_config["shape"])}
            if source.world_seed != original_config["world_seed"] or dict(source.grid) != original_grid:
                raise ValueError("embedded source seed/grid mismatch")
            for name in SOURCE_FIELDS:
                summary = original["arrays"]["final/" + name]
                if (summary["sha256"] != array_sha256_raw(arrays[name]) or summary["shape"] != list(arrays[name].shape)
                        or np.dtype(summary["dtype"]) != arrays[name].dtype):
                    raise ValueError("embedded source SHA/shape/dtype mismatch")
        if "volcanic_fraction" not in manifest["config"]:
            raise ValueError("volcanic configuration does not match algorithm version")
        if any(name not in manifest["config"] for name in MOTION_FIELDS):
            raise ValueError("spatial motion configuration is incomplete")
        if "chain_rotation_rad" not in manifest["config"]:
            raise ValueError("chain rotation configuration does not match algorithm version")
        declared = manifest["config"].get("layout_policy", ABSOLUTE_LAYOUT)
        if declared == CLUSTERED_LAYOUT:
            # A clustered manifest must carry the whole province parameter set and
            # its layout description; a missing field is a corrupt product, never a
            # silent fallback to the absolute-slot defaults.
            if any(name not in manifest["config"] for name in PROVINCE_FIELDS) or "layout_model" not in manifest:
                raise ValueError("clustered layout configuration is incomplete")
            if manifest["layout_model"].get("policy") != CLUSTERED_LAYOUT:
                raise ValueError("layout description does not match the declared policy")
        elif declared == ABSOLUTE_LAYOUT:
            if any(name in manifest["config"] for name in PROVINCE_FIELDS) or "layout_model" in manifest:
                raise ValueError("absolute-slot product must not carry clustered layout fields")
        else:
            raise ValueError("unsupported layout policy in product")
        config = OceanIslandConfig(**dict({"volcanic_fraction": 0., "volcanic_lava_strength": 0.}, **manifest["config"]))
        product = FrozenOceanIslands(source, config, (OceanIslandFeature(**record) for record in manifest["features"]), manifest)
    except (KeyError, TypeError, OSError, EOFError, zipfile.BadZipFile, json.JSONDecodeError) as error:
        raise ValueError("invalid ocean island product") from error
    if expected_identity is not None and product.identity != expected_identity:
        raise ValueError("unexpected island identity")
    return product


# CPU composition, condition samples and finite raster views.
def connected_ocean(elevation_m, lagoon=None, sea_level_m=0.0):
    """Four-connected wet cells reachable from a finite domain perimeter.

    This is a finite raster topology, not a point query or periodic topology.
    Registered lagoons are kept separate even if coarse cells bridge a reef.
    """
    height = np.asarray(elevation_m)
    if height.ndim != 2 or not height.size or not np.isfinite(height).all():
        raise ValueError("finite nonempty 2D elevation required")
    wet = height < sea_level_m
    if lagoon is not None:
        lagoon = np.asarray(lagoon, dtype=bool)
        if lagoon.shape != height.shape:
            raise ValueError("lagoon shape mismatch")
        wet &= ~lagoon
    seeds = np.zeros_like(wet)
    seeds[[0, -1], :] = wet[[0, -1], :]
    seeds[:, [0, -1]] = wet[:, [0, -1]]
    return ndimage.binary_propagation(seeds, mask=wet)


def compose_surface(product, x_m, z_m, base_elevation_m=None):
    """Apply frozen island support after base smoothing/coast cleanup.

    A supplied terrain is preserved outside island supports; a continuous weight
    blends its outer fringe, while island and lagoon interiors are authoritative.
    No old ocean mask is applied. No global ocean connectivity is inferred here.
    """
    if not isinstance(product, FrozenOceanIslands):
        raise TypeError("prepared FrozenOceanIslands required")
    result = dict(product.query(x_m, z_m))
    if base_elevation_m is not None:
        base = np.asarray(base_elevation_m, dtype=float)
        try:
            base = np.broadcast_to(base, result["elevation_m"].shape)
        except ValueError as error:
            raise ValueError("base surface shape mismatch") from error
        if not np.isfinite(base).all():
            raise ValueError("nonfinite base surface")
        weight = result["protection_weight"]
        result["elevation_m"] = base + weight * (result["elevation_m"] - base)
        result["frozen_base_elevation_m"] = result["base_elevation_m"]
        result["frozen_relief_m"] = result["relief_m"]
        result["base_elevation_m"] = base.copy()
        result["relief_m"] = result["elevation_m"] - result["base_elevation_m"]
        result["lagoon"] = result["lagoon"] & (result["elevation_m"] < product.source.sea_level_m)
    result["land"] = result["elevation_m"] >= product.source.sea_level_m
    result["below_sea"] = ~result["land"]
    return result


def sample_td_condition(product, x_m, z_m, base_elevation_m=None, *, periodic=False):
    """Vector-aware TD condition input; CPU only, no model generation.

    Explicit periodic=True maps coordinates into the finite source first. This
    repeats that finite plan; it does not generate islands outside its domain.
    The finite product does not guarantee continuity across its periodic seams.
    Conditioning spacing and the model can still fail to resolve tiny islands.
    """
    x, z = np.broadcast_arrays(np.asarray(x_m, float), np.asarray(z_m, float))
    if periodic:
        if not np.isfinite(x).all() or not np.isfinite(z).all():
            raise ValueError("nonfinite condition coordinate")
        xmin, zmin, xmax, zmax = product.source.bounds_m
        x = xmin + (x - xmin) % (xmax - xmin)
        z = zmin + (z - zmin) % (zmax - zmin)
    return compose_surface(product, x, z, base_elevation_m)


@dataclass(frozen=True)
class OceanIslandRaster:
    x_m: np.ndarray
    z_m: np.ndarray
    fields: dict
    bounds_m: tuple
    spacing_m: float
    cell_area_m2: np.ndarray
    land_fraction: np.ndarray
    protected_fraction: np.ndarray
    lagoon_fraction: np.ndarray
    ocean_connected: object
    metadata: dict


def rasterize(product, bounds_m=None, spacing_m=2000.0, land_supersamples=2, max_cells=1000000, area_refinement=8):
    """Directly sample frozen features at arbitrary permitted cell spacing.

    Cell footprints partition bounds (the last row/column may be narrower).
    Fractional land is a bounded regular supersampling estimate, never a claim
    of exact vector area. All feature IDs survive regardless of raster coverage.
    Only a whole-source raster receives a finite-domain ocean topology.
    """
    if not isinstance(product, FrozenOceanIslands):
        raise TypeError("prepared FrozenOceanIslands required")
    if not math.isfinite(spacing_m) or spacing_m <= 0:
        raise ValueError("positive finite spacing required")
    if type(land_supersamples) is not int or not 1 <= land_supersamples <= 8:
        raise ValueError("land_supersamples must be an integer in [1,8]")
    if type(area_refinement) is not int or not 1 <= area_refinement <= 8:
        raise ValueError("area_refinement must be an integer in [1,8]")
    bounds = tuple(product.source.bounds_m if bounds_m is None else bounds_m)
    source_bounds = product.source.bounds_m
    if (len(bounds) != 4 or not all(math.isfinite(v) for v in bounds)
            or not source_bounds[0] <= bounds[0] < bounds[2] <= source_bounds[2]
            or not source_bounds[1] <= bounds[1] < bounds[3] <= source_bounds[3]):
        raise ValueError("raster bounds outside finite source")
    nx = math.ceil((bounds[2] - bounds[0]) / spacing_m)
    nz = math.ceil((bounds[3] - bounds[1]) / spacing_m)
    if type(max_cells) is not int or max_cells < 1 or nx * nz > max_cells:
        raise ValueError("raster exceeds output cell budget")
    x_edges = np.minimum(bounds[0] + np.arange(nx + 1) * spacing_m, bounds[2])
    z_edges = np.minimum(bounds[1] + np.arange(nz + 1) * spacing_m, bounds[3])
    dx, dz = np.diff(x_edges), np.diff(z_edges)
    x = x_edges[:-1] + dx / 2
    z = z_edges[:-1] + dz / 2
    fields = compose_surface(product, x[None, :], z[:, None])
    fractions = {name: np.zeros((nz, nx), np.float32) for name in ("land", "protected", "lagoon")}
    for iz in range(land_supersamples):
        sz = z_edges[:-1] + dz * ((iz + .5) / land_supersamples)
        for ix in range(land_supersamples):
            sx = x_edges[:-1] + dx * ((ix + .5) / land_supersamples)
            sampled = product.query(sx[None, :], sz[:, None])
            for name, fraction in fractions.items():
                fraction += sampled[name] / land_supersamples**2
    # Refine potential exposed interiors independently of grid-centre land.
    # This keeps small off-centre islands and narrow reef/lagoon fractions in
    # the consumer, without expanding them into an entire cell of dry land.
    refine = np.zeros((nz, nx), dtype=bool)
    feature_cells = []
    for feature in product.features:
        radius = feature.support_radius_m
        ix0 = max(0, int(np.searchsorted(x_edges, feature.center_x_m-radius, side="right"))-1)
        ix1 = min(nx, int(np.searchsorted(x_edges, feature.center_x_m+radius, side="left")))
        iz0 = max(0, int(np.searchsorted(z_edges, feature.center_z_m-radius, side="right"))-1)
        iz1 = min(nz, int(np.searchsorted(z_edges, feature.center_z_m+radius, side="left")))
        intersects = ix0 < ix1 and iz0 < iz1
        feature_cells.append({"feature_id": feature.feature_id, "kind": feature.kind,
                              "support_cells_zx": [iz0, ix0, iz1, ix1] if intersects else None})
        if feature.peak_elevation_m >= 0 and intersects:
            inner = .5 * radius
            columns = (x_edges[:-1] < feature.center_x_m+inner) & (x_edges[1:] > feature.center_x_m-inner)
            rows = (z_edges[:-1] < feature.center_z_m+inner) & (z_edges[1:] > feature.center_z_m-inner)
            refine |= rows[:, None] & columns[None, :]
    rows, columns = np.nonzero(refine)
    refinement = max(area_refinement, land_supersamples)
    if len(rows) * refinement**2 > 8000000:
        raise ValueError("subgrid area refinement exceeds eight-million-point budget")
    offsets = (np.arange(refinement) + .5) / refinement
    ox, oz = np.meshgrid(offsets, offsets)
    for start in range(0, len(rows), 2048):
        rz, cx = rows[start:start+2048], columns[start:start+2048]
        sx = x_edges[cx, None] + dx[cx, None] * ox.ravel()[None, :]
        sz = z_edges[rz, None] + dz[rz, None] * oz.ravel()[None, :]
        sampled = product.query(sx, sz)
        for name, fraction in fractions.items():
            fraction[rz, cx] = sampled[name].mean(axis=1)
    full_source = bounds == tuple(source_bounds)
    ocean = connected_ocean(fields["elevation_m"], fields["lagoon"]) if full_source else None
    metadata = {"product_identity": product.identity, "source_identity": product.source.identity,
                "source_world_seed": product.source.world_seed, "coordinates": "X east, Z south; metres; cell centres",
                "shape_zx": [nz, nx], "bounds_m": bounds, "spacing_m": spacing_m,
                "land_area_method": f"{land_supersamples}x{land_supersamples} regular samples; potential exposed inner supports refined {refinement}x{refinement}; finite quadrature can miss narrower strips",
                "refined_cells": int(len(rows)), "refinement_query_points": int(len(rows) * refinement**2),
                "area_refinement_requested": area_refinement, "area_refinement_used": refinement,
                "area_error": f"No exact vector-area bound. Fractions are approximate; narrower than spacing/{refinement} may remain unresolved. Never inflate a detected island to one full cell.",
                "feature_support_cells": feature_cells,
                "feature_ids": [f.feature_id for f in product.features], "feature_authority": "frozen vector inventory retained independently of raster",
                "topology": "whole finite source; four-neighbour perimeter flood; lagoons excluded; no periodic seams" if full_source else "window only; global ocean topology not computed"}
    return OceanIslandRaster(x, z, fields, bounds, spacing_m, dz[:, None] * dx[None, :],
                             fractions["land"], fractions["protected"], fractions["lagoon"], ocean, metadata)


# Explicit cold reading of archived products.
class _HistoricalOceanIslands(FrozenOceanIslands):
    """Read-only current interface over a validated, frozen historical reader."""
    __slots__ = ("_reader_product",)

    def __init__(self, product):
        for name in FrozenOceanIslands.__slots__:
            object.__setattr__(self, name, getattr(product, name))
        source = product.source
        object.__setattr__(self, "source", PlateOceanSource(
            source.grid, {name: getattr(source, name) for name in SOURCE_FIELDS},
            source.identity, source.world_seed, source.source_kind, json.loads(source._provenance_json)))
        object.__setattr__(self, "config", OceanIslandConfig(**asdict(product.config)))
        object.__setattr__(self, "features", tuple(OceanIslandFeature(**asdict(f)) for f in product.features))
        object.__setattr__(self, "_reader_product", product)

    def query(self, x_m, z_m):
        return self._reader_product.query(x_m, z_m)


@lru_cache(maxsize=4)
def _historical_reader(algorithm=None):
    """Load only the fixed archived package, checking its byte-exact manifest."""
    batch = ("reef-sand-cays-20261116" if algorithm == COASTAL_ALGORITHM else
             "island-morphology-20261116" if algorithm == DIVERSE_ALGORITHM else
             "island-diversity-20261115" if algorithm == ROTATED_ALGORITHM else "plate-module-consolidation-20261114")
    root = Path(__file__).resolve().parents[1] / "legacy-code" / batch
    record = strict_json((root / "manifest.json").read_text(encoding="utf-8"))
    directory = root / "terrain_pipeline"
    names = record.get("historical_reader_files", record["files"])
    for name in names:
        path = root/name if algorithm in (ROTATED_ALGORITHM, DIVERSE_ALGORITHM, COASTAL_ALGORITHM) else directory/name
        expected = record["files"][name]
        if hashlib.sha256(path.read_bytes()).hexdigest() != expected:
            raise ValueError("historical island reader source SHA mismatch: " + name)
    package = "_terragenesis_islands_" + batch.replace("-", "_")
    spec = importlib.util.spec_from_loader(package, loader=None, is_package=True)
    module = importlib.util.module_from_spec(spec)
    module.__path__ = [str(directory)]
    sys.modules[package] = module
    return __import__(package + ".ocean_islands", fromlist=["ocean_islands"])


def load_historical_product(path, expected_identity=None):
    """Explicitly read a saved v1-v10 product; never regenerate or republish it."""
    manifest, _ = _archive(path)
    if manifest.get("algorithm") not in HISTORICAL_ALGORITHMS:
        raise ValueError("expected a historical v1-v10 ocean island product")
    return _HistoricalOceanIslands(_historical_reader(manifest['algorithm']).load_product(path, expected_identity))
