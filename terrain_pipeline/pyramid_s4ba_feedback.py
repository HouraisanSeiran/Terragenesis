"""Saved first pass and fixed-basin replay of the tagged S4b-a candidate."""
from types import SimpleNamespace

import numpy as np

from .pyramid_direct_transient import integrate
from .pyramid_erosion import _LevelRouting
from .pyramid_p2_bed_repair import repair_and_measure
from .pyramid_talus_candidate import relax_surface
from .pyramid_terrain_levels import raster_perimeter

VERSION = 's4ba-fixed-basin-feedback-1'
AGE = 7.39155702645758


def fixed_inputs(initial, land, perimeter_height, inland_base):
    """Inland terminals override the initial bed, never the inherited outer edge."""
    h = np.array(initial, dtype=np.float64, copy=True)
    outer = raster_perimeter(h.shape) | ~land
    pins = np.isfinite(inland_base)
    if np.any(pins & outer):
        raise ValueError('Inland anchors overlap inherited exterior terminals')
    # Lake levels must be representable in the persisted float32 terrain.
    anchors = np.asarray(inland_base, dtype=np.float32)
    h[outer] = perimeter_height[outer]
    h[pins] = anchors[pins]
    return h, outer | pins, anchors


def terrain_callback(base, mesh, *, initial_m=None, progress=None, checkpoint=None):
    """First call reads the completed product; second replays identical physical inputs."""
    from pathlib import Path
    base = Path(base)
    land = np.load(base / 'land.npy')
    initial = np.load(base / 'initial.npy') if initial_m is None else np.asarray(initial_m)
    original = np.load(base / 'bed.npy')
    origin = (float(mesh.node_x_m[0]), float(mesh.node_z_m[0]))

    def level(h, receiver, order):
        return SimpleNamespace(bed_m=h, land=land, origin_m=origin,
            spacing_m=mesh.spacing_m, receiver=receiver, order=order, mesh=mesh)

    def run(anchors):
        if anchors is None:
            with np.load(base / 'region.npz') as saved:
                result = level(original, saved['receiver'], saved['order'])
            return result, dict(first_pass='saved r11 product; no terrain computation', version=VERSION)
        h, fixed, stored_anchors = fixed_inputs(initial, land, original, anchors)
        pins = np.isfinite(anchors)
        u = np.load(base / 'uplift.npy')
        k = np.load(base / 'rock.npy')
        def step(record, bed):
            if progress:
                progress(record)
            if checkpoint and record['step'] % 10 == 0:
                checkpoint(record, bed)
        h, receiver, order, area, integration = integrate(h, u, k, mesh, fixed,
            age=AGE, steps=60, diffusion_coefficient=0, fixed_height=fixed, progress=step)
        if not integration['completed']:
            raise RuntimeError('Second terrain pass did not finish its fixed 60 steps')
        del u, k, receiver, order
        transport = {}
        relax_surface(h, fixed, np.ones(h.shape), mesh.spacing_m,
            talus_slope=np.tan(np.deg2rad(22)), talus_steps=8,
            channel_sink_mask=(area >= 1e7) & land, transport_report=transport)
        del area
        bed, repair, before, delta = repair_and_measure(h, mesh, fixed, land,
            mesh.spacing_m, origin)
        del h, before, delta
        if not np.array_equal(bed[fixed], np.where(pins, stored_anchors, original)[fixed]):
            raise RuntimeError('S4b-a postprocessing moved a fixed terminal')
        # Preserve the actual Budyko level rather than silently rounding basin metadata.
        bed = bed.astype(np.float64)
        bed[pins] = anchors[pins]
        receiver, order = _LevelRouting(mesh, fixed, None).route(bed.astype(float))
        return level(bed, receiver, order), dict(version=VERSION, integration=integration,
            transport=transport, repair=repair, fixed_inland_cells=int(pins.sum()),
            terminal_rule='nonland, perimeter, and Budyko inland floor anchors')
    return run
