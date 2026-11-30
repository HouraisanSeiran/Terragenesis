"""Equivalent compiled local tangent-plane display projection and audit."""

import numpy as np
import logging
import time

from terrain_pipeline.pyramid_display_profile import cached_shared_design_profiles
from terrain_pipeline.pyramid_display_kernel import project_line, verify_line


def carve_design_channels(bed, lines, box):
    result = bed.copy()
    height,width=bed.shape
    x0,x1,z0,z1=box
    started=time.perf_counter()
    profiles,report=cached_shared_design_profiles(lines)
    profile_seconds=time.perf_counter()-started
    assignments=np.full(bed.shape,np.inf)
    conflicts=np.zeros(bed.shape,np.bool_)
    paths=[]
    projection_started=time.perf_counter()
    for line,profile in zip(lines,profiles):
        points=np.asarray(line['points_xz_m'],float)
        xy=(points-(x0,z0))*(width/(x1-x0),height/(z1-z0))-.5
        paths.append(project_line(bed,result,assignments,conflicts,xy,profile))
    projection_seconds=time.perf_counter()-projection_started
    verification_started=time.perf_counter()
    uphill,flat,maximum,samples=0,0,0.,0
    for path in paths:
        up,level,rise=verify_line(result,path)
        uphill+=up
        flat+=level
        maximum=max(maximum,rise)
        samples+=len(path)
    valid=np.isfinite(bed)
    logging.getLogger(__name__).info('P7 display timing profiles=%.3fs projection=%.3fs verification=%.3fs reaches=%d pixels=%d',
        profile_seconds,projection_seconds,time.perf_counter()-verification_started,len(lines),bed.size)
    return result,dict(report,method='local-linear-tangent-plane; overlapping pixels take lower target',
        supported_pixels=int(np.isfinite(assignments).sum()),conflicting_projection_pixels=int(conflicts.sum()),
        verified_samples=samples,uphill_intervals=uphill,flat_verified_intervals=flat,
        maximum_uphill_m=maximum,maximum_display_cut_m=float(np.max(bed[valid]-result[valid],initial=0.)),
        passed=uphill==0,physical_bed_modified=False,
        limitation='Cut-only clipping, confluence bends and overlapping projected planes can retain display uphill; no global flattening repair')
