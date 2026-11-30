"""Equivalent compiled loops for the candidate display projection; no fastmath."""

import numpy as np
from numba import njit


@njit(cache=True)
def project_line(bed, result, assignments, conflicts, xy, profile):
    height, width = bed.shape
    path = []
    for segment in range(len(xy)-1):
        a, b = xy[segment], xy[segment+1]
        ha, hb = profile[segment], profile[segment+1]
        delta = b-a
        squared = np.dot(delta, delta)
        if squared == 0:
            continue
        first, last = 0., 1.
        for axis in range(2):
            coordinate, step = a[axis], delta[axis]
            limit = width-1.000001 if axis == 0 else height-1.000001
            if step == 0:
                if coordinate < 0 or coordinate > limit:
                    first, last = 1., 0.
                    break
            else:
                lo, hi = -coordinate/step, (limit-coordinate)/step
                if lo > hi:
                    lo, hi = hi, lo
                first, last = max(first, lo), min(last, hi)
        if first > last:
            continue
        count = max(2, int(np.ceil(np.max(np.abs(delta))*(last-first)*2))+1)
        # Match numpy.linspace's endpoint and multiply/add operation order.
        times = []
        increment = (last-first)/(count-1)
        for index in range(count):
            times.append(last if index == count-1 else first+index*increment)
        for axis in range(2):
            coordinate, step = a[axis], delta[axis]
            if step != 0:
                low, high = coordinate+first*step, coordinate+last*step
                if low > high:
                    low, high = high, low
                for boundary in range(int(np.ceil(low)), int(np.floor(high))+1):
                    times.append((boundary-coordinate)/step)
        times.sort()
        previous_time = np.nan
        for time in times:
            if time == previous_time:
                continue
            previous_time = time
            point = a+delta*time
            col, row = int(np.floor(point[0])), int(np.floor(point[1]))
            if not (np.isfinite(bed[row,col]) and np.isfinite(bed[row,col+1])
                    and np.isfinite(bed[row+1,col]) and np.isfinite(bed[row+1,col+1])):
                continue
            if len(path) == 0 or np.linalg.norm(point-path[-1]) > 1.e-9:
                path.append(point)
            for corner in range(4):
                rz, cx = row+corner//2, col+corner%2
                offset = np.array([float(cx),float(rz)])-a
                along = np.dot(offset,delta)/squared
                target = ha+(hb-ha)*along
                old = assignments[rz,cx]
                if np.isfinite(old) and abs(old-target)>1.e-7:
                    conflicts[rz,cx] = True
                assignments[rz,cx] = min(old,target)
                result[rz,cx] = min(bed[rz,cx],assignments[rz,cx])
    coordinates = np.empty((len(path),2))
    for index in range(len(path)):
        coordinates[index] = path[index]
    return coordinates


@njit(cache=True)
def verify_line(surface, path):
    uphill, flat, maximum = 0, 0, 0.
    previous = 0.
    for index in range(len(path)):
        x,z = path[index]
        col,row = int(np.floor(x)),int(np.floor(z))
        fx,fz = x-col,z-row
        value = ((1-fz)*((1-fx)*surface[row,col]+fx*surface[row,col+1])
                 +fz*((1-fx)*surface[row+1,col]+fx*surface[row+1,col+1]))
        if index:
            difference = value-previous
            uphill += difference>1.e-7
            flat += abs(difference)<=1.e-7
            maximum = max(maximum,difference)
        previous=value
    return uphill,flat,maximum
