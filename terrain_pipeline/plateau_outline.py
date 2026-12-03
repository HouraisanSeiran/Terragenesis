"""Optional fractal plateau potential and component shape screen."""
import numpy as np
from scipy import ndimage as ndi

from .analytic_uplift_relief import fbm, value_noise

WARP = ((160_000., 65_000.), (72_000., 26_000.), (32_000., 10_000.))
OUTLINE = ((96_000., .070), (48_000., .045), (24_000., .030),
           (12_000., .020), (6_000., .013), (3_000., .008))
HOTSPOT_WARP = ((384_000., 125_000.), (192_000., 75_000.),
                (96_000., 32_000.), (48_000., 12_000.))


def warp_coordinates(x, z, seed, layers, purpose):
    xw, zw = x.copy(), z.copy()
    for i, (wave, amp) in enumerate(layers):
        xw += amp * value_noise(x, z, wave, seed, f'{purpose}-x-{i}')
        zw += amp * value_noise(x, z, wave, seed, f'{purpose}-z-{i}')
    return xw, zw


def potential(x, z, seed, layers, detail, spacing):
    xw, zw = warp_coordinates(x, z, seed, WARP, 'plateau-outline-warp-r34')
    result = fbm(xw, zw, layers, seed, 'plateau') + detail(xw, zw)
    for i, (wave, amplitude) in enumerate(OUTLINE):
        if wave >= 3 * spacing:
            result += amplitude * value_noise(x, z, wave, seed, f'plateau-outline-r34-{i}')
    return result


def shape_metrics(mask):
    """Return four-direction Crofton circularity and inertia minor/major ratio."""
    rows, cols = np.nonzero(mask)
    if not rows.size:
        return 0., 0.
    p = np.pad(mask, 1)
    perimeter = np.pi / 8 * (
        np.count_nonzero(p[1:, :] != p[:-1, :]) +
        np.count_nonzero(p[:, 1:] != p[:, :-1]) +
        (np.count_nonzero(p[1:, 1:] != p[:-1, :-1]) +
         np.count_nonzero(p[1:, :-1] != p[:-1, 1:])) / np.sqrt(2.))
    width = np.linalg.eigvalsh(np.cov(np.vstack((rows, cols)), bias=True)) if rows.size > 1 else np.zeros(2)
    return (float(4 * np.pi * rows.size / perimeter**2),
            float(np.sqrt(max(width[0], 0.) / width[1])) if width[1] > 0 else 0.)


def screen(mask, spacing, min_km2):
    """Filter full components; an unresolved component at the halo edge is omitted."""
    labels, count = ndi.label(mask)
    sizes = np.bincount(labels.ravel(), minlength=count + 1)
    keep = np.zeros(count + 1, dtype=bool)
    for i, box in enumerate(ndi.find_objects(labels), 1):
        if sizes[i] * spacing**2 / 1e6 < min_km2:
            continue
        if any(s.start == 0 or s.stop == n for s, n in zip(box, mask.shape)):
            continue
        circularity, axes = shape_metrics(labels[box] == i)
        keep[i] = circularity <= .60 or axes <= .72
    return keep[labels]
