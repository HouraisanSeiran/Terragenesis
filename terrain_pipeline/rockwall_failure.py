"""Gravity detachment of finite, fully resolved near-surface joint blocks."""

import numpy as np
from scipy.ndimage import label

_GRAVITY = 9.81
_FACE_OFFSETS = np.array([[-1, 0, 0], [1, 0, 0], [0, -1, 0], [0, 1, 0],
                          [0, 0, -1], [0, 0, 1]])


def unsupported_blocks(solid, shell, opened_indices, stock, *, spacing_m, protection_cells,
                       density, cohesion):
    """Mark blocks after undercutting, using gravitational load and joint shear capacity.

    Any contact below provides bearing in this simplified criterion. Contacts
    from the other five sides provide joint cohesion scaled by the remaining
    solid fraction. A block touching unlabelled rock or the frame is incomplete
    and is held. Tests are against one snapshot before any marked blocks move.
    """
    if not len(opened_indices):
        return ()
    indices = shell["cell_index"]
    shape = np.asarray(solid.shape)
    opened = np.column_stack(np.unravel_index(opened_indices, solid.shape))
    adjacent = (opened[:, None, :] + _FACE_OFFSETS).reshape(-1, 3)
    adjacent = adjacent[((adjacent >= 0) & (adjacent < shape)).all(axis=1)]
    adjacent = adjacent[solid[tuple(adjacent.T)]]
    adjacent_flat = np.ravel_multi_index(adjacent.T, solid.shape)
    rows = np.searchsorted(indices, adjacent_flat)
    # Prior to opening, exposed neighbors in the surrounding shell may be
    # labelled. Only such blocks are candidates for immediate detachment.
    if not len(rows) or not len(indices):
        return ()
    in_range = rows < len(indices)
    rows = rows[in_range][indices[rows[in_range]] == adjacent_flat[in_range]]
    if not len(rows):
        return ()
    keys = shell["block_key"]
    # Split the labelled rows into contiguous groups in a single sort.
    unique, inverse = np.unique(keys, axis=0, return_inverse=True)
    order = np.argsort(inverse, kind="stable")
    offsets = np.r_[0, np.cumsum(np.bincount(inverse))]
    groups = np.unique(inverse[rows])
    removed = []
    alive = solid.ravel()[indices]
    voxel_m3 = spacing_m**3
    for group in groups:
        block = order[offsets[group]:offsets[group + 1]]
        block = block[alive[block]]
        coords = np.column_stack(np.unravel_index(indices[block], solid.shape))
        relative = coords - coords.min(axis=0)
        region = np.zeros(tuple(relative.max(axis=0) + 1), dtype=bool)
        region[tuple(relative.T)] = True
        labels, _ = label(region)
        members = labels[tuple(relative.T)]
        affected = np.isin(block, rows)
        for component in np.unique(members[affected]):
            selected = members == component
            cells = coords[selected]
            if ((cells < protection_cells) | (cells >= shape - protection_cells)).any():
                continue
            part = block[selected]
            flat = indices[part]
            neighbor = cells[:, None, :] + _FACE_OFFSETS
            neighbor_flat = np.ravel_multi_index(np.moveaxis(neighbor, -1, 0), solid.shape)
            # An unlabelled, solid neighbor could be a continuation of this block.
            external = solid.ravel()[neighbor_flat] & ~np.isin(neighbor_flat, flat)
            if external[:, 2].any() or not np.isin(neighbor_flat[external], indices).all():
                continue
            remaining = np.array([stock.get(int(cell), voxel_m3) for cell in flat])
            material = shell["rock_index"][part]
            weight = _GRAVITY * np.dot(remaining, density[material])
            joint_factor = 1. - .85 * shell["joint_weakness"][part]
            strength = np.dot(external.sum(axis=1) * joint_factor * cohesion[material], remaining) / spacing_m
            if weight > strength:
                removed.append((tuple(int(value) for value in unique[group]), flat, material, remaining))
    return tuple(removed)
