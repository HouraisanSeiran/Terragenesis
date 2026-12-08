"""Explicit hash routing preserves flood levels and physical node identity."""
from types import SimpleNamespace
import numpy as np
from scipy.sparse import csr_matrix
from terrain_pipeline.drainage import flood_route_arrays
from terrain_pipeline.pyramid_direct_transient import integrate
from terrain_pipeline.pyramid_erosion import _build_level_mesh
from terrain_pipeline.pyramid_hash_tie_routing import HashTieRouting
from terrain_pipeline.pyramid_terrain_levels import raster_perimeter


def test_hash_flood_preserves_levels_and_survives_node_renumbering():
    shape = (17, 17)
    mesh = _build_level_mesh(shape, 960., (-9600., -19200.), 20260903)
    bed = np.random.default_rng(31).integers(0, 8, shape).astype(float)
    exits = raster_perimeter(shape)
    routing = HashTieRouting(mesh, exits, 20260903)
    receiver, order = routing.route(bed)
    filled, _, _, _ = flood_route_arrays(bed, exits, mesh.node_x_m,
        mesh.node_z_m, mesh.indptr, mesh.indices)
    np.testing.assert_array_equal(routing.filled, filled)
    rank = np.empty(bed.size, int)
    rank[order] = np.arange(bed.size)
    donors = np.flatnonzero(receiver >= 0)
    assert np.all(rank[receiver[donors]] < rank[donors])
    permutation = np.random.default_rng(17).permutation(bed.size)
    matrix = csr_matrix((np.ones(len(mesh.indices)), mesh.indices, mesh.indptr),
                        shape=(bed.size, bed.size))[permutation][:, permutation]
    shuffled = SimpleNamespace(spacing_m=mesh.spacing_m,
        node_x_m=mesh.node_x_m[permutation], node_z_m=mesh.node_z_m[permutation],
        indptr=matrix.indptr, indices=matrix.indices)
    other = HashTieRouting(shuffled, exits.ravel()[permutation], 20260903)
    rec, _ = other.route(bed.ravel()[permutation])
    mapped = np.full(bed.size, -1)
    active = rec >= 0
    mapped[permutation[active]] = permutation[rec[active]]
    np.testing.assert_array_equal(mapped, receiver)


def test_submerged_incision_option_keeps_uplift_and_fixed_outlets():
    shape = (9, 9)
    mesh = _build_level_mesh(shape, 960., (0., 0.), 20260903)
    bed = np.full(shape, 20.)
    bed[2:7, 2:7] = 0.
    bed[4, 4] = 5.
    exits = raster_perimeter(shape)
    routing = HashTieRouting(mesh, exits, 20260903)
    routing.route(bed)
    wet = routing.filled.reshape(shape) > bed
    uplift = np.ones(shape)
    result = integrate(bed, uplift, np.ones(shape), mesh, exits,
        age=.1, steps=1, diffusion_coefficient=0,
        routing_rule='global-cell-hash', suppress_submerged_incision=True)
    np.testing.assert_array_equal(result[0][wet], (bed+.1)[wet])
    np.testing.assert_array_equal(result[0][exits], bed[exits])
