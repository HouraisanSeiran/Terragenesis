import contextlib
import io
import unittest
from unittest.mock import patch

import numpy as np
from scipy.ndimage import gaussian_filter

from terrain_pipeline.mountain_gpu import MountainDevice
from terrain_pipeline.mountain_region import MountainRegionConfig, generate_mountain_region


class SteadyRoutingTests(unittest.TestCase):
    def test_flood_order_and_slope_ties(self):
        from terrain_pipeline.drainage import _route

        outlets = np.array([True, False, False, True])
        offsets = np.array([0, 2, 4, 6, 8])
        neighbors = np.array([1, 2, 0, 3, 0, 3, 1, 2], dtype=np.int32)
        lengths = np.ones(8)
        for bed, expected_filled, expected_order in (
                ([1, 0, 0, 1], [1, 1, 1, 1], [0, 1, 2, 3]),
                ([0, 2, 2, 0], [0, 2, 2, 0], [0, 3, 1, 2])):
            with self.subTest(bed=bed):
                filled, order, rank, receiver = _route(np.array(bed, dtype=float), outlets,
                                                        offsets, neighbors, lengths)
                np.testing.assert_array_equal(filled, expected_filled)
                np.testing.assert_array_equal(order, expected_order)
                np.testing.assert_array_equal(rank[order], np.arange(4))
                np.testing.assert_array_equal(receiver, [-1, 0, 0, -1])

    def test_disconnected_component_still_requires_outlet(self):
        from terrain_pipeline.drainage import _route

        with self.assertRaisesRegex(ValueError, 'without an explicit outlet'):
            _route(np.zeros(2), np.array([True, False]), np.zeros(3, dtype=np.int64),
                   np.empty(0, dtype=np.int32), np.empty(0))


class DeviceSelectionTests(unittest.TestCase):
    def test_cpu_and_small_auto_do_not_import_cupy(self):
        with patch('terrain_pipeline.mountain_gpu._load_cupy') as load:
            self.assertEqual(MountainDevice('cpu', 625).active, 'cpu')
            with contextlib.redirect_stderr(io.StringIO()) as log:
                auto = MountainDevice('auto', 125)
            self.assertEqual(auto.active, 'cpu')
            self.assertIn('threshold', log.getvalue())
            load.assert_not_called()

    def test_missing_cuda_uses_scipy_and_reports_reason(self):
        values = np.arange(20, dtype=np.float32).reshape(4, 5)
        with patch('terrain_pipeline.mountain_gpu._load_cupy', side_effect=ImportError('missing CuPy')):
            with contextlib.redirect_stderr(io.StringIO()) as log:
                device = MountainDevice('cuda:0', 625)
        self.assertIn('missing CuPy', log.getvalue())
        self.assertEqual(device.timings()['active_device'], 'cpu')
        np.testing.assert_array_equal(device.gaussian_filter(values, 2), gaussian_filter(values, 2, mode='nearest'))

    def test_invalid_device_and_window(self):
        with self.assertRaisesRegex(ValueError, 'device must'):
            MountainDevice('cuda:-1', 625)
        with self.assertRaisesRegex(ValueError, 'at least 64'):
            generate_mountain_region(MountainRegionConfig(size_cells=63))


class CudaTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.device = MountainDevice('cuda', 625)
        if cls.device.active == 'cpu':
            raise unittest.SkipTest(cls.device.reason)

    def test_filter_matches_scipy_at_edges_and_preserves_dtype(self):
        for dtype in (np.float32, np.float64):
            for shape, sigma in (((1, 11), 2.0), ((27, 35), 19.52), ((125, 125), 62.5)):
                with self.subTest(dtype=dtype, shape=shape, sigma=sigma):
                    values = np.random.default_rng(123).normal(size=shape).astype(dtype)[:, ::-1]
                    expected = gaussian_filter(values, sigma, mode='nearest')
                    actual = self.device.gaussian_filter(values, sigma)
                    self.assertEqual(expected.dtype, actual.dtype)
                    np.testing.assert_allclose(actual, expected, rtol=0, atol=2e-14)
                    self.assertEqual(self.device.active, 'cuda:0')
        self.assertGreater(self.device.phases['gaussian']['compute_s'], 0)

    def test_hillshade_matches_matplotlib_on_flat_and_varied_terrain(self):
        from matplotlib.colors import LightSource, LinearSegmentedColormap

        light = LightSource(315, 45)
        terrain = LinearSegmentedColormap.from_list('test', ['#5f8f4e', '#ffffff'])
        land = np.ones((20, 30), dtype=bool)
        for height in (np.zeros(land.shape, dtype=np.float32),
                       np.random.default_rng(42).uniform(0, 4200, land.shape).astype(np.float32)):
            land[:, :2] = False
            height[~land] = 0
            vmax = 4000

            def cpu():
                rgba = light.shade(height, terrain, vert_exag=2, dx=960, dy=960,
                                   vmin=0, vmax=vmax, blend_mode='soft')
                rgba[~land, :3] = (0.62, 0.72, 0.82)
                return rgba

            actual = self.device.shade(height, land, 960, vmax, light, terrain, cpu)
            np.testing.assert_allclose(actual, cpu(), rtol=0, atol=1e-7)
        self.assertEqual(self.device.active, 'cuda:0')
        self.assertGreater(self.device.phases['hillshade']['compute_s'], 0)

    def test_runtime_failure_retries_on_cpu(self):
        device = MountainDevice('cuda', 64)
        values = np.arange(16, dtype=np.float64).reshape(4, 4)
        with patch.object(device, '_gaussian', side_effect=RuntimeError('CUDA operation failed')):
            with contextlib.redirect_stderr(io.StringIO()) as log:
                result = device.gaussian_filter(values, 3)
        self.assertIn('CUDA operation failed', log.getvalue())
        self.assertEqual(device.active, 'cpu')
        np.testing.assert_array_equal(result, gaussian_filter(values, 3, mode='nearest'))

    def test_unavailable_device_index_reports_visible_count(self):
        with contextlib.redirect_stderr(io.StringIO()) as log:
            device = MountainDevice('cuda:999', 625)
        self.assertEqual(device.active, 'cpu')
        self.assertIn('CUDA device 999 unavailable', log.getvalue())

    def test_receivers_match_on_flats_pits_and_shifted_mesh(self):
        from terrain_pipeline.pyramid_erosion import _build_level_mesh
        from terrain_pipeline.pyramid_hash_tie_routing import HashTieRouting
        from terrain_pipeline.pyramid_terrain_levels import raster_perimeter

        shape = (24, 37)
        mesh = _build_level_mesh(shape, 960, (-123.456, 725.112), 42)
        outlets = raster_perimeter(shape)
        cpu = HashTieRouting(mesh, outlets, 42)
        gpu = HashTieRouting(mesh, outlets, 42, accelerator=self.device)
        for bed in (np.zeros(shape), np.random.default_rng(7).integers(0, 4, shape).astype(float)):
            cpu_receiver, cpu_order = cpu.route(bed)
            gpu_receiver, gpu_order = gpu.route(bed)
            np.testing.assert_array_equal(gpu_receiver, cpu_receiver)
            np.testing.assert_array_equal(gpu_order, cpu_order)
        self.assertEqual(self.device.active, 'cuda:0')
        self.assertEqual(self.device.phases['receivers']['gpu_calls'], 2)


if __name__ == '__main__':
    unittest.main()
