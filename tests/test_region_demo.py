import json
from pathlib import Path
import tempfile
from types import SimpleNamespace
import unittest
from unittest.mock import patch

import numpy as np

from terrain_pipeline.pyramid_tile_grid import GridWindow
from terrain_pipeline.region_coast import restore_coast
from terrain_pipeline.pyramid_erosion_detail import enhance_mountain_relief
from terrain_pipeline.region_diffusion import certify_candidate, grid_line_step_p95, model_candidate, parent_conditioning, procedural_reference
from terrain_pipeline.region_parent_pair import combine_parent_surfaces
from terrain_pipeline.region_export import export_maps
from terrain_pipeline.region_tiles import audit_routing, audit_tiles, refine_window, sample_points, split_window
from terrain_pipeline.region_water import lake_stage, seasonal_water


class RegionTilesTests(unittest.TestCase):
    def test_mountain_relief_keeps_coast_lowlands_and_outlets_fixed(self):
        z, x = np.mgrid[:32, :40]
        land = x >= 3
        bed = np.where(land & (x >= 13), 1700 + 650 * np.cos(z / 1.35) * np.sin(x / 1.3), 100.).astype(np.float32)
        fixed = np.zeros_like(land)
        fixed[0] = True
        enhanced = enhance_mountain_relief(bed, land, fixed)
        np.testing.assert_array_equal(enhanced[:, :11], bed[:, :11])
        np.testing.assert_array_equal(enhanced[fixed], bed[fixed])
        slopes = np.abs(np.diff(bed[1:, 17:], axis=0))
        enhanced_slopes = np.abs(np.diff(enhanced[1:, 17:], axis=0))
        self.assertGreater(np.percentile(enhanced_slopes, 90), np.percentile(slopes, 90))
        self.assertLessEqual(np.max(np.abs(enhanced - bed)), 185.001)

    def test_independent_parents_blend_only_inside_the_overlap(self):
        left = GridWindow(960, -10, 0, 6, 4)
        right = GridWindow(960, -6, 0, 10, 4)
        land = np.ones((4, 20), dtype=bool)
        sources = (dict(bed_m=np.full((4, 16), bed), land=land[:, :16]) for bed in (100., 500.))
        joined, window, join, report = combine_parent_surfaces(left, right, *sources, land)
        self.assertEqual((window.shape, join), ((4, 20), 0))
        np.testing.assert_array_equal(joined[:, :4], 100.)
        np.testing.assert_array_equal(joined[:, -4:], 500.)
        self.assertTrue(np.all(np.diff(joined, axis=1) >= 0))
        self.assertLess(report['blended_join_p95_step_m'], report['hard_join_p95_step_m'])

    def test_shore_keeps_variation_and_preserves_inland(self):
        land = np.zeros((6, 40), dtype=bool)
        land[:, 8:] = True
        original = np.where(land, np.arange(6)[:, None] * 100 + 1400., 0.).astype(np.float32)
        result = restore_coast(original, land, np.full(original.shape, -170.), 960.)
        self.assertTrue(np.all(result[~land] < 0))
        self.assertTrue(np.all(result[:, 8] < 150.))
        self.assertEqual(np.unique(result[:, 8]).size, 6)
        np.testing.assert_array_equal(result[:, 25:], original[:, 25:])
        self.assertTrue(np.all(restore_coast(original, np.ones_like(land), original, 960) == original))

    def test_parent_merge_rejects_missing_shared_coast_elevations(self):
        west = GridWindow(960, 0, 0, 4, 4)
        east = GridWindow(960, 2, 0, 6, 4)
        source = dict(bed_m=np.full(west.shape, 200.), land=np.ones(west.shape, bool))
        land = np.ones((4, 6), bool)
        land[0, 2] = False
        with self.assertRaisesRegex(ValueError, 'no elevation matching the shared coastline'):
            combine_parent_surfaces(west, east, source, source, land)

    def test_core_and_halo_round_trip_with_negative_coordinates(self):
        window = GridWindow(960, -8, -4, 8, 4)
        bed = np.arange(128, dtype=np.float32).reshape(window.shape)
        land = bed > 24
        cores, reads = split_window(window, 2)
        _, report = audit_tiles(window, dict(bed_m=bed, land=land, lake_id=np.zeros_like(bed, dtype=int)), cores, reads)
        self.assertEqual(report['overlap_samples'], 32)
        self.assertTrue(report['passed'])
        x0, z0, x1, z1 = window.cell_bounds_m
        vals = sample_points(window, bed, [x0, x1 - 1, x1, x0], [z0, z1 - 1, z0, z1])
        np.testing.assert_array_equal(vals, [bed[0, 0], bed[-1, -1], np.nan, np.nan])

    def test_external_inflow_is_replayed_once_even_across_each_owner(self):
        window = GridWindow(960, -4, -4, 4, 4)
        land = np.ones(window.shape, bool)
        cores, _ = split_window(window, 1)
        order = np.arange(land.size)
        receiver = np.where(order % window.shape[1] == 0, -1, order - 1)
        area, report, edges = audit_routing(window, land, receiver, order, cores)
        self.assertTrue(report['passed'])
        self.assertEqual(report['shared_land_edges'], 6)
        self.assertEqual(report['main_area_m2'], 4 * 960**2)
        self.assertEqual(area[1, 0], 8 * 960**2)
        self.assertEqual(report['main_downstream_path'][-1] % 8, 0)
        self.assertTrue(np.all(edges['global_cols'][:, 0] > edges['global_cols'][:, 1]))

    def test_refinement_pins_source_and_conserves_each_parent_cell(self):
        window = GridWindow(960, 0, 0, 8, 8)
        bed = np.arange(64, dtype=np.float32).reshape(8, 8) + 150
        locked = np.zeros_like(bed, dtype=bool)
        locked[2, 2] = True
        region = GridWindow(960, 2, 2, 6, 6)
        _, fine = refine_window(window, bed, locked, region, 42)
        np.testing.assert_array_equal(fine[:2, :2], np.full((2, 2), bed[2, 2]))
        means = fine.astype(float).reshape(4, 2, 4, 2).mean(axis=(1, 3))
        np.testing.assert_allclose(means, bed[2:6, 2:6], rtol=0, atol=0.0001)
        self.assertGreater(float(fine.std()), 0)


class RegionWaterTests(unittest.TestCase):
    def test_preview_uses_declared_seam_and_lake_outflow(self):
        window = GridWindow(960, -4, 0, 0, 4)
        bed = np.arange(16, dtype=np.float32).reshape(4, 4)
        land = np.ones((4, 4), bool)
        lakes = np.zeros((4, 4), int)
        lakes[1, 1:3] = 1
        receiver = np.full(16, -1, dtype=int)
        receiver[6] = -2
        nodes = np.arange(16)
        discharge = np.zeros((12, 4, 4))
        discharge[:, 1, 1] = 2.5
        water = dict(monthly_discharge_m3_s=discharge, annual_rain_mm=np.ones_like(bed),
                     lake_stage_m=np.full((12, 1), 7.), hydraulic_receiver=receiver.reshape(4, 4),
                     representative=np.where(nodes == 6, 5, nodes).reshape(4, 4))
        with tempfile.TemporaryDirectory() as directory:
            out = Path(directory)
            export_maps(out, window, bed, land, lakes, np.zeros_like(bed), receiver, water,
                        {'main_donor': None}, seam_col=-3)
            page = (out / 'preview.html').read_text(encoding='utf-8')
        data = json.loads(page.split('id="data" type="application/json">', 1)[1].split('</script>', 1)[0])
        self.assertEqual(data['split_column'], 1)
        self.assertEqual(data['receiver'][6], 5)
        self.assertEqual(data['discharge'][6], 2.5)
        self.assertTrue(data['lake'][6])

    def test_monthly_runoff_and_lake_spill_close(self):
        window = GridWindow(960, 0, 0, 4, 4)
        bed = np.tile([9., 10., 11., 12.], (4, 1))
        land = np.ones_like(bed, bool)
        lake_ids = np.zeros_like(bed, dtype=np.int32)
        lake_ids[1, 1:3] = 1
        nodes = np.arange(16, dtype=np.int64)
        bed[1, 2] = 10.
        representatives = np.where(nodes == 6, 5, nodes)
        receivers = np.where(nodes % 4 == 0, -1, nodes - 1)
        receivers[[6, 7]] = [-2, 5]
        result = SimpleNamespace(lake_id=lake_ids, physical_bed_m=bed, collapsed_node=representatives,
                                 collapsed_receiver=receivers, basins=({'spill_node': 5, 'spill_level_m': 10.01},))
        owner = np.tile([1, 1, 2, 2], 4)
        report, water, _ = seasonal_water(window, result, land, owner, audit_partitions=True)
        self.assertTrue(report['passed'])
        self.assertEqual(report['spilling_basins'], 1)
        self.assertEqual(len(report['months']), 12)
        self.assertEqual(report['spill_check']['status'], 'passed')
        self.assertGreater(report['spill_check']['overflow_m3'], 0)
        self.assertLess(max(abs(m['water_residual_m3']) for m in report['months']), 1e-7)
        self.assertLess(max(m['replay_max_flow_error_m3'] for m in report['months']), 1e-7)
        self.assertLess(max(m['replay_max_storage_error_m3'] for m in report['months']), 1e-7)
        self.assertGreater(water['monthly_cross_discharge_m3_s'].min(), 0)
        np.testing.assert_array_equal(water['lake_member_donor'], [6])
        np.testing.assert_array_equal(water['lake_member_receiver'], [5])
        self.assertTrue(np.all(water['monthly_lake_member_transfer_m3'] > 0))
        for i, month in enumerate(report['months']):
            self.assertAlmostEqual(month['lake_member_transfer_m3'], water['monthly_lake_member_transfer_m3'][i, 0])
            self.assertLess(max(abs(v) for v in month['partition_residual_m3']), 1e-7)
            self.assertAlmostEqual(month['boundary_transfer_m3'], month['river_transfer_m3'] + month['lake_member_transfer_m3'])
        self.assertAlmostEqual(lake_stage(np.array([10., 12.]), 6., 1.), 14.)


class RegionDiffusionTests(unittest.TestCase):
    def test_parent_conditioning_registers_row_before_column(self):
        window = GridWindow(960, -32, 8, 32, 72)
        data = parent_conditioning(np.full(window.shape, 1150.), window.first_xz_m, 960, 42)
        np.testing.assert_array_equal(data['origin'], [1, -4])
        self.assertEqual(data['elevation'].shape, (8, 8))
        np.testing.assert_array_equal(data['elevation'][2:-2, 2:-2], 1150.)

    def test_projection_preserves_waterline_locked_cells_and_means(self):
        bed = np.array([[135., 157.], [0., -7.]], dtype=np.float32)
        land = bed > 0
        locked = np.array([[True, False], [False, False]])
        raw = np.arange(64).reshape(8, 8) * 8.
        detail, mask, report = certify_candidate(raw, bed, land, locked)
        self.assertTrue(report['passed'])
        self.assertGreater(report['modified_cells'], 0)
        np.testing.assert_array_equal(mask, land.repeat(4, axis=0).repeat(4, axis=1))
        reference = procedural_reference(bed, 4).astype(np.float32)
        np.testing.assert_array_equal(detail[:4, :4], reference[:4, :4])

    def test_smooth_reference_reduces_parent_grid_edges(self):
        z, x = np.mgrid[:6, :6]
        bed = (160 + 20 * x + 16 * z + 5 * np.sin(x)).astype(np.float32)
        ratio = 32
        repeated = bed.repeat(ratio, 0).repeat(ratio, 1)
        reference = procedural_reference(bed, ratio)
        np.testing.assert_allclose(reference.reshape(6, ratio, 6, ratio).mean(axis=(1, 3)), bed, atol=1e-9)
        self.assertLess(grid_line_step_p95(reference, ratio), 0.1 * grid_line_step_p95(repeated, ratio))

    def test_parent_boundary_slope_converges_from_both_sides(self):
        bed = np.tile([250., 306., 280., 280., 190.], (2, 1))

        def slope_jump(ratio):
            height = procedural_reference(bed, ratio)[0]
            edges = np.arange(1, bed.shape[1]) * ratio
            left = (height[edges - 1] - height[edges - 2]) * ratio
            right = (height[edges + 1] - height[edges]) * ratio
            return np.max(np.abs(left - right))

        self.assertLess(slope_jump(256), slope_jump(32) / 4)

    def test_overlapping_candidates_share_identical_locked_reference(self):
        z, x = np.mgrid[:9, :14]
        parent = 1500 + 250 * np.sin(x) + 120 * np.cos(z * x)
        ratio = 32
        left = np.s_[2:8, 2:8]
        right = np.s_[2:8, 7:13]
        result = []
        for subset, raw_value in ((left, 0.), (right, 500.)):
            bed = parent[subset]
            reference = procedural_reference(parent, ratio, subset)
            locked = np.zeros_like(bed, bool)
            locked[:, [0, -1]] = True
            raw = np.arange(reference.size).reshape(reference.shape) * .1 + raw_value
            refined, _, report = certify_candidate(raw, bed, np.ones_like(locked), locked, reference=reference)
            self.assertTrue(report['passed'])
            result.append(refined)
        np.testing.assert_array_equal(result[0][:, -ratio:], result[1][:, :ratio])

    def test_model_texture_continues_across_editable_parent_cells(self):
        bed = np.full((5, 5), 1500., dtype=np.float32)
        locked = np.zeros_like(bed, dtype=bool)
        locked[[0, -1], :] = True
        locked[:, [0, -1]] = True
        raw = np.broadcast_to(800. + 12 * np.sin(np.arange(160)[:, None] * 2 * np.pi / 8), (160, 160))
        fine, _, report = certify_candidate(raw, bed, np.ones_like(locked), locked)
        self.assertTrue(report['passed'])
        np.testing.assert_array_equal(fine[64:96, 63], fine[64:96, 64])
        self.assertGreater(float(np.ptp(fine[64:96, 64])), 10.)

    def test_coast_refinement_is_continuous_and_preserves_inland_negative_land(self):
        bed = np.tile([-30., -2., 8., 20.], (4, 1))
        land = np.tile([False, True, True, True], (4, 1))
        ratio = 32
        reference = procedural_reference(bed, ratio)
        coast_edge = 2 * ratio
        self.assertLess(np.max(np.abs(reference[:, coast_edge] - reference[:, coast_edge - 1])), 1.)
        raw = np.zeros_like(reference)
        refined, mask, report = certify_candidate(raw, bed, land, np.zeros_like(land), reference=reference)
        self.assertTrue(report['passed'])
        self.assertGreater(report['land_cells_below_datum'], 0)
        self.assertFalse(np.any(refined[~mask] > 0))

    def test_near_zero_elevations_keep_sign_and_mean_in_a_large_parent(self):
        subset = np.s_[200:201, 200:201]
        parent = np.full((224, 320), 2500.)
        for elevation in (-1e-10, 0., 1e-10):
            with self.subTest(elevation=elevation):
                parent[200, 200] = elevation
                reference = procedural_reference(parent, 32, subset)
                np.testing.assert_array_equal(np.sign(reference), np.sign(elevation))
                np.testing.assert_allclose(reference.mean(), elevation, rtol=1e-12, atol=0.)
                land = np.array([[elevation > 0]])
                _, _, report = certify_candidate(np.zeros_like(reference), parent[subset], land,
                                                 np.ones((1, 1), bool), reference=reference)
                self.assertTrue(report['passed'])

    def test_reference_accepts_open_ended_contiguous_slices(self):
        parent = np.arange(12., dtype=float).reshape(3, 4)
        reference = procedural_reference(parent, 4)
        np.testing.assert_array_equal(procedural_reference(parent, 4, (slice(1, None), slice(None))), reference[4:])
        np.testing.assert_array_equal(procedural_reference(parent, 4, (slice(None), slice(-2, None))), reference[:, -8:])
        with self.assertRaisesRegex(ValueError, 'contiguous'):
            procedural_reference(parent, 4, (slice(None), slice(None, None, 2)))

    def test_model_preflight_and_native_request(self):
        with tempfile.TemporaryDirectory() as directory, patch('diffusion.paths.ROOT', Path(directory)):
            root = Path(directory)
            with self.assertRaisesRegex(ValueError, 'upstream is unavailable'):
                model_candidate('model', 42, (4, 5), 8, 30, 'cpu')
            (root / 'runtime').mkdir()
            (root / 'runtime/upstream.json').write_text('{}', encoding='utf-8')
            (root / 'model').mkdir()
            (root / 'model/manifest.json').write_text('{}', encoding='utf-8')
            with patch('diffusion.backend.TerrainDiffusionBackend') as adapter:
                backend = adapter.return_value
                backend.generate.return_value = (np.ones((8, 8)), None, {'native_resolution_m': 30})
                bed, _ = model_candidate('model', 42, (4, 5), 8, 30, 'cpu')
                backend.generate.assert_called_once_with(42, 4, 5, 8)
                backend.close.assert_called_once()
                np.testing.assert_array_equal(bed, np.ones((8, 8)))


if __name__ == '__main__':
    unittest.main()
