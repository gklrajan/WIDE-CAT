"""Unit tests for the standalone WIDE-CAT Python analysis pipeline."""

from __future__ import annotations

import json
import sys
import tempfile
import unittest
from pathlib import Path

import numpy as np
from scipy import io

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "ca_analysis_scripts"))

from run_widecat_analysis import analyze_recording
from widecat_io import load_geometry, load_scheduled_onsets, load_signals
from widecat_stats import (
    LAGS,
    POST,
    PRE,
    block_contrast,
    epochs,
    heldout,
    holm,
    motion_design,
    phase_clusters,
    preprocess,
    rotations_for,
    signflip,
    spatial_graph,
    trial_scores,
)


class TestWidecatAnalysis(unittest.TestCase):
    def test_explicit_volume_plane_roi_flattening_matches_geometry(self):
        rng = np.random.default_rng(7)
        n_time, n_planes, n_rois = 60, 3, 4
        # Tag each (plane, roi) with a distinct oscillatory signature
        t = np.arange(n_time)
        absolute = np.full((n_time, n_planes, n_rois), 100.0)
        for z in range(n_planes):
            for r in range(n_rois):
                absolute[:, z, r] += (z + 1) * 2.0 * np.sin(2 * np.pi * t / 15.0 + r) + rng.normal(0, 0.01, n_time)
        background = np.full((n_time, n_planes), 10.0)
        included = np.ones((n_planes, n_rois), dtype=bool)

        flat, _, _ = preprocess(absolute, background, None, included, adjust=False, common=False)
        self.assertEqual(flat.shape, (n_time, n_planes * n_rois))
        # Column z * n_rois + r must correspond to (plane=z, roi=r)
        for z in range(n_planes):
            for r in range(n_rois):
                col = flat[:, z * n_rois + r]
                # Amplitude scales with (z + 1)
                self.assertAlmostEqual(np.std(col), np.std(flat[:, z * n_rois + 0]), delta=0.15)
        self.assertGreater(np.std(flat[:, 2 * n_rois + 0]), np.std(flat[:, 0 * n_rois + 0]))

    def test_phase_clusters_parseval_and_planted_3d_cluster(self):
        rng = np.random.default_rng(123)
        for n_time in (125, 126):  # Test both odd and even recording lengths
            n_vox = 40
            data = rng.normal(0.0, 0.5, size=(n_time, n_vox))
            onsets = np.array([20, 45, 70, 95])
            # Plant a spatially contiguous 6-voxel cluster responding strongly to stimuli
            xyz = np.column_stack([np.arange(n_vox) * 10.0, np.zeros(n_vox), np.zeros(n_vox)])
            for on in onsets:
                data[on : on + len(POST), :6] += 3.0

            graph = spatial_graph(xyz, lateral=15.0, axial=10.0, z_step=10.0)
            rot = rotations_for(n_time, 199, seed=42)
            res = phase_clusters(data, onsets, graph, rot, threshold=2.5)

            self.assertLess(res["best_p"], 0.05)
            self.assertGreater(res["best_mass"], 0.0)
            self.assertTrue(np.all(res["labels"][:6] > 0))

    def test_heldout_and_epochs_baseline_centering(self):
        n_time, n_vox = 120, 20
        rng = np.random.default_rng(9)
        data = rng.normal(0, 0.1, (n_time, n_vox))
        onsets_a = np.array([15, 40])
        onsets_b = np.array([15, 40])
        # Voxel 0 responds consistently across both blocks
        for on in onsets_a:
            data[on : on + len(POST), 0] += 5.0
        block_a = data[:60].copy()
        block_b = data[:60].copy()
        ep_a = epochs(block_a, onsets_a)
        ep_b = epochs(block_b, onsets_b)
        np.testing.assert_allclose(ep_a[:, : len(PRE)].mean(axis=1), 0.0, atol=1e-12)

        trials = heldout([ep_a, ep_b], fraction=0.05)
        self.assertEqual(trials.shape, (4, len(LAGS)))
        stim_mean = trials[:, len(PRE) : len(PRE) + len(POST)].mean()
        self.assertGreater(stim_mean, 4.0)

    def test_exact_group_helpers(self):
        values = np.array([1.0, 2.0, 0.1, 0.2, 1.5, 0.0])
        groups = np.array([True, False, True, False, True, False])
        batch = np.array(["a", "a", "b", "b", "c", "c"])
        res = block_contrast(values, groups, batch)
        self.assertEqual(res["assignments"], 8)
        self.assertTrue(0.0 <= res["p"] <= 1.0)
        self.assertLessEqual(signflip(np.array([1.0, 1.0, 1.0, 1.0])), 0.125 + 1e-12)
        np.testing.assert_allclose(holm(np.array([0.01, 0.04, 0.03])), np.array([0.03, 0.06, 0.06]))

    def test_end_to_end_cli_on_synthetic_mat_directory(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            dff_dir = root / "dfF"
            out_dir = root / "out"
            dff_dir.mkdir()

            n_planes, n_time, n_rois = 2, 155, 6
            h, w = 40, 40
            rng = np.random.default_rng(11)

            # Build 6 non-overlapping ROI masks well inside the 40x40 brain mask
            brain_mask = np.zeros((h, w, n_planes), dtype=bool)
            brain_mask[2:38, 2:38, :] = True
            hex_rois = np.empty((n_planes, 1), dtype=object)
            for z in range(n_planes):
                row_cell = np.empty((1, n_rois), dtype=object)
                for r in range(n_rois):
                    m = np.zeros((h, w), dtype=bool)
                    cy, cx = 14 + (r // 3) * 10, 12 + (r % 3) * 8
                    m[cy - 2 : cy + 3, cx - 2 : cx + 3] = True
                    row_cell[0, r] = m
                hex_rois[z, 0] = row_cell

            bg_signal = np.full((n_planes, n_time), 20.0, dtype=np.float32)
            roi_corr = rng.normal(80.0, 0.5, size=(n_planes, n_time, n_rois)).astype(np.float32)
            onsets_1based = [20, 45, 70, 95, 120]
            # Plant stimulus response in first 2 ROIs of plane 0
            for on in onsets_1based:
                roi_corr[0, on - 1 : on - 1 + 5, :2] += 4.0

            # Build stim_periods_per_slice [slice, vol, time, status]
            rows = []
            for v in range(1, n_time + 1):
                st = any(on <= v < on + 5 for on in onsets_1based)
                for s in range(1, n_planes + 1):
                    rows.append([s, v, ((v - 1) * n_planes + (s - 1)) * 0.03, float(st)])
            stim_slices = np.array(rows, dtype=np.float64)

            io.savemat(dff_dir / "roi_signals_corrected.mat", {"roi_signals_corrected": roi_corr, "bg_signal": bg_signal})
            io.savemat(dff_dir / "hex_rois.mat", {"hex_rois": hex_rois})
            io.savemat(dff_dir / "brain_mask.mat", {"brain_mask": brain_mask})
            io.savemat(dff_dir / "stim_slices.mat", {"stim_periods_per_slice": stim_slices})
            io.savemat(dff_dir / "mean_volume.mat", {"mean_vol": np.ones((h, w), dtype=np.float32)})

            metrics_path = root / "rec_motion_metrics.mat"
            io.savemat(
                metrics_path,
                {
                    "medX": rng.normal(0, 0.1, n_time),
                    "medY": rng.normal(0, 0.1, n_time),
                    "medPost": np.full(n_time, 0.95),
                },
            )

            # Verify loader round-trip
            sig, bg = load_signals(dff_dir)
            self.assertEqual(sig.shape, (n_time, n_planes, n_rois))
            self.assertEqual(bg.shape, (n_time, n_planes))
            xyz, inc = load_geometry(dff_dir, n_planes, n_rois, interior_margin_px=5.0)
            self.assertEqual(xyz.shape, (n_planes * n_rois, 3))
            self.assertTrue(inc.all())
            np.testing.assert_array_equal(load_scheduled_onsets(dff_dir, n_time, n_planes), np.array(onsets_1based) - 1)

            summary = analyze_recording(
                dff_dir,
                out_dir,
                motion_metrics_path=metrics_path,
                interior_margin_px=5.0,
                n_surrogates=99,
                seed=7,
            )
            self.assertEqual(summary["included_voxels"], n_planes * n_rois)
            self.assertEqual(summary["n_valid_onsets"], 5)
            self.assertTrue((out_dir / "widecat_analysis.npz").is_file())
            saved = json.loads((out_dir / "summary.json").read_text(encoding="utf-8"))
            self.assertEqual(saved["included_voxels"], n_planes * n_rois)


if __name__ == "__main__":
    unittest.main()
