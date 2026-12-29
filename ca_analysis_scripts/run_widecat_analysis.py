"""Standalone CLI for WIDE-CAT ΔF/F processing, split-block response evaluation, and 3D cluster statistics."""

from __future__ import annotations

import argparse
import json
import os
from pathlib import Path

os.environ.setdefault("OPENBLAS_NUM_THREADS", "4")

import numpy as np
from scipy import io, stats

from widecat_io import (
    DEFAULT_PX_UM,
    DEFAULT_Z_STEP_UM,
    load_geometry,
    load_scheduled_onsets,
    load_signals,
)
from widecat_stats import (
    LAGS,
    POST,
    PRE,
    epochs,
    heldout,
    motion_design,
    phase_clusters,
    preprocess,
    rotations_for,
    spatial_graph,
    temporal_blocks,
    trial_scores,
)


def analyze_recording(
    dff_dir: Path,
    out_dir: Path,
    *,
    motion_metrics_path: Path | None = None,
    px_um: float = DEFAULT_PX_UM,
    z_step_um: float = DEFAULT_Z_STEP_UM,
    lateral_um: float = 27.0,
    axial_um: float = 18.0,
    interior_margin_px: float = 7.0,
    hp_window: int = 41,
    cluster_threshold: float = 2.5,
    n_surrogates: int = 4999,
    seed: int = 17621,
) -> dict:
    """Run full-record preprocessing, split-block cross-validation, and 3D cluster permutation."""
    signal, background = load_signals(dff_dir)
    n_time, n_planes, n_rois = signal.shape

    motion = None
    if motion_metrics_path is not None:
        motion = motion_design(io.loadmat(motion_metrics_path, simplify_cells=True))
        if len(motion) != n_time:
            raise ValueError(f"Motion metrics length ({len(motion)}) != recording volumes ({n_time})")

    xyz, included = load_geometry(
        dff_dir,
        n_planes,
        n_rois,
        px_um=px_um,
        z_step_um=z_step_um,
        interior_margin_px=interior_margin_px,
    )
    mask = included.ravel()
    if not np.any(mask):
        raise ValueError("No interior voxels remain after boundary margin filtering")

    all_onsets = load_scheduled_onsets(dff_dir, n_time, n_planes)
    valid_onsets = all_onsets[(all_onsets + LAGS[0] >= 0) & (all_onsets + LAGS[-1] < n_time)]
    if len(valid_onsets) < 3:
        raise ValueError(f"Need at least 3 complete stimulus cycles, found {len(valid_onsets)}")

    # Split-block held-out response and map repeatability
    blocks = temporal_blocks(signal, background, motion, included, valid_onsets, hp_window=hp_window)
    heldout_traces = heldout([epochs(part, idx) for part, idx in blocks])
    early_map, late_map = [trial_scores(part, idx).mean(axis=0) for part, idx in blocks]
    repeatability = float(stats.spearmanr(early_map, late_map).statistic)

    # Full-recording ΔF/F and common-phase 3D cluster permutation
    dff_full, _, _ = preprocess(signal, background, motion, included, hp_window=hp_window)
    dff_included = dff_full[:, mask]
    graph = spatial_graph(xyz[mask], lateral_um, axial_um, z_step_um)
    rotations = rotations_for(n_time, n_surrogates, seed)
    phase = phase_clusters(dff_included, valid_onsets, graph, rotations, threshold=cluster_threshold)

    out_dir.mkdir(parents=True, exist_ok=True)
    mean_vol_path = dff_dir / "mean_volume.mat"
    mean_image = io.loadmat(mean_vol_path)["mean_vol"] if mean_vol_path.is_file() else np.empty((0, 0))

    np.savez_compressed(
        out_dir / "widecat_analysis.npz",
        xyz_um=xyz[mask].astype(np.float32),
        dff_percent=dff_included.astype(np.float32),
        response_pct=phase["score"].astype(np.float32),
        z_scores=phase["z"].astype(np.float32),
        cluster_labels=phase["labels"],
        cluster_masses=phase["masses"],
        cluster_p=phase["p"],
        null_max_mass=phase["null"],
        heldout_traces=heldout_traces.astype(np.float32),
        heldout_lags=LAGS,
        stimulus_onsets_0based=valid_onsets,
        mean_image=mean_image,
    )

    stim_slice = slice(len(PRE), len(PRE) + len(POST))
    summary = {
        "volumes": int(n_time),
        "planes": int(n_planes),
        "rois_per_plane": int(n_rois),
        "included_voxels": int(mask.sum()),
        "n_valid_onsets": int(len(valid_onsets)),
        "heldout_response_pct": float(heldout_traces[:, stim_slice].mean()),
        "split_block_map_spearman_r": repeatability,
        "best_cluster_p": float(phase["best_p"]),
        "best_cluster_mass": float(phase["best_mass"]),
        "n_clusters": int(len(phase["masses"])),
        "n_surrogates": int(n_surrogates),
    }
    (out_dir / "summary.json").write_text(json.dumps(summary, indent=2), encoding="utf-8")
    return summary


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--dff-dir", type=Path, required=True, help="Recording dfF directory from Z01_ca_pipeline_lnm_batch")
    parser.add_argument("--motion-metrics", type=Path, default=None, help="Optional *_motion_metrics.mat file")
    parser.add_argument("--out", type=Path, required=True, help="Output directory for results")
    parser.add_argument("--px-um", type=float, default=DEFAULT_PX_UM, help="XY pixel calibration in um/px")
    parser.add_argument("--z-step-um", type=float, default=DEFAULT_Z_STEP_UM, help="Z step size in um")
    parser.add_argument("--lateral-um", type=float, default=27.0, help="In-plane neighbor threshold in um")
    parser.add_argument("--axial-um", type=float, default=18.0, help="Adjacent-plane XY neighbor threshold in um")
    parser.add_argument("--interior-margin-px", type=float, default=7.0, help="Minimum distance from brain mask boundary (px)")
    parser.add_argument("--hp-window", type=int, default=41, help="Centered moving-mean detrending window (volumes)")
    parser.add_argument("--threshold", type=float, default=2.5, help="Cluster-forming standardized score threshold")
    parser.add_argument("--surrogates", type=int, default=4999, help="Number of common-phase Fourier surrogates")
    parser.add_argument("--seed", type=int, default=17621, help="Random seed for phase surrogates")
    args = parser.parse_args()

    summary = analyze_recording(
        args.dff_dir,
        args.out,
        motion_metrics_path=args.motion_metrics,
        px_um=args.px_um,
        z_step_um=args.z_step_um,
        lateral_um=args.lateral_um,
        axial_um=args.axial_um,
        interior_margin_px=args.interior_margin_px,
        hp_window=args.hp_window,
        cluster_threshold=args.threshold,
        n_surrogates=args.surrogates,
        seed=args.seed,
    )
    print(json.dumps(summary, indent=2))


if __name__ == "__main__":
    main()
