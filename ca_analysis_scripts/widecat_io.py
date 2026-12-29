"""I/O utilities for loading WIDE-CAT MATLAB extraction outputs."""

from __future__ import annotations

from pathlib import Path
from typing import Tuple

import numpy as np
from scipy import io, ndimage

DEFAULT_PX_UM = 1.3
DEFAULT_Z_STEP_UM = 10.0


def _load_hex_rois_v7(path: Path) -> list[list[np.ndarray]]:
    """Load hex_rois cell array from a MATLAB v5/v7 .mat file."""
    mat = io.loadmat(path, squeeze_me=False)
    if "hex_rois" not in mat:
        raise KeyError(f"Expected variable 'hex_rois' in {path}")
    raw = mat["hex_rois"]
    planes: list[list[np.ndarray]] = []
    for z_cell in raw.ravel():
        plane_masks = [np.asarray(m, dtype=bool) for m in np.asarray(z_cell).ravel()]
        planes.append(plane_masks)
    return planes


def _load_hex_rois_v73(path: Path) -> list[list[np.ndarray]]:
    """Load hex_rois cell array from a MATLAB v7.3 (HDF5) .mat file."""
    import h5py

    planes: list[list[np.ndarray]] = []
    with h5py.File(path, "r") as fh:
        if "hex_rois" not in fh:
            raise KeyError(f"Expected variable 'hex_rois' in {path}")
        top = fh["hex_rois"]
        for ref in np.asarray(top).ravel():
            plane_ds = fh[ref]
            plane_masks: list[np.ndarray] = []
            for mask_ref in np.asarray(plane_ds).ravel():
                # MATLAB v7.3 HDF5 stores 2D arrays transposed (W, H); transpose back to (H, W)
                arr = np.asarray(fh[mask_ref], dtype=bool).T
                plane_masks.append(arr)
            planes.append(plane_masks)
    return planes


def load_hex_rois(path: Path) -> list[list[np.ndarray]]:
    """Load hex_rois from either MATLAB v7 or v7.3 (HDF5) storage."""
    try:
        return _load_hex_rois_v7(path)
    except NotImplementedError:
        return _load_hex_rois_v73(path)


def load_signals(dff_dir: Path) -> Tuple[np.ndarray, np.ndarray]:
    """Load roi_signals_corrected.mat and reconstruct pre-subtraction fluorescence.

    Returns
    -------
    signal : ndarray of shape (n_time, n_planes, n_rois), float64
        Pre-subtraction fluorescence (roi_signals_corrected + bg_signal).
    background : ndarray of shape (n_time, n_planes), float64
        Per-plane background fluorescence trace.
    """
    loaded = io.loadmat(dff_dir / "roi_signals_corrected.mat")
    if "roi_signals_corrected" not in loaded or "bg_signal" not in loaded:
        raise KeyError("roi_signals_corrected.mat must contain 'roi_signals_corrected' and 'bg_signal'")
    # MATLAB saves bg_signal as (n_planes, n_time) and roi_signals_corrected as (n_planes, n_time, n_rois)
    background = np.asarray(loaded["bg_signal"], dtype=np.float64).T
    corrected = np.asarray(loaded["roi_signals_corrected"], dtype=np.float64).transpose(1, 0, 2)
    signal = corrected + background[:, :, None]
    return signal, background


def load_geometry(
    dff_dir: Path,
    n_planes: int,
    n_rois: int,
    *,
    px_um: float = DEFAULT_PX_UM,
    z_step_um: float = DEFAULT_Z_STEP_UM,
    interior_margin_px: float = 7.0,
) -> Tuple[np.ndarray, np.ndarray]:
    """Compute native 3D voxel centroids (um) and interior inclusion mask.

    Row ``z * n_rois + r`` of ``xyz`` corresponds to ``(plane=z, roi=r)``,
    matching ``signal.reshape(n_time, n_planes * n_rois)`` in C-order.
    """
    hex_rois = load_hex_rois(dff_dir / "hex_rois.mat")
    if len(hex_rois) != n_planes:
        raise ValueError(f"Expected {n_planes} planes in hex_rois.mat, got {len(hex_rois)}")

    bm_mat = io.loadmat(dff_dir / "brain_mask.mat")
    if "brain_mask" not in bm_mat:
        raise KeyError(f"Expected variable 'brain_mask' in {dff_dir / 'brain_mask.mat'}")
    brain_mask = np.asarray(bm_mat["brain_mask"], dtype=bool)
    if brain_mask.ndim == 2:
        brain_mask = np.repeat(brain_mask[:, :, None], n_planes, axis=2)

    height, width = brain_mask.shape[:2]
    xyz = np.full((n_planes, n_rois, 3), np.nan, dtype=np.float64)
    included = np.zeros((n_planes, n_rois), dtype=bool)

    for z in range(n_planes):
        plane_rois = hex_rois[z]
        if len(plane_rois) != n_rois:
            raise ValueError(f"Plane {z}: expected {n_rois} ROIs, got {len(plane_rois)}")

        # Euclidean distance from excluded pixels (pixels outside image also count as excluded)
        padded = np.pad(brain_mask[:, :, z], 1, mode="constant", constant_values=False)
        dist_px = ndimage.distance_transform_edt(padded)[1:-1, 1:-1]

        for r, roi_mask in enumerate(plane_rois):
            rows, cols = np.nonzero(roi_mask)
            if rows.size == 0:
                continue
            # 1-based MATLAB centroid coordinates scaled to micrometres
            cx_px = float(np.mean(cols)) + 1.0
            cy_px = float(np.mean(rows)) + 1.0
            xyz[z, r, 0] = cx_px * px_um
            xyz[z, r, 1] = cy_px * px_um
            xyz[z, r, 2] = z * z_step_um

            # Nearest 0-based pixel to scaled centroid for interior distance check
            col_i = int(np.rint(cx_px)) - 1
            row_i = int(np.rint(cy_px)) - 1
            if 0 <= row_i < height and 0 <= col_i < width:
                included[z, r] = dist_px[row_i, col_i] >= interior_margin_px

    return xyz.reshape(n_planes * n_rois, 3), included


def load_scheduled_onsets(dff_dir: Path, n_time: int, n_planes: int) -> np.ndarray:
    """Return 0-based stimulus onset volume indices from stim_slices.mat."""
    mat = io.loadmat(dff_dir / "stim_slices.mat")
    if "stim_periods_per_slice" not in mat:
        raise KeyError(f"Expected 'stim_periods_per_slice' in {dff_dir / 'stim_slices.mat'}")
    stim = np.asarray(mat["stim_periods_per_slice"], dtype=np.float64)
    if stim.ndim != 2 or stim.shape[1] < 4:
        raise ValueError("stim_periods_per_slice must have at least 4 columns")
    if len(stim) < n_time * n_planes:
        raise ValueError(f"stim_slices has {len(stim)} rows; expected at least {n_time * n_planes}")

    vols = stim[:, 1].astype(int)
    active = stim[:, 3] > 0
    status = np.zeros(n_time, dtype=bool)
    for v in range(1, n_time + 1):
        status[v - 1] = bool(np.any(active[vols == v]))

    prev = np.concatenate(([False], status[:-1]))
    onsets_0based = np.flatnonzero(status & ~prev)
    return onsets_0based
