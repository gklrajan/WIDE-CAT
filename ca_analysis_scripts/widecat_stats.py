"""ΔF/F preprocessing, held-out evaluation, and common-phase 3D cluster statistics for WIDE-CAT."""

from __future__ import annotations

from itertools import combinations, product

import numpy as np
from scipy import fft, ndimage, sparse
from scipy.spatial import cKDTree

PRE = np.arange(-5, 0)
POST = np.arange(5)
LAGS = np.arange(-5, 13)


def trial_scores(data: np.ndarray, onsets: np.ndarray, pre: np.ndarray = PRE, post: np.ndarray = POST) -> np.ndarray:
    """Per-trial stimulus-window response: mean(post) - mean(pre)."""
    return data[onsets[:, None] + post].mean(axis=1) - data[onsets[:, None] + pre].mean(axis=1)


def highpass(data: np.ndarray, window: int = 41) -> np.ndarray:
    """Subtract a centered moving mean with reflected edges along axis 0."""
    return data - ndimage.uniform_filter1d(data, size=window, axis=0, mode="reflect")


def motion_design(metrics: dict) -> np.ndarray:
    """Build per-volume motion nuisance matrix from *_motion_metrics.mat."""
    shifts = np.column_stack([np.asarray(metrics["medX"], dtype=np.float64),
                              np.asarray(metrics["medY"], dtype=np.float64)])
    jump = np.diff(shifts, axis=0, prepend=shifts[:1])
    return np.column_stack((shifts, jump, np.linalg.norm(jump, axis=1),
                            np.asarray(metrics["medPost"], dtype=np.float64)))


def preprocess(
    absolute: np.ndarray,
    background: np.ndarray,
    motion: np.ndarray | None,
    included: np.ndarray,
    *,
    hp_window: int = 41,
    adjust: bool = True,
    common: bool = True,
) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Compute signed ΔF/F0 (%) relative to time-median pre-subtraction fluorescence.

    Parameters
    ----------
    absolute : ndarray of shape (n_time, n_planes, n_rois)
        Pre-subtraction voxel fluorescence.
    background : ndarray of shape (n_time, n_planes)
        Per-plane background fluorescence trace.
    motion : ndarray of shape (n_time, n_cov) or None
        Optional per-volume motion nuisance covariates from ``motion_design``.
    included : ndarray of shape (n_planes, n_rois), bool
        Interior ROI mask per plane used to compute the shared plane median.

    Returns
    -------
    dff_flat : ndarray of shape (n_time, n_planes * n_rois)
        Flattened in C-order (ROI varies fastest, plane varies slowest).
    global_trace : ndarray of shape (n_time, n_planes)
        Per-plane interior-voxel median trace prior to common-mode subtraction.
    background_hp : ndarray of shape (n_time, n_planes)
        High-pass-filtered percent background trace.
    """
    absolute = np.asarray(absolute, dtype=np.float64)
    background = np.asarray(background, dtype=np.float64)
    included = np.asarray(included, dtype=bool)

    f0 = np.median(absolute, axis=0)
    if not (np.isfinite(absolute).all() and np.all(f0 > 0)):
        raise ValueError("Nonfinite signal or nonpositive reference intensity")
    bg_med = np.median(background, axis=0)
    if not (np.isfinite(background).all() and np.all(bg_med > 0)):
        raise ValueError("Nonfinite background or nonpositive background median")

    signal = highpass((absolute / f0 - 1.0) * 100.0, window=hp_window)
    global_trace = np.empty((len(absolute), signal.shape[1]), dtype=np.float32)
    motion_hp = highpass(np.asarray(motion, dtype=np.float64), window=hp_window) if motion is not None else None
    background_hp = highpass((background / bg_med - 1.0) * 100.0, window=hp_window)

    for z, mask in enumerate(included):
        plane = signal[:, z, :]
        if adjust:
            nuisance = (
                np.column_stack((motion_hp, background_hp[:, z]))
                if motion_hp is not None
                else background_hp[:, z : z + 1]
            )
            scale = nuisance.std(axis=0)
            valid = scale > 1e-9
            if np.any(valid):
                nuisance = nuisance[:, valid] / scale[valid]
                u, s, _ = np.linalg.svd(nuisance, full_matrices=False)
                u = u[:, s > 1e-6]
                plane -= u @ (u.T @ plane)
        ref_mask = mask if np.any(mask) else np.ones(plane.shape[1], dtype=bool)
        global_trace[:, z] = np.median(plane[:, ref_mask], axis=1)
        if common:
            plane -= global_trace[:, z, None]

    return signal.reshape(len(absolute), -1), global_trace, background_hp


def epochs(data: np.ndarray, onsets: np.ndarray, lags: np.ndarray = LAGS, pre: np.ndarray = PRE) -> np.ndarray:
    """Extract lag-aligned trial epochs baseline-centered on their own pre-stimulus window."""
    values = data[onsets[:, None] + lags]
    pre_mask = np.isin(lags, pre)
    return values - values[:, pre_mask].mean(axis=1, keepdims=True)


def heldout(
    block_epochs: list[np.ndarray],
    *,
    fraction: float = 0.01,
    lags: np.ndarray = LAGS,
    post: np.ndarray = POST,
) -> np.ndarray:
    """Cross-validate voxel selection across two temporal blocks."""
    if len(block_epochs) != 2:
        raise ValueError("heldout expects exactly two temporal blocks")
    post_mask = np.isin(lags, post)
    scores = [part[:, post_mask].mean(axis=(0, 1)) for part in block_epochs]
    k = max(1, int(np.ceil(fraction * len(scores[0]))))
    chosen = [np.argsort(-score, kind="stable")[:k] for score in scores]
    trials = np.concatenate([part[:, :, idx].mean(axis=2) for part, idx in zip(block_epochs, chosen[::-1])])
    return trials


def temporal_blocks(
    signal: np.ndarray,
    background: np.ndarray,
    motion: np.ndarray | None,
    included: np.ndarray,
    starts: np.ndarray,
    *,
    lags: np.ndarray = LAGS,
    post: np.ndarray = POST,
    hp_window: int = 41,
) -> list[tuple[np.ndarray, np.ndarray]]:
    """Split a recording into two independent temporal blocks separated by the middle onset."""
    if len(starts) < 3:
        raise ValueError("Need at least 3 complete stimulus cycles for split-block evaluation")
    mid = len(starts) // 2
    split = int(starts[mid] + len(post))
    windows = (slice(0, split), slice(split, None))
    onsets = (starts[:mid], starts[mid + 1 :] - split)
    mask = included.ravel()
    blocks = []
    for window, onset in zip(windows, onsets):
        motion_w = motion[window] if motion is not None else None
        data, _, _ = preprocess(signal[window], background[window], motion_w, included, hp_window=hp_window)
        valid_onset = onset[(onset + lags[0] >= 0) & (onset + lags[-1] < len(data))]
        if len(valid_onset) == 0:
            raise ValueError("No complete stimulus epochs remain inside a temporal split block")
        blocks.append((data[:, mask], valid_onset))
    return blocks


def spatial_graph(xyz: np.ndarray, lateral: float, axial: float, z_step: float) -> sparse.csr_matrix:
    """Build undirected 3D voxel adjacency graph linking lateral and adjacent-plane neighbors."""
    xyz = np.asarray(xyz, dtype=np.float64)
    n_vox = len(xyz)
    if n_vox == 0:
        return sparse.csr_matrix((0, 0), dtype=bool)
    xy = xyz[:, :2]
    pairs = cKDTree(xy).query_pairs(max(lateral, axial), output_type="ndarray")
    if len(pairs) == 0:
        return sparse.csr_matrix((n_vox, n_vox), dtype=bool)
    z_delta = np.abs(xyz[pairs[:, 0], 2] - xyz[pairs[:, 1], 2])
    dist = np.linalg.norm(xy[pairs[:, 0]] - xy[pairs[:, 1]], axis=1)
    keep = (np.isclose(z_delta, 0.0, atol=1e-6) & (dist < lateral)) | (
        np.isclose(z_delta, z_step, atol=1e-6) & (dist < axial)
    )
    pairs = pairs[keep]
    if len(pairs) == 0:
        return sparse.csr_matrix((n_vox, n_vox), dtype=bool)
    a, b = pairs.T
    return sparse.csr_matrix(
        (np.ones(2 * len(a), dtype=bool), (np.r_[a, b], np.r_[b, a])),
        shape=(n_vox, n_vox),
    )


def components(z_scores: np.ndarray, graph: sparse.csr_matrix, threshold: float, keep_labels: bool = False):
    """Find supra-threshold positive and negative 3D clusters and excess cluster masses."""
    masses_all, labels_all = [], np.zeros(len(z_scores), dtype=np.int32)
    offset = 0
    for sign in (1, -1):
        indices = np.flatnonzero(sign * z_scores > threshold)
        if len(indices):
            n, local = sparse.csgraph.connected_components(graph[indices][:, indices], directed=False)
            masses = np.bincount(local, weights=sign * z_scores[indices] - threshold, minlength=n)
            masses_all.append(masses)
            if keep_labels:
                labels_all[indices] = sign * (local + 1 + offset)
            offset += n
    masses = np.concatenate(masses_all) if masses_all else np.empty(0)
    return (masses, labels_all) if keep_labels else float(masses.max(initial=0.0))


def rotations_for(length: int, n_surrogates: int, seed: int) -> np.ndarray:
    """Generate common-phase Fourier surrogate cosine/sine rotation matrix."""
    angles = np.random.default_rng(seed).uniform(0, 2 * np.pi, (n_surrogates, (length - 1) // 2))
    return np.column_stack((np.cos(angles), np.sin(angles))).astype(np.float32)


def phase_clusters(
    data: np.ndarray,
    onsets: np.ndarray,
    graph: sparse.csr_matrix,
    rotations: np.ndarray,
    *,
    threshold: float = 2.5,
    pre: np.ndarray = PRE,
    post: np.ndarray = POST,
) -> dict:
    """Evaluate common-phase Fourier surrogates in score space via Parseval's identity."""
    data64 = np.asarray(data, dtype=np.float64)
    n = len(data64)
    weights = np.zeros(n, dtype=np.float64)
    weights[onsets[:, None] + pre] = -1.0 / (len(onsets) * len(pre))
    weights[onsets[:, None] + post] = 1.0 / (len(onsets) * len(post))

    # Exclude DC and the real-only Nyquist component from both data and surrogates.
    stop = None if n % 2 else -1
    coeff = (2.0 / n) * fft.rfft(weights)[1:stop, None].conj() * fft.rfft(data64, axis=0)[1:stop]
    score = coeff.real.sum(axis=0)
    if n % 2:
        np.testing.assert_allclose(score, weights @ data64, atol=1e-6, rtol=1e-5)

    scale = np.sqrt(np.sum(np.abs(coeff) ** 2, axis=0) / 2.0)
    standardized = np.divide(coeff, scale, out=np.zeros_like(coeff), where=scale > 1e-12)
    observed = standardized.real.sum(axis=0)
    masses, labels = components(observed, graph, threshold, keep_labels=True)

    matrix = np.ascontiguousarray(
        np.concatenate([standardized.real, -standardized.imag], axis=0), dtype=np.float32
    )
    rot32 = np.asarray(rotations, dtype=np.float32)
    null = np.empty(len(rot32), dtype=np.float64)
    for start in range(0, len(rot32), 64):
        stop_batch = min(start + 64, len(rot32))
        chunk = rot32[start:stop_batch] @ matrix
        null[start:stop_batch] = [components(row, graph, threshold) for row in chunk]

    p = np.array([(1.0 + np.sum(null >= mass)) / (len(null) + 1.0) for mass in masses])
    return dict(
        score=score,
        z=observed,
        labels=labels,
        masses=masses,
        p=p,
        null=null,
        best_p=float(p.min(initial=1.0)),
        best_mass=float(masses.max(initial=0.0)),
    )


def holm(p: np.ndarray) -> np.ndarray:
    """Holm step-down adjusted p-values."""
    p = np.asarray(p, dtype=np.float64)
    order = np.argsort(p)
    adjusted = np.empty(len(p), dtype=np.float64)
    adjusted[order] = np.minimum(1.0, np.maximum.accumulate(p[order] * np.arange(len(p), 0, -1)))
    return adjusted


def exact_p(null: np.ndarray, observed: float) -> float:
    """Two-sided exact permutation p-value."""
    return float(np.mean(np.abs(null) >= abs(observed) - 1e-10))


def signflip(values: np.ndarray) -> float:
    """Exact two-sided paired sign-flip permutation p-value."""
    values = np.asarray(values, dtype=np.float64)
    patterns = np.asarray(list(product((-1, 1), repeat=len(values))))
    return exact_p(patterns @ values / len(values), float(np.mean(values)))


def block_contrast(values: np.ndarray, groups: np.ndarray, batch: np.ndarray) -> dict:
    """Conditional exact permutation test precision-weighted across mixed blocks."""
    values = np.asarray(values, dtype=np.float64)
    groups = np.asarray(groups, dtype=bool)
    batch = np.asarray(batch)

    blocks = [np.flatnonzero(batch == b) for b in np.unique(batch)]
    mixed = [ids for ids in blocks if 0 < np.sum(groups[ids]) < len(ids)]
    if not mixed:
        raise ValueError("No batch contains both groups")

    sets = [list(combinations(ids, int(np.sum(groups[ids])))) for ids in mixed]
    weights = np.zeros((int(np.prod([len(s) for s in sets])), len(groups)), dtype=np.float64)
    norm = sum(np.mean(groups[ids]) * np.sum(~groups[ids]) for ids in mixed)
    for row, choice in zip(weights, product(*sets)):
        for ids, members in zip(mixed, choice):
            n_g = len(members)
            row[ids] = -n_g / len(ids) / norm
            row[list(members)] = (len(ids) - n_g) / len(ids) / norm

    a, b = weights @ values, weights @ groups
    observed = float(a[np.argmax(b)])
    p = exact_p(a, observed)

    split = np.unique(
        np.r_[
            (a[b < 1 - 1e-10] - observed) / (b[b < 1 - 1e-10] - 1),
            (a[b > -1 + 1e-10] + observed) / (b[b > -1 + 1e-10] + 1),
        ]
    )
    edges = np.r_[-np.inf, split, np.inf]
    accepted = []
    for low, high in zip(edges[:-1], edges[1:]):
        trial = (low + high) / 2 if np.isfinite([low, high]).all() else (high - 1 if np.isfinite(high) else low + 1)
        if exact_p(a - trial * b, observed - trial) > 0.05:
            accepted.append((float(low), float(high)))
    accepted.extend((float(s), float(s)) for s in split if exact_p(a - s * b, observed - s) > 0.05)

    low = min((start for start, _ in accepted), default=np.nan)
    high = max((end for _, end in accepted), default=np.nan)
    return dict(
        effect=observed,
        low=low,
        high=high,
        p=p,
        assignments=len(a),
        n_pos=int(sum(groups[ids].sum() for ids in mixed)),
        n_neg=int(sum((~groups[ids]).sum() for ids in mixed)),
    )
