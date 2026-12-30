"""
costeslab.detection
===================
Wavelet-based foci detection for fluorescence microscopy images.

Implements the à trous (stationary) wavelet transform and inter-scale
correlation spot detection algorithm (Costes & Chen, LBNL).

Works natively in 2D (Y,X) and 3D (Z,Y,X) at any image size.

Authors: Sylvain Costes (Costes Lab, NASA Ames / University of Pittsburgh)
"""

import numpy as np
from scipy import ndimage
from scipy.ndimage import (gaussian_filter,
                            label as nd_label,
                            binary_fill_holes)
from skimage.morphology import local_maxima, disk, ball
from skimage.segmentation import watershed


# ── Private helpers ────────────────────────────────────────────────────────

def _bounding_box(mask, pad=2):
    """
    Return bounding box [[lo, hi], ...] for each axis with padding.
    Returns None if mask is empty.

    Parameters
    ----------
    mask : np.ndarray bool
    pad  : int — number of pixels to add on each side

    Returns
    -------
    list of [lo, hi] per axis, or None
    """
    idx = np.where(mask)
    if len(idx[0]) == 0:
        return None
    coords = []
    for ax, ix in enumerate(idx):
        lo = max(0, int(ix.min()) - pad)
        hi = min(mask.shape[ax], int(ix.max()) + pad + 1)
        coords.append([lo, hi])
    return coords


# ── Wavelet transform ──────────────────────────────────────────────────────

def a_trous(img, levels, do_z_conv=False):
    """
    À trous (stationary) wavelet transform.

    Works natively in 2D and 3D at any image size.
    Each level: wavelet_plane[i] = smoothed[i-1] - smoothed[i]
    wavelet_planes[0] = scale 1 (finest), wavelet_planes[1] = scale 2, etc.

    Scale interpretation (at 0.19 µm/px):
        Scale 1 : ~2-4px  — nuclear texture (skip for 53BP1)
        Scale 2 : ~4-8px  — foci core
        Scale 3 : ~8-16px — foci halo
        Scale 4 : ~16-32px — larger structures

    Uses B3-spline kernel [1/16, 1/4, 3/8, 1/4, 1/16] dilated at each level.
    scipy.ndimage.convolve1d: separable convolution with mirror boundary.

    Parameters
    ----------
    img        : np.ndarray float32 — 2D or 3D image
    levels     : int — number of scales to compute
    do_z_conv  : bool — apply convolution along Z axis (for isotropic 3D)

    Returns
    -------
    smoothed_planes : list of np.ndarray — smoothed images at each scale
    wavelet_planes  : list of np.ndarray — wavelet coefficients at each scale
    """
    from scipy.ndimage import convolve1d

    img   = np.array(img, dtype=np.float32)
    dimen = img.ndim

    # B3-spline kernel, dilated by inserting zeros between elements
    kernel_base = np.array([1/16, 1/4, 3/8, 1/4, 1/16], dtype=np.float32)

    smoothed_planes = [img.copy()]
    wavelet_planes  = []
    current         = img.copy()

    for level in range(1, levels + 1):
        n_zeros = 2 ** (level - 1) - 1
        if n_zeros == 0:
            kernel = kernel_base.copy()
        else:
            kernel = np.zeros(4 * n_zeros + 5, dtype=np.float32)
            for k, v in enumerate(kernel_base):
                kernel[k * (n_zeros + 1)] = v

        # Separable convolution: X then Y (then Z if 3D isotropic)
        smoothed = convolve1d(current, kernel, axis=-1, mode='mirror')  # X
        smoothed = convolve1d(smoothed, kernel, axis=-2, mode='mirror') # Y
        if dimen == 3 and do_z_conv:
            smoothed = convolve1d(smoothed, kernel, axis=0, mode='mirror') # Z

        wavelet_planes.append(current - smoothed)   # detail = coarse diff
        smoothed_planes.append(smoothed)
        current = smoothed

    return smoothed_planes, wavelet_planes


def wavelet_spot_detection(img, nucleus_mask, levels, k,
                            start_level=2, do_z_conv=False):
    """
    Detect spots using à trous wavelet inter-scale correlation.

    Translation of wavelet_spot_detection.m (Costes & Chen, LBNL).

    A pixel is kept as a spot only if its wavelet coefficient exceeds
    k × sigma at ALL kept scales (inter-scale correlation). This
    suppresses noise (which is rarely coherent across scales) while
    preserving real foci.

    Parameters
    ----------
    img          : np.ndarray float32 — 2D or 3D image (single channel)
    nucleus_mask : np.ndarray bool — restrict detection to this region
    levels       : int — total scales to compute (use 3 or 4)
    k            : float — threshold multiplier (higher = fewer, brighter foci)
    start_level  : int — skip scales below this index (default=2)
                   Set to 2 for 53BP1: scale 1 captures nuclear texture, not foci
    do_z_conv    : bool — Z convolution for isotropic 3D data

    Returns
    -------
    foci_mask     : np.ndarray bool — detected spot pixels
    wavelet_planes: list of np.ndarray — raw wavelet coefficients (for QC)
    """
    img = np.array(img, dtype=np.float32)
    _, wavelet_planes = a_trous(img, levels, do_z_conv)

    thresholded = []
    for i, wp in enumerate(wavelet_planes):
        scale = i + 1
        if scale < start_level:
            continue   # skip fine scales (e.g. nuclear texture at scale 1)

        # Robust sigma via MAD estimator (median / 0.6745)
        sigma_i = np.median(np.abs(wp)) / 0.6745
        wp_t    = wp.copy()
        wp_t[wp_t < k * sigma_i] = 0.0
        thresholded.append(wp_t)

    if not thresholded:
        return np.zeros_like(img, dtype=bool), wavelet_planes

    # Inter-scale correlation: pixel survives only if above threshold at ALL scales
    cor_mat = thresholded[0].copy()
    for wp in thresholded[1:]:
        cor_mat = cor_mat * wp

    foci_mask = (np.abs(cor_mat) > 0) & nucleus_mask

    # Remove objects smaller than 3 voxels (single-pixel noise)
    labeled, _ = nd_label(foci_mask)
    if labeled.max() > 0:
        sizes = ndimage.sum(foci_mask, labeled, range(1, labeled.max() + 1))
        for i, sz in enumerate(sizes):
            if sz < 3:
                foci_mask[labeled == i + 1] = False

    return foci_mask, wavelet_planes


# ── Main detection function ────────────────────────────────────────────────

def detect_foci(spot_img, label_nuc, k_val=4.0, min_int=1000,
                min_size=10, max_foci_size=1, bg_sigma=10.0,
                do_z_conv=False, verbose=True):
    """
    Detect foci in a spot channel image given nuclear segmentation labels.

    Translation of james_spot_detection7.m (Costes & Chen, LBNL).
    Works in 2D (Y,X) and 3D (Z,Y,X) at any image size.

    Pipeline per nucleus:
    1. Crop to bounding box
    2. Gaussian background subtraction (2D only)
    3. Dual-scale wavelet detection (union of two parameter sets)
    4. Watershed region growing from local maxima seeds
    5. Intensity gate: reject foci below min_int

    Parameters
    ----------
    spot_img      : np.ndarray float32 — spot/foci channel
    label_nuc     : np.ndarray int — nuclear labels (0 = background)
    k_val         : float — wavelet threshold stringency (higher = fewer foci)
    min_int       : float — minimum peak intensity to accept a focus
                    For 53BP1: set to a low floor (e.g. 1000); wavelet does
                    real discrimination. Foci must exceed diffuse nuclear pool.
    min_size      : int — minimum voxel count for a focus
    max_foci_size : int — watershed seed footprint radius in pixels
    bg_sigma      : float — Gaussian sigma for background subtraction (2D only)
    do_z_conv     : bool — Z convolution in wavelet (True for isotropic 3D)
    verbose       : bool — print per-nucleus progress

    Returns
    -------
    foci_label : np.ndarray int — labeled foci (0 = background)
    seeds      : np.ndarray bool — watershed seed positions
    foci_rows  : list of dict — per-focus measurements:
                 nuc_id, foci_id, size, mean_int, max_int,
                 center_z (None if 2D), center_y, center_x
    """
    spot_img  = np.array(spot_img,  dtype=np.float32)
    label_nuc = np.array(label_nuc, dtype=np.int32)
    dimen     = spot_img.ndim
    total_nuc = int(label_nuc.max())

    foci_label_full = np.zeros_like(spot_img, dtype=np.int32)
    seeds_full      = np.zeros_like(spot_img, dtype=bool)
    foci_rows       = []
    global_foci_id  = 1

    for nuc_id in range(1, total_nuc + 1):
        if verbose:
            print(f'  Nucleus {nuc_id}/{total_nuc}...', end=' ', flush=True)

        nuc_binary = (label_nuc == nuc_id)
        coords     = _bounding_box(nuc_binary, pad=2)
        if coords is None:
            if verbose: print('empty')
            continue

        slices     = tuple(slice(c[0], c[1]) for c in coords)
        local_spot = spot_img[slices].copy()
        local_mask = nuc_binary[slices]

        # ── Background subtraction (2D only) ──────────────────────────────
        # Large Gaussian removes diffuse 53BP1 nuclear signal,
        # leaving structures smaller than bg_sigma pixels (i.e. foci).
        # 3D: wavelet handles background implicitly via multi-scale decomp.
        if dimen == 2:
            bg       = gaussian_filter(local_spot, sigma=bg_sigma)
            cor_spot = np.clip(local_spot - bg, 0, None)
        else:
            cor_spot = local_spot.copy()
        cor_spot = cor_spot.astype(np.float32)

        # ── Dual-scale wavelet detection ───────────────────────────────────
        # start_level=2: skip scale 1 (nuclear texture) — critical for 53BP1
        # Run A: levels=3, k=1.5×k_val — scales 2,3 — bright compact foci
        # Run B: levels=4, k=k_val     — scales 2,3,4 — larger/dimmer foci
        # Union: robust to variation in foci size and brightness
        #
        # NOTE: binary_dilation/erosion hole-filling intentionally removed.
        # Only needed for 12-bit CCD cameras saturating at 4095.
        # Uncomment if using older hardware:
        #   if (local_spot >= 4095).any():
        #       from skimage.morphology import disk, binary_dilation, binary_erosion
        #       se = disk(2)
        #       mask = binary_dilation(mask, se)
        #       mask = binary_erosion(mask, se)
        #       mask = mask | (local_spot >= 4095)
        try:
            mask_a, _ = wavelet_spot_detection(
                cor_spot, local_mask,
                levels=3, k=1.5 * k_val,
                start_level=2,
                do_z_conv=do_z_conv
            )
            mask_b, _ = wavelet_spot_detection(
                cor_spot, local_mask,
                levels=4, k=k_val,
                start_level=2,
                do_z_conv=do_z_conv
            )
            local_foci_mask = mask_a | mask_b
        except Exception as e:
            if verbose: print(f'wavelet error: {e}')
            continue

        # Restrict to nucleus
        local_foci_mask = local_foci_mask & local_mask

        # Remove tiny objects
        lbl, _ = nd_label(local_foci_mask)
        if lbl.max() > 0:
            sizes = ndimage.sum(local_foci_mask, lbl, range(1, lbl.max() + 1))
            for i, sz in enumerate(sizes):
                if sz < min_size:
                    local_foci_mask[lbl == i + 1] = False

        if not local_foci_mask.any():
            if verbose: print('0 foci')
            continue

        # ── Watershed seeding on local maxima ──────────────────────────────
        fp            = disk(max_foci_size) if dimen == 2 else ball(max_foci_size)
        seeds_local   = local_maxima(local_spot, footprint=fp) & local_foci_mask
        labeled_seeds, n_seeds = nd_label(seeds_local)
        if n_seeds == 0:
            if verbose: print('0 seeds')
            continue

        local_label_foci = watershed(-local_spot, labeled_seeds,
                                      mask=local_foci_mask)
        local_label_foci = local_label_foci * local_mask

        # ── Intensity gate ─────────────────────────────────────────────────
        foci_ids         = np.unique(local_label_foci)
        foci_ids         = foci_ids[foci_ids > 0]
        local_label_kept = np.zeros_like(local_label_foci)
        local_seeds_kept = np.zeros_like(seeds_local)
        n_kept           = 0

        for fid in foci_ids:
            mask_f = (local_label_foci == fid)
            vox    = local_spot[mask_f]
            if vox.max() < min_int:
                continue

            ctr        = np.array(ndimage.center_of_mass(mask_f))
            ctr_global = ctr + np.array([c[0] for c in coords])

            local_label_kept[mask_f] = global_foci_id

            seed_idx = tuple(np.clip(
                np.round(ctr).astype(int), 0,
                np.array(local_spot.shape) - 1
            ))
            local_seeds_kept[seed_idx] = True

            foci_rows.append({
                'nuc_id':   nuc_id,
                'foci_id':  global_foci_id,
                'size':     int(mask_f.sum()),
                'mean_int': float(vox.mean()),
                'max_int':  float(vox.max()),
                'center_z': float(ctr_global[0]) if dimen == 3 else None,
                'center_y': float(ctr_global[-2]),
                'center_x': float(ctr_global[-1]),
            })
            global_foci_id += 1
            n_kept         += 1

        foci_label_full[slices] += local_label_kept
        seeds_full[slices]      |= local_seeds_kept

        if verbose: print(f'{n_kept} foci')

    return foci_label_full, seeds_full, foci_rows
