"""
costeslab.measurements
======================
Per-nucleus and per-focus measurements, parameter auto-tuning,
and output file generation.

Authors: Sylvain Costes (Costes Lab, NASA Ames / University of Pittsburgh)
"""

import numpy as np
import pandas as pd
import diplib as dip
import matplotlib.pyplot as plt
from pathlib import Path
from datetime import date
from scipy.ndimage import label as nd_label, center_of_mass


# ── Private helpers ────────────────────────────────────────────────────────

def _bounding_box(mask, pad=2):
    """Return bounding box [[lo, hi], ...] with padding. Returns None if empty."""
    idx = np.where(mask)
    if len(idx[0]) == 0:
        return None
    coords = []
    for ax, ix in enumerate(idx):
        lo = max(0, int(ix.min()) - pad)
        hi = min(mask.shape[ax], int(ix.max()) + pad + 1)
        coords.append([lo, hi])
    return coords


# ── Parameter auto-tuning ──────────────────────────────────────────────────

def auto_tune_params(dapi_img, spot_img, label_nuc, n_sigma=5, verbose=True):
    """
    Estimate display stretch and detection parameters from first image statistics.

    Uses pixels outside nuclei as background reference for min_int.
    Uses nuclear signal percentiles for display stretch.

    Note: min_int is estimated here for reference only. For 53BP1,
    set min_int=1000 as a low floor and let wavelet k_val do the
    real discrimination. See Cell 11 in the notebook.

    Parameters
    ----------
    dapi_img  : 2D np.ndarray
    spot_img  : 2D np.ndarray
    label_nuc : 2D np.ndarray int (0=background)
    n_sigma   : float — detection threshold multiplier above background
    verbose   : bool

    Returns
    -------
    dict with keys:
        min_int, dapi_min_stretch, dapi_max_stretch,
        spot_min_stretch, spot_max_stretch
    """
    bg_mask  = (label_nuc == 0)
    nuc_mask = (label_nuc > 0)

    # Background statistics from spot channel
    spot_bg_mean = float(spot_img[bg_mask].mean())
    spot_bg_std  = float(spot_img[bg_mask].std())

    # Signal statistics inside nuclei
    dapi_nuc_p99 = float(np.percentile(dapi_img[nuc_mask], 99))
    spot_nuc_p99 = (
        float(np.max(spot_img[nuc_mask])) +
        float(np.percentile(spot_img[nuc_mask], 99))
    ) / 2

    # Detection threshold: n_sigma above background
    min_int = spot_bg_mean + n_sigma * spot_bg_std

    # Display stretch
    dapi_vmin = max(0.0, float(np.percentile(dapi_img[bg_mask], 50)))
    dapi_vmax = dapi_nuc_p99
    spot_vmin = max(0.0, spot_bg_mean)
    spot_vmax = spot_nuc_p99

    suggested = {
        'min_int':           round(min_int),
        'dapi_min_stretch':  round(dapi_vmin),
        'dapi_max_stretch':  round(dapi_vmax),
        'spot_min_stretch':  round(spot_vmin),
        'spot_max_stretch':  round(spot_vmax),
    }

    if verbose:
        print('Auto-tuned from first image:')
        print(f'  Background mean ± std  : '
              f'{spot_bg_mean:.0f} ± {spot_bg_std:.0f}')
        print(f'  min_int (bg + {n_sigma}×std): {min_int:.0f}')
        print(f'  DAPI stretch           : {dapi_vmin:.0f} - {dapi_vmax:.0f}')
        print(f'  SPOT stretch           : {spot_vmin:.0f} - {spot_vmax:.0f}')
        print('  Override any of these in params if needed.')

    return suggested


# ── Per-nucleus measurements ───────────────────────────────────────────────

def measure_nuclei(label_nuc, dapi_img, spot_img, dxy=0.19):
    """
    Measure per-nucleus intensity and morphology metrics via diplib.

    Parameters
    ----------
    label_nuc : 2D np.ndarray int — labeled nuclei
    dapi_img  : 2D np.ndarray float — DAPI channel
    spot_img  : 2D np.ndarray float — spot/foci channel
    dxy       : float — pixel size in µm/px

    Returns
    -------
    pd.DataFrame with columns:
        nuc_id, area_px, area_um2, p2a,
        dapi_mean, spot_mean, spot_sum,
        center_y, center_x
    """
    lbl_dip   = dip.Image(label_nuc.astype(np.uint32))
    dapi_dip  = dip.Image(dapi_img.astype(np.float32))
    spot_dip  = dip.Image(spot_img.astype(np.float32))

    ms_morph = dip.MeasurementTool.Measure(
        lbl_dip, dapi_dip, ['Size', 'P2A', 'Center', 'Mean']
    )
    ms_spot  = dip.MeasurementTool.Measure(
        lbl_dip, spot_dip, ['Mean', 'Mass']
    )

    rows = []
    for obj in ms_morph.Objects():
        ctr = ms_morph['Center'][obj]
        rows.append({
            'nuc_id':    int(obj),
            'area_px':   float(ms_morph['Size'][obj][0]),
            'area_um2':  float(ms_morph['Size'][obj][0]) * dxy ** 2,
            'p2a':       float(ms_morph['P2A'][obj][0]),
            'dapi_mean': float(ms_morph['Mean'][obj][0]),
            'spot_mean': float(ms_spot['Mean'][obj][0]),
            'spot_sum':  float(ms_spot['Mass'][obj][0]),
            'center_x':  float(ctr[0]),
            'center_y':  float(ctr[1]),
        })

    return pd.DataFrame(rows)


# ── Output file generation ─────────────────────────────────────────────────

def save_outputs(tif_path, dapi_img, spot_img, label_nuc,
                 foci_label, foci_rows, cc_df, meta,
                 output_dir, spot_min=500, spot_max=4000,
                 nuc_sum_fh=None, foci_sum_fh=None, first_image=True):
    """
    Save all outputs for one image:
    - Per-nucleus summary TSV (nuc_summary_DATE.txt)
    - Per-focus summary TSV (foci_summary_DATE.txt)
    - Per-nucleus spot check JPEGs

    nuc_summary columns (matches legacy MATLAB output):
        nucID, image, fitc_background, nuc_dapi, nuc_area_um2,
        p2a, nfoci, spot_mean, fitc_mean, fitc_sum, foci_dapi,
        cell_cycle, sister_pair_id

    foci_summary columns:
        nucID, foci_dapi, spot_mean, image, nuc_dapi

    Parameters
    ----------
    tif_path    : Path — source TIFF file
    dapi_img    : 2D np.ndarray — DAPI channel
    spot_img    : 2D np.ndarray — spot channel
    label_nuc   : 2D np.ndarray int — labeled nuclei
    foci_label  : 2D np.ndarray int — labeled foci
    foci_rows   : list of dict — per-focus data from detect_foci()
    cc_df       : pd.DataFrame — cell cycle data from classify_cell_cycle()
    meta        : dict — from read_tiff_metadata()
    output_dir  : Path — where to save outputs
    spot_min    : float — display stretch minimum for spot channel
    spot_max    : float — display stretch maximum for spot channel
    nuc_sum_fh  : file handle or None — nuc_summary file (None = create new)
    foci_sum_fh : file handle or None — foci_summary file (None = create new)
    first_image : bool — write headers if True

    Returns
    -------
    nuc_sum_fh, foci_sum_fh : file handles (pass back for next image)
    """
    import matplotlib.colors as mcolors

    dxy       = meta['dxy']
    stem      = tif_path.stem.replace(' ', '_')
    today     = date.today().strftime('%d-%b-%Y')
    total_nuc = int(label_nuc.max())
    output_dir = Path(output_dir)

    # ── Open summary files on first image ─────────────────────────────────
    if nuc_sum_fh is None:
        nuc_sum_path  = output_dir / f'nuc_summary_{today}.txt'
        foci_sum_path = output_dir / f'foci_summary_{today}.txt'
        nuc_sum_fh    = open(nuc_sum_path,  'w')
        foci_sum_fh   = open(foci_sum_path, 'w')
        nuc_sum_fh.write(
            'nucID\timage\tfitc_background\t'
            'nuc_dapi\tnuc_area_um2\tp2a\t'
            'nfoci\tspot_mean\tfitc_mean\tfitc_sum\t'
            'foci_dapi\tcell_cycle\tsister_pair_id\n'
        )
        foci_sum_fh.write('nucID\tfoci_dapi\tspot_mean\timage\tnuc_dapi\n')
        print(f'Output files: {nuc_sum_path.name}, {foci_sum_path.name}')

    # Background intensity: mean of spot channel outside all nuclei
    bg_mask  = (label_nuc == 0)
    fitc_bg  = float(spot_img[bg_mask].mean()) if bg_mask.any() else 0.0

    # Build per-focus lookup by nucleus
    foci_by_nuc = {}
    for fr in foci_rows:
        foci_by_nuc.setdefault(fr['nuc_id'], []).append(fr)

    for nuc_id in range(1, total_nuc + 1):
        nuc_mask = (label_nuc == nuc_id)
        coords   = _bounding_box(nuc_mask, pad=5)
        if coords is None:
            continue

        slices    = tuple(slice(c[0], c[1]) for c in coords)
        crop_dapi = dapi_img[slices]
        crop_spot = spot_img[slices]
        crop_foci = foci_label[slices]
        crop_mask = nuc_mask[slices]

        # diplib: per-nucleus measurements
        lbl_dip  = dip.Label(dip.Image(crop_mask.astype(bool)))
        ms_nuc   = dip.MeasurementTool.Measure(
            lbl_dip, dip.Image(crop_dapi.astype(np.float32)),
            ['Size', 'P2A', 'Mean']
        )
        ms_fitc  = dip.MeasurementTool.Measure(
            lbl_dip, dip.Image(crop_spot.astype(np.float32)),
            ['Mean', 'Mass']
        )

        obj_ids = list(ms_nuc.Objects())
        if not obj_ids:
            continue
        obj       = obj_ids[0]
        nuc_area  = float(ms_nuc['Size'][obj][0]) * dxy ** 2
        p2a       = float(ms_nuc['P2A'][obj][0])
        nuc_dapi  = float(ms_nuc['Mean'][obj][0])
        fitc_mean = float(ms_fitc['Mean'][obj][0])
        fitc_sum  = float(ms_fitc['Mass'][obj][0])

        # Per-nucleus foci summary
        nuc_foci  = foci_by_nuc.get(nuc_id, [])
        n_foci    = len(nuc_foci)
        spot_mean = float(np.mean([f['mean_int'] for f in nuc_foci])) \
                    if n_foci > 0 else np.nan
        foci_dapi = nuc_dapi if n_foci > 0 else np.nan

        # Cell cycle info
        cc_row    = cc_df[cc_df['nuc_id'] == nuc_id]
        cc_phase  = cc_row['cell_cycle'].values[0]     if len(cc_row) > 0 else 'unknown'
        sister_id = cc_row['sister_pair_id'].values[0] if len(cc_row) > 0 else np.nan

        try:
            sister_str = str(int(sister_id)) if not np.isnan(float(sister_id)) else 'NaN'
        except (TypeError, ValueError):
            sister_str = 'NaN'

        image_id = f'{stem}_{nuc_id:03d}_DAPI'

        # Write nuc_summary row
        nuc_sum_fh.write(
            f'{nuc_id}\t{image_id}\t{fitc_bg:.6f}\t'
            f'{nuc_dapi:.6f}\t{nuc_area:.6f}\t{p2a:.6f}\t'
            f'{n_foci}\t'
            f'{spot_mean if not np.isnan(spot_mean) else "NaN"}\t'
            f'{fitc_mean:.6f}\t{fitc_sum:.6f}\t'
            f'{foci_dapi if not np.isnan(foci_dapi) else "NaN"}\t'
            f'{cc_phase}\t{sister_str}\n'
        )

        # Write foci_summary rows
        for fr in nuc_foci:
            foci_sum_fh.write(
                f'{nuc_id}\t{nuc_dapi:.6f}\t{fr["mean_int"]:.6f}\t'
                f'{image_id}\t{nuc_dapi:.6f}\n'
            )

        # ── Per-nucleus spot check JPEG ────────────────────────────────────
        fig, ax = plt.subplots(figsize=(4, 4))
        ax.imshow(crop_spot, cmap='gray', vmin=spot_min, vmax=spot_max)

        # Yellow nucleus contour
        ax.contour(crop_mask.astype(float),
                   levels=[0.5], colors='yellow', linewidths=0.8)

        # Red foci contours
        if crop_foci.max() > 0:
            ax.contour((crop_foci > 0).astype(float),
                       levels=[0.5], colors='red', linewidths=0.8)

        ax.set_title(f'{image_id}\n{cc_phase} | {n_foci} foci', fontsize=7)
        ax.axis('off')
        plt.tight_layout(pad=0.2)

        jpg_path = output_dir / f'{image_id}_spot_check.jpg'
        fig.savefig(str(jpg_path), dpi=100, bbox_inches='tight', format='jpeg')
        plt.close(fig)

    return nuc_sum_fh, foci_sum_fh
