"""
costeslab.segmentation
======================
Nuclear segmentation and cell cycle classification for fluorescence microscopy.

Provides three segmentation backends:
  - Classical (diplib + scipy) — fast, no GPU, works everywhere
  - Cellpose 3               — AI-based, handles dense/touching nuclei
  - Interactive (napari)     — manual correction via GUI (local only)

Authors: Sylvain Costes (Costes Lab, NASA Ames / University of Pittsburgh)
"""

import numpy as np
import pandas as pd
import diplib as dip
from scipy.ndimage import gaussian_filter, label as nd_label, binary_fill_holes
from sklearn.mixture import GaussianMixture


# ── Classical segmentation ─────────────────────────────────────────────────

def segment_nuclei_2d(dapi, nuc_rad=40, th_factor=1.1, remove_border=True,
                      min_area_frac=0.3, max_area_frac=10.0, max_p2a=1.5):
    """
    2D nuclear segmentation using local background thresholding and shape filtering.

    Pipeline:
    1. Large Gaussian → local background estimate
    2. Threshold: pixels > th_factor × background
    3. Fill enclosed holes (dark nucleoli)
    4. Remove border-touching nuclei (optional)
    5. diplib: Label + MeasurementTool for size and shape filtering

    Best for: isolated or lightly touching nuclei (blood cells, cultured cells).
    For dense tissue sections use segment_nuclei_cellpose() instead.

    Parameters
    ----------
    dapi           : 2D np.ndarray — DAPI channel
    nuc_rad        : int — expected nuclear radius in pixels
    th_factor      : float — threshold as multiple of local background
                     1.1 = 10% above background
    remove_border  : bool — remove nuclei touching image edges
    min_area_frac  : float — minimum area as fraction of π×r²
    max_area_frac  : float — maximum area as fraction of π×r²
    max_p2a        : float — P2A shape filter (1.0=circle, higher=irregular)
                     1.5 works for round nuclei; increase to 2.5+ for elongated

    Returns
    -------
    np.ndarray int32 — labeled nuclei (0=background, 1..N=nuclei)
    """
    dapi = np.array(dapi, dtype=np.float32)

    # scipy: large Gaussian = local background estimate
    bg   = gaussian_filter(dapi, sigma=nuc_rad * 2)
    mask = dapi > th_factor * bg

    # scipy: fill enclosed holes (e.g. dark nucleoli inside nucleus)
    mask = binary_fill_holes(mask)

    # Remove border-touching nuclei
    if remove_border:
        border          = np.zeros_like(mask)
        border[0, :]    = border[-1, :] = True
        border[:, 0]    = border[:, -1] = True
        lbl_tmp, _      = nd_label(mask | border)
        border_ids      = np.unique(lbl_tmp[border])
        for bid in border_ids:
            mask[lbl_tmp == bid] = False

    # diplib: connected component labeling
    lbl_dip = dip.Label(dip.Image(mask.astype(bool)))

    # diplib: measure Size (area in px) and P2A (shape factor) per object
    ms = dip.MeasurementTool.Measure(
        lbl_dip, dip.Image(dapi), ['Size', 'P2A']
    )

    min_area = np.pi * nuc_rad ** 2 * min_area_frac
    max_area = np.pi * nuc_rad ** 2 * max_area_frac

    keep_ids  = []
    rej_size  = 0
    rej_shape = 0

    for obj in ms.Objects():
        size = float(ms['Size'][obj][0])
        p2a  = float(ms['P2A'][obj][0])
        if size < min_area or size > max_area:
            rej_size  += 1
            continue
        if p2a > max_p2a:
            rej_shape += 1
            continue
        keep_ids.append(obj)

    # Rebuild label image with sequential IDs
    label_nuc = np.array(lbl_dip, dtype=np.int32)
    clean     = np.zeros_like(label_nuc)
    for new_id, old_id in enumerate(keep_ids, start=1):
        clean[label_nuc == old_id] = new_id

    print(f'Segmented  {len(keep_ids)} nuclei kept')
    print(f'Rejected   {rej_size} by size  '
          f'(min={min_area:.0f}px, max={max_area:.0f}px)')
    print(f'Rejected   {rej_shape} by shape (P2A > {max_p2a})')

    return clean.astype(np.int32)


def segment_nuclei_cellpose(dapi, model_type='nuclei', diameter=None,
                             flow_threshold=0.4, cellprob_threshold=0.0,
                             use_gpu=False):
    """
    2D or 3D nuclear segmentation using Cellpose 3.

    Best for: dense tissue sections with touching/overlapping nuclei,
    irregular shapes, or low SNR images (Cellpose 3 includes denoising).

    Requires: pip install cellpose

    Parameters
    ----------
    dapi               : 2D or 3D np.ndarray — DAPI channel
    model_type         : str — 'nuclei' (default) or path to custom model
    diameter           : float or None — expected nucleus diameter in pixels
                         None = Cellpose auto-estimates from image
    flow_threshold     : float — higher = more objects detected (0-1)
    cellprob_threshold : float — lower = more objects detected
    use_gpu            : bool — use CUDA GPU if available

    Returns
    -------
    np.ndarray int32 — labeled nuclei (0=background, 1..N=nuclei)
    """
    try:
        from cellpose import models
    except ImportError:
        raise ImportError(
            'cellpose is required for AI segmentation. '
            'Install with: pip install cellpose'
        )

    model  = models.Cellpose(model_type=model_type, gpu=use_gpu)
    img    = np.array(dapi, dtype=np.float32)

    # Cellpose expects (Y, X) for 2D or (Z, Y, X) for 3D
    # channels=[0, 0] means grayscale (no cytoplasm channel)
    masks, _, _, _ = model.eval(
        img,
        diameter          = diameter,
        channels          = [0, 0],
        flow_threshold    = flow_threshold,
        cellprob_threshold= cellprob_threshold,
        do_3D             = (img.ndim == 3),
    )

    n_nuclei = int(masks.max())
    print(f'Cellpose segmented {n_nuclei} nuclei')

    return masks.astype(np.int32)


def segment_nuclei_interactive(dapi, label_nuc=None):
    """
    Open napari viewer for interactive segmentation or correction.

    Launches napari with:
    - DAPI image layer
    - Existing label layer (if provided) for correction
    - nnInteractive plugin (if installed) for AI-assisted annotation

    LOCAL ONLY — requires a display (not available on Colab).

    Requires: pip install "napari[all]" napari-nninteractive

    Parameters
    ----------
    dapi      : 2D or 3D np.ndarray — DAPI channel
    label_nuc : np.ndarray int or None — existing segmentation to correct

    Returns
    -------
    np.ndarray int32 — corrected label image (from napari Labels layer)
    """
    try:
        import napari
    except ImportError:
        raise ImportError(
            'napari is required for interactive segmentation. '
            'Install with: pip install "napari[all]"'
        )

    viewer = napari.Viewer()
    viewer.add_image(dapi, name='DAPI', colormap='gray')

    if label_nuc is not None:
        viewer.add_labels(label_nuc, name='nuclei')
    else:
        # Empty labels layer for drawing from scratch
        viewer.add_labels(
            np.zeros(dapi.shape, dtype=np.int32), name='nuclei'
        )

    print('napari viewer opened.')
    print('Edit the "nuclei" labels layer, then close the viewer.')
    print('The corrected labels will be returned.')

    # Try to activate nnInteractive plugin if installed
    try:
        viewer.window.add_plugin_dock_widget('napari-nninteractive')
        print('nnInteractive plugin loaded.')
    except Exception:
        print('nnInteractive not found — using standard napari tools.')

    napari.run()

    # Return the corrected labels after viewer is closed
    return np.array(viewer.layers['nuclei'].data, dtype=np.int32)


# ── Cell cycle classification ──────────────────────────────────────────────

def classify_cell_cycle(label_nuc, dapi_img, dxy=0.19):
    """
    Estimate cell cycle phase for each nucleus and identify mitotic sister pairs.

    Method:
    - diplib: measure Size, P2A, Center, Mean per nucleus
    - sklearn GMM: fit 3 components on nuclear area → G1/S/G2 size classes
    - P2A outliers → M_early (condensed/irregular chromosomes)
    - Proximity search for small nucleus pairs → M_late (sister chromatids)

    Note on 53BP1 biology: nuclear mean intensity increases at t=0
    (all diffuse) and decreases at later timepoints as protein concentrates
    into foci. This means mean+kσ gives inconsistent thresholds across the
    time series — use GMM on area instead.

    Parameters
    ----------
    label_nuc : 2D np.ndarray int — labeled nuclei (0=background)
    dapi_img  : 2D np.ndarray float — DAPI channel
    dxy       : float — pixel size in µm/px

    Returns
    -------
    pd.DataFrame with columns:
        nuc_id, area_px, area_um2, p2a, dapi_mean,
        center_y, center_x, cell_cycle, sister_pair_id
    """
    # diplib: measure all nuclei at once
    lbl_dip  = dip.Image(label_nuc.astype(np.uint32))
    dapi_dip = dip.Image(dapi_img.astype(np.float32))
    ms = dip.MeasurementTool.Measure(
        lbl_dip, dapi_dip,
        ['Size', 'P2A', 'Center', 'Mean']
    )

    rows = []
    for obj in ms.Objects():
        ctr = ms['Center'][obj]
        rows.append({
            'nuc_id':    int(obj),
            'area_px':   float(ms['Size'][obj][0]),
            'p2a':       float(ms['P2A'][obj][0]),
            'dapi_mean': float(ms['Mean'][obj][0]),
            'center_x':  float(ctr[0]),
            'center_y':  float(ctr[1]),
        })

    df = pd.DataFrame(rows)
    if df.empty:
        return df

    df['area_um2']      = df['area_px'] * dxy ** 2
    df['cell_cycle']    = 'G1'
    df['sister_pair_id'] = np.nan

    # ── GMM on nuclear area → G1 / S / G2 ────────────────────────────────
    areas        = df['area_px'].values.reshape(-1, 1)
    n_components = min(3, len(df))
    try:
        gmm        = GaussianMixture(
            n_components=n_components, random_state=42
        ).fit(areas)
        labels_gmm = gmm.predict(areas)
        order      = np.argsort(gmm.means_.flatten())
        phase_map  = {order[i]: ['G1', 'S', 'G2'][i]
                      for i in range(n_components)}
        df['cell_cycle'] = [phase_map[l] for l in labels_gmm]
    except Exception as e:
        print(f'  GMM failed ({e}) — all nuclei labelled G1')

    # ── M_early: high P2A (condensed/irregular chromosomes) ───────────────
    p2a_median = df['p2a'].median()
    p2a_std    = df['p2a'].std()
    m_early    = df['p2a'] > p2a_median + 2 * p2a_std
    df.loc[m_early, 'cell_cycle'] = 'M_early'

    # ── M_late: pairs of small nuclei close together (sister chromatids) ──
    median_area = df['area_px'].median()
    small_mask  = df['area_px'] < median_area * 0.8
    small_nuc   = df[small_mask].copy()

    if len(small_nuc) >= 2:
        import numpy.linalg as LA
        proximity = 1.5 * np.sqrt(median_area / np.pi) * 2
        coords    = small_nuc[['center_y', 'center_x']].values
        ids       = small_nuc['nuc_id'].values
        pair_id   = 1
        used      = set()

        for i in range(len(coords)):
            if ids[i] in used:
                continue
            for j in range(i + 1, len(coords)):
                if ids[j] in used:
                    continue
                if LA.norm(coords[i] - coords[j]) < proximity:
                    df.loc[df['nuc_id'] == ids[i], 'cell_cycle']      = 'M_late'
                    df.loc[df['nuc_id'] == ids[j], 'cell_cycle']      = 'M_late'
                    df.loc[df['nuc_id'] == ids[i], 'sister_pair_id']  = pair_id
                    df.loc[df['nuc_id'] == ids[j], 'sister_pair_id']  = pair_id
                    used.add(ids[i])
                    used.add(ids[j])
                    pair_id += 1
                    break

    print('Cell cycle distribution:')
    print(df['cell_cycle'].value_counts().to_string())
    n_pairs = int(df['sister_pair_id'].notna().sum() / 2)
    if n_pairs > 0:
        print(f'Sister pairs identified: {n_pairs}')

    return df[['nuc_id', 'area_px', 'area_um2', 'p2a', 'dapi_mean',
               'center_y', 'center_x', 'cell_cycle', 'sister_pair_id']]
