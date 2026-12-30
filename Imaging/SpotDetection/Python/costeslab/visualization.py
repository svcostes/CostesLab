"""
costeslab.visualization
=======================
QC plots and display utilities for fluorescence microscopy analysis.

Authors: Sylvain Costes (Costes Lab, NASA Ames / University of Pittsburgh)
"""

import numpy as np
import matplotlib.pyplot as plt
import matplotlib.patches as mpatches
import matplotlib.colors as mcolors


# ── Color scheme ───────────────────────────────────────────────────────────

PHASE_COLORS = {
    'G1':      '#4CAF50',
    'S':       '#2196F3',
    'G2':      '#FF9800',
    'M_early': '#E91E63',
    'M_late':  '#9C27B0',
    'unknown': '#9E9E9E',
}


# ── QC plot ────────────────────────────────────────────────────────────────

def qc_plot(dapi_2d, spot_2d, label_2d, foci_2d, cc_df, foci_rows,
            params, image_name='', show=True, save_path=None):
    """
    4-panel QC plot for one image.

    Panel 1: DAPI channel
    Panel 2: Cell cycle overlay (DAPI + colored nucleus fills)
    Panel 3: Spot channel + nucleus contours colored by cell cycle + red foci
    Panel 4: Spot channel only

    Parameters
    ----------
    dapi_2d    : 2D np.ndarray — DAPI channel
    spot_2d    : 2D np.ndarray — spot/foci channel
    label_2d   : 2D np.ndarray int — labeled nuclei
    foci_2d    : 2D np.ndarray int — labeled foci
    cc_df      : pd.DataFrame — from classify_cell_cycle()
    foci_rows  : list of dict — from detect_foci()
    params     : dict — must contain:
                   dapi_min_stretch, dapi_max_stretch,
                   spot_min_stretch, spot_max_stretch,
                   k_val, min_int
    image_name : str — shown in figure title
    show       : bool — call plt.show()
    save_path  : str or Path or None — save figure if provided

    Returns
    -------
    matplotlib.figure.Figure
    """
    vmin_d = params.get('dapi_min_stretch', 0)
    vmax_d = params.get('dapi_max_stretch', dapi_2d.max())
    vmin_s = params.get('spot_min_stretch', 0)
    vmax_s = params.get('spot_max_stretch', spot_2d.max())

    nuc_phase = dict(zip(cc_df['nuc_id'], cc_df['cell_cycle'])) \
                if cc_df is not None and len(cc_df) > 0 else {}

    fig, axes = plt.subplots(1, 4, figsize=(24, 5))

    # ── Panel 1: DAPI ─────────────────────────────────────────────────────
    axes[0].imshow(dapi_2d, cmap='gray', vmin=vmin_d, vmax=vmax_d)
    axes[0].set_title(f'DAPI  [{vmin_d} - {vmax_d}]')
    axes[0].axis('off')

    # ── Panel 2: Cell cycle overlay ───────────────────────────────────────
    cc_overlay = np.zeros((*label_2d.shape, 3), dtype=np.float32)
    for nid, phase in nuc_phase.items():
        color = mcolors.to_rgb(PHASE_COLORS.get(phase, '#9E9E9E'))
        cc_overlay[label_2d == nid] = color

    axes[1].imshow(dapi_2d, cmap='gray', vmin=vmin_d, vmax=vmax_d)
    axes[1].imshow(cc_overlay, alpha=0.6)

    present_phases = set(nuc_phase.values()) if nuc_phase else set()
    patches = [
        mpatches.Patch(color=v, label=k)
        for k, v in PHASE_COLORS.items()
        if k in present_phases
    ]
    if patches:
        axes[1].legend(handles=patches, loc='lower right',
                       fontsize=6, framealpha=0.7)
    axes[1].set_title('Cell cycle')
    axes[1].axis('off')

    # ── Panel 3: Spot + nucleus contours + foci ───────────────────────────
    axes[2].imshow(spot_2d, cmap='gray', vmin=vmin_s, vmax=vmax_s)
    for nid, phase in nuc_phase.items():
        color = PHASE_COLORS.get(phase, '#9E9E9E')
        axes[2].contour(
            (label_2d == nid).astype(float),
            levels=[0.5], colors=[color], linewidths=1.0
        )
    if foci_2d is not None and foci_2d.max() > 0:
        axes[2].contour(
            (foci_2d > 0).astype(float),
            levels=[0.5], colors=['red'], linewidths=0.8
        )
    axes[2].set_title(
        f'Spot [{vmin_s} - {vmax_s}] + nuclei (cell cycle) + foci (red)'
    )
    axes[2].axis('off')

    # ── Panel 4: Spot only ────────────────────────────────────────────────
    axes[3].imshow(spot_2d, cmap='gray', vmin=vmin_s, vmax=vmax_s)
    axes[3].set_title(
        f'Spot — {len(foci_rows) if foci_rows else 0} total foci'
    )
    axes[3].axis('off')

    plt.suptitle(
        f'{image_name}  |  '
        f'min_int={params.get("min_int", "?")}  '
        f'k_val={params.get("k_val", "?")}  '
        f'n_nuc={label_2d.max()}',
        fontsize=10
    )
    plt.tight_layout()

    if save_path is not None:
        fig.savefig(str(save_path), dpi=150, bbox_inches='tight')

    if show:
        plt.show()

    return fig


# ── Single nucleus overlay ─────────────────────────────────────────────────

def show_nucleus(spot_crop, dapi_crop, nuc_mask, foci_mask=None,
                 spot_min=500, spot_max=4000,
                 title='', show=True, save_path=None):
    """
    Two-panel plot for a single nucleus crop.

    Panel 1: DAPI with nucleus contour
    Panel 2: Spot with nucleus contour (yellow) and foci contours (red)

    Parameters
    ----------
    spot_crop  : 2D np.ndarray — spot channel crop
    dapi_crop  : 2D np.ndarray — DAPI channel crop
    nuc_mask   : 2D np.ndarray bool — nucleus binary mask
    foci_mask  : 2D np.ndarray bool or None — foci binary mask
    spot_min   : float — display stretch minimum
    spot_max   : float — display stretch maximum
    title      : str
    show       : bool
    save_path  : str or Path or None

    Returns
    -------
    matplotlib.figure.Figure
    """
    fig, axes = plt.subplots(1, 2, figsize=(8, 4))

    # Panel 1: DAPI
    axes[0].imshow(dapi_crop, cmap='Blues_r',
                   vmin=dapi_crop[nuc_mask].min() if nuc_mask.any() else 0,
                   vmax=float(np.percentile(dapi_crop[nuc_mask], 99.9))
                        if nuc_mask.any() else dapi_crop.max())
    axes[0].contour(nuc_mask.astype(float),
                    levels=[0.5], colors='yellow', linewidths=0.8)
    axes[0].set_title('DAPI')
    axes[0].axis('off')

    # Panel 2: Spot
    axes[1].imshow(spot_crop, cmap='gray', vmin=spot_min, vmax=spot_max)
    axes[1].contour(nuc_mask.astype(float),
                    levels=[0.5], colors='yellow', linewidths=0.8)
    if foci_mask is not None and foci_mask.any():
        axes[1].contour(foci_mask.astype(float),
                        levels=[0.5], colors='red', linewidths=0.8)
    axes[1].set_title('Spot + foci')
    axes[1].axis('off')

    if title:
        plt.suptitle(title, fontsize=9)
    plt.tight_layout()

    if save_path is not None:
        fig.savefig(str(save_path), dpi=100, bbox_inches='tight',
                    format='jpeg')

    if show:
        plt.show()

    return fig


# ── Foci count summary plot ────────────────────────────────────────────────

def plot_foci_counts(nuc_summary_path, group_col=None,
                     title='Foci per nucleus', show=True, save_path=None):
    """
    Bar plot of mean foci counts per nucleus from a nuc_summary TSV file.

    Parameters
    ----------
    nuc_summary_path : str or Path — nuc_summary_DATE.txt output file
    group_col        : str or None — column to group by (e.g. 'cell_cycle')
    title            : str
    show             : bool
    save_path        : str or Path or None

    Returns
    -------
    matplotlib.figure.Figure
    """
    import pandas as pd

    df = pd.read_csv(str(nuc_summary_path), sep='\t')

    fig, ax = plt.subplots(figsize=(8, 5))

    if group_col and group_col in df.columns:
        grouped = df.groupby(group_col)['nfoci']
        means   = grouped.mean()
        sems    = grouped.sem()
        means.plot(kind='bar', yerr=sems, ax=ax, color='steelblue',
                   capsize=4, edgecolor='black')
        ax.set_xlabel(group_col)
    else:
        # Group by image name (stem)
        df['image_stem'] = df['image'].str.rsplit('_', n=2).str[0]
        grouped = df.groupby('image_stem')['nfoci']
        means   = grouped.mean()
        sems    = grouped.sem()
        means.plot(kind='bar', yerr=sems, ax=ax, color='steelblue',
                   capsize=4, edgecolor='black')
        ax.set_xlabel('Image')

    ax.set_ylabel('Mean foci per nucleus')
    ax.set_title(title)
    plt.xticks(rotation=45, ha='right')
    plt.tight_layout()

    if save_path is not None:
        fig.savefig(str(save_path), dpi=150, bbox_inches='tight')

    if show:
        plt.show()

    return fig


# ── Napari viewer helper ───────────────────────────────────────────────────

def view_in_napari(dapi, spot=None, label_nuc=None, foci_label=None):
    """
    Open a napari viewer with image and label layers.

    LOCAL ONLY — requires a display (not available on Colab).

    Parameters
    ----------
    dapi      : np.ndarray — DAPI channel (2D or 3D)
    spot      : np.ndarray or None — spot channel
    label_nuc : np.ndarray int or None — nuclear labels
    foci_label: np.ndarray int or None — foci labels
    """
    try:
        import napari
    except ImportError:
        raise ImportError(
            'napari is required. Install with: pip install "napari[all]"'
        )

    viewer = napari.Viewer()
    viewer.add_image(dapi, name='DAPI', colormap='blue')

    if spot is not None:
        viewer.add_image(spot, name='Spot', colormap='green', blending='additive')

    if label_nuc is not None:
        viewer.add_labels(label_nuc, name='Nuclei')

    if foci_label is not None:
        viewer.add_labels(foci_label, name='Foci')

    napari.run()
    return viewer
