"""
costeslab
=========
Costes Lab image analysis library for fluorescence microscopy.

Modules
-------
io            : Image I/O and metadata extraction
segmentation  : Nuclear segmentation and cell cycle classification
detection     : Wavelet-based foci detection
measurements  : Per-nucleus/foci measurements and output file generation
visualization : QC plots and display utilities
stats         : Statistical analysis (ANOVA, Tukey, plots)

Quick start
-----------
from costeslab.io import load_volume, read_tiff_metadata, assign_channels
from costeslab.segmentation import segment_nuclei_2d, classify_cell_cycle
from costeslab.detection import detect_foci
from costeslab.measurements import auto_tune_params, save_outputs
from costeslab.visualization import qc_plot
from costeslab.stats import load_summary, run_stats, plot_groups
"""

__version__ = '0.1.0'
__author__  = 'Sylvain Costes'

# ── Convenience imports ────────────────────────────────────────────────────
# Import the most commonly used functions directly at package level
# so users can write: from costeslab import load_volume

from .io import (
    load_volume,
    read_tiff_metadata,
    list_images,
    assign_channels,
    max_project,
)

from .segmentation import (
    segment_nuclei_2d,
    segment_nuclei_cellpose,
    classify_cell_cycle,
)

from .detection import (
    a_trous,
    wavelet_spot_detection,
    detect_foci,
)

from .measurements import (
    auto_tune_params,
    measure_nuclei,
    save_outputs,
)

from .visualization import (
    qc_plot,
    show_nucleus,
    plot_foci_counts,
    PHASE_COLORS,
)

from .stats import (
    load_summary,
    compute_sample_stats,
    compute_animal_stats,
    perform_anova_tukey,
    run_stats,
    plot_groups,
    plot_all_metrics,
)
