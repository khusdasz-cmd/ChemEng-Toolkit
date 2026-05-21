"""ChemEng-Toolkit: Python tools for chemical engineering data analysis."""

__version__ = "0.1.0"

from chemeng_toolkit.thermal_analysis import (
    TGAProcessor,
    FTIRProcessor,
    coats_redfern,
    run_coats_redfern_batch,
    segmented_coats_redfern,
    plot_ea_vs_alpha,
)
from chemeng_toolkit.utils import (
    COLORS,
    SAMPLE_LABELS,
    setup_plot_style,
    downsample_data,
    save_or_show,
)

__all__ = [
    "TGAProcessor",
    "FTIRProcessor",
    "coats_redfern",
    "run_coats_redfern_batch",
    "segmented_coats_redfern",
    "plot_ea_vs_alpha",
    "COLORS",
    "SAMPLE_LABELS",
    "setup_plot_style",
    "downsample_data",
    "save_or_show",
]
