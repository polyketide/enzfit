"""enzfit — zero-dependency enzyme kinetics fitting and biochemical assay verification."""

__version__ = "0.1.0"

from .assays import (  # noqa: F401
    benjamini_hochberg,
    calibration_fit,
    enantiomeric_excess,
    grubbs_outlier,
    kinetics_consistency,
    lod_loq,
    mass_balance,
    power_ttest,
    replicate_stats,
    sample_size_ttest,
    welch_t_test,
)
from .mm import f_cdf, f_ppf95, fit_mm, parse_mm, report_mm  # noqa: F401
from .plot import render_mm_svg, write_mm_svg  # noqa: F401
