"""enzfit — zero-dependency enzyme kinetics fitting, biochemical assay gates, and biophysical interaction sensors."""

__version__ = "0.2.0"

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
from .biophysics import (  # noqa: F401
    afm_wlc,
    csp_interface,
    fret_distance,
    hdx_protection,
    itc_consistency,
    mst_kd,
    proximity_enrichment,
    spr_kinetics,
    xlms_satisfaction,
)
from .mm import f_cdf, f_ppf95, fit_mm, parse_mm, report_mm  # noqa: F401
from .plot import render_mm_svg, write_mm_svg  # noqa: F401
