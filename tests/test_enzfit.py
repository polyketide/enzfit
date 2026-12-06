"""Pytest suite for enzfit (enforces zero third-party runtime dependencies)."""
from __future__ import annotations

import ast
from pathlib import Path

from enzfit import (
    afm_wlc,
    benjamini_hochberg,
    calibration_fit,
    csp_interface,
    enantiomeric_excess,
    fit_mm,
    fret_distance,
    grubbs_outlier,
    hdx_protection,
    itc_consistency,
    kinetics_consistency,
    lod_loq,
    mass_balance,
    mst_kd,
    power_ttest,
    proximity_enrichment,
    replicate_stats,
    sample_size_ttest,
    spr_kinetics,
    welch_t_test,
    xlms_satisfaction,
)
from enzfit.mm import _synth, mm_selftest
from enzfit.plot import write_mm_svg

PKG_DIR = Path(__file__).resolve().parents[1] / "enzfit"
STDLIB = {"__future__", "argparse", "json", "math", "pathlib", "random", "statistics", "sys", "typing"}


def test_mm_selftest_passes():
    assert mm_selftest(quiet=True) == 0


def test_stdlib_only_imports():
    for py in PKG_DIR.glob("*.py"):
        tree = ast.parse(py.read_text(encoding="utf-8"))
        for node in ast.walk(tree):
            if isinstance(node, ast.Import):
                for alias in node.names:
                    top = alias.name.split(".")[0]
                    assert top in STDLIB or top == "enzfit", f"non-stdlib import {top} in {py.name}"
            elif isinstance(node, ast.ImportFrom) and node.level == 0 and node.module:
                top = node.module.split(".")[0]
                assert top in STDLIB or top == "enzfit", f"non-stdlib import {top} in {py.name}"


def test_calibration_catches_curved_response_despite_high_r2():
    xs = [3.125, 6.25, 12.5, 25.0, 50.0, 100.0]
    ys_curved = [1000.0 * (x ** 0.83) for x in xs]
    c = calibration_fit(xs, ys_curved)
    assert c["gates"]["r2"] is True
    assert c["ok"] is False
    assert c["LOD"] is None  # curvature-dominated residual must not yield fake LOD

    ys_lin = [1000.0 * x for x in xs]
    c_lin = calibration_fit(xs, ys_lin)
    assert c_lin["ok"] is True


def test_assay_and_statistics_helpers():
    assert mass_balance([1.0], [0.97])["ok"] is True
    assert mass_balance([1.0], [0.80])["ok"] is False
    assert kinetics_consistency(10.0, 0.002, 5000.0)["ok"] is True
    assert kinetics_consistency(10.0, 0.002, 1000.0)["ok"] is False
    assert enantiomeric_excess(95.0, 5.0)["ee_percent"] == 90.0
    assert replicate_stats([10.0, 10.2, 9.8])["ok"] is True
    assert welch_t_test([1.0, 1.1, 0.9], [5.0, 5.2, 4.8])["significant"] is True
    assert benjamini_hochberg([0.001, 0.02, 0.5, 0.9])["n_rejected"] == 2
    assert grubbs_outlier([10.0, 10.1, 10.2, 9.9, 25.0])["ok"] is False
    assert lod_loq([0.01, 0.012, 0.009, 0.011], signal=0.5)["classification"] == "quantifiable"
    assert sample_size_ttest(1.0)["n_per_group"] >= 16
    assert power_ttest(20, 1.0)["adequately_powered"] is True


def test_svg_generation(tmp_path: Path):
    import xml.etree.ElementTree as ET

    a = _synth(1090.0, 1.0, [25.0, 50.0, 100.0, 150.0, 200.0, 300.0, 400.0, 540.0], 0.04, seed=1, batch="batch1")
    b = _synth(1090.0, 1.7, [62.5, 125.0, 187.5, 250.0, 500.0, 1000.0, 1500.0, 2000.0], 0.04, seed=2, batch="batch2")
    res = fit_mm(a + b)
    out = write_mm_svg(a + b, res, tmp_path / "mm.svg")
    txt = out.read_text(encoding="utf-8")
    assert out.is_file() and "<svg" in txt
    ET.fromstring(txt)


def test_biophysics_nine_sensors_pure_stdlib():
    # 1. MST Kd via exact 1-D variable projection (saturated vs unsaturated warning)
    concs = [0.5, 2.0, 8.0, 25.0, 80.0, 250.0, 800.0]
    true_kd = 20.0
    resps = [100.0 - 45.0 * (c / (true_kd + c)) for c in concs]
    m_sat = mst_kd(concs, resps)
    assert m_sat["ok"] and abs(m_sat["kd"] - true_kd) < 1e-6 and m_sat["flags"] == []

    m_unsat = mst_kd(concs[:4], resps[:4])
    assert m_unsat["ok"] and any("10*Kd" in f for f in m_unsat["flags"])

    # 2. SPR kinetics + steady-state cross-check
    concs_m = [1e-8, 3e-8, 1e-7, 3e-7, 1e-6, 3e-6]
    reqs_consistent = [120.0 * (c / (1e-7 + c)) for c in concs_m]
    spr_ok = spr_kinetics(1e5, 1e-2, req=reqs_consistent, conc=concs_m)
    assert spr_ok["ok"] and spr_ok["flags"] == []

    reqs_bad = [120.0 * (c / (2e-6 + c)) for c in concs_m]
    spr_bad = spr_kinetics(1e5, 1e-2, req=reqs_bad, conc=concs_m)
    assert any("disagree >3x" in f for f in spr_bad["flags"])

    # 3. ITC thermodynamic consistency (Kd = 1 uM -> dG ~ -8.186 kcal/mol at 298.15 K)
    itc_ok = itc_consistency(1e-6, dH_kcal=-10.0, dS_cal=-6.08, temp_K=298.15, n=0.98)
    assert itc_ok["ok"] and itc_ok["binding_mode"] == "enthalpy-driven"
    itc_bad = itc_consistency(1e-6, dH_kcal=-4.0, dS_cal=-6.08, temp_K=298.15)
    assert not itc_bad["ok"]

    # 4. NMR CSP interface
    csp = csp_interface([
        {"residue": "G12", "d_h": 0.01, "d_n": 0.05},
        {"residue": "A13", "d_h": 0.02, "d_n": 0.08},
        {"residue": "V14", "d_h": 0.01, "d_n": 0.04},
        {"residue": "R45", "d_h": 0.28, "d_n": 1.40},
    ])
    assert csp["ok"] and csp["interface_residues"][0]["residue"] == "R45"

    # 5. HDX-MS protection
    hdx = hdx_protection([
        {"peptide": "10-22", "uptake_apo": 4.2, "uptake_complex": 2.9},
        {"peptide": "50-62", "uptake_apo": 3.1, "uptake_complex": 3.0},
    ])
    assert hdx["ok"] and len(hdx["protected"]) == 1 and hdx["protected"][0]["peptide"] == "10-22"

    # 6. XL-MS distance satisfaction
    xl = xlms_satisfaction([
        {"pair": "K15-K88", "ca_distance_A": 22.4},
        {"pair": "K42-K190", "ca_distance_A": 38.5},
    ])
    assert xl["ok"] and xl["fraction_satisfied"] == 0.5 and len(xl["violations"]) == 1

    # 7. FRET distance (E=0.5 -> r == R0)
    fr = fret_distance(54.0, efficiency=0.5)
    assert fr["ok"] and fr["distance_A"] == 54.0
    assert not fret_distance(54.0, efficiency=0.97)["ok"]

    # 8. AFM Marko-Siggia WLC inversion
    wlc = afm_wlc(force_pN=80.0, extension_nm=25.0, persistence_nm=0.4)
    assert wlc["ok"] and 28.0 < wlc["contour_length_nm"] < 36.0

    # 9. Proximity proteomics enrichment + control gate
    rows = [{"protein": "P1", "log2_ratio": 2.4, "q": 0.004}, {"protein": "P2", "log2_ratio": 0.3, "q": 0.4}]
    assert proximity_enrichment(rows, has_control=True)["ok"] is True
    assert proximity_enrichment(rows, has_control=False)["ok"] is False
