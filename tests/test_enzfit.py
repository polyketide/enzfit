"""Pytest suite for enzfit (enforces zero third-party runtime dependencies)."""
from __future__ import annotations

import ast
from pathlib import Path

from enzfit import (
    benjamini_hochberg,
    calibration_fit,
    enantiomeric_excess,
    fit_mm,
    grubbs_outlier,
    kinetics_consistency,
    lod_loq,
    mass_balance,
    power_ttest,
    replicate_stats,
    sample_size_ttest,
    welch_t_test,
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
    a = _synth(1090.0, 1.0, [25.0, 50.0, 100.0, 150.0, 200.0, 300.0, 400.0, 540.0], 0.04, seed=1, batch="batch1")
    b = _synth(1090.0, 1.7, [62.5, 125.0, 187.5, 250.0, 500.0, 1000.0, 1500.0, 2000.0], 0.04, seed=2, batch="batch2")
    res = fit_mm(a + b)
    out = write_mm_svg(a + b, res, tmp_path / "mm.svg")
    assert out.is_file() and "<svg" in out.read_text(encoding="utf-8")
