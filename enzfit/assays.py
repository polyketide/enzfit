"""Deterministic biochemical assay, ICH M10 calibration linearity, and statistical checks (stdlib only)."""
from __future__ import annotations

import math
from statistics import mean, stdev, variance
from typing import Any

from .mm import betainc

_T95 = {
    1: 12.706, 2: 4.303, 3: 3.182, 4: 2.776, 5: 2.571, 6: 2.447, 7: 2.365, 8: 2.306,
    9: 2.262, 10: 2.228, 12: 2.179, 15: 2.131, 20: 2.086, 30: 2.042, 60: 2.000,
}

_GRUBBS_05 = {
    3: 1.155, 4: 1.481, 5: 1.715, 6: 1.887, 7: 2.020, 8: 2.127, 9: 2.215,
    10: 2.290, 11: 2.355, 12: 2.412, 13: 2.462, 14: 2.507, 15: 2.549,
    16: 2.585, 17: 2.620, 18: 2.651, 19: 2.681, 20: 2.709,
}


def _t95(df: int) -> float:
    return _T95.get(df, 1.96 if df > 60 else _T95[min(_T95, key=lambda k: abs(k - df))])


def _t_sf_two_sided(t: float, df: float) -> float:
    return betainc(df / 2.0, 0.5, df / (df + t * t))


def mass_balance(inputs_mol: list[float], outputs_mol: list[float], tolerance: float = 0.05) -> dict[str, Any]:
    """Stoichiometric mass-balance closure."""
    tin, tout = sum(inputs_mol), sum(outputs_mol)
    if tin <= 0.0:
        return {"ok": False, "flag": "[BLOCKING] total input <= 0"}
    ratio = tout / tin
    within = abs(ratio - 1.0) <= tolerance + 1e-9
    flag = "balanced" if within else f"[CHECK] mass balance off by {(ratio - 1.0) * 100:+.1f}% (> {tolerance * 100:.0f}%)"
    return {"ok": within, "input_mol": tin, "output_mol": tout, "closure_ratio": round(ratio, 4), "flag": flag}


def replicate_stats(values: list[float], min_n: int = 3, cv_warn: float = 20.0) -> dict[str, Any]:
    """Mean, SD, SEM, CV%, and Student-t 95% CI half-width."""
    n = len(values)
    if n == 0:
        return {"ok": False, "flag": "[BLOCKING] no values"}
    m = mean(values)
    sd = stdev(values) if n >= 2 else 0.0
    sem = sd / math.sqrt(n) if n >= 2 else 0.0
    tmult = _t95(n - 1) if n >= 2 else 0.0
    ci95 = tmult * sem
    cv = (sd / abs(m) * 100.0) if m else float("nan")
    flags: list[str] = []
    if n < min_n:
        flags.append(f"[CHECK] n={n} < {min_n}: underpowered")
    if n >= 2 and (m == 0.0 or abs(cv) > cv_warn):
        flags.append(f"[CHECK] CV={cv:.0f}% (> {cv_warn:.0f}%) or mean=0")
    if any(v < 0.0 for v in values):
        flags.append("[CHECK] negative value(s); check blank / report <LOD")
    return {
        "ok": n >= min_n,
        "n": n,
        "mean": m,
        "sd": sd,
        "sem": sem,
        "t_multiplier": tmult,
        "ci95_halfwidth": ci95,
        "cv_percent": cv,
        "flag": "; ".join(flags) or "ok",
    }


def welch_t_test(group_a: list[float], group_b: list[float], alpha: float = 0.05) -> dict[str, Any]:
    """Two-sample Welch's t-test with exact incomplete-beta two-sided p-value."""
    na, nb = len(group_a), len(group_b)
    if na < 2 or nb < 2:
        return {"ok": False, "flag": "[BLOCKING] need >=2 replicates per group"}
    ma, mb = mean(group_a), mean(group_b)
    va, vb = variance(group_a), variance(group_b)
    se = math.sqrt(va / na + vb / nb)
    if se == 0.0:
        return {
            "ok": True, "t": float("inf") if ma != mb else 0.0, "df": na + nb - 2,
            "p_value": 0.0 if ma != mb else 1.0, "mean_a": ma, "mean_b": mb,
            "diff": ma - mb, "significant": ma != mb,
            "flag": "zero within-group variance",
        }
    t = (ma - mb) / se
    df = (va / na + vb / nb) ** 2 / ((va / na) ** 2 / (na - 1) + (vb / nb) ** 2 / (nb - 1))
    p = _t_sf_two_sided(t, df)
    return {
        "ok": True, "t": round(t, 4), "df": round(df, 2), "p_value": p,
        "mean_a": ma, "mean_b": mb, "diff": ma - mb, "significant": p < alpha,
        "flag": f"significant (p={p:.3g})" if p < alpha else f"[CHECK] not significant (p={p:.3g})",
    }


def _loglog(xs: list[float], ys: list[float]) -> tuple[float | None, float | None]:
    lx, ly = [math.log(v) for v in xs], [math.log(v) for v in ys]
    n = len(lx)
    mx, my = sum(lx) / n, sum(ly) / n
    sxx = sum((u - mx) ** 2 for u in lx)
    if sxx == 0.0:
        return None, None
    b = sum((u - mx) * (v - my) for u, v in zip(lx, ly)) / sxx
    ss_tot = sum((v - my) ** 2 for v in ly)
    ss_res = sum((v - my - b * (u - mx)) ** 2 for u, v in zip(lx, ly))
    return b, ((1.0 - ss_res / ss_tot) if ss_tot > 0.0 else None)


def _wss_power(xs: list[float], ys: list[float], b: float) -> float:
    w = [1.0 / (v * v) for v in xs]
    z = [v ** b for v in xs]
    sw = sum(w)
    mz = sum(p * q for p, q in zip(w, z)) / sw
    my = sum(p * r for p, r in zip(w, ys)) / sw
    szz = sum(p * (q - mz) ** 2 for p, q in zip(w, z))
    if szz <= 0.0:
        return math.inf
    k = sum(p * (q - mz) * (r - my) for p, q, r in zip(w, z, ys)) / szz
    return sum(p * (r - my - k * (q - mz)) ** 2 for p, q, r in zip(w, z, ys))


def _curvature(xs: list[float], ys: list[float], alpha: float) -> dict[str, Any]:
    """1/x^2-weighted extra-SS F-test of y = a + k*x^b against linear b = 1."""
    out: dict[str, Any] = {
        "tested": False, "b_fit": None, "share": None, "F": None,
        "p": None, "alpha": alpha, "dominated": None, "note": "",
    }
    n = len(xs)
    if n < 4:
        out["note"] = "fewer than 4 positive levels; curvature not separable from noise"
        return out
    ss1 = _wss_power(xs, ys, 1.0)
    if ss1 <= 1e-20 * sum((r / v) ** 2 for v, r in zip(xs, ys)):
        out["note"] = "exact fit: no residual"
        return out
    b0 = min((0.10 + 0.01 * i for i in range(291)), key=lambda b: _wss_power(xs, ys, b))
    lo, hi = max(0.10, b0 - 0.01), min(3.00, b0 + 0.01)
    g = (math.sqrt(5.0) - 1.0) / 2.0
    for _ in range(60):
        c, d = hi - g * (hi - lo), lo + g * (hi - lo)
        if _wss_power(xs, ys, c) < _wss_power(xs, ys, d):
            hi = d
        else:
            lo = c
    b_fit = 0.5 * (lo + hi)
    ssm = min(_wss_power(xs, ys, b_fit), ss1)
    share = (ss1 - ssm) / ss1
    df = n - 3
    if ssm <= 0.0:
        f_stat, p = None, 0.0
    else:
        f_stat = (ss1 - ssm) / (ssm / df)
        p = _t_sf_two_sided(math.sqrt(f_stat), df)
    out.update(tested=True, b_fit=b_fit, share=share, F=f_stat, p=p, dominated=bool(share > 0.5 and p < alpha))
    return out


def calibration_fit(
    x: list[float],
    y: list[float],
    r2_min: float = 0.99,
    *,
    exponent_range: tuple[float, float] = (0.95, 1.05),
    r2_log_min: float = 0.99,
    rf_cv_max: float = 15.0,
    re_max: float = 15.0,
    re_max_lowest: float = 20.0,
    curvature_alpha: float = 0.05,
) -> dict[str, Any]:
    """Linear calibration curve gated by ICH M10 back-calculation, log-log exponent, RF CV, and curvature."""
    n = len(x)
    if n < 3 or len(y) != n:
        return {"ok": False, "flag": "[BLOCKING] need >=3 paired (x, y) points"}
    sx, sy = sum(x), sum(y)
    sxx, sxy = sum(i * i for i in x), sum(i * j for i, j in zip(x, y))
    denom = n * sxx - sx * sx
    if denom == 0.0:
        return {"ok": False, "flag": "[BLOCKING] x has no spread"}
    slope = (n * sxy - sx * sy) / denom
    inter = (sy - slope * sx) / n
    ybar = sy / n
    ss_tot = sum((j - ybar) ** 2 for j in y)
    ss_res = sum((j - (slope * i + inter)) ** 2 for i, j in zip(x, y))
    r2 = (1.0 - ss_res / ss_tot) if ss_tot > 0.0 else float("nan")
    resid_sd = math.sqrt(ss_res / (n - 2)) if n > 2 else 0.0

    pos = [(i, j) for i, j in zip(x, y) if i > 0.0 and j > 0.0]
    px, py = [p[0] for p in pos], [p[1] for p in pos]
    gates: dict[str, bool | None] = {"r2": bool(r2 == r2 and r2 >= r2_min)}
    b, r2_log = _loglog(px, py) if (len(pos) >= 3 and len(set(px)) >= 2) else (None, None)
    gates["exponent"] = (
        None if b is None
        else bool(exponent_range[0] <= b <= exponent_range[1] and r2_log is not None and r2_log > r2_log_min)
    )
    rf = [j / i for i, j in pos]
    rf_mean = mean(rf) if len(rf) >= 3 else None
    rf_cv = (stdev(rf) / rf_mean * 100.0) if rf_mean else None
    gates["rf_cv"] = None if rf_cv is None else bool(rf_cv < rf_cv_max)
    back: list[dict[str, Any]] = []
    if slope != 0.0 and any(i > 0.0 for i in x):
        lowest = min(i for i in x if i > 0.0)
        for i, j in zip(x, y):
            if i <= 0.0:
                continue
            xb = (j - inter) / slope
            re_pct = (xb - i) / i * 100.0
            lim = re_max_lowest if i == lowest else re_max
            back.append({"x": i, "y": j, "x_back": xb, "re_pct": re_pct, "limit_pct": lim, "ok": abs(re_pct) <= lim})
    gates["back_calc"] = bool(all(d["ok"] for d in back)) if back else None
    ok = slope != 0.0 and all(v is True for v in gates.values())

    curv = _curvature(px, py, curvature_alpha)
    exact = resid_sd <= 1e-9 * max(abs(j) for j in y)
    if (not ok) or exact or curv["dominated"] or not curv["tested"]:
        lod = loq = None
        basis = "withheld (use blank scatter lod_loq on >=3 blanks)"
    else:
        lod, loq = 3.3 * resid_sd / abs(slope), 10.0 * resid_sd / abs(slope)
        basis = "curve residual (3.3*sigma/S, 10*sigma/S)"

    return {
        "ok": ok, "n": n, "slope": slope, "intercept": inter, "r2": r2,
        "residual_sd": resid_sd, "LOD": lod, "LOQ": loq,
        "exponent": b, "r2_log": r2_log, "rf_cv_pct": rf_cv,
        "back_calc": back, "curvature": curv, "gates": gates, "lod_loq_basis": basis,
    }


def benjamini_hochberg(pvalues: list[float], alpha: float = 0.05) -> dict[str, Any]:
    """Benjamini-Hochberg FDR control returning step-up q-values."""
    m = len(pvalues)
    if m == 0:
        return {"ok": False, "flag": "[BLOCKING] no p-values"}
    order = sorted(range(m), key=lambda i: pvalues[i])
    ranked = [pvalues[i] for i in order]
    max_k = -1
    for k in range(m):
        if ranked[k] <= (k + 1) / m * alpha:
            max_k = k
    q_sorted, prev = [0.0] * m, 1.0
    for k in range(m - 1, -1, -1):
        prev = min(prev, ranked[k] * m / (k + 1))
        q_sorted[k] = min(prev, 1.0)
    qvalues = [0.0] * m
    for pos, i in enumerate(order):
        qvalues[i] = q_sorted[pos]
    return {"ok": True, "m": m, "alpha": alpha, "n_rejected": max_k + 1, "qvalues": qvalues}


def kinetics_consistency(kcat: float, km: float, kcat_over_km: float, rel_tol: float = 0.05) -> dict[str, Any]:
    """Verify that reported kcat/Km agrees with kcat / Km within ``rel_tol``."""
    if km <= 0.0 or kcat < 0.0 or kcat_over_km <= 0.0:
        return {"ok": False, "flag": "[BLOCKING] need Km > 0, kcat >= 0, and kcat/Km > 0"}
    comp = kcat / km
    rel = abs(comp - kcat_over_km) / kcat_over_km
    return {"ok": rel <= rel_tol + 1e-9, "computed_kcat_over_km": comp, "rel_diff": rel}


def enantiomeric_excess(area_major: float, area_minor: float) -> dict[str, Any]:
    """Compute ee% and dr from chiral chromatogram peak areas."""
    if area_major < 0.0 or area_minor < 0.0 or (area_major + area_minor) == 0.0:
        return {"ok": False, "flag": "[BLOCKING] invalid peak areas"}
    ee = (area_major - area_minor) / (area_major + area_minor) * 100.0
    dr = f"{area_major / area_minor:.1f}:1" if area_minor > 0.0 else ">99:1 (minor not detected)"
    return {"ok": True, "ee_percent": round(ee, 2), "dr": dr}


def grubbs_outlier(values: list[float]) -> dict[str, Any]:
    """Two-sided Grubbs outlier test (alpha=0.05, n=3..20)."""
    n = len(values)
    if n < 3:
        return {"ok": False, "flag": "[BLOCKING] Grubbs needs n >= 3"}
    m, sd = mean(values), stdev(values)
    if sd == 0.0:
        return {"ok": True, "outlier": None}
    gi = max(range(n), key=lambda i: abs(values[i] - m))
    g_stat = abs(values[gi] - m) / sd
    if n > 20:
        return {"ok": True, "G": round(g_stat, 3), "outlier_index": gi, "outlier_value": values[gi]}
    crit = _GRUBBS_05[n]
    return {"ok": g_stat <= crit, "G": round(g_stat, 3), "G_crit_0.05": crit, "outlier_index": gi, "outlier_value": values[gi]}


def lod_loq(blank_values: list[float], signal: float | None = None) -> dict[str, Any]:
    """Blank-scatter LOD (mean + 3*SD) and LOQ (mean + 10*SD)."""
    if len(blank_values) < 3:
        return {"ok": False, "flag": "[BLOCKING] need >=3 blank replicates"}
    mb, sb = mean(blank_values), stdev(blank_values)
    lod, loq = mb + 3.0 * sb, mb + 10.0 * sb
    out: dict[str, Any] = {"ok": True, "blank_mean": mb, "blank_sd": sb, "LOD": lod, "LOQ": loq}
    if signal is not None:
        out["signal"] = signal
        out["classification"] = "below_LOD" if signal < lod else ("between_LOD_LOQ" if signal < loq else "quantifiable")
    return out


def _inv_norm(p: float) -> float:
    if not 0.0 < p < 1.0:
        raise ValueError("p must be in (0, 1)")
    a = [-39.69683028665376, 220.9460984245205, -275.9285104469687, 138.3577518672690, -30.66479806614716, 2.506628277459239]
    b = [-54.47609879822406, 161.5858368580409, -155.6989798598866, 66.80131188771972, -13.28068155288572]
    c = [-0.007784894002430293, -0.3223964580411365, -2.400758277161838, -2.549732539343734, 4.374664141464968, 2.938163982698783]
    d = [0.007784695709041462, 0.3224671290700398, 2.445134137142996, 3.754408661907416]
    plow, phigh = 0.02425, 1.0 - 0.02425
    if p < plow:
        q = math.sqrt(-2.0 * math.log(p))
        return (((((c[0]*q+c[1])*q+c[2])*q+c[3])*q+c[4])*q+c[5]) / ((((d[0]*q+d[1])*q+d[2])*q+d[3])*q+1.0)
    if p > phigh:
        q = math.sqrt(-2.0 * math.log(1.0 - p))
        return -(((((c[0]*q+c[1])*q+c[2])*q+c[3])*q+c[4])*q+c[5]) / ((((d[0]*q+d[1])*q+d[2])*q+d[3])*q+1.0)
    q = p - 0.5
    r = q * q
    return (((((a[0]*r+a[1])*r+a[2])*r+a[3])*r+a[4])*r+a[5])*q / (((((b[0]*r+b[1])*r+b[2])*r+b[3])*r+b[4])*r+1.0)


def sample_size_ttest(effect_size_d: float, alpha: float = 0.05, power: float = 0.8) -> dict[str, Any]:
    """Pre-hoc required replicates per group for a two-sample t-test (Cohen's d)."""
    if effect_size_d is None or effect_size_d <= 0.0:
        return {"ok": False, "error": "effect_size_d must be > 0"}
    za, zb = _inv_norm(1.0 - alpha / 2.0), _inv_norm(power)
    return {"ok": True, "n_per_group": math.ceil(2.0 * (za + zb) ** 2 / (effect_size_d ** 2))}


def power_ttest(n_per_group: int, effect_size_d: float, alpha: float = 0.05) -> dict[str, Any]:
    """Achieved statistical power of a two-sample t-test."""
    if n_per_group < 2 or effect_size_d <= 0.0:
        return {"ok": False, "error": "need n_per_group >= 2 and effect_size_d > 0"}
    za = _inv_norm(1.0 - alpha / 2.0)
    ncp = effect_size_d * math.sqrt(n_per_group / 2.0)
    pwr = 0.5 * math.erfc((za - ncp) / math.sqrt(2.0))
    return {"ok": True, "power": round(pwr, 3), "adequately_powered": pwr >= 0.8}
