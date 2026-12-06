"""Zero-dependency biophysical protein–ligand and protein–protein interaction sensors.

Pure Python standard library (`math`, `typing`) deterministic checks for nine experimental
biophysics modalities:
  - Affinity & thermodynamics: ``mst_kd``, ``spr_kinetics``, ``itc_consistency``
  - Structural interface & distance: ``csp_interface``, ``hdx_protection``,
    ``xlms_satisfaction``, ``fret_distance``
  - Single-molecule & cellular proximity: ``afm_wlc``, ``proximity_enrichment``

``mst_kd`` and steady-state ``spr_kinetics`` solve the 1:1 Langmuir binding isotherm via
exact 1-D variable projection (closed-form linear least squares at each candidate ``Kd`` over
a logarithmic bracket + golden-section refinement), requiring zero external numerical packages
and zero starting-guess tuning.
"""
from __future__ import annotations

import math
from typing import Any

_KBT_298 = 4.114          # kB * T at 298 K, in pN * nm
_R_KCAL = 1.987204e-3     # gas constant, kcal / (mol * K)
_PHI = 0.5 * (math.sqrt(5.0) - 1.0)


def _f(x: Any) -> float | None:
    try:
        v = float(x)
        return v if math.isfinite(v) else None
    except (TypeError, ValueError):
        return None


def _fit_1to1_with_baseline(cs: list[float], ys: list[float]) -> tuple[float, float, float]:
    """Minimize sum((y_i - (base + amp * c_i / (kd + c_i)))^2) over kd > 0 via variable projection."""
    n = len(cs)
    y_mean = sum(ys) / n

    def eval_kd(log_kd: float) -> tuple[float, float, float]:
        kd = math.exp(log_kd)
        us = [c / (kd + c) for c in cs]
        u_mean = sum(us) / n
        suu = sum((u - u_mean) ** 2 for u in us)
        if suu < 1e-30:
            ssr = sum((y - y_mean) ** 2 for y in ys)
            return ssr, y_mean, 0.0
        suy = sum((u - u_mean) * (y - y_mean) for u, y in zip(us, ys))
        amp = suy / suu
        base = y_mean - amp * u_mean
        ssr = sum((y - (base + amp * u)) ** 2 for u, y in zip(us, ys))
        return ssr, base, amp

    pos_c = [c for c in cs if c > 0.0]
    lo_c = min(pos_c) if pos_c else 1e-9
    hi_c = max(pos_c) if pos_c else 1.0
    lo_lk = math.log(max(lo_c * 1e-4, 1e-30))
    hi_lk = math.log(max(hi_c * 1e4, 1e-20))

    n_grid = 400
    step = (hi_lk - lo_lk) / n_grid
    best_idx = 0
    best_ssr = float("inf")
    for i in range(n_grid + 1):
        ssr, _, _ = eval_kd(lo_lk + i * step)
        if ssr < best_ssr:
            best_ssr, best_idx = ssr, i

    a = lo_lk + max(0, best_idx - 2) * step
    b = lo_lk + min(n_grid, best_idx + 2) * step
    x1 = b - _PHI * (b - a)
    x2 = a + _PHI * (b - a)
    f1 = eval_kd(x1)[0]
    f2 = eval_kd(x2)[0]
    for _ in range(70):
        if f1 < f2:
            b, x2, f2 = x2, x1, f1
            x1 = b - _PHI * (b - a)
            f1 = eval_kd(x1)[0]
        else:
            a, x1, f1 = x1, x2, f2
            x2 = a + _PHI * (b - a)
            f2 = eval_kd(x2)[0]
    opt_lk = 0.5 * (a + b)
    _, base, amp = eval_kd(opt_lk)
    return base, amp, math.exp(opt_lk)


def _fit_1to1_origin(cs: list[float], ys: list[float]) -> tuple[float, float]:
    """Minimize sum((y_i - rmax * c_i / (kd + c_i))^2) with rmax >= 0 over kd > 0."""
    def eval_kd(log_kd: float) -> tuple[float, float]:
        kd = math.exp(log_kd)
        us = [c / (kd + c) for c in cs]
        suu = sum(u * u for u in us)
        if suu < 1e-30:
            return sum(y * y for y in ys), 0.0
        rmax = max(0.0, sum(u * y for u, y in zip(us, ys)) / suu)
        ssr = sum((y - rmax * u) ** 2 for u, y in zip(us, ys))
        return ssr, rmax

    pos_c = [c for c in cs if c > 0.0]
    lo_c = min(pos_c) if pos_c else 1e-9
    hi_c = max(pos_c) if pos_c else 1.0
    lo_lk = math.log(max(lo_c * 1e-4, 1e-30))
    hi_lk = math.log(max(hi_c * 1e4, 1e-20))
    n_grid = 400
    step = (hi_lk - lo_lk) / n_grid
    best_idx = min(range(n_grid + 1), key=lambda i: eval_kd(lo_lk + i * step)[0])
    a = lo_lk + max(0, best_idx - 2) * step
    b = lo_lk + min(n_grid, best_idx + 2) * step
    x1 = b - _PHI * (b - a)
    x2 = a + _PHI * (b - a)
    f1 = eval_kd(x1)[0]
    f2 = eval_kd(x2)[0]
    for _ in range(70):
        if f1 < f2:
            b, x2, f2 = x2, x1, f1
            x1 = b - _PHI * (b - a)
            f1 = eval_kd(x1)[0]
        else:
            a, x1, f1 = x1, x2, f2
            x2 = a + _PHI * (b - a)
            f2 = eval_kd(x2)[0]
    opt_lk = 0.5 * (a + b)
    _, rmax = eval_kd(opt_lk)
    return rmax, math.exp(opt_lk)


def mst_kd(concentrations: list[float], responses: list[float]) -> dict[str, Any]:
    """Microscale Thermophoresis: fit 1:1 binding isotherm f = base + amp * c / (Kd + c)."""
    c_raw = [_f(x) for x in (concentrations or [])]
    r_raw = [_f(x) for x in (responses or [])]
    if len(c_raw) != len(r_raw):
        return {"ok": False, "error": "concentrations and responses must have equal length", "note": "flag"}
    pairs = [(c, r) for c, r in zip(c_raw, r_raw) if c is not None and r is not None and c >= 0.0]
    if len(pairs) < 4 or not any(c > 0.0 for c, _ in pairs):
        return {"ok": False, "error": "need >=4 valid paired (concentration, response) points", "note": "flag"}
    cs = [p[0] for p in pairs]
    rs = [p[1] for p in pairs]
    base, amp, kd = _fit_1to1_with_baseline(cs, rs)
    flags: list[str] = []
    if max(cs) < 10.0 * kd:
        flags.append("max concentration < 10*Kd — binding curve not saturated; Kd is extrapolated")
    if abs(amp) < 0.1 * (abs(amp) + abs(base) + 1e-9):
        flags.append("low binding amplitude relative to baseline — weak or ambiguous signal")
    return {
        "ok": True,
        "kd": kd,
        "amplitude": amp,
        "baseline": base,
        "n_points": len(cs),
        "flags": flags,
        "note": "Kd in input concentration units via exact 1-D variable projection.",
    }


def spr_kinetics(
    ka: float,
    kd: float,
    *,
    req: list[float] | None = None,
    conc: list[float] | None = None,
) -> dict[str, Any]:
    """Surface Plasmon Resonance: kinetic Kd = kd/ka, residence time tau = 1/kd, and optional steady-state check."""
    ka_, kd_ = _f(ka), _f(kd)
    if not ka_ or not kd_ or ka_ <= 0.0 or kd_ <= 0.0:
        return {"ok": False, "error": "need positive ka (M^-1 s^-1) and kd (s^-1)", "note": "flag"}
    kd_kin = kd_ / ka_
    out: dict[str, Any] = {
        "ok": True,
        "kd_kinetic_M": kd_kin,
        "residence_time_s": 1.0 / kd_,
        "ka": ka_,
        "kd": kd_,
        "flags": [],
    }
    if not (1e2 <= ka_ <= 1e8):
        out["flags"].append(f"ka {ka_:.1e} outside typical 1e3-1e7 M^-1 s^-1 window")
    if not (1e-6 <= kd_ <= 1.0):
        out["flags"].append(f"kd {kd_:.1e} outside typical 1e-5-1e-1 s^-1 window")
    if req and conc and len(req) == len(conc) and len(req) >= 4:
        pairs = [(_f(c), _f(r)) for c, r in zip(conc, req)]
        clean = [(c, r) for c, r in pairs if c is not None and r is not None and c >= 0.0]
        if len(clean) >= 4 and any(c > 0.0 for c, _ in clean):
            _, kd_ss = _fit_1to1_origin([p[0] for p in clean], [p[1] for p in clean])
            out["kd_steadystate_M"] = kd_ss
            if max(kd_ss, kd_kin) / max(min(kd_ss, kd_kin), 1e-30) > 3.0:
                out["flags"].append(
                    f"kinetic Kd ({kd_kin:.1e}) vs steady-state Kd ({kd_ss:.1e}) disagree >3x — check mass transport or binding stoichiometry"
                )
    out["note"] = "Kinetic Kd = kd/ka; cross-check against steady-state Req whenever equilibrium plateaus are reached."
    return out


def itc_consistency(
    kd_M: float,
    dH_kcal: float,
    dS_cal: float,
    *,
    temp_K: float = 298.15,
    n: float | None = None,
) -> dict[str, Any]:
    """ITC thermodynamic consistency: compare dG(Kd) = RT ln(Kd) against dH - T*dS."""
    kd, dH, dS = _f(kd_M), _f(dH_kcal), _f(dS_cal)
    if not kd or kd <= 0.0 or dH is None or dS is None:
        return {"ok": False, "error": "need Kd > 0 (M), dH (kcal/mol), dS (cal/(mol*K))", "note": "flag"}
    dG_kd = _R_KCAL * temp_K * math.log(kd)
    tdS = temp_K * dS / 1000.0
    dG_cal = dH - tdS
    disagree = abs(dG_kd - dG_cal)
    flags: list[str] = []
    if disagree > 0.5:
        flags.append(
            f"dG(Kd)={dG_kd:.2f} vs dG(dH-TdS)={dG_cal:.2f} kcal/mol disagree by {disagree:.2f} kcal/mol — check units or active fraction"
        )
    driven = "enthalpy-driven" if dH < tdS else "entropy-driven"
    n_val = _f(n) if n is not None else None
    if n_val is not None and not (0.7 <= n_val <= 1.3):
        flags.append(f"stoichiometry n={n_val} outside [0.7, 1.3] — check active enzyme fraction or oligomeric state")
    return {
        "ok": not flags,
        "dG_from_kd": round(dG_kd, 3),
        "dG_from_calorimetry": round(dG_cal, 3),
        "TdS_kcal": round(tdS, 3),
        "binding_mode": driven,
        "n": n_val,
        "flags": flags,
        "note": "Thermodynamic identity requires dG = RT*ln(Kd) = dH - T*dS.",
    }


def csp_interface(
    perturbations: list[dict[str, Any]],
    *,
    alpha: float = 0.14,
    cutoff: float | None = None,
) -> dict[str, Any]:
    """Protein-NMR 1H/15N HSQC chemical-shift perturbation (CSP) interface mapping."""
    rows: list[tuple[Any, float]] = []
    for p in perturbations or []:
        dh, dn = _f(p.get("d_h")), _f(p.get("d_n", 0.0))
        if dh is None:
            continue
        rows.append((p.get("residue"), math.sqrt(dh * dh + (alpha * (dn or 0.0)) ** 2)))
    if len(rows) < 3:
        return {"ok": False, "error": "need >=3 residues with d_h (and optional d_n) in ppm", "note": "flag"}
    vals = [v for _, v in rows]
    nz = [v for v in vals if v > 0.0]
    if cutoff is None:
        mean = sum(nz) / len(nz) if nz else 0.0
        sd = math.sqrt(sum((v - mean) ** 2 for v in nz) / len(nz)) if nz else 0.0
        cutoff = mean + sd
    interface = sorted(
        [{"residue": r, "csp": round(v, 4)} for r, v in rows if v >= cutoff],
        key=lambda x: -x["csp"],
    )
    return {
        "ok": True,
        "cutoff": round(cutoff, 4),
        "n_residues": len(rows),
        "interface_residues": interface,
        "note": "Combined 1H/15N CSP above threshold; corroborate direct contact vs allosteric shift with mutagenesis or XL-MS.",
    }


def hdx_protection(peptides: list[dict[str, Any]], *, cutoff_da: float = 0.5) -> dict[str, Any]:
    """HDX-MS differential deuterium uptake classifier (protected vs deprotected peptides)."""
    out: list[dict[str, Any]] = []
    for p in peptides or []:
        a, b = _f(p.get("uptake_apo")), _f(p.get("uptake_complex"))
        if a is None or b is None:
            continue
        d = b - a
        state = "protected" if d < -cutoff_da else ("deprotected" if d > cutoff_da else "unchanged")
        out.append({"peptide": p.get("peptide"), "delta_D": round(d, 3), "state": state})
    if not out:
        return {"ok": False, "error": "need peptide rows with uptake_apo and uptake_complex (Da)", "note": "flag"}
    protected = [r for r in out if r["state"] == "protected"]
    return {
        "ok": True,
        "cutoff_da": cutoff_da,
        "peptides": out,
        "protected": protected,
        "note": "Protected peptides (delta_D < -cutoff_da) mark candidate binding interfaces or ligand-induced ordering.",
    }


def xlms_satisfaction(crosslinks: list[dict[str, Any]], *, default_linker_max_A: float = 30.0) -> dict[str, Any]:
    """Cross-linking MS distance restraint satisfaction check against a 3D model."""
    rows, sat, viol = [], 0, []
    for x in crosslinks or []:
        d = _f(x.get("ca_distance_A"))
        lim = _f(x.get("linker_max_A")) or default_linker_max_A
        if d is None:
            continue
        ok = d <= lim
        rows.append({"pair": x.get("pair"), "ca_distance_A": d, "linker_max_A": lim, "satisfied": ok})
        if ok:
            sat += 1
        else:
            viol.append({"pair": x.get("pair"), "ca_distance_A": d, "linker_max_A": lim})
    if not rows:
        return {"ok": False, "error": "need crosslinks with ca_distance_A", "note": "flag"}
    return {
        "ok": True,
        "n": len(rows),
        "satisfied": sat,
        "fraction_satisfied": round(sat / len(rows), 3),
        "violations": viol,
        "note": "Violated crosslinks indicate an alternative conformation or mis-docked interface; never drop violations silently.",
    }


def fret_distance(
    r0_A: float,
    *,
    efficiency: float | None = None,
    i_d: float | None = None,
    i_da: float | None = None,
) -> dict[str, Any]:
    """Förster resonance energy transfer donor–acceptor distance r = R0 * ((1 - E)/E)^(1/6)."""
    r0 = _f(r0_A)
    e = _f(efficiency)
    if e is None and i_d is not None and i_da is not None:
        id_v, ida_v = _f(i_d), _f(i_da)
        if id_v and id_v > 0.0 and ida_v is not None:
            e = 1.0 - ida_v / id_v
    if not r0 or r0 <= 0.0 or e is None:
        return {"ok": False, "error": "need R0 (A) and either efficiency or (i_d, i_da)", "note": "flag"}
    if e <= 0.0 or e >= 1.0:
        return {"ok": False, "error": f"efficiency {e:.3f} must lie strictly inside (0, 1)", "note": "flag"}
    r = r0 * ((1.0 - e) / e) ** (1.0 / 6.0)
    flags: list[str] = []
    if e < 0.1 or e > 0.9:
        flags.append(f"E={e:.2f} outside [0.1, 0.9] — sixth-root distance sensitivity degrades near 0 and 1")
    return {
        "ok": not flags,
        "efficiency": round(e, 4),
        "distance_A": round(r, 2),
        "r0_A": r0,
        "flags": flags,
        "note": "Apparent ensemble/orientation-averaged Förster distance.",
    }


def afm_wlc(
    force_pN: float,
    extension_nm: float,
    *,
    persistence_nm: float = 0.4,
    temp_K: float = 298.15,
) -> dict[str, Any]:
    """Invert the Marko–Siggia worm-like chain (WLC) force–extension relation for contour length Lc."""
    F, x, lp = _f(force_pN), _f(extension_nm), _f(persistence_nm)
    if not F or not x or F <= 0.0 or x <= 0.0 or not lp or lp <= 0.0:
        return {"ok": False, "error": "need positive force_pN, extension_nm, and persistence_nm", "note": "flag"}
    kbt = _KBT_298 * (temp_K / 298.0)

    def wlc_force(lc: float) -> float:
        u = x / lc
        if u >= 0.999:
            return float("inf")
        return (kbt / lp) * (1.0 / (4.0 * (1.0 - u) ** 2) - 0.25 + u)

    lo, hi = x * 1.001, x * 50.0
    if wlc_force(hi) > F:
        return {"ok": False, "error": "no physical contour length for given force/extension/persistence", "note": "flag"}
    for _ in range(80):
        mid = 0.5 * (lo + hi)
        if wlc_force(mid) > F:
            lo = mid
        else:
            hi = mid
    lc = 0.5 * (lo + hi)
    flags: list[str] = []
    if x / lc > 0.9:
        flags.append("x/Lc > 0.9 — enthalpic bond-stretching regime; inextensible WLC becomes model-sensitive")
    return {
        "ok": not flags,
        "contour_length_nm": round(lc, 3),
        "x_over_Lc": round(x / lc, 3),
        "persistence_nm": lp,
        "flags": flags,
        "note": "Marko-Siggia WLC contour length (~0.36 nm per unfolded amino acid residue).",
    }


def proximity_enrichment(
    rows: list[dict[str, Any]],
    *,
    log2_cutoff: float = 1.0,
    q_cutoff: float = 0.05,
    has_control: bool = True,
) -> dict[str, Any]:
    """Proximity-labeling proteomics (TurboID / BioID / APEX) enrichment and FDR gate."""
    hits: list[dict[str, Any]] = []
    n = 0
    for r in rows or []:
        lr, q = _f(r.get("log2_ratio")), _f(r.get("q"))
        if lr is None or q is None:
            continue
        n += 1
        if lr >= log2_cutoff and q <= q_cutoff:
            hits.append({"protein": r.get("protein"), "log2_ratio": lr, "q": q})
    if n == 0:
        return {"ok": False, "error": "need rows with log2_ratio and q", "note": "flag"}
    hits.sort(key=lambda h: -h["log2_ratio"])
    flags = [] if has_control else ["missing negative control (e.g., unfused ligase/peroxidase); hit list is not interpretable"]
    return {
        "ok": not flags,
        "n_tested": n,
        "n_hits": len(hits),
        "candidate_interactors": hits,
        "flags": flags,
        "note": "Spatial proximity (~10-20 nm biotinylation radius), not proof of direct binary binding.",
    }
