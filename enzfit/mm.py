"""Variable-projection joint Michaelis-Menten fitting with profile-SSR 95% confidence intervals.

Zero external dependencies (standard library only).

Method:
  For any fixed Km, ``v = Vmax_b * [S] / (Km + [S])`` is linear in every per-batch ``Vmax_b``,
  so every ``Vmax_b`` is solved in closed form (weighted least squares through the origin) and
  profiled out. This reduces nonlinear regression to a deterministic 1-D search over ``log(Km)``
  (log grid + golden-section refinement) with no initial guesses and no convergence traps.

Gates enforced (each proved by a failing mutant in self-tests):
  1. ``Km NOT IDENTIFIED``: refuses to quote a point Km when the 95% profile-SSR interval is
     open on either side inside the search bracket, reporting the valid one-sided bound instead.
  2. ``SHARED-Km REJECTED``: extra-sum-of-squares F-test checks whether letting each batch keep
     its own Km significantly improves fit (p < 0.05).
  3. ``n <= p``: refuses to fit without residual degrees of freedom.
  4. Strict input validation: non-positive ``[S]``, non-finite ``v``, or non-positive ``sd=`` raise.
"""
from __future__ import annotations

import math
import random
import statistics
from typing import Any

INF = float("inf")


# --------------------------------------------------------------------------- Exact stdlib F distribution
def _betacf(a: float, b: float, x: float) -> float:
    """Continued fraction for the incomplete beta function (Lentz's method)."""
    tiny, eps, itmax = 1e-30, 3e-16, 300
    qab, qap, qam = a + b, a + 1.0, a - 1.0
    c = 1.0
    d = 1.0 - qab * x / qap
    if abs(d) < tiny:
        d = tiny
    d = 1.0 / d
    h = d
    for m in range(1, itmax + 1):
        m2 = 2 * m
        aa = m * (b - m) * x / ((qam + m2) * (a + m2))
        d = 1.0 + aa * d
        if abs(d) < tiny:
            d = tiny
        c = 1.0 + aa / c
        if abs(c) < tiny:
            c = tiny
        d = 1.0 / d
        h *= d * c
        aa = -(a + m) * (qab + m) * x / ((a + m2) * (qap + m2))
        d = 1.0 + aa * d
        if abs(d) < tiny:
            d = tiny
        c = 1.0 + aa / c
        if abs(c) < tiny:
            c = tiny
        d = 1.0 / d
        delta = d * c
        h *= delta
        if abs(delta - 1.0) < eps:
            return h
    raise ValueError("betacf did not converge")


def betainc(a: float, b: float, x: float) -> float:
    """Regularized incomplete beta function I_x(a, b)."""
    if x < 0.0 or x > 1.0:
        raise ValueError("betainc: x outside [0, 1]")
    if x in (0.0, 1.0):
        bt = 0.0
    else:
        bt = math.exp(
            math.lgamma(a + b) - math.lgamma(a) - math.lgamma(b)
            + a * math.log(x) + b * math.log1p(-x)
        )
    if x < (a + 1.0) / (a + b + 2.0):
        return bt * _betacf(a, b, x) / a
    return 1.0 - bt * _betacf(b, a, 1.0 - x) / b


def f_cdf(f: float, d1: int, d2: int) -> float:
    """CDF of F(d1, d2) evaluated at ``f``."""
    if f <= 0.0:
        return 0.0
    return betainc(d1 / 2.0, d2 / 2.0, d1 * f / (d1 * f + d2))


def f_ppf95(d1: int, d2: int) -> float:
    """95th percentile of F(d1, d2) via bisection."""
    lo, hi = 1e-6, 1.0
    while f_cdf(hi, d1, d2) < 0.95:
        hi *= 2.0
        if hi > 1e12:
            raise ValueError("f_ppf95: no bracket for given dof")
    for _ in range(200):
        mid = 0.5 * (lo + hi)
        if f_cdf(mid, d1, d2) < 0.95:
            lo = mid
        else:
            hi = mid
    return 0.5 * (lo + hi)


# --------------------------------------------------------------------------- Input parsing
def parse_mm(lines: list[str]) -> list[dict[str, Any]]:
    """Parse whitespace-separated lines ``<batch> <S_uM> <v> [sd=<sd>] [id=<id>]``."""
    pts: list[dict[str, Any]] = []
    for raw in lines:
        s = raw.split("#")[0].strip()
        if not s:
            continue
        fields = s.split()
        if len(fields) < 3:
            raise ValueError(f"need >=3 fields (batch S_uM v), got: {raw.strip()!r}")
        p: dict[str, Any] = {"batch": fields[0], "id": "", "sd": None}
        try:
            p["S"] = float(fields[1])
            p["v"] = float(fields[2])
        except ValueError as exc:
            raise ValueError(f"fields 2-3 must be numeric (S_uM v): {raw.strip()!r}") from exc
        for tok in fields[3:]:
            if tok.startswith("sd="):
                p["sd"] = float(tok[3:])
            elif tok.startswith("id="):
                p["id"] = tok[3:]
            else:
                raise ValueError(f"unrecognised token {tok!r}")
        if not (p["S"] > 0.0):
            raise ValueError(f"[S] must be > 0 (zero-substrate belongs to blanks): {raw.strip()!r}")
        if not math.isfinite(p["v"]):
            raise ValueError(f"v must be finite: {raw.strip()!r}")
        if p["sd"] is not None and not (p["sd"] > 0.0):
            raise ValueError(f"sd= must be > 0: {raw.strip()!r}")
        pts.append(p)
    if not pts:
        raise ValueError("no usable data points on input")
    return pts


# --------------------------------------------------------------------------- Variable-projection fit
def ssr_at_km(km: float, pts: list[dict[str, Any]], batches: list[str]) -> tuple[float, dict[str, float]]:
    """Profile out per-batch Vmax in closed form at fixed ``km``."""
    num = {b: 0.0 for b in batches}
    den = {b: 0.0 for b in batches}
    for p in pts:
        x = p["S"] / (km + p["S"])
        w = 1.0 / (p["sd"] ** 2) if p.get("sd") else 1.0
        num[p["batch"]] += w * x * p["v"]
        den[p["batch"]] += w * x * x
    vmax = {b: (num[b] / den[b] if den[b] > 0.0 else 0.0) for b in batches}
    ssr = 0.0
    for p in pts:
        x = p["S"] / (km + p["S"])
        w = 1.0 / (p["sd"] ** 2) if p.get("sd") else 1.0
        r = p["v"] - vmax[p["batch"]] * x
        ssr += w * r * r
    return ssr, vmax


def _minimise_km(
    pts: list[dict[str, Any]],
    batches: list[str],
    km_lo: float,
    km_hi: float,
    ngrid: int = 600,
) -> tuple[float, float, dict[str, float], bool]:
    lg_lo, lg_hi = math.log(km_lo), math.log(km_hi)
    best_i, best = 0, INF
    grid: list[tuple[float, float]] = []
    for i in range(ngrid + 1):
        km = math.exp(lg_lo + (lg_hi - lg_lo) * i / ngrid)
        ssr, _ = ssr_at_km(km, pts, batches)
        grid.append((km, ssr))
        if ssr < best:
            best, best_i = ssr, i
    at_edge = best_i == ngrid
    a = grid[max(0, best_i - 1)][0]
    c = grid[min(ngrid, best_i + 1)][0]
    gr = (math.sqrt(5.0) - 1.0) / 2.0
    la, lc = math.log(a), math.log(c)
    lb, ld = lc - gr * (lc - la), la + gr * (lc - la)
    fb = ssr_at_km(math.exp(lb), pts, batches)[0]
    fd = ssr_at_km(math.exp(ld), pts, batches)[0]
    for _ in range(120):
        if fb < fd:
            lc, ld, fd = ld, lb, fb
            lb = lc - gr * (lc - la)
            fb = ssr_at_km(math.exp(lb), pts, batches)[0]
        else:
            la, lb, fb = lb, ld, fd
            ld = la + gr * (lc - la)
            fd = ssr_at_km(math.exp(ld), pts, batches)[0]
        if abs(lc - la) < 1e-12:
            break
    km = math.exp(0.5 * (la + lc))
    ssr, vmax = ssr_at_km(km, pts, batches)
    return km, ssr, vmax, at_edge


def _cross(prof, km_hat: float, km_edge: float, thr: float) -> float | None:
    if prof(km_edge) <= thr:
        return None
    lo, hi = math.log(km_hat), math.log(km_edge)
    for _ in range(200):
        mid = 0.5 * (lo + hi)
        if prof(math.exp(mid)) <= thr:
            lo = mid
        else:
            hi = mid
    return math.exp(0.5 * (lo + hi))


def _inv00(mat: list[list[float]]) -> float | None:
    n = len(mat)
    a = [row[:] + [1.0 if i == j else 0.0 for j in range(n)] for i, row in enumerate(mat)]
    for c in range(n):
        piv = max(range(c, n), key=lambda r: abs(a[r][c]))
        if abs(a[piv][c]) < 1e-300:
            return None
        a[c], a[piv] = a[piv], a[c]
        d = a[c][c]
        a[c] = [x / d for x in a[c]]
        for r in range(n):
            if r != c and a[r][c] != 0.0:
                f = a[r][c]
                a[r] = [x - f * y for x, y in zip(a[r], a[c])]
    return a[0][n]


def _se_km_linear(
    pts: list[dict[str, Any]],
    batches: list[str],
    km: float,
    vmax: dict[str, float],
    dof: int,
    ssr: float,
) -> float | None:
    if dof <= 0 or ssr <= 0.0:
        return None
    idx = {b: i + 1 for i, b in enumerate(batches)}
    p = 1 + len(batches)
    jtj = [[0.0] * p for _ in range(p)]
    for pt in pts:
        s, b = pt["S"], pt["batch"]
        w = 1.0 / (pt["sd"] ** 2) if pt.get("sd") else 1.0
        g = [0.0] * p
        g[0] = -vmax[b] * s / (km + s) ** 2
        g[idx[b]] = s / (km + s)
        for i in range(p):
            for j in range(p):
                jtj[i][j] += w * g[i] * g[j]
    inv00 = _inv00(jtj)
    if inv00 is None or inv00 < 0.0:
        return None
    return math.sqrt(ssr / dof * inv00)


def fit_mm(pts: list[dict[str, Any]]) -> dict[str, Any]:
    """Joint Michaelis-Menten fit (shared Km, per-batch Vmax) with profile-SSR 95% CI and gates."""
    batches = sorted({p["batch"] for p in pts}, key=lambda b: [pp["batch"] for pp in pts].index(b))
    n = len(pts)
    npar = 1 + len(batches)
    res: dict[str, Any] = {"n": n, "npar": npar, "batches": batches, "dof": n - npar, "flags": [], "notes": []}
    if n <= npar:
        res["flags"].append(f"n={n} <= p={npar}: NOT FITTABLE (no residual degrees of freedom)")
        res["km"] = None
        return res

    smin = min(p["S"] for p in pts)
    smax = max(p["S"] for p in pts)
    km_lo, km_hi = smin / 1e4, smax * 1e4
    km, ssr, vmax, at_edge = _minimise_km(pts, batches, km_lo, km_hi)
    res.update(km=km, ssr=ssr, vmax=vmax, smin=smin, smax=smax, km_lo=km_lo, km_hi=km_hi)
    res["s_over_km"] = smax / km if km > 0.0 else INF

    thr = ssr * (1.0 + f_ppf95(1, res["dof"]) / res["dof"]) if ssr > 0.0 else 0.0
    res["ssr_threshold"] = thr

    def prof(km_try: float) -> float:
        return ssr_at_km(km_try, pts, batches)[0]

    lo_b = _cross(prof, km, km_lo, thr)
    hi_b = _cross(prof, km, km_hi, thr)
    res["ci"] = (lo_b, hi_b)

    open_hi = at_edge or hi_b is None or hi_b >= km_hi * 0.999
    open_lo = lo_b is None or lo_b <= km_lo * 1.001
    if open_hi or open_lo:
        res["identified"] = False
        which = "above" if open_hi and not open_lo else ("below" if open_lo and not open_hi else "both")
        res["flags"].append(
            f"Km NOT IDENTIFIED (95% profile interval open {which} in [{km_lo:.4g}, {km_hi:.4g}]). "
            + (f"Reportable instead: Km > {lo_b:.4g} (95%) and initial slope Vmax/Km." if lo_b else "Do not quote point Km.")
        )
    else:
        res["identified"] = True

    res["se_lin"] = _se_km_linear(pts, batches, km, vmax, res["dof"], ssr)

    if len(batches) >= 2:
        ssr_sep, km_sep, ok_sep = 0.0, {}, True
        for b in batches:
            sub = [p for p in pts if p["batch"] == b]
            if len(sub) <= 2:
                ok_sep = False
                continue
            kb, sb, _, edge_b = _minimise_km(sub, [b], min(p["S"] for p in sub) / 1e4, max(p["S"] for p in sub) * 1e4)
            km_sep[b] = (kb, edge_b)
            ssr_sep += sb
        res["km_separate"] = km_sep
        q = len(batches) - 1
        dof2 = n - 2 * len(batches)
        if ok_sep and dof2 > 0 and ssr_sep > 0.0:
            fstat = ((ssr - ssr_sep) / q) / (ssr_sep / dof2)
            pval = 1.0 - f_cdf(fstat, q, dof2)
            res["shared_km_F"] = (fstat, q, dof2, pval)
            if pval < 0.05:
                res["flags"].append(
                    f"SHARED-Km REJECTED (F({q},{dof2})={fstat:.3g}, p={pval:.3g}): "
                    "batches differ by more than a multiplicative scale factor."
                )
        else:
            res["notes"].append("shared-Km F-test skipped (too few points in a batch)")

    if len(batches) == 2:
        b1, b2 = batches
        if vmax[b2] != 0.0:
            res["ratio"] = (b1, b2, vmax[b1] / vmax[b2])
    return res


def report_mm(res: dict[str, Any]) -> str:
    """Format a human-readable summary of ``fit_mm()`` output."""
    out = [f"n = {res['n']} points across {len(res['batches'])} batch(es) {res['batches']} · p = {res['npar']} · dof = {res['dof']}"]
    if res.get("km") is None:
        out.append("NO FIT.")
        out.extend("  FLAG: " + f for f in res["flags"])
        return "\n".join(out)
    lo, hi = res["ci"]
    se = res.get("se_lin")
    se_txt = f"linearised SE {se:.1f} ({100 * se / res['km']:.0f}%)" if se is not None else "linearised SE n/a"
    if res["identified"]:
        out.append(f"Km = {res['km']:.1f}   95% profile CI [{lo:.1f}, {hi:.1f}]   ({se_txt})")
        out.append(f"top [S] = {res['smax']:.4g} = {res['s_over_km']:.2f} x Km")
    else:
        out.append(f"Km = NOT IDENTIFIED (point estimate {res['km']:.4g} is a search artefact; {se_txt})")
    for b in res["batches"]:
        out.append(f"Vmax[{b}] = {res['vmax'][b]:.6g}")
    if "ratio" in res:
        b1, b2, r = res["ratio"]
        out.append(f"batch amplitude ratio Vmax[{b1}]/Vmax[{b2}] = {r:.3f}")
    if "shared_km_F" in res:
        f_, q, d2, pv = res["shared_km_F"]
        out.append(f"shared-Km F-test: F({q},{d2}) = {f_:.3g}, p = {pv:.3g} -> {'REJECTED' if pv < 0.05 else 'survives'}")
    out.append(f"SSR = {res['ssr']:.6g}")
    out.extend("  FLAG: " + f for f in res["flags"])
    out.extend("  note: " + nt for nt in res["notes"])
    return "\n".join(out)


def _synth(km: float, vmax: float, conc: list[float], noise: float, seed: int, batch: str = "A") -> list[dict[str, Any]]:
    rng = random.Random(seed)
    return [{"batch": batch, "S": s, "v": vmax * s / (km + s) * (1.0 + rng.gauss(0.0, noise)), "sd": None, "id": ""} for s in conc]


def _synth_abs(km: float, vmax: float, conc: list[float], noise: float, seed: int, batch: str = "A") -> list[dict[str, Any]]:
    rng = random.Random(seed)
    return [{"batch": batch, "S": s, "v": vmax * s / (km + s) + rng.gauss(0.0, noise * vmax), "sd": None, "id": ""} for s in conc]


def mm_selftest(quiet: bool = False) -> int:
    """Self-test with mutation checks proving every gate can fire."""
    ok = True
    log = (lambda *_: None) if quiet else print

    def chk(name: str, cond: bool) -> None:
        nonlocal ok
        log(("  PASS  " if cond else "  FAIL  ") + name)
        ok &= bool(cond)

    c_low = [25.0, 50.0, 100.0, 150.0, 200.0, 300.0, 400.0, 540.0]
    c_high = [62.5, 125.0, 187.5, 250.0, 500.0, 1000.0, 1500.0, 2000.0]
    km_true = 1090.0

    chk("F(1,10) 95th percentile = 4.965", abs(f_ppf95(1, 10) - 4.9646) < 0.01)
    chk("F(2,20) 95th percentile = 3.493", abs(f_ppf95(2, 20) - 3.4928) < 0.01)

    a = _synth(km_true, 1.00, c_low, 0.04, seed=1, batch="batch1")
    b = _synth(km_true, 1.70, c_high, 0.04, seed=2, batch="batch2")
    r = fit_mm(a + b)
    chk("joint fit identifies Km and covers truth", r["identified"] and r["ci"][0] < km_true < r["ci"][1])
    chk("amplitude ratio recovers 1/1.7", abs(r["ratio"][2] - 1.0 / 1.7) < 0.08)
    chk("shared-Km F-test survives when batches share Km", r["shared_km_F"][3] >= 0.05)

    # Scale-invariance of weights
    w1 = [{**p, "sd": max(abs(p["v"]), 1e-9)} for p in a + b]
    w7 = [{**p, "sd": 7.0 * max(abs(p["v"]), 1e-9)} for p in a + b]
    f1, f7 = fit_mm(w1), fit_mm(w7)
    chk("weights are scale-invariant (sd vs 7*sd)", abs(f1["km"] - f7["km"]) / f1["km"] < 1e-9)

    # Mutants
    r_unid = fit_mm(_synth_abs(km_true, 1.00, c_low, 0.04, seed=21, batch="batch1"))
    chk("mutant: sub-Km constant-noise curve -> Km NOT IDENTIFIED", r_unid["identified"] is False)

    a2 = _synth(600.0, 1.00, c_low, 0.02, seed=3, batch="batch1")
    b2 = _synth(2400.0, 1.70, c_high, 0.02, seed=4, batch="batch2")
    r_rej = fit_mm(a2 + b2)
    chk("mutant: distinct batch Km -> SHARED-Km REJECTED", any("SHARED-Km REJECTED" in f for f in r_rej["flags"]))

    r_dof = fit_mm([{"batch": "A", "S": 100.0, "v": 1.0, "sd": None}, {"batch": "A", "S": 200.0, "v": 1.5, "sd": None}])
    chk("mutant: n <= p -> NOT FITTABLE", r_dof.get("km") is None)

    for bad in ("A 0 1.0", "A 100", "A 100 1.0 junk=3", "A abc 1.0", "A 100 1.0 sd=0"):
        try:
            parse_mm([bad])
            chk(f"mutant: {bad!r} raises", False)
        except ValueError:
            chk(f"mutant: {bad!r} raises", True)

    # Median tightening check over 25 seeds
    solo, both = [], []
    for k in range(25):
        aa = _synth(km_true, 1.00, c_low, 0.04, seed=1000 + k, batch="batch1")
        bb = _synth(km_true, 1.70, c_high, 0.04, seed=2000 + k, batch="batch2")
        for src, sink in ((aa, solo), (aa + bb, both)):
            rr = fit_mm(src)
            if rr["identified"]:
                sink.append(100.0 * (rr["ci"][1] - rr["ci"][0]) / 2.0 / rr["km"])
    chk("joint fit tightens median CI >2x vs sub-Km batch alone", statistics.median(solo) / statistics.median(both) > 2.0)

    return 0 if ok else 1
