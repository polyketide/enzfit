"""Pure-stdlib dual-panel SVG figure for joint Michaelis-Menten fit and Profile-SSR 95% CI."""
from __future__ import annotations

import math
from pathlib import Path
from typing import Any

from .mm import ssr_at_km


def _esc(s: str) -> str:
    return s.replace("&", "&amp;").replace("<", "&lt;").replace(">", "&gt;")


def render_mm_svg(pts: list[dict[str, Any]], res: dict[str, Any], *, title: str = "Joint Michaelis-Menten Fit & Profile-SSR 95% CI") -> str:
    """Render a standalone SVG showing (A) multi-batch saturation curves and (B) asymmetric profile-SSR CI."""
    if not res.get("identified"):
        raise ValueError("render_mm_svg expects an identified fit result")

    w, h = 820, 345
    colors = ["#2563eb", "#0f766e", "#d97706", "#7c3aed"]
    batches = res["batches"]
    km = res["km"]
    ci_lo, ci_hi = res["ci"]
    ssr_min = res["ssr"]
    ssr_thr = res["ssr_threshold"]

    parts = [
        f'<svg xmlns="http://www.w3.org/2000/svg" width="{w}" height="{h}" viewBox="0 0 {w} {h}" '
        f'font-family="Helvetica, Arial, sans-serif" font-size="11.5">',
        f'<rect width="{w}" height="{h}" fill="#ffffff"/>',
        f'<text x="22" y="26" font-size="14.5" font-weight="bold" fill="#1f2937">{_esc(title)}</text>',
    ]

    # --- Panel A: v vs [S] (x: 58..395, y: 62..278)
    lx0, lx1, ly0, ly1 = 58.0, 395.0, 62.0, 278.0
    smax = max(p["S"] for p in pts) * 1.08
    vmax_plot = max(max(p["v"] for p in pts), max(res["vmax"].values()) * smax / (km + smax)) * 1.12

    def sx_a(s: float) -> float:
        return lx0 + s / max(1e-9, smax) * (lx1 - lx0)

    def sy_a(v: float) -> float:
        return ly1 - v / max(1e-9, vmax_plot) * (ly1 - ly0)

    parts.append(f'<text x="{lx0:.1f}" y="50" font-size="12" font-weight="bold" fill="#374151">A. Shared-Km joint fit (Km = {km:.0f} µM)</text>')
    parts.append(f'<line x1="{lx0:.1f}" y1="{ly1:.1f}" x2="{lx1:.1f}" y2="{ly1:.1f}" stroke="#374151" stroke-width="1.2"/>')
    parts.append(f'<line x1="{lx0:.1f}" y1="{ly0:.1f}" x2="{lx0:.1f}" y2="{ly1:.1f}" stroke="#374151" stroke-width="1.2"/>')
    for frac in (0.0, 0.25, 0.5, 0.75, 1.0):
        s_t = smax * frac
        parts.append(f'<text x="{sx_a(s_t):.1f}" y="{ly1 + 16:.1f}" text-anchor="middle" fill="#6b7280">{s_t:.0f}</text>')
    for frac in (0.0, 0.5, 1.0):
        v_t = vmax_plot * frac
        parts.append(f'<line x1="{lx0:.1f}" y1="{sy_a(v_t):.1f}" x2="{lx1:.1f}" y2="{sy_a(v_t):.1f}" stroke="#f3f4f6"/>')
        parts.append(f'<text x="{lx0 - 6:.1f}" y="{sy_a(v_t) + 4:.1f}" text-anchor="end" fill="#6b7280">{v_t:.2f}</text>')
    parts.append(f'<text x="{(lx0 + lx1) / 2:.1f}" y="{ly1 + 34:.1f}" text-anchor="middle" fill="#374151">[S] (µM)</text>')
    parts.append(f'<text x="18" y="{(ly0 + ly1) / 2:.1f}" text-anchor="middle" fill="#374151" transform="rotate(-90 18 {(ly0 + ly1) / 2:.1f})">Rate v (a.u.)</text>')

    # Km vertical dashed line
    if km <= smax:
        kx = sx_a(km)
        parts.append(f'<line x1="{kx:.1f}" y1="{ly0:.1f}" x2="{kx:.1f}" y2="{ly1:.1f}" stroke="#9ca3af" stroke-dasharray="4,3"/>')
        parts.append(f'<text x="{kx + 5:.1f}" y="{ly0 + 14:.1f}" font-size="10.5" fill="#4b5563">Km</text>')

    for idx, b in enumerate(batches):
        col = colors[idx % len(colors)]
        vm = res["vmax"][b]
        curve = " ".join(
            f"{sx_a(smax * i / 120.0):.1f},{sy_a(vm * (smax * i / 120.0) / (km + smax * i / 120.0)):.1f}"
            for i in range(121)
        )
        parts.append(f'<polyline fill="none" stroke="{col}" stroke-width="2.2" points="{curve}"/>')
        for p in pts:
            if p["batch"] == b:
                parts.append(f'<circle cx="{sx_a(p["S"]):.1f}" cy="{sy_a(p["v"]):.1f}" r="3.8" fill="{col}" stroke="#ffffff" stroke-width="1"/>')
        ly_leg = ly0 + 16 + idx * 17
        parts.append(f'<circle cx="{lx1 - 88:.1f}" cy="{ly_leg - 3:.1f}" r="3.8" fill="{col}"/>')
        parts.append(f'<text x="{lx1 - 80:.1f}" y="{ly_leg:.1f}" font-size="10.5" fill="#374151">{b} (Vmax={vm:.2f})</text>')

    # --- Panel B: Profile-SSR vs Km (x: 468..796, y: 62..278)
    rx0, rx1, ry0, ry1 = 468.0, 796.0, 62.0, 278.0
    k_lo = max(1e-6, ci_lo * 0.65)
    k_hi = ci_hi * 1.45
    ks = [k_lo + (k_hi - k_lo) * i / 120.0 for i in range(121)]
    ssrs = [ssr_at_km(k, pts, batches)[0] / max(1e-12, ssr_min) for k in ks]
    thr_ratio = ssr_thr / max(1e-12, ssr_min)
    ymax_r = max(thr_ratio * 1.35, min(max(ssrs), thr_ratio * 2.2))

    def sx_b(k: float) -> float:
        return rx0 + (k - k_lo) / max(1e-9, k_hi - k_lo) * (rx1 - rx0)

    def sy_b(r_val: float) -> float:
        clamped = min(ymax_r, max(0.95, r_val))
        return ry1 - (clamped - 0.95) / max(1e-9, ymax_r - 0.95) * (ry1 - ry0)

    parts.append(f'<text x="{rx0:.1f}" y="50" font-size="12" font-weight="bold" fill="#374151">B. Profile-SSR 95% CI [{ci_lo:.0f}, {ci_hi:.0f}] µM</text>')
    # Shaded 95% CI region
    parts.append(f'<rect x="{sx_b(ci_lo):.1f}" y="{ry0:.1f}" width="{sx_b(ci_hi) - sx_b(ci_lo):.1f}" height="{ry1 - ry0:.1f}" fill="#dbeafe" opacity="0.65"/>')
    # Threshold line
    y_thr = sy_b(thr_ratio)
    parts.append(f'<line x1="{rx0:.1f}" y1="{y_thr:.1f}" x2="{rx1:.1f}" y2="{y_thr:.1f}" stroke="#dc2626" stroke-dasharray="4,3"/>')
    parts.append(f'<text x="{rx1 - 4:.1f}" y="{y_thr - 5:.1f}" text-anchor="end" font-size="10" fill="#b91c1c">95% F-threshold ({thr_ratio:.2f}x)</text>')

    parts.append(f'<line x1="{rx0:.1f}" y1="{ry1:.1f}" x2="{rx1:.1f}" y2="{ry1:.1f}" stroke="#374151" stroke-width="1.2"/>')
    parts.append(f'<line x1="{rx0:.1f}" y1="{ry0:.1f}" x2="{rx0:.1f}" y2="{ry1:.1f}" stroke="#374151" stroke-width="1.2"/>')
    for frac in (0.0, 0.33, 0.67, 1.0):
        kt = k_lo + (k_hi - k_lo) * frac
        parts.append(f'<text x="{sx_b(kt):.1f}" y="{ry1 + 16:.1f}" text-anchor="middle" fill="#6b7280">{kt:.0f}</text>')
    parts.append(f'<text x="{(rx0 + rx1) / 2:.1f}" y="{ry1 + 34:.1f}" text-anchor="middle" fill="#374151">Candidate Km (µM)</text>')
    parts.append(f'<text x="430" y="{(ry0 + ry1) / 2:.1f}" text-anchor="middle" fill="#374151" transform="rotate(-90 430 {(ry0 + ry1) / 2:.1f})">SSR(Km) / SSR_min</text>')

    pts_b = " ".join(f"{sx_b(k):.1f},{sy_b(r_v):.1f}" for k, r_v in zip(ks, ssrs))
    parts.append(f'<polyline fill="none" stroke="#1d4ed8" stroke-width="2.3" points="{pts_b}"/>')
    parts.append(f'<circle cx="{sx_b(km):.1f}" cy="{sy_b(1.0):.1f}" r="4.2" fill="#dc2626" stroke="#ffffff" stroke-width="1.2"/>')

    parts.append(
        f'<text x="22" y="{h - 12}" font-size="10.5" fill="#6b7280">'
        f'Generated offline by enzfit (standard library only · variable-projection exact Vmax profiling)</text>'
    )
    parts.append("</svg>\n")
    return "\n".join(parts)


def write_mm_svg(pts: list[dict[str, Any]], res: dict[str, Any], out_path: str | Path, **kwargs: Any) -> Path:
    p = Path(out_path)
    p.parent.mkdir(parents=True, exist_ok=True)
    p.write_text(render_mm_svg(pts, res, **kwargs), encoding="utf-8")
    return p
