"""CLI entry point for enzfit."""
from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

from .mm import fit_mm, mm_selftest, parse_mm, report_mm
from .html_report import write_mm_html
from .plot import write_mm_svg


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(prog="enzfit", description="Zero-dependency enzyme kinetics & biochemical assay toolkit.")
    sub = ap.add_subparsers(dest="cmd")

    sub.add_parser("selftest", help="Run built-in kinetics and mutation-tested gate checks.")

    p_fit = sub.add_parser("fit", help="Fit joint Michaelis-Menten curve from whitespace-separated table.")
    p_fit.add_argument("file", nargs="?", help="Input file (reads stdin if omitted).")
    p_fit.add_argument("--json", action="store_true", dest="as_json", help="Emit JSON output.")
    p_fit.add_argument("--svg", help="Optional path to write a dual-panel SVG figure.")
    p_fit.add_argument("--html", help="Optional path to write a standalone interactive HTML report.")

    args = ap.parse_args(argv)
    if args.cmd == "selftest":
        return mm_selftest()
    if args.cmd == "fit":
        lines = Path(args.file).read_text(encoding="utf-8").splitlines() if args.file else sys.stdin.read().splitlines()
        try:
            pts = parse_mm(lines)
        except ValueError as exc:
            print(f"ERROR: {exc}", file=sys.stderr)
            return 2
        res = fit_mm(pts)
        if args.svg and res.get("identified"):
            write_mm_svg(pts, res, args.svg)
        if args.html:
            write_mm_html(pts, res, args.html)
        print(json.dumps(res, indent=2) if args.as_json else report_mm(res))
        return 0
    ap.print_help()
    return 0


if __name__ == "__main__":
    sys.exit(main())
