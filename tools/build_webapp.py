#!/usr/bin/env python3
"""Build the zero-backend Pyodide WASM browser app (Mode A) + standalone HTML sample (Mode B) for enzfit."""
from __future__ import annotations

import argparse
import json
import shutil
import sys
from pathlib import Path

REPO = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO))

from enzfit.mm import fit_mm, parse_mm
from enzfit.plot import render_mm_svg


def build(out_dir: Path) -> None:
    out_dir.mkdir(parents=True, exist_ok=True)
    pkg_files = {p.name: p.read_text(encoding="utf-8") for p in sorted((REPO / "enzfit").glob("*.py"))}
    sample_ok = (REPO / "examples/demo/two_batch_rates.tsv").read_text(encoding="utf-8")
    sample_unid = (
        "# Linear sub-Km regime ([S] << Km): point Km is unidentifiable -> gate refuses to fabricate\n"
        "prep_A\t5\t0.010\nprep_A\t10\t0.020\nprep_A\t20\t0.039\nprep_A\t40\t0.078\nprep_A\t60\t0.116\n"
    )
    sample_rej = (
        "# Two enzyme variants with genuinely different Km (120 uM vs 1400 uM) -> shared-Km F-test rejects\n"
        "WT\t30\t0.20\nWT\t120\t0.50\nWT\t400\t0.77\nWT\t1200\t0.91\n"
        "Mut\t100\t0.07\nMut\t400\t0.22\nMut\t1400\t0.50\nMut\t3500\t0.71\n"
    )

    pts = parse_mm(sample_ok.splitlines())
    res = fit_mm(pts)
    svg0 = render_mm_svg(pts, res)

    rep_src = REPO / "examples/demo/two_batch_report.html"
    if rep_src.is_file():
        shutil.copy2(rep_src, out_dir / "two_batch_report.html")

    vfs_json = json.dumps(pkg_files).replace("</", r"<\/")
    presets_json = json.dumps({"ok": sample_ok, "unid": sample_unid, "rej": sample_rej}).replace("</", r"<\/")
    init_json = json.dumps({"points": pts, "result": res, "svg": svg0}, separators=(",", ":")).replace("</", r"<\/")

    html = f"""<!doctype html>
<html lang="en">
<head>
<meta charset="utf-8">
<meta name="viewport" content="width=device-width,initial-scale=1">
<title>enzfit — Zero-Install Browser Kinetics &amp; Assay Gate Workbench</title>
<style>
  *{{box-sizing:border-box;margin:0;padding:0}}
  body{{background:#f1f5f9;color:#0f172a;font-family:-apple-system,BlinkMacSystemFont,"Segoe UI",Roboto,"Hiragino Sans","Noto Sans JP",sans-serif;padding:20px}}
  .wrap{{max-width:1140px;margin:0 auto}}
  .hdr{{background:#0f172a;color:#f8fafc;padding:18px 22px;border-radius:12px;display:flex;align-items:center;justify-content:space-between;flex-wrap:wrap;gap:12px;margin-bottom:16px}}
  .hdr h1{{font-size:18px;font-weight:700}}
  .sub{{font-size:12.5px;color:#94a3b8;margin-top:4px}}
  .pill{{font-size:11.5px;padding:4px 10px;border-radius:999px;background:#1e293b;border:1px solid #334155;color:#38bdf8;font-family:monospace}}
  .pill.ready{{color:#4ade80;border-color:#166534;background:rgba(22,101,52,0.25)}}
  .btn{{border:1px solid #475569;background:#1e293b;color:#e2e8f0;padding:7px 13px;border-radius:7px;font-size:12.5px;cursor:pointer;font-weight:600;text-decoration:none}}
  .btn.pri{{background:#2563eb;border-color:#3b82f6;color:#fff}}
  .btn.act{{background:#2563eb;border-color:#3b82f6;color:#fff}}
  .panel{{background:#fff;border:1px solid #cbd5e1;border-radius:12px;padding:18px;margin-bottom:16px}}
  textarea{{width:100%;height:140px;padding:10px;border:1px solid #cbd5e1;border-radius:8px;font-family:"SF Mono",Menlo,Consolas,monospace;font-size:12.5px;margin-bottom:10px}}
  .grid{{display:grid;grid-template-columns:repeat(auto-fit,minmax(195px,1fr));gap:12px;margin-bottom:14px}}
  .card{{background:#f8fafc;border:1px solid #e2e8f0;border-radius:9px;padding:12px 14px}}
  .lbl{{font-size:11.5px;color:#64748b;font-weight:600;margin-bottom:4px}}
  .val{{font-size:16px;font-weight:700;font-family:"SF Mono",Menlo,Consolas,monospace}}
  .gate-ok{{background:#dcfce7;color:#166534;border:1px solid #86efac;padding:10px 14px;border-radius:8px;font-weight:700;font-size:13.5px;margin-bottom:12px}}
  .gate-bad{{background:#fef3c7;color:#92400e;border:1px solid #fcd34d;padding:10px 14px;border-radius:8px;font-weight:700;font-size:13.5px;margin-bottom:12px}}
  table{{width:100%;border-collapse:collapse;font-size:12.5px;font-family:"SF Mono",Menlo,Consolas,monospace}}
  th,td{{padding:6px 10px;border-bottom:1px solid #e2e8f0;text-align:left}}
  th{{background:#f8fafc;font-family:sans-serif}}
</style>
</head>
<body>
<div class="wrap">
  <div class="hdr">
    <div>
      <h1 data-en="enzfit — Browser Kinetics Workbench (Mode A: Live WASM · Mode B: Offline HTML)" data-ja="enzfit — 酵素速度論ブラウザ解析台（モードA: ローカルWASM実行 · モードB: 単一HTML出力）">enzfit — Browser Kinetics Workbench (Mode A: Live WASM · Mode B: Offline HTML)</h1>
      <div class="sub" data-en="Variable-projection joint Michaelis-Menten + exact profile-SSR 95% CI in 100% pure Python stdlib." data-ja="初期値不要の変数射影ミカエリス・メンテン共同フィット＆厳密プロファイル95%信頼区間（完全ローカル実行）。">Variable-projection joint Michaelis-Menten + exact profile-SSR 95% CI in 100% pure Python stdlib.</div>
    </div>
    <div style="display:flex;gap:8px;align-items:center;flex-wrap:wrap">
      <span class="pill" id="wasm-pill" data-en="⚡ Instant Demo Active (Loading WASM...)" data-ja="⚡ 即時デモ表示中（WASM読込中...）">⚡ Instant Demo Active (Loading WASM...)</span>
      <button class="btn pri" onclick="exportHtml()" data-en="⬇ Export Offline HTML (Mode B)" data-ja="⬇ 単一HTMLレポート保存（モードB）">⬇ Export Offline HTML (Mode B)</button>
      <a class="btn" href="https://github.com/polyketide/enzfit" target="_blank" rel="noopener">GitHub</a>
      <button class="btn act" id="b-en" onclick="setLang('en')">EN</button>
      <button class="btn" id="b-ja" onclick="setLang('ja')">日本語</button>
    </div>
  </div>

  <div class="panel">
    <div style="display:flex;gap:8px;flex-wrap:wrap;margin-bottom:10px">
      <button class="btn" onclick="loadPreset('ok')" data-en="Preset 1: Two-Batch Identified Fit" data-ja="例1: 2バッチ共通Km同定成功">Preset 1: Two-Batch Identified Fit</button>
      <button class="btn" onclick="loadPreset('unid')" data-en="Preset 2: Sub-Km Unidentified Gate" data-ja="例2: 未飽和データ（Km非同定ゲート発動）">Preset 2: Sub-Km Unidentified Gate</button>
      <button class="btn" onclick="loadPreset('rej')" data-en="Preset 3: Shared-Km F-Test Rejection" data-ja="例3: 異種Km混在（F検定による棄却）">Preset 3: Shared-Km F-Test Rejection</button>
    </div>
    <textarea id="tsv-in">{sample_ok}</textarea>
    <button class="btn pri" onclick="runFit()" data-en="▶ Fit Joint Michaelis-Menten" data-ja="▶ ミカエリス・メンテン共同フィット実行">▶ Fit Joint Michaelis-Menten</button>
  </div>

  <div class="panel">
    <div id="gate-box"></div>
    <div class="grid" id="cards"></div>
    <div id="svg-box" style="margin:12px 0;overflow-x:auto"></div>
    <table id="tbl"></table>
  </div>
</div>

<script>
const VFS = {vfs_json};
const PRESETS = {presets_json};
let STATE = {init_json};
let LANG = 'en';
let pyReady = null;

function setLang(l){{
  LANG = l;
  document.getElementById('b-en').classList.toggle('act', l==='en');
  document.getElementById('b-ja').classList.toggle('act', l==='ja');
  document.querySelectorAll('[data-en]').forEach(el=>{{ el.textContent = el.getAttribute('data-'+l); }});
  render();
}}
function render(){{
  const R = STATE.result, pts = STATE.points;
  const gb = document.getElementById('gate-box');
  const rej = (R.flags||[]).some(f=>f.includes('SHARED-Km')) || (R.shared_km_F && R.shared_km_F[3] < 0.05);
  if(!R.identified){{
    gb.innerHTML = '<div class="gate-bad">⚠ '+(LANG==='en'?'GATE REFUSED: Km NOT IDENTIFIED — 95% profile-SSR interval stays open at upper bracket; point Km withheld.':'ゲート拒否: Km 非同定 — 95%プロファイル区間の上限が開放のため点推定値の捏造を拒否し下限値のみ報告します。')+'</div>';
  }} else if(rej){{
    gb.innerHTML = '<div class="gate-bad">⚠ '+(LANG==='en'?'GATE WARNING: SHARED-Km REJECTED by extra-sum-of-squares F-test (p = '+(R.shared_km_F?R.shared_km_F[3]:0).toExponential(2)+')':'ゲート警告: バッチ間共通 Km 仮説が F 検定で棄却されました (p = '+(R.shared_km_F?R.shared_km_F[3]:0).toExponential(2)+')')+'</div>';
  }} else {{
    gb.innerHTML = '<div class="gate-ok">✓ '+(LANG==='en'?'ALL GATES PASSED: Shared Km identified with bounded 95% profile-SSR confidence interval.':'全品質ゲート通過: 共通 Km および非対称 95% プロファイル信頼区間が確定しました。')+'</div>';
  }}
  const ciTxt = R.ci ? ('['+(R.ci[0]?R.ci[0].toFixed(1):'open')+', '+(isFinite(R.ci[1])?R.ci[1].toFixed(1):'∞')+'] µM') : '—';
  const vmTxt = Object.entries(R.vmax||{{}}).map(([k,v])=>k+': '+v.toFixed(3)).join(' · ');
  const fTxt = R.shared_km_F ? ('F='+R.shared_km_F[0].toFixed(2)+' (p='+R.shared_km_F[3].toFixed(3)+')') : '—';
  const items = [
    [LANG==='en'?'Fitted Km':'推定 Km', R.identified ? R.km.toFixed(1)+' µM' : ('>= '+(R.ci&&R.ci[0]?R.ci[0].toFixed(1):'?')+' µM (open)')],
    [LANG==='en'?'95% Profile-SSR CI':'95% プロファイル区間', ciTxt],
    [LANG==='en'?'Batch Vmax':'バッチ別 Vmax', vmTxt||'—'],
    [LANG==='en'?'Shared-Km F-Test':'共通 Km F検定', fTxt]
  ];
  document.getElementById('cards').innerHTML = items.map(x=>'<div class="card"><div class="lbl">'+x[0]+'</div><div class="val">'+x[1]+'</div></div>').join('');
  document.getElementById('svg-box').innerHTML = STATE.svg || '';
  const hdr = LANG==='en'?['Batch','[S] (µM)','Measured v','Fitted v','Residual']:['バッチ','[S] (µM)','実測 v','理論 v','残差'];
  document.getElementById('tbl').innerHTML = '<thead><tr>'+hdr.map(h=>'<th>'+h+'</th>').join('')+'</tr></thead><tbody>'+pts.map(p=>{{
    const vm=(R.vmax||{{}})[p.batch]||0, fv=R.km?(vm*p.S/(R.km+p.S)):0, rs=p.v-fv;
    return `<tr><td>${{p.batch}}</td><td>${{p.S}}</td><td>${{p.v.toFixed(4)}}</td><td>${{fv.toFixed(4)}}</td><td>${{(rs>=0?'+':'')+rs.toFixed(4)}}</td></tr>`;
  }}).join('')+'</tbody>';
}}
async function ensurePy(){{
  if(pyReady) return pyReady;
  pyReady = (async()=>{{
    const s = document.createElement('script');
    s.src = 'https://cdn.jsdelivr.net/pyodide/v0.26.4/full/pyodide.js';
    document.head.appendChild(s);
    await new Promise((r,j)=>{{ s.onload=r; s.onerror=j; }});
    const py = await loadPyodide();
    py.FS.mkdirTree('/app/enzfit');
    for(const [k,v] of Object.entries(VFS)) py.FS.writeFile('/app/enzfit/'+k, v);
    await py.runPythonAsync("import sys; sys.path.insert(0,'/app'); import enzfit");
    const pill = document.getElementById('wasm-pill');
    pill.classList.add('ready');
    pill.setAttribute('data-en','🟢 Local Python 3.12 WASM Ready (0 bytes uploaded)');
    pill.setAttribute('data-ja','🟢 ローカル Python WASM 稼働中（外部送信ゼロ）');
    pill.textContent = pill.getAttribute('data-'+LANG);
    return py;
  }})();
  return pyReady;
}}
function loadPreset(k){{ document.getElementById('tsv-in').value = PRESETS[k]; runFit(); }}
async function runFit(){{
  const py = await ensurePy();
  py.globals.set('_raw_tsv', document.getElementById('tsv-in').value);
  const out = await py.runPythonAsync(`
import json
from enzfit.mm import parse_mm, fit_mm
from enzfit.plot import render_mm_svg
pts = parse_mm(_raw_tsv.splitlines())
res = fit_mm(pts)
svg = render_mm_svg(pts, res) if res.get("identified") else ""
json.dumps({{"points": pts, "result": res, "svg": svg}})
`);
  STATE = JSON.parse(out);
  render();
}}
async function exportHtml(){{
  const py = await ensurePy();
  py.globals.set('_st_json', JSON.stringify(STATE));
  const htmlStr = await py.runPythonAsync("import json; from enzfit.html_report import render_mm_html; d=json.loads(_st_json); render_mm_html(d['points'], d['result'])");
  const a = document.createElement('a');
  a.href = URL.createObjectURL(new Blob([htmlStr], {{type:'text/html'}}));
  a.download = 'enzfit_report.html'; a.click();
}}
render();
setTimeout(()=>{{ ensurePy().catch(()=>{{}}); }}, 150);
</script>
</body>
</html>"""
    (out_dir / "index.html").write_text(html, encoding="utf-8")


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--out", type=Path, default=Path("./site"))
    args = ap.parse_args()
    build(args.out)
    print(f"Built enzfit webapp at {args.out}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
