"""Zero-CDN offline single-file HTML report (Mode B) for enzfit (EN / 日本語 switchable)."""
from __future__ import annotations

import json
from pathlib import Path
from typing import Any

from .plot import render_mm_svg


def render_mm_html(pts: list[dict[str, Any]], res: dict[str, Any]) -> str:
    """Render a self-contained single-file interactive Michaelis-Menten & gate report."""
    svg_html = render_mm_svg(pts, res) if res.get("identified") else ""
    payload = json.dumps({"points": pts, "result": res}, separators=(",", ":")).replace("</", r"<\/")
    return f"""<!doctype html>
<html lang="en">
<head>
<meta charset="utf-8">
<meta name="viewport" content="width=device-width,initial-scale=1">
<title>enzfit — Joint Michaelis-Menten &amp; Profile-SSR 95% CI Report</title>
<style>
  *{{box-sizing:border-box;margin:0;padding:0}}
  body{{background:#f8fafc;color:#0f172a;font-family:-apple-system,BlinkMacSystemFont,"Segoe UI",Roboto,"Hiragino Sans","Noto Sans JP",sans-serif;padding:24px}}
  .wrap{{max-width:1060px;margin:0 auto}}
  .hdr{{background:#0f172a;color:#f8fafc;padding:16px 22px;border-radius:12px;display:flex;align-items:center;justify-content:space-between;flex-wrap:wrap;gap:12px;margin-bottom:18px}}
  .hdr h1{{font-size:17px;font-weight:700}}
  .btn{{border:1px solid #475569;background:#1e293b;color:#e2e8f0;padding:6px 12px;border-radius:7px;font-size:12px;cursor:pointer;text-decoration:none;font-weight:600}}
  .btn.act{{background:#2563eb;border-color:#3b82f6;color:#fff}}
  .grid{{display:grid;grid-template-columns:repeat(auto-fit,minmax(190px,1fr));gap:12px;margin-bottom:16px}}
  .card{{background:#fff;border:1px solid #e2e8f0;border-radius:10px;padding:14px 16px}}
  .lbl{{font-size:11.5px;color:#64748b;font-weight:600;margin-bottom:4px}}
  .val{{font-size:19px;font-weight:700;font-family:"SF Mono",Menlo,Consolas,monospace}}
  .panel{{background:#fff;border:1px solid #e2e8f0;border-radius:10px;padding:18px;margin-bottom:16px}}
  .gate-ok{{background:#dcfce7;color:#166534;border:1px solid #86efac;padding:10px 14px;border-radius:8px;font-weight:700;font-size:13.5px;margin-bottom:14px}}
  .gate-bad{{background:#fef3c7;color:#92400e;border:1px solid #fcd34d;padding:10px 14px;border-radius:8px;font-weight:700;font-size:13.5px;margin-bottom:14px}}
  table{{width:100%;border-collapse:collapse;font-size:13px;font-family:"SF Mono",Menlo,Consolas,monospace}}
  th,td{{padding:7px 10px;border-bottom:1px solid #e2e8f0;text-align:left}}
  th{{background:#f1f5f9;font-family:sans-serif;font-weight:700}}
  tr:hover{{background:#eff6ff}}
</style>
</head>
<body>
<div class="wrap">
  <div class="hdr">
    <div>
      <h1 data-en="enzfit — Variable-Projection Michaelis-Menten &amp; Profile-SSR Report" data-ja="enzfit — 変数射影ミカエリス・メンテン共同フィット＆プロファイル信頼区間レポート">enzfit — Variable-Projection Michaelis-Menten &amp; Profile-SSR Report</h1>
      <div style="font-size:12px;color:#94a3b8;margin-top:3px" data-en="100% Standalone HTML (Zero Network · Pure Python Stdlib Math)" data-ja="完全スタンドアロンHTML（通信ゼロ・標準ライブラリ厳密統計）">100% Standalone HTML (Zero Network · Pure Python Stdlib Math)</div>
    </div>
    <div style="display:flex;gap:8px">
      <a class="btn" href="https://polyketide.github.io/enzfit/" target="_blank" rel="noopener" data-en="🌐 Open Live Web App" data-ja="🌐 ブラウザ版を開く">🌐 Open Live Web App</a>
      <button class="btn" onclick="dlJson()">⬇ JSON</button>
      <button class="btn act" id="b-en" onclick="setLang('en')">EN</button>
      <button class="btn" id="b-ja" onclick="setLang('ja')">日本語</button>
    </div>
  </div>
  <div id="gate-banner"></div>
  <div class="grid" id="cards"></div>
  <div class="panel" id="fig-panel">{svg_html}</div>
  <div class="panel">
    <div style="font-weight:700;margin-bottom:10px" data-en="Observations &amp; Fitted Residuals" data-ja="実測データおよびフィット残差一覧">Observations &amp; Fitted Residuals</div>
    <table id="tbl"></table>
  </div>
</div>
<script>
const D = {payload};
let LANG = 'en';
function setLang(l){{
  LANG = l;
  document.getElementById('b-en').classList.toggle('act', l==='en');
  document.getElementById('b-ja').classList.toggle('act', l==='ja');
  document.querySelectorAll('[data-en]').forEach(el=>{{ el.textContent = el.getAttribute('data-'+l); }});
  render();
}}
function render(){{
  const R = D.result;
  const gb = document.getElementById('gate-banner');
  const sharedRej = (R.flags||[]).some(f=>f.includes('SHARED-Km')) || (R.shared_km_F && R.shared_km_F[3] < 0.05);
  if(!R.identified){{
    gb.innerHTML = '<div class="gate-bad">⚠ '+(LANG==='en'?'GATE REFUSED: Km NOT IDENTIFIED (95% profile-SSR interval open on high end; reporting valid lower bound only)':'ゲート拒否: Km 非同定（基質濃度が飽和域に達しておらず95%プロファイル区間が開放；有効下限値のみ報告）')+'</div>';
    document.getElementById('fig-panel').style.display = 'none';
  }} else if(sharedRej){{
    gb.innerHTML = '<div class="gate-bad">⚠ '+(LANG==='en'?'GATE WARNING: SHARED-Km REJECTED by extra-sum-of-squares F-test (p = '+(R.shared_km_F?R.shared_km_F[3]:0).toExponential(2)+')':'ゲート警告: バッチ間共通 Km 仮説が F 検定により棄却されました (p = '+(R.shared_km_F?R.shared_km_F[3]:0).toExponential(2)+')')+'</div>';
  }} else {{
    gb.innerHTML = '<div class="gate-ok">✓ '+(LANG==='en'?'ALL GATES PASSED: Shared Km identified with bounded asymmetric 95% profile-SSR interval':'全品質ゲート通過: 共通 Km 同定完了・非対称 95% プロファイル信頼区間確定')+'</div>';
  }}
  const ciTxt = R.ci ? ('['+(R.ci[0]?R.ci[0].toFixed(1):'open')+', '+(isFinite(R.ci[1])?R.ci[1].toFixed(1):'∞')+']') : '—';
  const vmaxTxt = Object.entries(R.vmax||{{}}).map(([k,v])=>k+': '+v.toFixed(3)).join(' · ');
  const fTxt = R.shared_km_F ? ('F='+R.shared_km_F[0].toFixed(2)+' (p='+R.shared_km_F[3].toFixed(3)+')') : (LANG==='en'?'Single batch':'単一バッチ');
  const items = [
    [LANG==='en'?'Fitted Km':'推定 Km', R.identified ? R.km.toFixed(1)+' µM' : ('>= '+(R.ci&&R.ci[0]?R.ci[0].toFixed(1):'?')+' µM (open)')],
    [LANG==='en'?'95% Profile-SSR CI':'95% プロファイル信頼区間', ciTxt+' µM'],
    [LANG==='en'?'Per-Batch Vmax':'バッチ別 Vmax', vmaxTxt||'—'],
    [LANG==='en'?'Shared-Km F-Test':'バッチ間共通 Km 検定', fTxt]
  ];
  document.getElementById('cards').innerHTML = items.map(x=>'<div class="card"><div class="lbl">'+x[0]+'</div><div class="val" style="font-size:15.5px">'+x[1]+'</div></div>').join('');
  const hdr = LANG==='en' ? ['Batch','[S] (µM)','Measured v','Fitted v','Residual'] : ['バッチ','[S] (µM)','実測速度 v','理論速度 v','残差'];
  const rows = D.points.map(p=>{{
    const vm = (R.vmax||{{}})[p.batch]||0;
    const fit = R.km ? (vm * p.S / (R.km + p.S)) : 0;
    const res = p.v - fit;
    return `<tr><td>${{p.batch}}</td><td>${{p.S}}</td><td>${{p.v.toFixed(4)}}</td><td>${{fit.toFixed(4)}}</td><td>${{(res>=0?'+':'')+res.toFixed(4)}}</td></tr>`;
  }}).join('');
  document.getElementById('tbl').innerHTML = '<thead><tr>'+hdr.map(h=>'<th>'+h+'</th>').join('')+'</tr></thead><tbody>'+rows+'</tbody>';
}}
function dlJson(){{
  const a = document.createElement('a');
  a.href = URL.createObjectURL(new Blob([JSON.stringify(D,null,2)], {{type:'application/json'}}));
  a.download = 'enzfit_result.json'; a.click();
}}
render();
</script>
</body>
</html>"""


def write_mm_html(pts: list[dict[str, Any]], res: dict[str, Any], out_path: str | Path) -> Path:
    p = Path(out_path)
    p.parent.mkdir(parents=True, exist_ok=True)
    p.write_text(render_mm_html(pts, res), encoding="utf-8")
    return p
