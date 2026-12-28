#!/usr/bin/env python3
"""Build self-contained, zero-CDN Option 1 Live Evidence HTML5 Dashboard.

Reads the already-verified JSON bundle:
  <HOME>/protein-design/peptide_tag/results/option1/dashboard_bundle_2026-12-14.json
and emits:
  <HOME>/protein-design/peptide_tag/reports/peptide_tag_option1_live_evidence_dashboard.html
"""

from __future__ import annotations

import argparse
import json
import math
from pathlib import Path
from typing import Any


ROOT = Path("<HOME>/protein-design/peptide_tag")
DEFAULT_BUNDLE = ROOT / "results/option1/dashboard_bundle_2026-12-14.json"
DEFAULT_OUT = ROOT / "reports/peptide_tag_option1_live_evidence_dashboard.html"


def _verify_no_nan_inf(obj: Any, path: str = "root") -> None:
    if isinstance(obj, float):
        if not math.isfinite(obj):
            raise ValueError(f"Non-finite float at {path}: {obj}")
    elif isinstance(obj, dict):
        for k, v in obj.items():
            _verify_no_nan_inf(v, f"{path}.{k}")
    elif isinstance(obj, list):
        for i, v in enumerate(obj):
            _verify_no_nan_inf(v, f"{path}[{i}]")


HTML_TEMPLATE = r"""<!DOCTYPE html>
<html lang="en">
<head>
<meta charset="utf-8">
<meta name="viewport" content="width=device-width, initial-scale=1.0">
<title>peptide_tag · Option 1 Live Evidence Dashboard</title>
<style>
:root {
  --bg: #f8fafc; --surface: #ffffff; --subtle: #f1f5f9;
  --ink: #0f172a; --muted: #475569; --line: #cbd5e1; --line-soft: #e2e8f0;
  --teal: #0d9488; --teal-bg: #f0fdfa; --coral: #e14b32; --coral-bg: #fef2f2;
  --amber: #d97706; --amber-bg: #fffbeb; --slate: #64748b; --violet: #7c3aed; --cyan: #0891b2;
  --blue: #2563eb; --magenta: #c026d3; --green: #16a34a;
  --shadow: 0 2px 12px rgba(15, 23, 42, 0.06);
}
html[data-theme="dark"] {
  --bg: #0f172a; --surface: #1e293b; --subtle: #283548;
  --ink: #f1f5f9; --muted: #94a3b8; --line: #334155; --line-soft: #293548;
  --teal: #2dd4bf; --teal-bg: #132a28; --coral: #fb7185; --coral-bg: #2e1920;
  --amber: #fbbf24; --amber-bg: #2d2212; --violet: #a78bfa; --cyan: #22d3ee;
  --blue: #60a5fa; --magenta: #e879f9; --green: #4ade80;
  --shadow: 0 4px 16px rgba(0, 0, 0, 0.4);
}
@media (prefers-color-scheme: dark) {
  html:not([data-theme="light"]) {
    --bg: #0f172a; --surface: #1e293b; --subtle: #283548;
    --ink: #f1f5f9; --muted: #94a3b8; --line: #334155; --line-soft: #293548;
    --teal: #2dd4bf; --teal-bg: #132a28; --coral: #fb7185; --coral-bg: #2e1920;
    --amber: #fbbf24; --amber-bg: #2d2212; --violet: #a78bfa; --cyan: #22d3ee;
    --blue: #60a5fa; --magenta: #e879f9; --green: #4ade80;
    --shadow: 0 4px 16px rgba(0, 0, 0, 0.4);
  }
}
* { box-sizing: border-box; }
body { margin: 0; background: var(--bg); color: var(--ink); font-family: -apple-system, BlinkMacSystemFont, "Segoe UI", Roboto, sans-serif; line-height: 1.5; }
.wrap { max-width: 1340px; margin: 0 auto; padding: 16px 18px 64px; }
h1, h2, h3, h4 { font-family: Georgia, "Times New Roman", serif; margin: 0 0 6px; letter-spacing: -0.01em; }
.mono { font-family: "SF Mono", Menlo, Consolas, monospace; font-variant-numeric: tabular-nums; }
.small { font-size: 12.5px; }
.xs { font-size: 11.5px; }
.muted { color: var(--muted); }
.fw7 { font-weight: 700; }
.topbar { display: flex; flex-wrap: wrap; justify-content: space-between; align-items: center; gap: 10px; padding: 10px 14px; background: var(--surface); border: 1px solid var(--line-soft); border-radius: 12px; margin-bottom: 12px; box-shadow: var(--shadow); }
.live-pill { display: inline-flex; align-items: center; gap: 7px; padding: 5px 11px; border-radius: 999px; background: var(--teal-bg); color: var(--teal); font-size: 12px; font-weight: 600; border: 1px solid rgba(13,148,136,0.28); }
.pulse { width: 8px; height: 8px; border-radius: 50%; background: var(--teal); }
.nav-tabs { display: flex; flex-wrap: wrap; gap: 8px; margin-bottom: 14px; }
.tab-btn { cursor: pointer; padding: 9px 15px; border-radius: 10px; border: 1px solid var(--line); background: var(--surface); color: var(--ink); font-weight: 600; font-size: 13px; transition: all 0.15s; }
.tab-btn.active { background: var(--teal); color: #fff; border-color: var(--teal); }
.btn-ghost { cursor: pointer; padding: 6px 12px; border-radius: 8px; border: 1px solid var(--line); background: var(--subtle); color: var(--ink); font-size: 12px; font-weight: 600; }
.panel { display: none; }
.panel.active { display: block; }
.card { background: var(--surface); border: 1px solid var(--line-soft); border-radius: 14px; padding: 16px; box-shadow: var(--shadow); margin-bottom: 14px; }
.hero { background: linear-gradient(135deg, var(--surface) 0%, var(--teal-bg) 100%); border: 1px solid var(--line-soft); padding: 14px 18px; }
.kpi-grid { display: grid; grid-template-columns: repeat(auto-fit, minmax(230px, 1fr)); gap: 10px; margin-top: 10px; }
.kpi { background: var(--surface); border: 1px solid var(--line-soft); border-radius: 11px; padding: 11px 13px; }
.kpi-val { font-size: 20px; font-weight: 800; color: var(--teal); margin: 2px 0; }
.viewer-grid { display: grid; grid-template-columns: repeat(auto-fit, minmax(560px, 1fr)); gap: 14px; }
.preset-bar { display: flex; flex-wrap: wrap; gap: 7px; align-items: center; margin-top: 8px; }
.btn-xs { cursor: pointer; padding: 5px 9px; border-radius: 7px; border: 1px solid var(--line); background: var(--subtle); color: var(--ink); font-size: 11.5px; font-weight: 600; }
.btn-xs:hover { border-color: var(--teal); }
.btn-xs.active { background: var(--teal); color: #fff; border-color: var(--teal); }
.btn-xs.play-on { background: var(--coral); color: #fff; border-color: var(--coral); }
.select-in { padding: 5px 9px; border-radius: 8px; border: 1px solid var(--line); background: var(--surface); color: var(--ink); font-size: 12px; font-weight: 600; max-width: 100%; }
.viewer-toolbar { display: flex; flex-wrap: wrap; gap: 6px; margin: 8px 0; align-items: center; }
.sep { width: 1px; height: 18px; background: var(--line); margin: 0 2px; }
.canvas-wrap { width: 100%; height: 350px; border-radius: 10px; overflow: hidden; border: 1px solid var(--line-soft); background: var(--subtle); position: relative; }
canvas { width: 100%; height: 100%; display: block; cursor: grab; }
canvas:active { cursor: grabbing; }
.scrubber-row { display: flex; align-items: center; gap: 10px; margin: 9px 0 6px; flex-wrap: wrap; }
.scrubber-row input[type=range] { flex: 1 1 180px; accent-color: var(--teal); cursor: pointer; }
.metric-strip { display: flex; flex-wrap: wrap; gap: 6px; margin: 6px 0 8px; }
.mpill { display: inline-flex; align-items: center; gap: 4px; padding: 3px 8px; border-radius: 7px; background: var(--subtle); border: 1px solid var(--line-soft); font-size: 11.5px; }
.mpill .k { color: var(--muted); font-weight: 600; }
.mpill .v { font-weight: 700; color: var(--ink); }
.svg-wrap { width: 100%; border-radius: 10px; border: 1px solid var(--line-soft); background: var(--surface); padding: 6px; }
.svg-grid { display: grid; grid-template-columns: repeat(auto-fit, minmax(560px, 1fr)); gap: 14px; }
.legend-strip { display: flex; flex-wrap: wrap; gap: 11px; font-size: 11.5px; color: var(--muted); margin-top: 7px; }
.dot { display: inline-block; width: 9px; height: 9px; border-radius: 50%; margin-right: 4px; vertical-align: middle; }
.tbl-wrap { overflow-x: auto; max-height: 520px; border: 1px solid var(--line-soft); border-radius: 10px; }
table { width: 100%; border-collapse: collapse; font-size: 11.8px; }
th, td { padding: 7px 8px; border-bottom: 1px solid var(--line-soft); text-align: left; white-space: nowrap; }
th { background: var(--subtle); font-weight: 700; position: sticky; top: 0; z-index: 2; }
tr.spotlight { background: rgba(13, 148, 136, 0.08); }
tr.warnrow { background: rgba(217, 119, 6, 0.07); }
tr.failrow { background: rgba(225, 75, 50, 0.06); }
.cell-pill { display: inline-block; padding: 2px 7px; border-radius: 6px; font-weight: 700; font-size: 11px; }
.cell-pill.pass { background: #dcfce7; color: #166534; }
.cell-pill.warn { background: #fef3c7; color: #92400e; }
.cell-pill.fail { background: #fee2e2; color: #991b1b; }
.cell-pill.neutral { background: var(--subtle); color: var(--muted); }
html[data-theme="dark"] .cell-pill.pass { background: #14532d; color: #bbf7d0; }
html[data-theme="dark"] .cell-pill.warn { background: #451a03; color: #fde68a; }
html[data-theme="dark"] .cell-pill.fail { background: #450a0a; color: #fecaca; }
.callout-honest { background: var(--amber-bg); border: 1px solid var(--amber); border-left: 5px solid var(--amber); border-radius: 12px; padding: 13px 15px; margin: 10px 0; }
.callout-teal { background: var(--teal-bg); border: 1px solid var(--teal); border-left: 5px solid var(--teal); border-radius: 12px; padding: 13px 15px; margin: 10px 0; }
.design-pill-bar { display: flex; flex-wrap: wrap; gap: 7px; margin-top: 8px; }
.summary-cards { display: grid; grid-template-columns: repeat(auto-fit, minmax(210px, 1fr)); gap: 10px; margin-top: 10px; }
.scard { background: var(--subtle); border: 1px solid var(--line-soft); border-radius: 10px; padding: 10px 12px; }
.subtab-bar { display: flex; flex-wrap: wrap; gap: 7px; margin-bottom: 12px; }
.tbl-section { margin-bottom: 16px; }
.tbl-head { display: flex; justify-content: space-between; align-items: center; flex-wrap: wrap; gap: 8px; margin-bottom: 8px; }
@media (max-width: 640px) {
  .viewer-grid, .svg-grid { grid-template-columns: 1fr; }
}
@media print { .nav-tabs, .topbar button, .preset-bar, .subtab-bar { display: none; } .panel { display: block !important; page-break-inside: avoid; } }
</style>
</head>
<body>
<div class="wrap">
  <div class="topbar">
    <div>
      <strong>peptide_tag &middot; Option 1 Live Evidence Dashboard</strong>
      <span class="muted small"> &middot; 100% Real Coordinates, MD Trajectories &amp; Verified Tables</span>
    </div>
    <div style="display:flex;gap:10px;align-items:center;flex-wrap:wrap;">
      <span class="live-pill"><span class="pulse"></span><span id="bundleMetaBadge">Loading verified bundle...</span></span>
      <button class="btn-ghost" id="themeToggle">Theme</button>
    </div>
  </div>

  <div class="card hero">
    <h1 style="font-size:23px;">De Novo Patent-Free Mini-Catcher &amp; Linear Backup &mdash; Live Molecular Evidence</h1>
    <div class="muted small">All 3D cartoons, MD movies, time-series plots, and tables are rendered offline directly from <span class="mono">dashboard_bundle_2026-12-14.json</span> (zero CDN, zero fabricated numbers).</div>
    <div class="kpi-grid" id="heroKpis"></div>
  </div>

  <div class="nav-tabs" id="mainTabs">
    <button class="tab-btn active" data-tab="movies">1. Live 3D MD Movie Theater (13 &times; 22 Frames)</button>
    <button class="tab-btn" data-tab="explorer">2. APO vs. HOLO &amp; Multi-Host 3D Explorer (49)</button>
    <button class="tab-btn" data-tab="dynamics">3. Complete MD Dynamics Comparison (13 Runs)</button>
    <button class="tab-btn" data-tab="tables">4. Everything We Ran (11 Verified Tables)</button>
  </div>

  <!-- TAB 1: LIVE 3D MD MOVIE THEATER -->
  <section class="panel active" id="tab-movies">
    <div class="card">
      <div style="display:flex;justify-content:space-between;align-items:flex-start;flex-wrap:wrap;gap:10px;">
        <div>
          <h2>Live 3D MD Movie Theater</h2>
          <div class="small muted">Compare any two of the 13 explicit-water MD trajectories side-by-side (22 core-aligned 3D frames + 160-point full trajectory trace). Drag to rotate, scroll to zoom, or click the SVG plot to scrub time.</div>
        </div>
        <div style="display:flex;gap:6px;flex-wrap:wrap;">
          <button class="btn-xs" id="btnPlayBoth">Play Both</button>
          <button class="btn-xs" id="btnPauseBoth">Pause Both</button>
          <button class="btn-xs" id="btnSyncFrames">Sync Frame 0</button>
        </div>
      </div>
      <div class="preset-bar" id="moviePresets">
        <span class="xs fw7 muted">Quick-Compare Presets:</span>
        <button class="btn-xs active" data-preset="A">Preset A (Default): az01 Open 310K vs mpnn3 Closed 310K</button>
        <button class="btn-xs" data-preset="B">Preset B: az18 Live Open 310K vs res3 Closed 350K</button>
        <button class="btn-xs" data-preset="C">Preset C: Catalytic TI w5c_mpnn3 vs w5c_res3</button>
        <button class="btn-xs" data-preset="D">Preset D: Catalytic t5_r8 (Dry) vs bb04_v04 (Water-Flooded)</button>
      </div>
    </div>

    <div class="viewer-grid">
      <div class="card" id="movieCardL">
        <div style="display:flex;justify-content:space-between;align-items:center;gap:8px;flex-wrap:wrap;">
          <span class="xs fw7 muted">LEFT TRAJECTORY</span>
          <select class="select-in mono" id="movieSelL"></select>
        </div>
        <div class="viewer-toolbar" id="movieToolsL">
          <button class="btn-xs" id="playBtnL">Play</button>
          <button class="btn-xs" data-spd="0.5">0.5&times;</button>
          <button class="btn-xs active" data-spd="1">1&times;</button>
          <button class="btn-xs" data-spd="2">2&times;</button>
          <span class="sep"></span>
          <button class="btn-xs active" data-mcam="overview">Overview</button>
          <button class="btn-xs" data-mcam="triad">Triad/Walls</button>
          <button class="btn-xs" data-mtog="mode">Cartoon</button>
          <button class="btn-xs active" data-mtog="hb">H-Bonds</button>
          <button class="btn-xs" id="resetBtnL">Reset View</button>
        </div>
        <div class="canvas-wrap"><canvas id="movieCanvasL" width="580" height="350"></canvas></div>
        <div class="legend-strip">
          <span><i class="dot" style="background:#0d9488"></i>Catcher</span>
          <span><i class="dot" style="background:#d97706"></i>Tag (Gold/Amber)</span>
          <span><i class="dot" style="background:#e11d48"></i>Catalytic Triad</span>
          <span><i class="dot" style="background:#7c3aed"></i>Anti-Zip Walls (C&beta;2/C&beta;4)</span>
          <span><i class="dot" style="background:#06b6d4"></i>1-Cys Dye</span>
        </div>
        <div class="scrubber-row">
          <button class="btn-xs" id="prevBtnL">&lsaquo;</button>
          <input type="range" id="scrubL" min="0" max="21" value="0">
          <button class="btn-xs" id="nextBtnL">&rsaquo;</button>
          <span class="mono xs fw7" id="frameLblL">Frame 1/22 &middot; 0.05 ns</span>
        </div>
        <div class="metric-strip mono" id="metricsL"></div>
        <div class="svg-wrap" id="svgTsL"></div>
      </div>

      <div class="card" id="movieCardR">
        <div style="display:flex;justify-content:space-between;align-items:center;gap:8px;flex-wrap:wrap;">
          <span class="xs fw7 muted">RIGHT TRAJECTORY</span>
          <select class="select-in mono" id="movieSelR"></select>
        </div>
        <div class="viewer-toolbar" id="movieToolsR">
          <button class="btn-xs" id="playBtnR">Play</button>
          <button class="btn-xs" data-spd="0.5">0.5&times;</button>
          <button class="btn-xs active" data-spd="1">1&times;</button>
          <button class="btn-xs" data-spd="2">2&times;</button>
          <span class="sep"></span>
          <button class="btn-xs active" data-mcam="overview">Overview</button>
          <button class="btn-xs" data-mcam="triad">Triad/Walls</button>
          <button class="btn-xs" data-mtog="mode">Cartoon</button>
          <button class="btn-xs active" data-mtog="hb">H-Bonds</button>
          <button class="btn-xs" id="resetBtnR">Reset View</button>
        </div>
        <div class="canvas-wrap"><canvas id="movieCanvasR" width="580" height="350"></canvas></div>
        <div class="legend-strip">
          <span><i class="dot" style="background:#0d9488"></i>Catcher</span>
          <span><i class="dot" style="background:#d97706"></i>Tag (Gold/Amber)</span>
          <span><i class="dot" style="background:#e11d48"></i>Catalytic Triad</span>
          <span><i class="dot" style="background:#7c3aed"></i>Anti-Zip Walls (C&beta;2/C&beta;4)</span>
          <span><i class="dot" style="background:#06b6d4"></i>1-Cys Dye</span>
        </div>
        <div class="scrubber-row">
          <button class="btn-xs" id="prevBtnR">&lsaquo;</button>
          <input type="range" id="scrubR" min="0" max="21" value="0">
          <button class="btn-xs" id="nextBtnR">&rsaquo;</button>
          <span class="mono xs fw7" id="frameLblR">Frame 1/22 &middot; 0.05 ns</span>
        </div>
        <div class="metric-strip mono" id="metricsR"></div>
        <div class="svg-wrap" id="svgTsR"></div>
      </div>
    </div>
  </section>

  <!-- TAB 2: APO VS HOLO & MULTI-HOST 3D EXPLORER -->
  <section class="panel" id="tab-explorer">
    <div class="card">
      <h2>APO vs. HOLO &amp; Multi-Host 3D Explorer (All 49 Core-Aligned Structures)</h2>
      <div class="small muted">Select any of the 10 designs below to compare its APO state(s) on the left against its HOLO / Multi-Host state(s) (<span class="mono">AF3</span>, <span class="mono">Chai-1</span>, <span class="mono">sfGFP</span>, <span class="mono">1HZH IgG1 Fc</span>) on the right.</div>
      <div class="design-pill-bar" id="explorerDesignBar"></div>
      <div class="summary-cards" id="explorerSummaryCards"></div>
    </div>

    <div class="viewer-grid">
      <div class="card">
        <div style="display:flex;justify-content:space-between;align-items:center;gap:8px;flex-wrap:wrap;">
          <h3 id="expTitleL">APO State</h3>
          <span class="mono xs muted" id="expKeyL"></span>
        </div>
        <div class="viewer-toolbar" id="expStateBtnsL"></div>
        <div class="viewer-toolbar" id="expToolsL">
          <button class="btn-xs active" data-ecam="overview">Overview</button>
          <button class="btn-xs" data-ecam="triad">Triad / Walls</button>
          <button class="btn-xs" data-ecam="exit">Exit &amp; 1-Cys</button>
          <span class="sep"></span>
          <button class="btn-xs" data-etog="mode">Cartoon</button>
          <button class="btn-xs active" data-etog="hb">H-Bonds</button>
          <button class="btn-xs" data-etog="spin">Spin</button>
          <button class="btn-xs" id="expResetL">Reset View</button>
        </div>
        <div class="canvas-wrap"><canvas id="expCanvasL" width="580" height="350"></canvas></div>
        <div class="legend-strip">
          <span><i class="dot" style="background:#0d9488"></i>Catcher ribbon</span>
          <span><i class="dot" style="background:#d97706"></i>Tag hairpin/strand (Gold/Amber)</span>
          <span><i class="dot" style="background:#e11d48"></i>Catalytic triad (K95/E87/Y66/D13)</span>
          <span><i class="dot" style="background:#7c3aed"></i>Anti-zip walls (C&beta;2 / C&beta;4)</span>
          <span><i class="dot" style="background:#06b6d4"></i>1-Cys Dye</span>
        </div>
      </div>

      <div class="card">
        <div style="display:flex;justify-content:space-between;align-items:center;gap:8px;flex-wrap:wrap;">
          <h3 id="expTitleR">HOLO / Multi-Host State</h3>
          <span class="mono xs muted" id="expKeyR"></span>
        </div>
        <div class="viewer-toolbar" id="expStateBtnsR"></div>
        <div class="viewer-toolbar" id="expToolsR">
          <button class="btn-xs active" data-ecam="overview">Overview</button>
          <button class="btn-xs" data-ecam="triad">Triad / Walls</button>
          <button class="btn-xs" data-ecam="exit">Exit &amp; 1-Cys</button>
          <span class="sep"></span>
          <button class="btn-xs" data-etog="mode">Cartoon</button>
          <button class="btn-xs active" data-etog="host">Host: On</button>
          <button class="btn-xs active" data-etog="hb">H-Bonds</button>
          <button class="btn-xs" data-etog="spin">Spin</button>
          <button class="btn-xs" id="expResetR">Reset View</button>
        </div>
        <div class="canvas-wrap"><canvas id="expCanvasR" width="580" height="350"></canvas></div>
        <div class="legend-strip">
          <span><i class="dot" style="background:#0d9488"></i>Catcher ribbon</span>
          <span><i class="dot" style="background:#d97706"></i>Tag hairpin/strand (Gold/Amber)</span>
          <span><i class="dot" style="background:#64748b"></i>Host (GFP / IgG Fc)</span>
          <span><i class="dot" style="background:#e11d48"></i>Catalytic triad (K95/E87/Y66/D13)</span>
          <span><i class="dot" style="background:#06b6d4"></i>1-Cys Dye</span>
        </div>
      </div>
    </div>
  </section>

  <!-- TAB 3: COMPLETE MD DYNAMICS COMPARISON -->
  <section class="panel" id="tab-dynamics">
    <div class="card">
      <h2>Complete MD Dynamics Comparison (All 13 Explicit-Water Trajectories)</h2>
      <div class="small muted">Full 160-point time-series comparisons across all 9 APO cleft-opening/stability runs (20&ndash;50 ns) and all 4 Catalytic TI runs (20 ns), rendered directly from verified simulation outputs.</div>
      <div class="preset-bar" id="dynSeriesFilter"></div>
    </div>
    <div class="svg-grid">
      <div class="card">
        <h3>(a) APO Wall Distance <span class="mono">d_wall_A</span> Over Time</h3>
        <div class="xs muted" style="margin-bottom:6px;">Open-cleft gate threshold <span class="mono">12.22 &Aring;</span>. <span class="mono">az01_apo_open</span> stays wide open (<span class="mono">21.55 &Aring;</span>), <span class="mono">az18</span> stays open (<span class="mono">16.00 &Aring;</span>), while <span class="mono">mpnn3_closed</span> stays trapped shut (<span class="mono">5.30 &Aring;</span>).</div>
        <div class="svg-wrap" id="chartApoDwall"></div>
      </div>
      <div class="card">
        <h3>(b) APO Cross-Cleft H-Bonds <span class="mono">n_HB_cross</span> Over Time</h3>
        <div class="xs muted" style="margin-bottom:6px;"><span class="mono">mpnn3</span> closed locks <span class="mono">4.74</span> cross-cleft H-bonds, whereas <span class="mono">res3</span> closed drops to <span class="mono">2.52</span> (310K) / <span class="mono">2.25</span> (350K) and <span class="mono">az01/az18</span> open stay near <span class="mono">0.01&ndash;0.04</span>.</div>
        <div class="svg-wrap" id="chartApoHb"></div>
      </div>
      <div class="card">
        <h3>(c) APO Core Stability <span class="mono">core_rmsd_A</span> Over Time</h3>
        <div class="xs muted" style="margin-bottom:6px;"><span class="mono">w5c_res3</span> holds a tight core (<span class="mono">1.27 &Aring;</span> mean, <span class="mono">1.68 &Aring;</span> max) vs <span class="mono">w5c_mpnn3</span> (<span class="mono">2.15 &Aring;</span> mean, <span class="mono">3.03 &Aring;</span> max); <span class="mono">az18</span> remains rock-solid at <span class="mono">1.46 &Aring;</span>.</div>
        <div class="svg-wrap" id="chartApoRmsd"></div>
      </div>
      <div class="card">
        <h3>(d) Catalytic TI Summary (20 ns Explicit-Water MD)</h3>
        <div class="xs muted" style="margin-bottom:6px;"><span class="mono">p_dual_reach</span>, <span class="mono">p_shuttle</span>, <span class="mono">hb_od1_prot</span> (+ <span class="mono">hb_od1_triad</span> for <span class="mono">t5_r8</span>), and active-site hydration <span class="mono">waters_4A_nz</span> vs <span class="mono">Spy003</span> TI<sub>4H</sub> baseline (<span class="mono">65.1%</span>).</div>
        <div class="svg-wrap" id="chartTiSummary"></div>
      </div>
    </div>
    <div class="card">
      <h3>All 13 MD Trajectories &mdash; Exact Summary Metrics</h3>
      <div class="tbl-wrap" id="mdSummaryTableWrap"></div>
    </div>
  </section>

  <!-- TAB 4: EVERYTHING WE RAN (11 VERIFIED TABLES) -->
  <section class="panel" id="tab-tables">
    <div class="card">
      <h2>Everything We Ran &mdash; All 11 Verified Tables</h2>
      <div class="small muted">Complete auditable record across Option 1A-v2, Option 1A, Wave 5C Multi-Host &amp; P2 Dimeric IgG / 1-Cys, Option 1B Track-5 Linear Backups, and P1-A / P1-B DFT QM/MM.</div>
      <div class="subtab-bar" id="tableSubTabs" style="margin-top:10px;">
        <button class="btn-xs active" data-tgroup="opt1a">Option 1A-v2 &amp; 1A Anti-Zip (3 tables)</button>
        <button class="btn-xs" data-tgroup="w5c">Wave 5C &amp; P2 IgG / 1-Cys (3 tables)</button>
        <button class="btn-xs" data-tgroup="track5">Option 1B Track-5 &amp; t5_r8 (3 tables)</button>
        <button class="btn-xs" data-tgroup="qmmm">P1-A &amp; P1-B DFT QM/MM (2 tables)</button>
        <button class="btn-xs" data-tgroup="all">Show All 11 Tables</button>
      </div>
    </div>
    <div id="tablesContainer"></div>
  </section>
</div>

<script>
window.OPTION1_BUNDLE = __BUNDLE_JSON__;
</script>
<script>
/* KryptonCartoonViewer — Self-Contained Zero-CDN PyMOL-Style Cartoon 3D Engine */
(function (global) {
  "use strict";
  function vecSub(a, b) { return [a[0] - b[0], a[1] - b[1], a[2] - b[2]]; }
  function vecAdd(a, b) { return [a[0] + b[0], a[1] + b[1], a[2] + b[2]]; }
  function vecScale(a, s) { return [a[0] * s, a[1] * s, a[2] * s]; }
  function vecDot(a, b) { return a[0] * b[0] + a[1] * b[1] + a[2] * b[2]; }
  function vecCross(a, b) { return [a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]]; }
  function vecLen(a) { return Math.sqrt(a[0] * a[0] + a[1] * a[1] + a[2] * a[2]); }
  function safeNorm(v, fb) {
    const len = vecLen(v);
    if (!Number.isFinite(len) || len < 1e-5) return fb ? fb.slice() : [0, 0, 1];
    return [v[0] / len, v[1] / len, v[2] / len];
  }
  function anyPerp(u) {
    const ref = Math.abs(u[0]) < 0.8 ? [1, 0, 0] : [0, 1, 0];
    return safeNorm(vecCross(u, ref), [0, 1, 0]);
  }
  function matMul(A, B) {
    const C = [[0, 0, 0], [0, 0, 0], [0, 0, 0]];
    for (let i = 0; i < 3; i++) for (let j = 0; j < 3; j++) C[i][j] = A[i][0] * B[0][j] + A[i][1] * B[1][j] + A[i][2] * B[2][j];
    return C;
  }
  function rotY(a) { const c = Math.cos(a), s = Math.sin(a); return [[c, 0, s], [0, 1, 0], [-s, 0, c]]; }
  function rotX(a) { const c = Math.cos(a), s = Math.sin(a); return [[1, 0, 0], [0, c, -s], [0, s, c]]; }
  function rotVec(R, v) {
    return [R[0][0] * v[0] + R[0][1] * v[1] + R[0][2] * v[2], R[1][0] * v[0] + R[1][1] * v[1] + R[1][2] * v[2], R[2][0] * v[0] + R[2][1] * v[1] + R[2][2] * v[2]];
  }
  function centroidOf(pts) {
    if (!pts || !pts.length) return [0, 0, 0];
    let x = 0, y = 0, z = 0;
    for (let i = 0; i < pts.length; i++) { x += pts[i][0]; y += pts[i][1]; z += pts[i][2]; }
    return [x / pts.length, y / pts.length, z / pts.length];
  }
  function hexToRgb(hex) {
    const h = String(hex || "#0d9488").replace("#", "");
    return [parseInt(h.slice(0, 2), 16) || 0, parseInt(h.slice(2, 4), 16) || 0, parseInt(h.slice(4, 6), 16) || 0];
  }
  function clampB(v) { return Math.max(0, Math.min(255, Math.round(v))); }
  function rgbStr(rgb) { return "rgb(" + clampB(rgb[0]) + "," + clampB(rgb[1]) + "," + clampB(rgb[2]) + ")"; }
  function mixRgb(a, b, t) { return [a[0] + (b[0] - a[0]) * t, a[1] + (b[1] - a[1]) * t, a[2] + (b[2] - a[2]) * t]; }
  function desaturateWarm(rgb, dark) {
    const lum = 0.299 * rgb[0] + 0.587 * rgb[1] + 0.114 * rgb[2];
    const wg = dark ? [lum * 0.65 + 22, lum * 0.62 + 20, lum * 0.58 + 18] : [lum * 0.58 + 38, lum * 0.55 + 34, lum * 0.51 + 30];
    return mixRgb(rgb, wg, 0.68);
  }
  const LIGHT_DIR = safeNorm([-0.38, 0.58, 0.72], [0, 0, 1]);
  const HALF_DIR = safeNorm(vecAdd(LIGHT_DIR, [0, 0, 1]), [0, 0, 1]);
  function shadeSurface(baseRgb, nCam, isInnerHelix, dark) {
    const n = nCam[2] < 0 ? [-nCam[0], -nCam[1], -nCam[2]] : nCam;
    const ndotl = Math.max(0, vecDot(n, LIGHT_DIR));
    const ndoth = Math.max(0, vecDot(n, HALF_DIR));
    if (isInnerHelix) {
      const ib = desaturateWarm(baseRgb, dark);
      const d = 0.34 + 0.52 * ndotl;
      return [ib[0] * d, ib[1] * d, ib[2] * d];
    }
    const f = (dark ? 0.38 : 0.40) + 0.62 * ndotl;
    const sp = 0.36 * Math.pow(ndoth, 22);
    return [baseRgb[0] * f + 255 * sp, baseRgb[1] * f + 255 * sp, baseRgb[2] * f + 255 * sp];
  }
  function catmullRomPoint(p0, p1, p2, p3, t) {
    const t2 = t * t, t3 = t2 * t;
    return [
      0.5 * ((2 * p1[0]) + (-p0[0] + p2[0]) * t + (2 * p0[0] - 5 * p1[0] + 4 * p2[0] - p3[0]) * t2 + (-p0[0] + 3 * p1[0] - 3 * p2[0] + p3[0]) * t3),
      0.5 * ((2 * p1[1]) + (-p0[1] + p2[1]) * t + (2 * p0[1] - 5 * p1[1] + 4 * p2[1] - p3[1]) * t2 + (-p0[1] + 3 * p1[1] - 3 * p2[1] + p3[1]) * t3),
      0.5 * ((2 * p1[2]) + (-p0[2] + p2[2]) * t + (2 * p0[2] - 5 * p1[2] + 4 * p2[2] - p3[2]) * t2 + (-p0[2] + 3 * p1[2] - 3 * p2[2] + p3[2]) * t3),
    ];
  }
  function catmullRomTangent(p0, p1, p2, p3, t) {
    const t2 = t * t;
    return [
      0.5 * ((-p0[0] + p2[0]) + 2 * (2 * p0[0] - 5 * p1[0] + 4 * p2[0] - p3[0]) * t + 3 * (-p0[0] + 3 * p1[0] - 3 * p2[0] + p3[0]) * t2),
      0.5 * ((-p0[1] + p2[1]) + 2 * (2 * p0[1] - 5 * p1[1] + 4 * p2[1] - p3[1]) * t + 3 * (-p0[1] + 3 * p1[1] - 3 * p2[1] + p3[1]) * t2),
      0.5 * ((-p0[2] + p2[2]) + 2 * (2 * p0[2] - 5 * p1[2] + 4 * p2[2] - p3[2]) * t + 3 * (-p0[2] + 3 * p1[2] - 3 * p2[2] + p3[2]) * t2),
    ];
  }
  function sampleSpline(ctrlPts, subdiv, startIdx, endIdx, smoothStrand) {
    const m = ctrlPts.length;
    if (m < 2) return [];
    const pts = ctrlPts.map(p => [p[0], p[1], p[2]]);
    if (smoothStrand && m >= 3) {
      const sm = pts.map(p => p.slice());
      for (let i = Math.max(1, startIdx); i <= Math.min(m - 2, endIdx); i++) {
        sm[i] = [0.22 * pts[i - 1][0] + 0.56 * pts[i][0] + 0.22 * pts[i + 1][0], 0.22 * pts[i - 1][1] + 0.56 * pts[i][1] + 0.22 * pts[i + 1][1], 0.22 * pts[i - 1][2] + 0.56 * pts[i][2] + 0.22 * pts[i + 1][2]];
      }
      for (let i = 0; i < m; i++) pts[i] = sm[i];
    }
    const out = [];
    for (let i = startIdx; i < endIdx; i++) {
      const p0 = pts[Math.max(0, i - 1)], p1 = pts[i], p2 = pts[Math.min(m - 1, i + 1)], p3 = pts[Math.min(m - 1, i + 2)];
      const limit = (i === endIdx - 1) ? subdiv + 1 : subdiv;
      for (let s = 0; s < limit; s++) {
        const t = s / subdiv;
        out.push({ pos: catmullRomPoint(p0, p1, p2, p3, t), tan: safeNorm(catmullRomTangent(p0, p1, p2, p3, t), safeNorm(vecSub(p2, p1), [1, 0, 0])), idxFloat: i + t });
      }
    }
    return out;
  }

  function KryptonCartoonViewer(canvasIdOrEl, opts) {
    opts = opts || {};
    this.canvas = typeof canvasIdOrEl === "string" && typeof document !== "undefined" ? document.getElementById(canvasIdOrEl) : (canvasIdOrEl || null);
    this.ctx = (this.canvas && typeof this.canvas.getContext === "function") ? this.canvas.getContext("2d") : null;
    this.focusMode = opts.focusMode || "overview";
    this.renderMode = opts.renderMode === "tube" ? "tube" : "cartoon";
    this.showHost = opts.showHost !== undefined ? Boolean(opts.showHost) : true;
    this.showHbonds = opts.showHbonds !== undefined ? Boolean(opts.showHbonds) : true;
    this.autoSpin = Boolean(opts.autoSpin);
    this.struct = null;
    this._cache = null;
    this.zoom = 1.0;
    this.rot = matMul(rotX(-0.18), rotY(0.35));
    this.center = [0, 0, 0];
    this.baseRadius = 26;
    this.w = (this.canvas && this.canvas.width) ? this.canvas.width : 560;
    this.h = (this.canvas && this.canvas.height) ? this.canvas.height : 350;
    this.dragging = false; this.lx = 0; this.ly = 0; this.rafId = null;
    if (this.canvas && typeof this.canvas.addEventListener === "function") this._bind();
  }

  KryptonCartoonViewer.prototype._bind = function () {
    const self = this, c = this.canvas, win = typeof window !== "undefined" ? window : null;
    c.addEventListener("mousedown", function (e) { self.dragging = true; self.lx = e.clientX; self.ly = e.clientY; });
    if (win) {
      win.addEventListener("mousemove", function (e) {
        if (!self.dragging) return;
        const dx = e.clientX - self.lx, dy = e.clientY - self.ly;
        self.lx = e.clientX; self.ly = e.clientY;
        self.rot = matMul(rotY(dx * 0.009), matMul(rotX(dy * 0.009), self.rot));
        self.render();
      });
      win.addEventListener("mouseup", function () { self.dragging = false; });
    }
    c.addEventListener("wheel", function (e) {
      if (e.preventDefault) e.preventDefault();
      self.zoom = Math.max(0.45, Math.min(4.8, self.zoom * (e.deltaY < 0 ? 1.11 : 0.90)));
      self.render();
    }, { passive: false });
  };

  KryptonCartoonViewer.prototype._prepareCache = function () {
    const s = this.struct;
    if (!s) { this._cache = null; return; }
    const resA = (s.ca_a || []).map(a => ({
      x: a[0], y: a[1], z: a[2], resnum: a[3],
      dom: String(a[5] || "HOST").toUpperCase(),
      ss: String(a[6] || "L").toUpperCase() === "E" ? "S" : String(a[6] || "L").toUpperCase(),
    }));
    const resB = (s.ca_b || []).map(b => ({
      x: b[0], y: b[1], z: b[2], resnum: b[3],
      dom: String(b[5] || "CATCHER").toUpperCase(),
      ss: String(b[6] || "L").toUpperCase() === "E" ? "S" : String(b[6] || "L").toUpperCase(),
    }));
    this._cache = { resA: resA, resB: resB };
  };

  KryptonCartoonViewer.prototype.load = function (s, opts) {
    opts = opts || {};
    this.struct = s || null;
    if (!this.struct) { this._cache = null; return; }
    this._prepareCache();
    this.setCamera(opts.cam || "overview");
    if (this.canvas && this.canvas.parentElement) this.resizeAndRender();
    else this.render();
    this.ensureLoop();
  };

  KryptonCartoonViewer.prototype.loadFrame = function (s) {
    this.struct = s || null;
    if (!this.struct) { this._cache = null; return; }
    this._prepareCache();
    this.render();
  };

  KryptonCartoonViewer.prototype.setCamera = function (mode) {
    this.focusMode = mode || "overview";
    const s = this.struct;
    if (!s) return;
    let pts = [];
    const caA = s.ca_a || [], caB = s.ca_b || [];
    if (mode === "triad") {
      const tAtoms = s.triad_atoms || [];
      pts = tAtoms.length ? tAtoms.map(x => [x[0], x[1], x[2]]) : (s.groove_center ? [s.groove_center] : []);
      if (!pts.length) pts = caB.length ? caB : caA;
      this.center = centroidOf(pts);
      this.zoom = 1.65;
      this.rot = matMul(rotX(0.20), rotY(-0.55));
    } else if (mode === "exit") {
      for (let i = 0; i < caA.length; i++) if (String(caA[i][5]).toUpperCase() !== "HOST") pts.push(caA[i]);
      pts = pts.concat(caB);
      if (s.exit_marker && s.exit_marker.tip) pts.push(s.exit_marker.tip);
      if (s.cys_markers) s.cys_markers.forEach(m => pts.push(m.pos));
      if (!pts.length) pts = caA;
      this.center = centroidOf(pts);
      this.zoom = 1.25;
      this.rot = matMul(rotX(-0.22), rotY(1.85));
    } else {
      for (let i = 0; i < caA.length; i++) if (this.showHost || String(caA[i][5]).toUpperCase() !== "HOST") pts.push(caA[i]);
      pts = pts.concat(caB);
      if (s.exit_marker && s.exit_marker.tip) pts.push(s.exit_marker.tip);
      this.center = centroidOf(pts);
      this.zoom = 1.05;
      this.rot = matMul(rotX(-0.18), rotY(0.32));
    }
    let maxR = 14;
    for (let i = 0; i < pts.length; i++) {
      const dx = pts[i][0] - this.center[0], dy = pts[i][1] - this.center[1], dz = pts[i][2] - this.center[2];
      const r = Math.sqrt(dx * dx + dy * dy + dz * dz);
      if (r > maxR) maxR = r;
    }
    this.baseRadius = maxR * 1.06;
    this.render();
  };

  KryptonCartoonViewer.prototype.toggle = function (prop, val) {
    if (prop === "renderMode") this.renderMode = val !== undefined ? val : (this.renderMode === "cartoon" ? "tube" : "cartoon");
    else this[prop] = val !== undefined ? Boolean(val) : !this[prop];
    if (prop === "showHost") this.setCamera(this.focusMode);
    if (prop === "autoSpin") this.ensureLoop();
    this.render();
    return this[prop];
  };

  KryptonCartoonViewer.prototype.projectCam = function (x, y, z) {
    const rx = x - this.center[0], ry = y - this.center[1], rz = z - this.center[2], R = this.rot;
    return [R[0][0] * rx + R[0][1] * ry + R[0][2] * rz, R[1][0] * rx + R[1][1] * ry + R[1][2] * rz, R[2][0] * rx + R[2][1] * ry + R[2][2] * rz];
  };
  KryptonCartoonViewer.prototype.projectScreen = function (camPt, w, h, scale) {
    const vx = camPt[0], vy = camPt[1], vz = camPt[2];
    const fov = Math.max(this.baseRadius * 4.4, 20);
    const persp = fov / Math.max(fov - vz * 0.52, this.baseRadius * 1.2, 8);
    return [w * 0.5 + vx * scale * persp, h * 0.5 - vy * scale * persp, vz, persp];
  };
  KryptonCartoonViewer.prototype.project = function (x, y, z, w, h, scale) {
    return this.projectScreen(this.projectCam(x, y, z), w, h, scale);
  };
  KryptonCartoonViewer.prototype.resizeAndRender = function () {
    if (!this.canvas || !this.ctx) return;
    let rw = 0, rh = 0;
    if (this.canvas.parentElement && typeof this.canvas.parentElement.getBoundingClientRect === "function") {
      const rect = this.canvas.parentElement.getBoundingClientRect();
      rw = rect.width; rh = rect.height;
    }
    if (rw < 20 || rh < 20) { rw = this.canvas.clientWidth || this.w || 560; rh = this.canvas.clientHeight || this.h || 350; }
    if (rw < 20 || rh < 20) return;
    const dpr = Math.min((typeof window !== "undefined" && window.devicePixelRatio) || 1, 2);
    this.canvas.width = Math.round(rw * dpr);
    this.canvas.height = Math.round(rh * dpr);
    if (typeof this.ctx.setTransform === "function") this.ctx.setTransform(dpr, 0, 0, dpr, 0, 0);
    this.w = rw; this.h = rh;
    this.render();
  };

  KryptonCartoonViewer.prototype._chainColorHex = function (res, dark) {
    if (res.dom === "CATCHER") {
      if (res.ss === "H") return dark ? "#14b8a6" : "#0f766e";
      if (res.ss === "S") return dark ? "#2dd4bf" : "#0d9488";
      return dark ? "#5eead4" : "#14b8a6";
    }
    if (res.dom === "TAG") return dark ? "#fbbf24" : "#d97706";
    if (res.dom === "LINK") return "#94a3b8";
    return "#64748b";
  };

  KryptonCartoonViewer.prototype._buildChainCartoon = function (residues, dark, w, h, scale, prims) {
    if (!residues || residues.length < 2) return;
    const self = this, subdiv = 5, segments = [];
    let cur = [residues[0]];
    for (let i = 1; i < residues.length; i++) {
      const a = residues[i - 1], b = residues[i];
      const d2 = (a.x - b.x) ** 2 + (a.y - b.y) ** 2 + (a.z - b.z) ** 2;
      if (d2 > 25.0 || Math.abs(b.resnum - a.resnum) > 3) { if (cur.length >= 2) segments.push(cur); cur = [b]; }
      else cur.push(b);
    }
    if (cur.length >= 2) segments.push(cur);

    for (let si = 0; si < segments.length; si++) {
      const seg = segments[si], m = seg.length, runs = [];
      let rStart = 0;
      while (rStart < m) {
        let rEnd = rStart;
        while (rEnd + 1 < m && seg[rEnd + 1].ss === seg[rStart].ss && seg[rEnd + 1].dom === seg[rStart].dom) rEnd++;
        runs.push({ ss: seg[rStart].ss, dom: seg[rStart].dom, start: rStart, end: rEnd });
        rStart = rEnd + 1;
      }
      const rawPts = seg.map(r => [r.x, r.y, r.z]);
      for (let ri = 0; ri < runs.length; ri++) {
        const run = runs[ri], ss = run.ss;
        const baseRgb = hexToRgb(self._chainColorHex(seg[Math.floor((run.start + run.end) * 0.5)], dark));
        const isHost = run.dom === "HOST";
        const ctrl = [];
        let sIdx = 0;
        if (run.start > 0) {
          if (run.start >= 2) ctrl.push(rawPts[run.start - 2]);
          ctrl.push(vecScale(vecAdd(rawPts[run.start - 1], rawPts[run.start]), 0.5));
          sIdx = ctrl.length - 1;
        }
        for (let i = run.start; i <= run.end; i++) ctrl.push(rawPts[i]);
        let eIdx = ctrl.length - 1;
        if (run.end < m - 1) {
          ctrl.push(vecScale(vecAdd(rawPts[run.end], rawPts[run.end + 1]), 0.5));
          eIdx = ctrl.length - 1;
          if (run.end + 1 < m) ctrl.push(rawPts[run.end + 1]);
        }
        if (ctrl.length < 2) continue;
        const samples = sampleSpline(ctrl, subdiv, sIdx, eIdx, ss === "S");
        if (samples.length < 2) continue;

        if (ss === "L" || this.renderMode === "tube") {
          const radiusA = this.renderMode === "tube" ? (isHost ? 0.34 : 0.48) : (run.dom === "TAG" ? 0.54 : (isHost ? 0.30 : 0.38));
          for (let k = 0; k < samples.length - 1; k++) {
            const p1 = self.project(samples[k].pos[0], samples[k].pos[1], samples[k].pos[2], w, h, scale);
            const p2 = self.project(samples[k + 1].pos[0], samples[k + 1].pos[1], samples[k + 1].pos[2], w, h, scale);
            if (!Number.isFinite(p1[0]) || !Number.isFinite(p2[0])) continue;
            const pxW = Math.max(1.4, radiusA * 2.0 * scale * ((p1[3] + p2[3]) * 0.5));
            const tCam = safeNorm(rotVec(self.rot, vecSub(samples[k + 1].pos, samples[k].pos)), [1, 0, 0]);
            const litRgb = shadeSurface(baseRgb, safeNorm([-tCam[1] * 0.3, tCam[0] * 0.3, 0.9], [0, 0, 1]), false, dark);
            prims.push({ kind: "tube", z: (p1[2] + p2[2]) * 0.5, x1: p1[0], y1: p1[1], x2: p2[0], y2: p2[1], col: rgbStr(litRgb), hiCol: rgbStr(mixRgb(litRgb, [255, 255, 255], 0.35)), width: pxW, alphaScale: isHost ? 0.58 : 1.0 });
          }
          continue;
        }

        const K = samples.length, normals = new Array(K), binorms = new Array(K);
        if (ss === "H") {
          const ctrlRadial = ctrl.map((p, idx) => {
            const prev = ctrl[Math.max(0, idx - 1)], next = ctrl[Math.min(ctrl.length - 1, idx + 1)];
            return safeNorm(vecSub(p, vecScale(vecAdd(prev, next), 0.5)), [0, 1, 0]);
          });
          for (let k = 0; k < K; k++) {
            const f = Math.max(0, Math.min(ctrl.length - 1.0001, samples[k].idxFloat));
            const i0 = Math.floor(f), frac = f - i0;
            const rInterp = vecAdd(vecScale(ctrlRadial[i0], 1 - frac), vecScale(ctrlRadial[Math.min(ctrl.length - 1, i0 + 1)], frac));
            const tan = samples[k].tan, rOrtho = vecSub(rInterp, vecScale(tan, vecDot(rInterp, tan)));
            const nVec = safeNorm(rOrtho, k > 0 ? normals[k - 1] : anyPerp(tan));
            normals[k] = nVec;
            let bVec = safeNorm(vecCross(tan, nVec), anyPerp(tan));
            if (k > 0 && vecDot(bVec, binorms[k - 1]) < 0 && vecLen(rOrtho) < 0.15) bVec = vecScale(binorms[k - 1], -1);
            binorms[k] = bVec;
          }
        } else {
          let sheetN = [0, 0, 0];
          for (let i = 1; i < ctrl.length - 1; i++) sheetN = vecAdd(sheetN, vecScale(vecSub(vecScale(vecAdd(ctrl[i - 1], ctrl[i + 1]), 0.5), ctrl[i]), (i % 2 === 0) ? 1 : -1));
          sheetN = vecLen(sheetN) < 1e-3 ? anyPerp(samples[0].tan) : safeNorm(sheetN, [0, 1, 0]);
          let prevB = safeNorm(vecCross(samples[0].tan, sheetN), anyPerp(samples[0].tan));
          for (let k = 0; k < K; k++) {
            const tan = samples[k].tan;
            let bVec = safeNorm(vecSub(prevB, vecScale(tan, vecDot(prevB, tan))), anyPerp(tan));
            if (k > 0 && vecDot(bVec, binorms[k - 1]) < 0) bVec = vecScale(bVec, -1);
            binorms[k] = bVec;
            normals[k] = safeNorm(vecCross(bVec, tan), sheetN);
            prevB = bVec;
          }
        }
        const halfWs = new Array(K), headSteps = ss === "S" ? Math.min(Math.max(3, Math.round(subdiv * 1.3)), Math.max(2, K - 2)) : 0, barbStart = K - 1 - headSteps;
        const baseW = isHost ? 0.78 : (run.dom === "TAG" ? 1.05 : 0.95);
        for (let k = 0; k < K; k++) {
          if (ss === "H") halfWs[k] = isHost ? 0.85 : 1.05;
          else if (k < barbStart) halfWs[k] = baseW;
          else { const u = (k - barbStart) / Math.max(1, headSteps); halfWs[k] = (baseW * 1.52) * (1 - u) + 0.08 * u; }
        }
        const leftCam = new Array(K), rightCam = new Array(K), leftScr = new Array(K), rightScr = new Array(K);
        for (let k = 0; k < K; k++) {
          const pL = vecSub(samples[k].pos, vecScale(binorms[k], halfWs[k])), pR = vecAdd(samples[k].pos, vecScale(binorms[k], halfWs[k]));
          leftCam[k] = self.projectCam(pL[0], pL[1], pL[2]); rightCam[k] = self.projectCam(pR[0], pR[1], pR[2]);
          leftScr[k] = self.projectScreen(leftCam[k], w, h, scale); rightScr[k] = self.projectScreen(rightCam[k], w, h, scale);
        }
        for (let k = 0; k < K - 1; k++) {
          const l0c = leftCam[k], r0c = rightCam[k], l0s = leftScr[k], r0s = rightScr[k];
          let l1c = leftCam[k + 1], r1c = rightCam[k + 1], l1s = leftScr[k + 1], r1s = rightScr[k + 1];
          if (ss === "S" && k === barbStart - 1 && barbStart > 0) {
            const pBL = vecSub(samples[k + 1].pos, vecScale(binorms[k + 1], baseW)), pBR = vecAdd(samples[k + 1].pos, vecScale(binorms[k + 1], baseW));
            l1c = self.projectCam(pBL[0], pBL[1], pBL[2]); r1c = self.projectCam(pBR[0], pBR[1], pBR[2]);
            l1s = self.projectScreen(l1c, w, h, scale); r1s = self.projectScreen(r1c, w, h, scale);
          }
          if (!Number.isFinite(l0s[0]) || !Number.isFinite(r0s[0]) || !Number.isFinite(l1s[0]) || !Number.isFinite(r1s[0])) continue;
          let faceN = safeNorm(vecCross(vecSub(r0c, l0c), vecSub(l1c, l0c)), [0, 0, 1]);
          if (vecDot(faceN, safeNorm(rotVec(self.rot, vecAdd(normals[k], normals[k + 1])), [0, 0, 1])) < 0) faceN = vecScale(faceN, -1);
          const lit = shadeSurface(baseRgb, faceN, (ss === "H") && (faceN[2] < 0), dark);
          const zMid = (l0c[2] + r0c[2] + l1c[2] + r1c[2]) * 0.25;
          if (ss === "S" && k === K - 2) {
            prims.push({ kind: "tri", z: zMid, pts: [[l0s[0], l0s[1]], [r0s[0], r0s[1]], [(l1s[0] + r1s[0]) * 0.5, (l1s[1] + r1s[1]) * 0.5]], col: rgbStr(lit), edgeCol: dark ? "rgba(15,23,42,0.58)" : "rgba(15,23,42,0.42)", edgeW: 0.55, alphaScale: isHost ? 0.58 : 1.0 });
          } else {
            prims.push({ kind: "quad", z: zMid, pts: [[l0s[0], l0s[1]], [r0s[0], r0s[1]], [r1s[0], r1s[1]], [l1s[0], l1s[1]]], col: rgbStr(lit), edgeCol: dark ? "rgba(15,23,42,0.48)" : "rgba(15,23,42,0.34)", edgeW: 0.55, outlineRails: true, outlineBarb: (ss === "S" && k === barbStart), alphaScale: isHost ? 0.58 : 1.0 });
          }
        }
      }
    }
  };

  KryptonCartoonViewer.prototype.render = function () {
    if (!this.ctx || !this.struct || !this.w || !this.h) return;
    const ctx = this.ctx, w = this.w, h = this.h, s = this.struct;
    let dark = false;
    if (typeof document !== "undefined" && document.documentElement) {
      const rt = document.documentElement.getAttribute("data-theme");
      const sd = typeof window !== "undefined" && window.matchMedia && window.matchMedia("(prefers-color-scheme: dark)").matches;
      dark = rt === "dark" || (!rt && sd);
    }
    ctx.fillStyle = dark ? "#111827" : "#f8fafc";
    ctx.fillRect(0, 0, w, h);
    if (!this._cache) this._prepareCache();
    const cache = this._cache;
    const scale = (Math.min(w, h) * 0.42 * this.zoom) / Math.max(this.baseRadius, 1);
    const prims = [];

    const visResA = [];
    for (let i = 0; i < cache.resA.length; i++) {
      if (!this.showHost && cache.resA[i].dom === "HOST") continue;
      visResA.push(cache.resA[i]);
    }
    this._buildChainCartoon(visResA, dark, w, h, scale, prims);
    this._buildChainCartoon(cache.resB, dark, w, h, scale, prims);

    if (this.showHbonds && s.hbonds) {
      for (let i = 0; i < s.hbonds.length; i++) {
        const hb = s.hbonds[i], p1 = this.project(hb[0], hb[1], hb[2], w, h, scale), p2 = this.project(hb[3], hb[4], hb[5], w, h, scale);
        if (Number.isFinite(p1[0]) && Number.isFinite(p2[0])) prims.push({ kind: "dash", z: (p1[2] + p2[2]) * 0.5 + 1.2, x1: p1[0], y1: p1[1], x2: p2[0], y2: p2[1], col: dark ? "#38bdf8" : "#0284c7", width: 1.7 });
      }
    }

    const tAtoms = s.triad_atoms || [], projT = tAtoms.map(pt => [pt, this.project(pt[0], pt[1], pt[2], w, h, scale)]);
    let hasWalls = false;
    for (let i = 0; i < tAtoms.length; i++) {
      const lb = String(tAtoms[i][6] || "");
      if (lb.startsWith("W1:") || lb.startsWith("W2:")) { hasWalls = true; break; }
    }
    for (let i = 0; i < (s.triad_bonds || []).length; i++) {
      const b = s.triad_bonds[i];
      if (!projT[b[0]] || !projT[b[1]]) continue;
      const lblA = String(projT[b[0]][0][6] || "");
      const isW1 = lblA.startsWith("W1:"), isW2 = lblA.startsWith("W2:");
      const stickCol = isW1 ? "#7c3aed" : (isW2 ? "#c026d3" : "#e11d48");
      const p1 = projT[b[0]][1], p2 = projT[b[1]][1];
      if (Number.isFinite(p1[0]) && Number.isFinite(p2[0])) prims.push({ kind: "stick", z: (p1[2] + p2[2]) * 0.5 + 1.1, x1: p1[0], y1: p1[1], x2: p2[0], y2: p2[1], col: stickCol, width: 3.0 });
    }
    const roleGroups = {};
    for (let i = 0; i < projT.length; i++) {
      const pt = projT[i][0], p = projT[i][1];
      if (!Number.isFinite(p[0])) continue;
      const el = String(pt[4] || "C").toUpperCase();
      const lbl = String(pt[6] || "");
      const isW1 = lbl.startsWith("W1:"), isW2 = lbl.startsWith("W2:");
      const cCol = isW1 ? "#7c3aed" : (isW2 ? "#c026d3" : "#e11d48");
      prims.push({ kind: "atom", z: p[2] + 1.35, x: p[0], y: p[1], r: 3.5 * p[3], col: el === "N" ? "#2563eb" : (el === "O" ? "#dc2626" : cCol) });
      if (lbl) { (roleGroups[lbl] = roleGroups[lbl] || []).push(p); }
    }
    for (const lbl of Object.keys(roleGroups)) {
      const c = centroidOf(roleGroups[lbl]);
      if (Number.isFinite(c[0])) {
        const bw = Math.max(42, lbl.length * 6.5 + 10);
        const bg = lbl.startsWith("W1:") ? "rgba(124, 58, 237, 0.92)" : (lbl.startsWith("W2:") ? "rgba(192, 38, 211, 0.92)" : "rgba(190, 18, 60, 0.92)");
        prims.push({ kind: "label", z: c[2] + 3.2, x: c[0] - bw * 0.5, y: c[1] - 20, w: bw, h: 15, bg: bg, text: lbl, tx: c[0], ty: c[1] - 9, align: "center" });
      }
    }
    for (let i = 0; i < (s.triad_links || []).length; i++) {
      const lk = s.triad_links[i], p1 = this.project(lk[0], lk[1], lk[2], w, h, scale), p2 = this.project(lk[3], lk[4], lk[5], w, h, scale);
      if (Number.isFinite(p1[0]) && Number.isFinite(p2[0])) prims.push({ kind: "dash", z: (p1[2] + p2[2]) * 0.5 + 1.8, x1: p1[0], y1: p1[1], x2: p2[0], y2: p2[1], col: hasWalls ? "#a855f7" : "#f59e0b", width: 2.3 });
    }

    if (s.cys_markers) {
      s.cys_markers.forEach(cm => {
        const cp = this.project(cm.pos[0], cm.pos[1], cm.pos[2], w, h, scale);
        if (Number.isFinite(cp[0])) {
          prims.push({ kind: "atom", z: cp[2] + 2.8, x: cp[0], y: cp[1], r: 7.0 * cp[3], col: "#06b6d4" });
          const bw = Math.max(66, cm.label.length * 6.2 + 12);
          prims.push({ kind: "label", z: cp[2] + 4.1, x: cp[0] - bw * 0.5, y: cp[1] + 10, w: bw, h: 16, bg: "rgba(8, 145, 178, 0.94)", text: cm.label, tx: cp[0], ty: cp[1] + 22, align: "center" });
        }
      });
    }

    prims.sort((a, b) => a.z - b.z);
    const zSpan = Math.max(this.baseRadius * 2.0, 1);
    for (let i = 0; i < prims.length; i++) {
      const pr = prims[i];
      ctx.globalAlpha = Math.max(0.45, Math.min(1.0, 0.78 + (pr.z / zSpan) * 0.40)) * (pr.alphaScale || 1.0);
      if (pr.kind === "quad" || pr.kind === "tri") {
        const pts = pr.pts;
        ctx.fillStyle = pr.col; ctx.beginPath(); ctx.moveTo(pts[0][0], pts[0][1]);
        for (let k = 1; k < pts.length; k++) ctx.lineTo(pts[k][0], pts[k][1]);
        ctx.closePath(); ctx.fill();
        if (pr.edgeCol) {
          ctx.strokeStyle = pr.edgeCol; ctx.lineWidth = pr.edgeW || 0.55;
          if (pr.outlineRails && pts.length === 4) {
            ctx.beginPath(); ctx.moveTo(pts[1][0], pts[1][1]); ctx.lineTo(pts[2][0], pts[2][1]);
            ctx.moveTo(pts[3][0], pts[3][1]); ctx.lineTo(pts[0][0], pts[0][1]);
            if (pr.outlineBarb) { ctx.moveTo(pts[0][0], pts[0][1]); ctx.lineTo(pts[1][0], pts[1][1]); }
            ctx.stroke();
          } else ctx.stroke();
        }
      } else if (pr.kind === "tube") {
        ctx.lineCap = "round";
        ctx.strokeStyle = dark ? "rgba(0,0,0,0.42)" : "rgba(15,23,42,0.18)"; ctx.lineWidth = pr.width + 1.0;
        ctx.beginPath(); ctx.moveTo(pr.x1, pr.y1); ctx.lineTo(pr.x2, pr.y2); ctx.stroke();
        ctx.strokeStyle = pr.col; ctx.lineWidth = pr.width;
        ctx.beginPath(); ctx.moveTo(pr.x1, pr.y1); ctx.lineTo(pr.x2, pr.y2); ctx.stroke();
        if (pr.hiCol && pr.width > 2.4) { ctx.strokeStyle = pr.hiCol; ctx.lineWidth = Math.max(0.7, pr.width * 0.28); ctx.beginPath(); ctx.moveTo(pr.x1, pr.y1); ctx.lineTo(pr.x2, pr.y2); ctx.stroke(); }
      } else if (pr.kind === "stick") {
        ctx.lineCap = "round"; ctx.strokeStyle = pr.col; ctx.lineWidth = pr.width;
        ctx.beginPath(); ctx.moveTo(pr.x1, pr.y1); ctx.lineTo(pr.x2, pr.y2); ctx.stroke();
      } else if (pr.kind === "atom") {
        ctx.fillStyle = pr.col; ctx.beginPath(); ctx.arc(pr.x, pr.y, Math.max(2.2, pr.r), 0, Math.PI * 2); ctx.fill();
      } else if (pr.kind === "dash") {
        ctx.save(); ctx.globalAlpha = 0.92; ctx.strokeStyle = pr.col; ctx.lineWidth = pr.width; ctx.setLineDash([4, 3]);
        ctx.beginPath(); ctx.moveTo(pr.x1, pr.y1); ctx.lineTo(pr.x2, pr.y2); ctx.stroke(); ctx.restore();
      } else if (pr.kind === "label") {
        ctx.save(); ctx.globalAlpha = 1.0; ctx.fillStyle = pr.bg; ctx.fillRect(pr.x, pr.y, pr.w, pr.h);
        ctx.fillStyle = "#ffffff"; ctx.font = "700 10px SF Mono, Menlo, monospace"; ctx.textAlign = pr.align || "center";
        ctx.fillText(pr.text, pr.tx, pr.ty); ctx.restore();
      }
    }
    ctx.globalAlpha = 1.0;
  };

  KryptonCartoonViewer.prototype.ensureLoop = function () {
    if (this.rafId || typeof requestAnimationFrame !== "function") return;
    const self = this;
    function tick() {
      if (self.autoSpin && !self.dragging && self.struct) { self.rot = matMul(rotY(0.006), self.rot); self.render(); }
      if (!self.autoSpin) { self.rafId = null; return; }
      self.rafId = requestAnimationFrame(tick);
    }
    this.rafId = requestAnimationFrame(tick);
  };

  if (typeof window !== "undefined") window.KryptonCartoonViewer = KryptonCartoonViewer;
  if (typeof module !== "undefined" && module.exports) module.exports = { KryptonCartoonViewer: KryptonCartoonViewer };
})(typeof globalThis !== "undefined" ? globalThis : this);

/* Dashboard Application Controller */
(function () {
  if (typeof document === "undefined") return;
  const B = window.OPTION1_BUNDLE;
  const htmlEl = document.documentElement;
  const allViewers = [];

  function esc(v) {
    return String(v == null ? "" : v).replace(/&/g, "&amp;").replace(/</g, "&lt;").replace(/>/g, "&gt;").replace(/"/g, "&quot;");
  }
  function fmt(v, dec) {
    if (v === null || v === undefined || v === "") return "\u2014";
    if (typeof v === "number") return Number.isInteger(v) ? String(v) : v.toFixed(dec == null ? 3 : dec);
    return String(v);
  }
  function meanArr(arr) {
    if (!arr || !arr.length) return null;
    let s = 0, c = 0;
    for (let i = 0; i < arr.length; i++) {
      if (arr[i] !== null && arr[i] !== undefined && Number.isFinite(arr[i])) { s += arr[i]; c++; }
    }
    return c ? s / c : null;
  }
  function timeNsArr(mv) {
    const ser = (mv.timeseries && mv.timeseries.series) || {};
    if (ser.computed_time_ns && ser.computed_time_ns.length) return ser.computed_time_ns;
    if (ser.time_ps && ser.time_ps.length) return ser.time_ps.map(p => p / 1000.0);
    return [];
  }

  /* Header & KPI Hero */
  document.getElementById("bundleMetaBadge").textContent =
    B.meta.n_structures + " Structures \u00b7 " + B.meta.n_movies + " MD Movies \u00b7 11 Tables \u00b7 " + B.meta.generated_utc;

  const az18Row = (B.tables.option1a_v2 || []).find(r => r.design_id && r.design_id.startsWith("az18")) || {};
  const az01Open = B.movies.az01_apo_open_310K ? B.movies.az01_apo_open_310K.summary : {};
  const mpnn3Closed = B.movies.mpnn3_apo_closed_310K ? B.movies.mpnn3_apo_closed_310K.summary : {};
  const tiMpnn3 = B.movies.w5c_mpnn3_ti_4h_rep1 ? B.movies.w5c_mpnn3_ti_4h_rep1.summary : {};
  const tiRes3 = B.movies.w5c_res3_ti_4h_rep1 ? B.movies.w5c_res3_ti_4h_rep1.summary : {};
  const p1aSpy = (B.tables.p1a_controls_qmmm || []).find(r => r.target_id === "Spy003") || {};
  const p1a4mli = (B.tables.p1a_controls_qmmm || []).find(r => r.target_id === "4MLI") || {};
  const p1aDog = (B.tables.p1a_controls_qmmm || []).find(r => r.target_id === "Dog") || {};

  document.getElementById("heroKpis").innerHTML =
    '<div class="kpi"><div class="xs muted fw7">Option 1A-v2 Anti-Zip Winner (az18)</div>' +
    '<div class="kpi-val">' + fmt(az18Row.af3_apo1x_hb_zipped, 0) + '/' + fmt(az18Row.af3_apo1x_n, 0) + ' AF3 &middot; ' + fmt(az18Row.chai1_apo1x_hb_zipped, 0) + '/' + fmt(az18Row.chai1_apo1x_n, 0) + ' Chai-1</div>' +
    '<div class="xs muted">Core RMSD ' + fmt(az18Row.af3_apo1x_med_core_rmsd_A, 3) + ' &Aring; &middot; Holo ipSAE ' + fmt(az18Row.af3_holo_max_ipsae, 4) + ' (' + fmt(az18Row.af3_holo_n_cat_pass, 0) + '/15 cat)</div></div>' +
    '<div class="kpi"><div class="xs muted fw7">Bidirectional APO MD (50 ns @ 310K)</div>' +
    '<div class="kpi-val">' + fmt(az01Open.mean_d_wall_A, 1) + ' &Aring; <span class="xs muted">vs ' + fmt(mpnn3Closed.mean_d_wall_A, 1) + ' &Aring;</span></div>' +
    '<div class="xs muted">az01 Open 100% open (' + fmt(az01Open.mean_n_HB_cross, 3) + ' HB) vs mpnn3 trapped (' + fmt(mpnn3Closed.mean_n_HB_cross, 2) + ' HB)</div></div>' +
    '<div class="kpi"><div class="xs muted fw7">Catalytic TI MD (20 ns Explicit Water)</div>' +
    '<div class="kpi-val">' + (tiMpnn3.mean_p_dual_reach * 100).toFixed(1) + '% / ' + (tiRes3.mean_p_dual_reach * 100).toFixed(1) + '%</div>' +
    '<div class="xs muted">w5c_mpnn3 (shuttle ' + (tiMpnn3.mean_p_shuttle * 100).toFixed(1) + '%, ' + fmt(tiMpnn3.mean_waters_4A_nz, 3) + ' H2O) &middot; w5c_res3 (' + (tiRes3.mean_p_shuttle * 100).toFixed(1) + '%)</div></div>' +
    '<div class="kpi"><div class="xs muted fw7">P1-A Calibrated DFT QM/MM Controls</div>' +
    '<div class="kpi-val">' + fmt(p1aSpy.dft_tb300k_dag_eff, 2) + ' &lt; ' + fmt(p1a4mli.dft_tb300k_dag_eff, 2) + ' &lt;&lt; ' + fmt(p1aDog.dft_tb300k_dag_eff, 2) + '</div>' +
    '<div class="xs muted">kcal/mol (Spy003 &lt; 4MLI/Spy001 &lt;&lt; Dog 5H) &middot; t5_r8 dry linear backup</div></div>';

  /* Theme & Main Tab Switching */
  document.getElementById("themeToggle").addEventListener("click", () => {
    const cur = htmlEl.getAttribute("data-theme");
    htmlEl.setAttribute("data-theme", cur === "dark" ? "light" : "dark");
    allViewers.forEach(v => v.render());
  });
  document.querySelectorAll("#mainTabs .tab-btn").forEach(btn => {
    btn.addEventListener("click", () => {
      const t = btn.dataset.tab;
      document.querySelectorAll("#mainTabs .tab-btn").forEach(b => b.classList.toggle("active", b === btn));
      document.querySelectorAll(".panel").forEach(p => p.classList.toggle("active", p.id === "tab-" + t));
      setTimeout(() => allViewers.forEach(v => v.resizeAndRender()), 30);
    });
  });
  window.addEventListener("resize", () => allViewers.forEach(v => v.resizeAndRender()));

  /* ============================================================
     TAB 1: LIVE 3D MD MOVIE THEATER
     ============================================================ */
  const MOVIE_ORDER = [
    "az01_apo_open_310K", "mpnn3_apo_closed_310K", "az18_apo_open_310K",
    "res3_apo_closed_350K", "res3_apo_closed_310K", "az01_apo_closed_310K",
    "mpnn3_apo_open_310K", "w5c_res3_apo_310K", "w5c_mpnn3_apo_310K",
    "w5c_mpnn3_ti_4h_rep1", "w5c_res3_ti_4h_rep1", "t5_r8_A0A016QLI0_478_ti_rep1",
    "w5b_bb04_v04_ti_4h_rep1"
  ];
  const MOVIE_LABELS = {
    az01_apo_open_310K: "az01 APO Open 310K (50 ns \u00b7 21.55 \u00c5 \u00b7 100% open)",
    mpnn3_apo_closed_310K: "mpnn3 APO Closed 310K (50 ns \u00b7 5.30 \u00c5 \u00b7 4.74 HBs)",
    az18_apo_open_310K: "az18 APO Open 310K (16.5 ns \u00b7 16.00 \u00c5 \u00b7 live open)",
    res3_apo_closed_350K: "res3 APO Closed 350K (20 ns \u00b7 6.58 \u00c5 \u00b7 2.25 HBs)",
    res3_apo_closed_310K: "res3 APO Closed 310K (50 ns \u00b7 6.30 \u00c5 \u00b7 2.52 HBs)",
    az01_apo_closed_310K: "az01 APO Closed 310K (50 ns \u00b7 5.42 \u00c5 \u00b7 4.27 HBs)",
    mpnn3_apo_open_310K: "mpnn3 APO Open 310K (19.3 ns \u00b7 18.34 \u00c5)",
    w5c_res3_apo_310K: "w5c_res3 APO 310K (50 ns \u00b7 1.27 \u00c5 core RMSD)",
    w5c_mpnn3_apo_310K: "w5c_mpnn3 APO 310K (50 ns \u00b7 2.15 \u00c5 core RMSD)",
    w5c_mpnn3_ti_4h_rep1: "w5c_mpnn3 TI_4H (20 ns \u00b7 90.5% dual \u00b7 80.2% shuttle)",
    w5c_res3_ti_4h_rep1: "w5c_res3 TI_4H (20 ns \u00b7 80.3% dual \u00b7 53.5% shuttle)",
    t5_r8_A0A016QLI0_478_ti_rep1: "t5_r8 TI_ASN (20 ns \u00b7 dry linear backup \u00b7 0.005 H2O)",
    w5b_bb04_v04_ti_4h_rep1: "bb04_v04 TI_4H (20 ns \u00b7 water-flooded 2.64 H2O \u00b7 0%)"
  };

  function makeSvgLinePath(xs, ys, xMin, xMax, yMin, yMax, px0, px1, py0, py1) {
    const pts = [];
    for (let i = 0; i < xs.length; i++) {
      if (ys[i] === null || ys[i] === undefined || !Number.isFinite(ys[i])) continue;
      const sx = px0 + ((xs[i] - xMin) / Math.max(1e-6, xMax - xMin)) * (px1 - px0);
      const sy = py1 - ((ys[i] - yMin) / Math.max(1e-6, yMax - yMin)) * (py1 - py0);
      pts.push(sx.toFixed(1) + "," + sy.toFixed(1));
    }
    return pts.join(" ");
  }

  function MoviePane(side) {
    this.side = side;
    this.sel = document.getElementById("movieSel" + side);
    this.playBtn = document.getElementById("playBtn" + side);
    this.scrub = document.getElementById("scrub" + side);
    this.frameLbl = document.getElementById("frameLbl" + side);
    this.metricsEl = document.getElementById("metrics" + side);
    this.svgEl = document.getElementById("svgTs" + side);
    this.toolsEl = document.getElementById("movieTools" + side);
    this.viewer = new window.KryptonCartoonViewer("movieCanvas" + side, { showHost: true, showHbonds: true });
    allViewers.push(this.viewer);

    this.movieId = null;
    this.frameIdx = 0;
    this.playing = false;
    this.speed = 1.0;
    this.timer = null;

    const self = this;
    MOVIE_ORDER.forEach(mk => {
      if (!B.movies[mk]) return;
      const opt = document.createElement("option");
      opt.value = mk;
      opt.textContent = MOVIE_LABELS[mk] || mk;
      self.sel.appendChild(opt);
    });

    this.sel.addEventListener("change", () => self.loadMovie(self.sel.value));
    this.playBtn.addEventListener("click", () => self.togglePlay());
    this.scrub.addEventListener("input", () => { self.setFrame(parseInt(self.scrub.value, 10) || 0); });
    document.getElementById("prevBtn" + side).addEventListener("click", () => self.setFrame((self.frameIdx - 1 + self.nFrames()) % self.nFrames()));
    document.getElementById("nextBtn" + side).addEventListener("click", () => self.setFrame((self.frameIdx + 1) % self.nFrames()));
    document.getElementById("resetBtn" + side).addEventListener("click", () => self.viewer.setCamera(self.viewer.focusMode));

    this.toolsEl.querySelectorAll("[data-spd]").forEach(btn => {
      btn.addEventListener("click", () => {
        self.speed = parseFloat(btn.dataset.spd) || 1.0;
        self.toolsEl.querySelectorAll("[data-spd]").forEach(b => b.classList.toggle("active", b === btn));
        if (self.playing) { self.stop(); self.play(); }
      });
    });
    this.toolsEl.querySelectorAll("[data-mcam]").forEach(btn => {
      btn.addEventListener("click", () => {
        self.toolsEl.querySelectorAll("[data-mcam]").forEach(b => b.classList.toggle("active", b === btn));
        self.viewer.setCamera(btn.dataset.mcam);
      });
    });
    this.toolsEl.querySelectorAll("[data-mtog]").forEach(btn => {
      btn.addEventListener("click", () => {
        const k = btn.dataset.mtog;
        if (k === "mode") {
          const m = self.viewer.toggle("renderMode");
          btn.textContent = m === "cartoon" ? "Cartoon" : "Tube";
          btn.classList.toggle("active", m === "tube");
        } else if (k === "hb") {
          btn.classList.toggle("active", self.viewer.toggle("showHbonds"));
        }
      });
    });
  }
  MoviePane.prototype.nFrames = function () {
    const mv = B.movies[this.movieId];
    return mv && mv.frames ? mv.frames.length : 22;
  };
  MoviePane.prototype.loadMovie = function (mk) {
    if (!B.movies[mk]) return;
    this.movieId = mk;
    this.sel.value = mk;
    const mv = B.movies[mk];
    this.frameIdx = 0;
    this.scrub.max = String(Math.max(0, mv.frames.length - 1));
    this.scrub.value = "0";
    this.viewer.load(mv.frames[0], { cam: this.viewer.focusMode || "overview" });
    this.renderTsSvg();
    this.updateFrameUI();
  };
  MoviePane.prototype.setFrame = function (idx) {
    const mv = B.movies[this.movieId];
    if (!mv) return;
    this.frameIdx = Math.max(0, Math.min(mv.frames.length - 1, idx));
    this.scrub.value = String(this.frameIdx);
    this.viewer.loadFrame(mv.frames[this.frameIdx]);
    this.updateFrameUI();
  };
  MoviePane.prototype.updateFrameUI = function () {
    const mv = B.movies[this.movieId];
    if (!mv) return;
    const fr = mv.frames[this.frameIdx];
    const m = fr.m || {};
    this.frameLbl.textContent = "Frame " + (this.frameIdx + 1) + "/" + mv.frames.length + " \u00b7 " + fmt(fr.t_ns, 2) + " ns";

    let pills = '<span class="mpill"><span class="k">Time</span><span class="v">' + fmt(fr.t_ns, 2) + ' ns</span></span>';
    if (!mv.is_holo) {
      const openState = m.is_open != null ? (m.is_open >= 0.5 ? "OPEN" : "CLOSED") : (m.d_wall_A != null ? (m.d_wall_A >= 12.22 ? "OPEN" : "CLOSED") : "\u2014");
      pills += '<span class="mpill"><span class="k">d_wall</span><span class="v">' + fmt(m.d_wall_A, 2) + ' &Aring;</span></span>';
      pills += '<span class="mpill"><span class="k">n_HB_cross</span><span class="v">' + fmt(m.n_HB_cross, 2) + '</span></span>';
      pills += '<span class="mpill"><span class="k">core_rmsd</span><span class="v">' + fmt(m.core_rmsd_A, 2) + ' &Aring;</span></span>';
      if (m.n_water_cleft != null) pills += '<span class="mpill"><span class="k">cleft H2O</span><span class="v">' + fmt(m.n_water_cleft, 0) + '</span></span>';
      else if (m.waters_4A_nz != null) pills += '<span class="mpill"><span class="k">H2O(4&Aring;)</span><span class="v">' + fmt(m.waters_4A_nz, 0) + '</span></span>';
      pills += '<span class="mpill"><span class="k">State</span><span class="v" style="color:' + (openState === "OPEN" ? "var(--teal)" : "var(--coral)") + '">' + openState + '</span></span>';
    } else {
      pills += '<span class="mpill"><span class="k">d(NZ-CG)</span><span class="v">' + fmt(m.d_nz_cg_A, 2) + ' &Aring;</span></span>';
      pills += '<span class="mpill"><span class="k">H2O(4&Aring; NZ)</span><span class="v">' + fmt(m.waters_4A_nz, 0) + '</span></span>';
      pills += '<span class="mpill"><span class="k">core_rmsd</span><span class="v">' + fmt(m.core_rmsd_A, 2) + ' &Aring;</span></span>';
      pills += '<span class="mpill"><span class="k">d(Glu-Lys)</span><span class="v">' + fmt(m.d_glu_lys_A, 2) + ' &Aring;</span></span>';
      pills += '<span class="mpill"><span class="k">dual_reach</span><span class="v">' + (m.p_dual_reach >= 0.5 ? "YES" : "NO") + '</span></span>';
      pills += '<span class="mpill"><span class="k">shuttle</span><span class="v">' + (m.p_shuttle >= 0.5 ? "YES" : "NO") + '</span></span>';
    }
    this.metricsEl.innerHTML = pills;

    // Move vertical playhead cursor on SVG
    const cursor = document.getElementById("cursor-" + this.side);
    if (cursor && this._tsMeta) {
      const x = this._tsMeta.px0 + ((fr.t_ns - this._tsMeta.xMin) / Math.max(1e-6, this._tsMeta.xMax - this._tsMeta.xMin)) * (this._tsMeta.px1 - this._tsMeta.px0);
      cursor.setAttribute("x1", x.toFixed(1));
      cursor.setAttribute("x2", x.toFixed(1));
    }
  };
  MoviePane.prototype.renderTsSvg = function () {
    const mv = B.movies[this.movieId];
    if (!mv) return;
    const tArr = timeNsArr(mv);
    const ser = mv.timeseries.series;
    const W = 560, H = 165, px0 = 46, px1 = 516, py0 = 20, py1 = 132;
    const xMin = 0, xMax = tArr.length ? Math.max(tArr[tArr.length - 1], 1) : 20;
    this._tsMeta = { px0, px1, py0, py1, xMin, xMax };

    let svg = '<svg viewBox="0 0 ' + W + ' ' + H + '" width="100%" style="cursor:pointer;" id="tsSvgEl-' + this.side + '">';
    // Grid & X-axis
    for (let i = 0; i <= 4; i++) {
      const gx = px0 + (i / 4) * (px1 - px0);
      const tv = xMin + (i / 4) * (xMax - xMin);
      svg += '<line x1="' + gx.toFixed(1) + '" y1="' + py0 + '" x2="' + gx.toFixed(1) + '" y2="' + py1 + '" stroke="var(--line-soft)" stroke-width="1"/>';
      svg += '<text x="' + gx.toFixed(1) + '" y="' + (py1 + 14) + '" text-anchor="middle" font-size="9.5" fill="var(--muted)">' + tv.toFixed(1) + ' ns</text>';
    }
    if (!mv.is_holo) {
      const dw = ser.d_wall_A || [], hb = ser.n_HB_cross || [];
      const yMaxL = Math.max(26, Math.ceil(Math.max.apply(null, dw.filter(x => x != null).concat([20])) / 5) * 5);
      const yMaxR = Math.max(6, Math.ceil(Math.max.apply(null, hb.filter(x => x != null).concat([4]))));
      for (let i = 0; i <= 4; i++) {
        const gy = py1 - (i / 4) * (py1 - py0);
        svg += '<line x1="' + px0 + '" y1="' + gy.toFixed(1) + '" x2="' + px1 + '" y2="' + gy.toFixed(1) + '" stroke="var(--line-soft)" stroke-width="1"/>';
        svg += '<text x="' + (px0 - 5) + '" y="' + (gy + 3).toFixed(1) + '" text-anchor="end" font-size="9.5" fill="var(--teal)">' + (i / 4 * yMaxL).toFixed(0) + '</text>';
        svg += '<text x="' + (px1 + 5) + '" y="' + (gy + 3).toFixed(1) + '" text-anchor="start" font-size="9.5" fill="var(--coral)">' + (i / 4 * yMaxR).toFixed(1) + '</text>';
      }
      // 12.22 A gate
      const yGate = py1 - (12.22 / yMaxL) * (py1 - py0);
      svg += '<line x1="' + px0 + '" y1="' + yGate.toFixed(1) + '" x2="' + px1 + '" y2="' + yGate.toFixed(1) + '" stroke="#0d9488" stroke-dasharray="4 3" stroke-width="1.1" opacity="0.7"/>';
      svg += '<text x="' + (px1 - 3) + '" y="' + (yGate - 3).toFixed(1) + '" text-anchor="end" font-size="8.5" fill="var(--teal)">12.22 &Aring; open gate</text>';
      svg += '<polyline fill="none" stroke="#e14b32" stroke-width="1.6" opacity="0.85" points="' + makeSvgLinePath(tArr, hb, xMin, xMax, 0, yMaxR, px0, px1, py0, py1) + '"/>';
      svg += '<polyline fill="none" stroke="#0d9488" stroke-width="2.0" points="' + makeSvgLinePath(tArr, dw, xMin, xMax, 0, yMaxL, px0, px1, py0, py1) + '"/>';
      svg += '<text x="' + px0 + '" y="13" font-size="10" font-weight="700" fill="var(--teal)">d_wall_A (&Aring;, left)</text>';
      svg += '<text x="' + px1 + '" y="13" text-anchor="end" font-size="10" font-weight="700" fill="var(--coral)">n_HB_cross (right)</text>';
    } else {
      const dnz = ser.d_nz_cg_A || [], rms = ser.core_rmsd_A || [], wat = ser.waters_4A_nz || [];
      const yMaxL = 3.5;
      const yMaxR = Math.max(4, Math.ceil(Math.max.apply(null, wat.filter(x => x != null).concat([2]))));
      for (let i = 0; i <= 4; i++) {
        const gy = py1 - (i / 4) * (py1 - py0);
        svg += '<line x1="' + px0 + '" y1="' + gy.toFixed(1) + '" x2="' + px1 + '" y2="' + gy.toFixed(1) + '" stroke="var(--line-soft)" stroke-width="1"/>';
        svg += '<text x="' + (px0 - 5) + '" y="' + (gy + 3).toFixed(1) + '" text-anchor="end" font-size="9.5" fill="var(--teal)">' + (i / 4 * yMaxL).toFixed(1) + '</text>';
        svg += '<text x="' + (px1 + 5) + '" y="' + (gy + 3).toFixed(1) + '" text-anchor="start" font-size="9.5" fill="var(--blue)">' + (i / 4 * yMaxR).toFixed(0) + '</text>';
      }
      svg += '<polyline fill="none" stroke="#2563eb" stroke-width="1.5" opacity="0.82" points="' + makeSvgLinePath(tArr, wat, xMin, xMax, 0, yMaxR, px0, px1, py0, py1) + '"/>';
      svg += '<polyline fill="none" stroke="#7c3aed" stroke-width="1.7" points="' + makeSvgLinePath(tArr, rms, xMin, xMax, 0, yMaxL, px0, px1, py0, py1) + '"/>';
      svg += '<polyline fill="none" stroke="#0d9488" stroke-width="2.0" points="' + makeSvgLinePath(tArr, dnz, xMin, xMax, 0, yMaxL, px0, px1, py0, py1) + '"/>';
      svg += '<text x="' + px0 + '" y="13" font-size="10" font-weight="700" fill="var(--teal)">d(NZ-CG) &Aring;</text>';
      svg += '<text x="' + (px0 + 95) + '" y="13" font-size="10" font-weight="700" fill="var(--violet)">core_rmsd &Aring;</text>';
      svg += '<text x="' + px1 + '" y="13" text-anchor="end" font-size="10" font-weight="700" fill="var(--blue)">waters_4A_nz (right)</text>';
    }
    svg += '<line id="cursor-' + this.side + '" x1="' + px0 + '" y1="' + py0 + '" x2="' + px0 + '" y2="' + py1 + '" stroke="var(--amber)" stroke-width="2.2"/>';
    svg += '</svg>';
    this.svgEl.innerHTML = svg;

    const svgNode = document.getElementById("tsSvgEl-" + this.side);
    const self = this;
    svgNode.addEventListener("click", e => {
      const rect = svgNode.getBoundingClientRect();
      const vx = ((e.clientX - rect.left) / rect.width) * W;
      const frac = Math.max(0, Math.min(1, (vx - px0) / (px1 - px0)));
      const targetT = xMin + frac * (xMax - xMin);
      let bestI = 0, bestD = 1e9;
      for (let i = 0; i < mv.frames.length; i++) {
        const d = Math.abs(mv.frames[i].t_ns - targetT);
        if (d < bestD) { bestD = d; bestI = i; }
      }
      self.setFrame(bestI);
    });
  };
  MoviePane.prototype.play = function () {
    if (this.playing) return;
    this.playing = true;
    this.playBtn.textContent = "Pause";
    this.playBtn.classList.add("play-on");
    const self = this;
    const ms = Math.round(360 / (this.speed || 1));
    this.timer = setInterval(() => {
      self.setFrame((self.frameIdx + 1) % self.nFrames());
    }, ms);
  };
  MoviePane.prototype.stop = function () {
    this.playing = false;
    this.playBtn.textContent = "Play";
    this.playBtn.classList.remove("play-on");
    if (this.timer) { clearInterval(this.timer); this.timer = null; }
  };
  MoviePane.prototype.togglePlay = function () {
    if (this.playing) this.stop(); else this.play();
  };

  const paneL = new MoviePane("L");
  const paneR = new MoviePane("R");

  const PRESETS = {
    A: ["az01_apo_open_310K", "mpnn3_apo_closed_310K"],
    B: ["az18_apo_open_310K", "res3_apo_closed_350K"],
    C: ["w5c_mpnn3_ti_4h_rep1", "w5c_res3_ti_4h_rep1"],
    D: ["t5_r8_A0A016QLI0_478_ti_rep1", "w5b_bb04_v04_ti_4h_rep1"]
  };
  function applyPreset(key) {
    const p = PRESETS[key] || PRESETS.A;
    paneL.stop(); paneR.stop();
    paneL.loadMovie(p[0]);
    paneR.loadMovie(p[1]);
    document.querySelectorAll("#moviePresets [data-preset]").forEach(b => b.classList.toggle("active", b.dataset.preset === key));
  }
  document.querySelectorAll("#moviePresets [data-preset]").forEach(b => {
    b.addEventListener("click", () => applyPreset(b.dataset.preset));
  });
  document.getElementById("btnPlayBoth").addEventListener("click", () => { paneL.play(); paneR.play(); });
  document.getElementById("btnPauseBoth").addEventListener("click", () => { paneL.stop(); paneR.stop(); });
  document.getElementById("btnSyncFrames").addEventListener("click", () => { paneL.setFrame(0); paneR.setFrame(0); });
  applyPreset("A");

  /* ============================================================
     TAB 2: APO VS HOLO & MULTI-HOST 3D EXPLORER (ALL 49)
     ============================================================ */
  const EXPLORER_DESIGNS = [
    { id: "az18", label: "az18 (Opt1A-v2 Lead)" },
    { id: "az13", label: "az13 (Opt1A-v2)" },
    { id: "az01", label: "az01 (Opt1A Open)" },
    { id: "w5c_res3", label: "w5c_res3" },
    { id: "w5c_mpnn3", label: "w5c_mpnn3" },
    { id: "t5_r8", label: "t5_r8 (Linear)" },
    { id: "Spy003", label: "Spy003 (Ctrl)" },
    { id: "Dog", label: "Dog (Ctrl)" },
    { id: "v43_bb03", label: "v43_bb03" },
    { id: "bb04_v04", label: "bb04_v04" }
  ];
  const VARIANT_LABELS = {
    af3_apo_open: "AF3 APO Open", af3_apo_closed: "AF3 APO Closed", af3_apo: "AF3 APO", chai1_apo: "Chai-1 APO",
    af3_holo: "AF3 Holo", chai1_holo: "Chai-1 Holo", gfp172: "sfGFP-172", gfp22: "sfGFP-22",
    igg_ch3: "IgG CH3", igg_hcc: "IgG HC_C", dimer_igg_ch3: "Dimeric 1HZH IgG CH3"
  };
  const APO_VARIANTS = ["af3_apo_open", "af3_apo_closed", "af3_apo", "chai1_apo"];
  const HOLO_VARIANTS = ["af3_holo", "chai1_holo", "gfp172", "gfp22", "igg_ch3", "igg_hcc", "dimer_igg_ch3"];

  const expViewerL = new window.KryptonCartoonViewer("expCanvasL", { showHost: true, showHbonds: true });
  const expViewerR = new window.KryptonCartoonViewer("expCanvasR", { showHost: true, showHbonds: true });
  allViewers.push(expViewerL, expViewerR);

  let curDesign = "az18";
  let curApoKey = null, curHoloKey = null;

  function bindExpTools(toolsId, viewer, isRight) {
    const bar = document.getElementById(toolsId);
    bar.querySelectorAll("[data-ecam]").forEach(btn => {
      btn.addEventListener("click", () => {
        bar.querySelectorAll("[data-ecam]").forEach(b => b.classList.toggle("active", b === btn));
        viewer.setCamera(btn.dataset.ecam);
      });
    });
    bar.querySelectorAll("[data-etog]").forEach(btn => {
      btn.addEventListener("click", () => {
        const k = btn.dataset.etog;
        if (k === "mode") {
          const m = viewer.toggle("renderMode");
          btn.textContent = m === "cartoon" ? "Cartoon" : "Tube";
          btn.classList.toggle("active", m === "tube");
        } else if (k === "host") {
          const on = viewer.toggle("showHost");
          btn.textContent = "Host: " + (on ? "On" : "Off");
          btn.classList.toggle("active", on);
        } else if (k === "hb") {
          btn.classList.toggle("active", viewer.toggle("showHbonds"));
        } else if (k === "spin") {
          btn.classList.toggle("active", viewer.toggle("autoSpin"));
        }
      });
    });
    document.getElementById(isRight ? "expResetR" : "expResetL").addEventListener("click", () => viewer.setCamera(viewer.focusMode));
  }
  bindExpTools("expToolsL", expViewerL, false);
  bindExpTools("expToolsR", expViewerR, true);

  function buildDesignSummaryCards(desId) {
    const cards = [];
    const addCard = (title, val, sub) => {
      cards.push('<div class="scard"><div class="xs muted fw7">' + esc(title) + '</div><div class="mono fw7" style="font-size:15px;color:var(--teal);margin:2px 0;">' + esc(val) + '</div><div class="xs muted">' + esc(sub) + '</div></div>');
    };
    if (desId === "az18" || desId === "az13") {
      const r = (B.tables.option1a_v2 || []).find(x => x.design_id.startsWith(desId));
      if (r) {
        addCard("AF3 APO1x HB-Zipped", r.af3_apo1x_hb_zipped + "/" + r.af3_apo1x_n, "zipped=" + r.af3_apo1x_zipped + ", med d_wall=" + fmt(r.af3_apo1x_med_d_wall_A, 2) + " A");
        addCard("Chai-1 APO1x HB-Zipped", r.chai1_apo1x_hb_zipped + "/" + r.chai1_apo1x_n, "zipped=" + r.chai1_apo1x_zipped + ", med d_wall=" + fmt(r.chai1_apo1x_med_d_wall_A, 2) + " A");
        addCard("AF3 Holo / Cat Pass", fmt(r.af3_holo_max_ipsae, 4) + " (" + r.af3_holo_n_cat_pass + "/15)", "core RMSD=" + fmt(r.af3_apo1x_med_core_rmsd_A, 3) + " A, b34=" + fmt(r.af3_apo1x_med_b34_rmsd_A, 2) + " A");
        addCard("APO2x Domain-Swap Gate", "ipSAE " + fmt(r.af3_apo2x_max_ipsae, 4), "max ipTM=" + fmt(r.af3_apo2x_max_iptm, 2) + ", med ipTM=" + fmt(r.af3_apo2x_med_iptm, 2));
      }
    } else if (desId === "az01") {
      const r = (B.tables.option1a_antizip || []).find(x => x.design_id.startsWith("az01"));
      const t2 = (B.tables.option1a_tier2_az01 || [])[0];
      if (r) {
        addCard("Opt1A Anti-Flip Guard", "PASS (" + r.af3_apo1x_hb_zipped + "/15 AF3, " + r.chai1_apo1x_hb_zipped + "/5 Chai-1)", "coreR=" + fmt(r.af3_apo1x_med_core_rmsd_A, 3) + " A, Holo=" + fmt(r.af3_holo_max_ipsae, 4));
      }
      if (t2) {
        addCard("Multi-Host Loops (0 Clash)", "GFP172=" + fmt(t2.gfp172_ipsae, 3) + " / GFP22=" + fmt(t2.gfp22_ipsae, 3), "Halo=" + fmt(t2.halo_ipsae, 3) + ", CH3=" + fmt(t2.ch3_ipsae, 3) + ", HCC=" + fmt(t2.hcc_ipsae, 3));
      }
      if (az01Open.mean_d_wall_A) {
        addCard("APO Open 310K MD (50 ns)", fmt(az01Open.mean_d_wall_A, 2) + " A (100% open)", "n_HB_cross=" + fmt(az01Open.mean_n_HB_cross, 3));
      }
    } else if (desId === "w5c_res3" || desId === "w5c_mpnn3") {
      const key = desId === "w5c_res3" ? "w5c_arm2B_s1_res3_E86_Q91_T2" : "w5c_arm2B_s1_mpnn3_E86_Q91_T2";
      const w = (B.tables.wave5c_portfolio || []).find(x => x.design_id === key);
      const ti = desId === "w5c_res3" ? tiRes3 : tiMpnn3;
      const apo = (desId === "w5c_res3" ? B.movies.w5c_res3_apo_310K : B.movies.w5c_mpnn3_apo_310K).summary;
      if (w) {
        addCard("AF3 Holo / Multi-Host", "Holo=" + fmt(w.holo_max_ipsae, 3) + ", CH3=" + fmt(w.igg_ch3_max_ipsae_tag, 3), "GFP172=" + fmt(w.gfp172_5g_max_ipsae_tag, 3) + ", Chai-1 Holo=" + fmt(w.chai1_holo_max_ipsae, 3));
      }
      if (ti) {
        addCard("TI_4H MD (20 ns)", (ti.mean_p_dual_reach * 100).toFixed(1) + "% dual / " + (ti.mean_p_shuttle * 100).toFixed(1) + "% shuttle", "H2O(4A)=" + fmt(ti.mean_waters_4A_nz, 3) + ", hb_od1_prot=" + fmt(ti.mean_n_hb_od1_prot, 3));
      }
      if (apo) {
        addCard("APO 310K Core RMSD (50 ns)", fmt(apo.mean_core_rmsd_A, 3) + " A", "max=" + fmt(apo.max_core_rmsd_A, 3) + " A");
      }
    } else if (desId === "t5_r8") {
      const hm = (B.tables.t5_md_harvest || []).find(x => x.run_tag.startsWith("t5_r8"));
      if (hm) {
        addCard("t5_r8 TI_ASN MD (20 ns)", "core=" + fmt(hm.mean_core_rmsd_A, 3) + " A, H2O=" + fmt(hm.mean_waters_4A_nz, 3), "p_dual=" + (hm.mean_p_dual_reach * 100).toFixed(1) + "%, triad_HB=" + fmt(hm.mean_n_hb_od1_triad, 3));
      }
      const afHolo = (B.tables.t5_r8_af3 || []).filter(x => x.axis === "Track5_holo");
      if (afHolo.length) {
        const mx = Math.max.apply(null, afHolo.map(x => x.ipsae || 0));
        addCard("AF3 Track5_holo (10 samples)", "max ipSAE=" + fmt(mx, 4), "End-tag linear Lys-Asn backup (2 Cys: S50C/E60C)");
      }
    } else if (desId === "Spy003" || desId === "Dog") {
      const p1 = (B.tables.p1a_controls_qmmm || []).find(x => x.target_id === desId);
      if (p1) {
        addCard("P1-A Calibrated DFT QM/MM", fmt(p1.dft_tb300k_dag_eff, 2) + " kcal/mol", "TS1=" + fmt(p1.dft_tb300k_TS1, 2) + ", TS2=" + fmt(p1.dft_tb300k_TS2, 2) + ", n_valid=" + p1.n_valid + "/" + p1.n_snaps);
      }
      addCard("Role in Pipeline", desId === "Spy003" ? "Minimal Baseline Control (Patented)" : "Negative Catalytic Control (Patented)", "Orthogonal AF3 + Chai-1 structural references");
    } else if (desId === "bb04_v04") {
      const w = (B.tables.wave5c_portfolio || []).find(x => x.design_id === "tB_B2_s3_T_inv_2_v04");
      const ti = B.movies.w5b_bb04_v04_ti_4h_rep1.summary;
      if (w) addCard("AF3 + Chai-1 Orthogonal", "Chai-1 Holo=" + fmt(w.chai1_holo_max_ipsae, 3), "102 aa MC_4H_inv (E53C / E56C)");
      if (ti) addCard("TI_4H MD (Water-Flooded)", "p_dual=0.0%, p_shuttle=0.0%", "waters_4A_nz=" + fmt(ti.mean_waters_4A_nz, 3) + " (water intrusion)");
    } else if (desId === "v43_bb03") {
      addCard("v43_bb03 (102 aa Scaffold)", "3 AF3 Conformations", "APO Open, APO Closed, and Holo aligned references");
    }
    document.getElementById("explorerSummaryCards").innerHTML = cards.join("");
  }

  function loadExplorerDesign(desId) {
    curDesign = desId;
    document.querySelectorAll("#explorerDesignBar [data-des]").forEach(b => b.classList.toggle("active", b.dataset.des === desId));

    const apoList = APO_VARIANTS.filter(v => B.structures[desId + "__" + v]).map(v => desId + "__" + v);
    const holoList = HOLO_VARIANTS.filter(v => B.structures[desId + "__" + v]).map(v => desId + "__" + v);

    const barL = document.getElementById("expStateBtnsL");
    barL.innerHTML = apoList.map((k, i) => {
      const v = k.split("__")[1];
      return '<button class="btn-xs' + (i === 0 ? " active" : "") + '" data-skey="' + k + '">' + esc(VARIANT_LABELS[v] || v) + '</button>';
    }).join("");
    barL.querySelectorAll("[data-skey]").forEach(btn => {
      btn.addEventListener("click", () => {
        barL.querySelectorAll("[data-skey]").forEach(b => b.classList.toggle("active", b === btn));
        curApoKey = btn.dataset.skey;
        document.getElementById("expKeyL").textContent = curApoKey;
        expViewerL.load(B.structures[curApoKey], { cam: expViewerL.focusMode || "overview" });
      });
    });

    const barR = document.getElementById("expStateBtnsR");
    barR.innerHTML = holoList.map((k, i) => {
      const v = k.split("__")[1];
      return '<button class="btn-xs' + (i === 0 ? " active" : "") + '" data-skey="' + k + '">' + esc(VARIANT_LABELS[v] || v) + '</button>';
    }).join("");
    barR.querySelectorAll("[data-skey]").forEach(btn => {
      btn.addEventListener("click", () => {
        barR.querySelectorAll("[data-skey]").forEach(b => b.classList.toggle("active", b === btn));
        curHoloKey = btn.dataset.skey;
        document.getElementById("expKeyR").textContent = curHoloKey;
        expViewerR.load(B.structures[curHoloKey], { cam: expViewerR.focusMode || "overview" });
      });
    });

    if (apoList.length) {
      curApoKey = apoList[0];
      document.getElementById("expKeyL").textContent = curApoKey;
      expViewerL.load(B.structures[curApoKey], { cam: "overview" });
    }
    if (holoList.length) {
      curHoloKey = holoList[0];
      document.getElementById("expKeyR").textContent = curHoloKey;
      expViewerR.load(B.structures[curHoloKey], { cam: "overview" });
    }
    buildDesignSummaryCards(desId);
  }

  const desBar = document.getElementById("explorerDesignBar");
  EXPLORER_DESIGNS.forEach(d => {
    const cnt = Object.keys(B.structures).filter(k => k.startsWith(d.id + "__")).length;
    const btn = document.createElement("button");
    btn.className = "btn-xs";
    btn.dataset.des = d.id;
    btn.textContent = d.label + " (" + cnt + ")";
    btn.addEventListener("click", () => loadExplorerDesign(d.id));
    desBar.appendChild(btn);
  });
  loadExplorerDesign("az18");

  /* ============================================================
     TAB 3: COMPLETE MD DYNAMICS COMPARISON (13 TRAJECTORIES)
     ============================================================ */
  const APO_MOVIES = [
    { id: "az01_apo_open_310K", label: "az01 Open 310K", col: "#0d9488", dash: "" },
    { id: "mpnn3_apo_open_310K", label: "mpnn3 Open 310K", col: "#0891b2", dash: "4 2" },
    { id: "az18_apo_open_310K", label: "az18 Open 310K", col: "#16a34a", dash: "" },
    { id: "w5c_res3_apo_310K", label: "w5c_res3 APO 310K", col: "#2563eb", dash: "" },
    { id: "w5c_mpnn3_apo_310K", label: "w5c_mpnn3 APO 310K", col: "#7c3aed", dash: "5 2" },
    { id: "res3_apo_closed_350K", label: "res3 Closed 350K", col: "#d97706", dash: "" },
    { id: "res3_apo_closed_310K", label: "res3 Closed 310K", col: "#ea580c", dash: "4 2" },
    { id: "az01_apo_closed_310K", label: "az01 Closed 310K", col: "#db2777", dash: "2 2" },
    { id: "mpnn3_apo_closed_310K", label: "mpnn3 Closed 310K", col: "#e11d48", dash: "" }
  ];
  const hiddenApo = {};

  function renderMultiCurveApoChart(targetId, field, yTitle, yMax, gateVal, gateLabel) {
    const W = 580, H = 290, px0 = 50, px1 = 562, py0 = 24, py1 = 224;
    let svg = '<svg viewBox="0 0 ' + W + ' ' + H + '" width="100%">';
    for (let i = 0; i <= 5; i++) {
      const gx = px0 + (i / 5) * (px1 - px0);
      svg += '<line x1="' + gx.toFixed(1) + '" y1="' + py0 + '" x2="' + gx.toFixed(1) + '" y2="' + py1 + '" stroke="var(--line-soft)"/>';
      svg += '<text x="' + gx.toFixed(1) + '" y="' + (py1 + 14) + '" text-anchor="middle" font-size="9.5" fill="var(--muted)">' + (i * 10) + ' ns</text>';
    }
    for (let i = 0; i <= 4; i++) {
      const gy = py1 - (i / 4) * (py1 - py0);
      svg += '<line x1="' + px0 + '" y1="' + gy.toFixed(1) + '" x2="' + px1 + '" y2="' + gy.toFixed(1) + '" stroke="var(--line-soft)"/>';
      svg += '<text x="' + (px0 - 6) + '" y="' + (gy + 3).toFixed(1) + '" text-anchor="end" font-size="9.5" fill="var(--muted)">' + (i / 4 * yMax).toFixed(1) + '</text>';
    }
    svg += '<text x="14" y="' + ((py0 + py1) / 2) + '" transform="rotate(-90 14 ' + ((py0 + py1) / 2) + ')" text-anchor="middle" font-size="10" font-weight="700" fill="var(--muted)">' + esc(yTitle) + '</text>';

    if (gateVal != null) {
      const yg = py1 - (gateVal / yMax) * (py1 - py0);
      svg += '<line x1="' + px0 + '" y1="' + yg.toFixed(1) + '" x2="' + px1 + '" y2="' + yg.toFixed(1) + '" stroke="#0d9488" stroke-dasharray="5 3" stroke-width="1.3"/>';
      svg += '<text x="' + (px1 - 4) + '" y="' + (yg - 4).toFixed(1) + '" text-anchor="end" font-size="9" font-weight="700" fill="var(--teal)">' + esc(gateLabel) + '</text>';
    }

    APO_MOVIES.forEach(cfg => {
      if (hiddenApo[cfg.id]) return;
      const mv = B.movies[cfg.id];
      if (!mv) return;
      const tArr = timeNsArr(mv);
      const yArr = mv.timeseries.series[field] || [];
      const pts = makeSvgLinePath(tArr, yArr, 0, 50, 0, yMax, px0, px1, py0, py1);
      svg += '<polyline fill="none" stroke="' + cfg.col + '" stroke-width="1.8" opacity="0.9"' + (cfg.dash ? ' stroke-dasharray="' + cfg.dash + '"' : '') + ' points="' + pts + '"/>';
    });

    // Legend 3x3 at bottom
    let lx = 26, ly = 252;
    APO_MOVIES.forEach((cfg, idx) => {
      const colIdx = idx % 3, rowIdx = Math.floor(idx / 3);
      const x = lx + colIdx * 182, y = ly + rowIdx * 13;
      const op = hiddenApo[cfg.id] ? "0.28" : "1.0";
      svg += '<g opacity="' + op + '"><line x1="' + x + '" y1="' + (y - 3) + '" x2="' + (x + 14) + '" y2="' + (y - 3) + '" stroke="' + cfg.col + '" stroke-width="2.2"' + (cfg.dash ? ' stroke-dasharray="' + cfg.dash + '"' : '') + '/>';
      svg += '<text x="' + (x + 18) + '" y="' + y + '" font-size="9" fill="var(--ink)">' + esc(cfg.label) + '</text></g>';
    });
    svg += '</svg>';
    document.getElementById(targetId).innerHTML = svg;
  }

  function renderTiSummaryChart() {
    const TI_CFG = [
      { id: "w5c_mpnn3_ti_4h_rep1", name: "w5c_mpnn3", sub: "0.013 H2O" },
      { id: "w5c_res3_ti_4h_rep1", name: "w5c_res3", sub: "0.117 H2O" },
      { id: "t5_r8_A0A016QLI0_478_ti_rep1", name: "t5_r8 (Linear)", sub: "0.005 H2O*" },
      { id: "w5b_bb04_v04_ti_4h_rep1", name: "bb04_v04", sub: "2.638 H2O" }
    ];
    const W = 580, H = 290, px0 = 48, px1 = 532, py0 = 26, py1 = 228;
    let svg = '<svg viewBox="0 0 ' + W + ' ' + H + '" width="100%">';
    for (let i = 0; i <= 4; i++) {
      const gy = py1 - (i / 4) * (py1 - py0);
      svg += '<line x1="' + px0 + '" y1="' + gy.toFixed(1) + '" x2="' + px1 + '" y2="' + gy.toFixed(1) + '" stroke="var(--line-soft)"/>';
      svg += '<text x="' + (px0 - 6) + '" y="' + (gy + 3).toFixed(1) + '" text-anchor="end" font-size="9.5" fill="var(--muted)">' + (i * 25) + '%</text>';
      svg += '<text x="' + (px1 + 6) + '" y="' + (gy + 3).toFixed(1) + '" text-anchor="start" font-size="9.5" fill="var(--blue)">' + (i * 0.75).toFixed(2) + '</text>';
    }
    svg += '<text x="' + (px1 + 6) + '" y="16" font-size="9" font-weight="700" fill="var(--blue)">waters_4A_nz</text>';
    // Spy003 reference line at 65.1%
    const ySpy = py1 - 0.651 * (py1 - py0);
    svg += '<line x1="' + px0 + '" y1="' + ySpy.toFixed(1) + '" x2="' + px1 + '" y2="' + ySpy.toFixed(1) + '" stroke="#0d9488" stroke-dasharray="5 3" stroke-width="1.3"/>';
    svg += '<text x="' + (px1 - 4) + '" y="' + (ySpy - 4).toFixed(1) + '" text-anchor="end" font-size="9" font-weight="700" fill="var(--teal)">Spy003 TI_4H p_dual_reach = 65.1%</text>';

    const grpW = (px1 - px0) / TI_CFG.length;
    const bw = 20;
    TI_CFG.forEach((c, idx) => {
      const s = (B.movies[c.id] && B.movies[c.id].summary) || {};
      const cx = px0 + idx * grpW + grpW * 0.5;
      const metrics = [
        { val: (s.mean_p_dual_reach || 0) * 100, max: 100, col: "#0d9488", lbl: ((s.mean_p_dual_reach || 0) * 100).toFixed(1) },
        { val: (s.mean_p_shuttle || 0) * 100, max: 100, col: "#7c3aed", lbl: ((s.mean_p_shuttle || 0) * 100).toFixed(1) },
        { val: (s.mean_n_hb_od1_prot || 0) * 100, max: 100, col: "#d97706", lbl: ((s.mean_n_hb_od1_prot || 0) * 100).toFixed(1) },
        { val: s.mean_waters_4A_nz || 0, max: 3.0, col: "#2563eb", lbl: fmt(s.mean_waters_4A_nz, 2) }
      ];
      const x0 = cx - (metrics.length * (bw + 3)) / 2;
      metrics.forEach((m, mi) => {
        const bh = Math.max(2, (Math.min(m.val, m.max) / m.max) * (py1 - py0));
        const bx = x0 + mi * (bw + 3), by = py1 - bh;
        svg += '<rect x="' + bx.toFixed(1) + '" y="' + by.toFixed(1) + '" width="' + bw + '" height="' + bh.toFixed(1) + '" rx="3" fill="' + m.col + '" opacity="0.9"/>';
        svg += '<text x="' + (bx + bw / 2).toFixed(1) + '" y="' + (by - 3).toFixed(1) + '" text-anchor="middle" font-size="8.5" font-weight="700" fill="var(--ink)">' + m.lbl + '</text>';
      });
      svg += '<text x="' + cx.toFixed(1) + '" y="' + (py1 + 14) + '" text-anchor="middle" font-size="10" font-weight="700" fill="var(--ink)">' + esc(c.name) + '</text>';
      svg += '<text x="' + cx.toFixed(1) + '" y="' + (py1 + 26) + '" text-anchor="middle" font-size="8.8" fill="var(--muted)">' + esc(c.sub) + '</text>';
    });
    svg += '<rect x="48" y="271" width="10" height="10" rx="2" fill="#0d9488"/><text x="62" y="280" font-size="9.5" fill="var(--muted)">p_dual_reach (%)</text>';
    svg += '<rect x="172" y="271" width="10" height="10" rx="2" fill="#7c3aed"/><text x="186" y="280" font-size="9.5" fill="var(--muted)">p_shuttle (%)</text>';
    svg += '<rect x="282" y="271" width="10" height="10" rx="2" fill="#d97706"/><text x="296" y="280" font-size="9.5" fill="var(--muted)">hb_od1_prot (% *t5_r8 triad=99.8%)</text>';
    svg += '<rect x="468" y="271" width="10" height="10" rx="2" fill="#2563eb"/><text x="482" y="280" font-size="9.5" fill="var(--muted)">waters_4A_nz</text>';
    svg += '</svg>';
    document.getElementById("chartTiSummary").innerHTML = svg;
  }

  function renderAllDynamicsCharts() {
    renderMultiCurveApoChart("chartApoDwall", "d_wall_A", "d_wall_A (A)", 28, 12.22, "Open Gate 12.22 A");
    renderMultiCurveApoChart("chartApoHb", "n_HB_cross", "n_HB_cross", 7, null, "");
    renderMultiCurveApoChart("chartApoRmsd", "core_rmsd_A", "core_rmsd_A (A)", 3.5, 2.5, "Stability Gate 2.5 A");
    renderTiSummaryChart();
  }

  const dynFilter = document.getElementById("dynSeriesFilter");
  dynFilter.innerHTML = '<span class="xs fw7 muted">Toggle APO curves:</span>';
  APO_MOVIES.forEach(cfg => {
    const b = document.createElement("button");
    b.className = "btn-xs active";
    b.textContent = cfg.label;
    b.style.borderLeft = "4px solid " + cfg.col;
    b.addEventListener("click", () => {
      hiddenApo[cfg.id] = !hiddenApo[cfg.id];
      b.classList.toggle("active", !hiddenApo[cfg.id]);
      renderAllDynamicsCharts();
    });
    dynFilter.appendChild(b);
  });
  renderAllDynamicsCharts();

  // All 13 MD summary table
  (function () {
    let html = '<table><thead><tr><th>Movie Run ID</th><th>Type</th><th>Family</th><th>Duration</th><th>d_wall / d_nz_cg</th><th>n_HB_cross / p_dual</th><th>p_shuttle / p_open</th><th>core_rmsd (A)</th><th>waters_4A_nz / cleft</th></tr></thead><tbody>';
    MOVIE_ORDER.forEach(mk => {
      const mv = B.movies[mk];
      if (!mv) return;
      const s = mv.summary || {};
      const ts = mv.timeseries.series || {};
      const tArr = timeNsArr(mv);
      const dur = s.sim_ns || s.duration_ns || (tArr.length ? tArr[tArr.length - 1] : null);
      const crm = s.mean_core_rmsd_A != null ? s.mean_core_rmsd_A : meanArr(ts.core_rmsd_A);
      if (!mv.is_holo) {
        const dw = s.mean_d_wall_A != null ? s.mean_d_wall_A : meanArr(ts.d_wall_A);
        const hb = s.mean_n_HB_cross != null ? s.mean_n_HB_cross : meanArr(ts.n_HB_cross);
        const w = s.mean_n_water_cleft != null ? s.mean_n_water_cleft : meanArr(ts.n_water_cleft);
        html += '<tr><td class="mono fw7">' + esc(mk) + '</td><td>APO</td><td class="mono">' + esc(mv.sys_family) + '</td><td class="mono">' + fmt(dur, 1) + ' ns</td>' +
          '<td class="mono">' + fmt(dw, 2) + ' A</td><td class="mono">' + fmt(hb, 3) + ' HB</td><td class="mono">' + (s.p_open != null ? (s.p_open * 100).toFixed(0) + '% open' : "\u2014") + '</td>' +
          '<td class="mono">' + fmt(crm, 3) + '</td><td class="mono">' + fmt(w, 1) + '</td></tr>';
      } else {
        html += '<tr><td class="mono fw7">' + esc(mk) + '</td><td>TI (' + esc(s.variant || "TI") + ')</td><td class="mono">' + esc(mv.sys_family) + '</td><td class="mono">' + fmt(dur, 1) + ' ns</td>' +
          '<td class="mono">' + fmt(s.d_nz_cg_mean_A, 3) + ' A</td><td class="mono">' + (s.mean_p_dual_reach != null ? (s.mean_p_dual_reach * 100).toFixed(1) + '% dual' : "\u2014") + '</td>' +
          '<td class="mono">' + (s.mean_p_shuttle != null ? (s.mean_p_shuttle * 100).toFixed(1) + '% shuttle' : "\u2014") + '</td>' +
          '<td class="mono">' + fmt(crm, 3) + '</td><td class="mono">' + fmt(s.mean_waters_4A_nz, 3) + '</td></tr>';
      }
    });
    html += '</tbody></table>';
    document.getElementById("mdSummaryTableWrap").innerHTML = html;
  })();

  /* ============================================================
     TAB 4: EVERYTHING WE RAN (ALL 11 VERIFIED TABLES)
     ============================================================ */
  function badge(txt, kind) {
    return '<span class="cell-pill ' + kind + '">' + esc(txt) + '</span>';
  }
  function makeGenericTable(rows, cols, rowClsFn) {
    let h = '<div class="tbl-wrap"><table><thead><tr>' + cols.map(c => '<th>' + esc(c.label) + '</th>').join("") + '</tr></thead><tbody>';
    rows.forEach(r => {
      const cls = rowClsFn ? rowClsFn(r) : "";
      h += '<tr class="' + cls + '">' + cols.map(c => '<td>' + (c.render ? c.render(r) : '<span class="mono">' + esc(fmt(r[c.key], c.dec)) + '</span>') + '</td>').join("") + '</tr>';
    });
    return h + '</tbody></table></div>';
  }

  function renderOpt1aTables() {
    const v2 = B.tables.option1a_v2 || [];
    const t1 = B.tables.option1a_antizip || [];
    const t2 = B.tables.option1a_tier2_az01 || [];

    let out = '<div class="card tbl-section"><div class="tbl-head"><h3>Table 1 &middot; Option 1A-v2 (az13..az20)</h3><span class="xs muted">8 designs &middot; Spotlight on az18 &amp; az13</span></div>' +
      '<div class="callout-teal small"><strong>Why az18 &amp; az13 Lead Option 1A-v2:</strong> <span class="mono">az18</span> achieved <strong>0/15 AF3</strong> and <strong>0/5 Chai-1</strong> <span class="mono">hb_zipped</span> (<span class="mono">0/15</span> AF3 zipped), <span class="mono">0.474 &Aring;</span> core RMSD, <span class="mono">4.480 &Aring;</span> &beta;3-&beta;4 RMSD, and <span class="mono">0.8957</span> Holo ipSAE (<span class="mono">15/15</span> cat pass). <span class="mono">az13</span> scored <span class="mono">1/15</span> AF3 <span class="mono">hb_zipped</span>, <span class="mono">0.468 &Aring;</span> core RMSD, and <span class="mono">apo2x=0.0105</span>.</div>';
    out += makeGenericTable(v2, [
      { label: "Design ID", render: r => '<span class="mono fw7">' + esc(r.design_id) + '</span>' },
      { label: "Group", key: "group" },
      { label: "AF3 hb_zip", render: r => badge(r.af3_apo1x_hb_zipped + "/" + r.af3_apo1x_n, r.af3_apo1x_hb_zipped <= 1 ? "pass" : (r.af3_apo1x_hb_zipped <= 4 ? "warn" : "fail")) },
      { label: "AF3 zip", render: r => '<span class="mono">' + fmt(r.af3_apo1x_zipped, 0) + '/' + fmt(r.af3_apo1x_n, 0) + '</span>' },
      { label: "Chai1 hb_zip", render: r => badge(r.chai1_apo1x_hb_zipped + "/" + r.chai1_apo1x_n, r.chai1_apo1x_hb_zipped === 0 ? "pass" : "warn") },
      { label: "Core RMSD", key: "af3_apo1x_med_core_rmsd_A", dec: 3 },
      { label: "b34 RMSD", key: "af3_apo1x_med_b34_rmsd_A", dec: 3 },
      { label: "Guard", render: r => r.fold_guard_pass ? badge("PASS", "pass") : badge("FAIL", "fail") },
      { label: "Holo ipSAE", render: r => badge(fmt(r.af3_holo_max_ipsae, 4), r.af3_holo_max_ipsae >= 0.85 ? "pass" : "fail") },
      { label: "Cat Pass", render: r => '<span class="mono">' + fmt(r.af3_holo_n_cat_pass, 0) + '/15</span>' },
      { label: "APO2x ipSAE / med ipTM", render: r => '<span class="mono">' + fmt(r.af3_apo2x_max_ipsae, 4) + ' / ' + fmt(r.af3_apo2x_med_iptm, 2) + '</span>' },
      { label: "E87 pKa", key: "propka_e87_pka", dec: 2 }
    ], r => r.design_id.startsWith("az18") || r.design_id.startsWith("az13") ? "spotlight" : "");
    out += '</div>';

    out += '<div class="card tbl-section"><div class="tbl-head"><h3>Table 2 &middot; Option 1A Anti-Zip (az01..az12) + Patched Anti-Flip Guard</h3><span class="xs muted">12 designs</span></div>' +
      '<div class="callout-honest small"><strong>Patched Anti-Flip Guard Diagnosis:</strong> All 5 <span class="mono">mpnn3</span> variants (<span class="mono">az02, az04, az07, az09, az11</span>) suffered APO domain-swap/strand-flip misfolding (<span class="mono">coreR=3.228&ndash;3.760 &Aring;</span>, <span class="mono">b34R=21.277&ndash;22.384 &Aring;</span>, <span class="mono">14&ndash;15/15</span> AF3 + <span class="mono">5/5</span> Chai-1 zipped) and were caught by <span class="mono">fold_guard_pass=0</span>, whereas <span class="mono">az01</span> passed cleanly (<span class="mono">coreR=0.528 &Aring;</span>, <span class="mono">Holo=0.9012</span>, <span class="mono">apo2x=0.0</span>).</div>';
    out += makeGenericTable(t1, [
      { label: "Design ID", render: r => '<span class="mono fw7">' + esc(r.design_id) + '</span>' },
      { label: "Parent", key: "parent" },
      { label: "Fold Guard", render: r => r.fold_guard_pass ? badge("PASS", "pass") : badge("FAIL", "fail") },
      { label: "AF3 hb_zip", render: r => '<span class="mono">' + fmt(r.af3_apo1x_hb_zipped, 0) + '/15</span>' },
      { label: "Chai1 hb_zip", render: r => '<span class="mono">' + fmt(r.chai1_apo1x_hb_zipped, 0) + '/5</span>' },
      { label: "Core RMSD", key: "af3_apo1x_med_core_rmsd_A", dec: 3 },
      { label: "b34 RMSD", key: "af3_apo1x_med_b34_rmsd_A", dec: 3 },
      { label: "Holo ipSAE", render: r => badge(fmt(r.af3_holo_max_ipsae, 4), r.af3_holo_max_ipsae >= 0.85 ? "pass" : (r.af3_holo_max_ipsae >= 0.6 ? "warn" : "fail")) },
      { label: "APO2x ipSAE / med ipTM", render: r => '<span class="mono">' + fmt(r.af3_apo2x_max_ipsae, 4) + ' / ' + fmt(r.af3_apo2x_med_iptm, 2) + '</span>' }
    ], r => r.design_id.startsWith("az01") ? "spotlight" : (!r.fold_guard_pass ? "failrow" : ""));
    out += '</div>';

    out += '<div class="card tbl-section"><div class="tbl-head"><h3>Table 3 &middot; Option 1A Tier-2 Multi-Host &amp; D37C Check (az01)</h3><span class="xs muted">1 design</span></div>';
    out += makeGenericTable(t2, [
      { label: "Design ID", render: r => '<span class="mono fw7">' + esc(r.design_id) + '</span>' },
      { label: "GFP-172 (cl)", render: r => '<span class="mono">' + fmt(r.gfp172_ipsae, 4) + ' (' + fmt(r.gfp172_clashes, 0) + ')</span>' },
      { label: "GFP-22 (cl)", render: r => '<span class="mono">' + fmt(r.gfp22_ipsae, 4) + ' (' + fmt(r.gfp22_clashes, 0) + ')</span>' },
      { label: "HaloTag (cl)", render: r => '<span class="mono">' + fmt(r.halo_ipsae, 4) + ' (' + fmt(r.halo_clashes, 0) + ')</span>' },
      { label: "IgG CH3 (cl)", render: r => '<span class="mono">' + fmt(r.ch3_ipsae, 4) + ' (' + fmt(r.ch3_clashes, 0) + ')</span>' },
      { label: "IgG HC_C (cl)", render: r => '<span class="mono">' + fmt(r.hcc_ipsae, 4) + ' (' + fmt(r.hcc_clashes, 0) + ')</span>' },
      { label: "Scrambled", key: "tag_scr_med_ipsae", dec: 4 },
      { label: "D37C Holo", render: r => badge(fmt(r.d37c_holo_max_ipsae, 4) + " (" + r.d37c_holo_n_cat + " cat)", "fail") },
      { label: "Top Cys", render: r => '<span class="mono">' + esc(r.cys_top1_res) + ' (' + esc(r.cys_top1_tier) + ')</span>' },
      { label: "Tier2 Pass", render: r => r.tier2_pass ? badge("PASS", "pass") : badge("FAIL", "fail") }
    ]);
    return out + '</div>';
  }

  function renderW5cTables() {
    const w5c = B.tables.wave5c_portfolio || [];
    const igg = B.tables.p2_dimeric_igg || [];
    const cys = B.tables.p2_single_cys || [];

    let out = '<div class="card tbl-section"><div class="tbl-head"><h3>Table 4 &middot; Wave 5C Portfolio (25 Designs)</h3><span class="xs muted">Arm 1 &amp; Arm 2 AF3 + Multi-Host + Chai-1</span></div>';
    out += makeGenericTable(w5c, [
      { label: "Design ID", render: r => '<span class="mono fw7">' + esc(r.design_id) + '</span>' },
      { label: "Arm", key: "arm" },
      { label: "Chem", key: "chemistry" },
      { label: "L", key: "L_c", dec: 0 },
      { label: "Holo ipSAE", render: r => '<span class="mono">' + fmt(r.holo_max_ipsae, 4) + '</span>' },
      { label: "GFP-172", render: r => '<span class="mono">' + fmt(r.gfp172_5g_max_ipsae_tag, 4) + '</span>' },
      { label: "IgG CH3", render: r => '<span class="mono">' + fmt(r.igg_ch3_max_ipsae_tag, 4) + '</span>' },
      { label: "IgG HC_C", render: r => '<span class="mono">' + fmt(r.igg_hcc_max_ipsae_tag, 4) + '</span>' },
      { label: "Chai-1 Holo", render: r => '<span class="mono">' + fmt(r.chai1_holo_max_ipsae, 4) + '</span>' },
      { label: "Chai-1 APO2x", render: r => '<span class="mono">' + fmt(r.chai1_apo2x_max_ipsae, 4) + '</span>' },
      { label: "Top Cys", render: r => '<span class="mono">' + esc(fmt(r.cys_top1_res)) + '</span>' }
    ]);
    out += '</div>';

    out += '<div class="card tbl-section"><div class="tbl-head"><h3>Table 5 &middot; P2 Dimeric 1HZH IgG1 Fc Evaluation (12 Runs)</h3><span class="xs muted">Full symmetric Fc dimer + Tag + Catcher</span></div>';
    out += makeGenericTable(igg, [
      { label: "Design ID", render: r => '<span class="mono fw7">' + esc(r.design_id) + '</span>' },
      { label: "Eval Mode", key: "eval_mode" },
      { label: "Joint Pass", render: r => '<span class="mono">' + fmt(r.n_joint_pass, 0) + '/' + fmt(r.n_samples, 0) + '</span>' },
      { label: "Dimer Pass", render: r => r.dimer_igg_pass ? badge("PASS", "pass") : badge("FAIL", "fail") },
      { label: "Best Tag ipSAE", render: r => '<span class="mono">' + fmt(r.best_ipsae_tag, 4) + '</span>' },
      { label: "Fc Dimer RMSD", key: "best_fc_dimer_rmsd_A", dec: 3 },
      { label: "Clashes C vs A/B", render: r => '<span class="mono">' + fmt(r.best_clashes_C_vs_A, 0) + ' / ' + fmt(r.best_clashes_C_vs_B, 0) + '</span>' },
      { label: "d_FcRn (A)", key: "best_d_fcrn_A", dec: 2 },
      { label: "d_CDR (A)", key: "best_d_cdr_A", dec: 2 }
    ], r => r.dimer_igg_pass ? "spotlight" : "");
    out += '</div>';

    out += '<div class="card tbl-section"><div class="tbl-head"><h3>Table 6 &middot; P2 Single-Cys Maleimide Verification (8 Mutants)</h3><span class="xs muted">WT vs 1-Cys AF3 Holo + APO1x + APO2x</span></div>';
    out += makeGenericTable(cys, [
      { label: "Mutant ID", render: r => '<span class="mono fw7">' + esc(r.mut_id) + '</span>' },
      { label: "Mut", key: "mut_label" },
      { label: "WT -> Cys Holo", render: r => '<span class="mono">' + fmt(r.wt_holo_max_ipsae, 3) + ' &rarr; ' + fmt(r.cys_holo_max_ipsae, 3) + '</span>' },
      { label: "Holo RMSD", key: "holo_wt_vs_cys_rmsd_A", dec: 3 },
      { label: "d(K-A) WT->Cys", render: r => '<span class="mono">' + fmt(r.wt_min_d_ka_A, 2) + ' &rarr; ' + fmt(r.cys_min_d_ka_A, 2) + '</span>' },
      { label: "APO1x pTM", render: r => '<span class="mono">' + fmt(r.wt_apo1x_med_ptm, 2) + ' &rarr; ' + fmt(r.cys_apo1x_med_ptm, 2) + '</span>' },
      { label: "APO2x ipSAE / ipTM", render: r => '<span class="mono">' + fmt(r.cys_apo2x_max_ipsae, 4) + ' / ' + fmt(r.cys_apo2x_max_iptm, 2) + '</span>' },
      { label: "Gate (<0.30)", render: r => r.cys_verify_pass_lt0p30 ? badge("PASS", "pass") : badge("WARN/FAIL", "warn") }
    ]);
    return out + '</div>';
  }

  function renderTrack5Tables() {
    const t5 = B.tables.option1b_track5 || [];
    const hm = B.tables.t5_md_harvest || [];
    const af = B.tables.t5_r8_af3 || [];

    let out = '<div class="card tbl-section"><div class="tbl-head"><h3>Table 7 &middot; Option 1B Track-5 Linear Backups (14 Candidates)</h3><span class="xs muted">PF01345 &amp; PF24346 screen</span></div>' +
      '<div class="callout-honest small"><strong>Why PF24346 Retired &amp; t5_r8 Won:</strong> All 14 Option 1B candidates (<span class="mono">t5_r9..t5_r22</span> across <span class="mono">PF01345</span> and <span class="mono">PF24346</span>) scored <span class="mono">tier1_pass=0</span> (<span class="mono">holo_n_cat_pass=0/None</span>, <span class="mono">apo2x_max_iptm=0.24&ndash;0.77</span>, and <span class="mono">t5_r16</span> failed FTO). By contrast, <span class="mono">t5_r8_A0A016QLI0_478</span> passed 10/10 AF3 cat + dry TI_ASN MD (<span class="mono">0.005</span> waters, <span class="mono">0.998</span> triad HB).</div>';
    out += makeGenericTable(t5, [
      { label: "Design ID", render: r => '<span class="mono fw7">' + esc(r.design_id) + '</span>' },
      { label: "Pfam", key: "pfam" },
      { label: "Holo ipSAE", render: r => '<span class="mono">' + fmt(r.holo_max_ipsae, 4) + '</span>' },
      { label: "Cat Pass", render: r => '<span class="mono">' + fmt(r.holo_n_cat_pass, 0) + '</span>' },
      { label: "APO1x pTM", key: "apo1x_med_ptm", dec: 3 },
      { label: "APO2x ipTM", key: "apo2x_max_iptm", dec: 2 },
      { label: "FTO OK", render: r => r.fto_ok ? badge("OK", "pass") : badge("FAIL", "fail") },
      { label: "Tier1 Pass", render: r => r.tier1_pass ? badge("PASS", "pass") : badge("FAIL", "fail") }
    ]);
    out += '</div>';

    out += '<div class="card tbl-section"><div class="tbl-head"><h3>Table 8 &middot; Track-5 MD Harvest (3 Runs)</h3><span class="xs muted">Why t5_r8 beat t5_r3</span></div>';
    out += makeGenericTable(hm, [
      { label: "Run Tag", render: r => '<span class="mono fw7">' + esc(r.run_tag) + '</span>' },
      { label: "Variant", key: "variant" },
      { label: "Core RMSD", key: "mean_core_rmsd_A", dec: 3 },
      { label: "d(NZ-CG)", key: "d_nz_cg_mean_A", dec: 3 },
      { label: "p_dual_reach", render: r => '<span class="mono">' + (r.mean_p_dual_reach != null ? (r.mean_p_dual_reach * 100).toFixed(1) + "%" : "\u2014") + '</span>' },
      { label: "p_shuttle", render: r => '<span class="mono">' + (r.mean_p_shuttle != null ? (r.mean_p_shuttle * 100).toFixed(1) + "%" : "\u2014") + '</span>' },
      { label: "hb_od1_triad", key: "mean_n_hb_od1_triad", dec: 3 },
      { label: "waters_4A_nz", key: "mean_waters_4A_nz", dec: 3 }
    ], r => r.run_tag.startsWith("t5_r8") ? "spotlight" : "");
    out += '</div>';

    out += '<div class="card tbl-section"><div class="tbl-head"><h3>Table 9 &middot; t5_r8_A0A016QLI0_478 AF3 Multi-Axis Runs (50 Samples)</h3><span class="xs muted">Track5_holo, APO, APO2x, HaloTag &amp; sfGFP loops</span></div>';
    out += makeGenericTable(af, [
      { label: "Axis", key: "axis" },
      { label: "Sample", key: "sample" },
      { label: "pTM", key: "ptm", dec: 2 },
      { label: "ipTM", key: "iptm", dec: 2 },
      { label: "ipSAE", key: "ipsae", dec: 4 },
      { label: "d(Lys-Asx)", key: "d_lys_asx_A", dec: 2 },
      { label: "d(Glu-Asx)", key: "d_glu_asx_A", dec: 2 },
      { label: "BD (deg)", key: "burgi_dunitz_deg", dec: 1 },
      { label: "Clashes", key: "heavy_clashes_lt2p2A", dec: 0 }
    ]);
    return out + '</div>';
  }

  function renderQmmmTables() {
    const p1a = B.tables.p1a_controls_qmmm || [];
    const p1b = B.tables.p1b_qmmm || {};
    const snaps = p1b.snaps || [];

    let out = '<div class="card tbl-section"><div class="tbl-head"><h3>Table 10 &middot; P1-A Calibrated DFT QM/MM Controls (Spy003, 4MLI, Dog)</h3><span class="xs muted">GPU4PySCF &omega;B97X-D3BJ / def2-TZVP // xTB</span></div>' +
      '<div class="callout-teal small"><strong>Calibration Separation Confirmed:</strong> <span class="mono">Spy003</span> (<span class="mono">21.44 kcal/mol</span>) &lt; <span class="mono">4MLI/Spy001</span> (<span class="mono">23.81 kcal/mol</span>) &lt;&lt; negative control <span class="mono">Dog 5H</span> (<span class="mono">39.12 kcal/mol</span>, <span class="mono">6/6</span> HE2 replaced). ' + esc(p1b.t5_r8_status || "") + '</div>';
    out += makeGenericTable(p1a, [
      { label: "Target", render: r => '<span class="mono fw7">' + esc(r.target_id) + '</span>' },
      { label: "Variant", key: "variant" },
      { label: "Valid", render: r => '<span class="mono">' + r.n_valid + '/' + r.n_snaps + '</span>' },
      { label: "xTB dE_eff", key: "xtb_tb300k_eff", dec: 2 },
      { label: "DFT TS1", key: "dft_tb300k_TS1", dec: 2 },
      { label: "DFT TI", key: "dft_tb300k_TI", dec: 2 },
      { label: "DFT TS2", key: "dft_tb300k_TS2", dec: 2 },
      { label: "DFT dG_eff (kcal/mol)", render: r => badge(fmt(r.dft_tb300k_dag_eff, 2), r.target_id === "Dog" ? "fail" : "pass") }
    ], r => r.target_id === "Dog" ? "failrow" : "spotlight");
    out += '</div>';

    out += '<div class="card tbl-section"><div class="tbl-head"><h3>Table 11 &middot; P1-B QM/MM Protocol Diagnostic (7 Snaps, 0/6 Valid)</h3><span class="xs muted">Transparent bug post-mortem</span></div>' +
      '<div class="callout-honest small"><strong>Transparent P1-B Y66 Oxyanion-Hole &amp; Glu-Routing Protocol Bug:</strong><br>' + esc(p1b.protocol_bug_note || "") + '</div>';
    out += makeGenericTable(snaps, [
      { label: "System", render: r => '<span class="mono fw7">' + esc(r.system) + '</span>' },
      { label: "Snap", key: "snap" },
      { label: "Included SC", render: r => '<span class="mono">' + esc((r.included_sc || []).join(", ")) + '</span>' },
      { label: "Glu Routing", render: r => badge(r.glu_routing_mode, "fail") },
      { label: "QC Valid", render: r => r.qmmm_snap_valid ? badge("VALID", "pass") : badge("INVALID", "fail") },
      { label: "min uH_mm", key: "min_key5_uH_mm_neg_A", dec: 3 },
      { label: "xTB dE_eff", key: "xtb_dE_dag_eff_kcal", dec: 2 },
      { label: "DFT TS1", key: "dft_dE_TS1_kcal", dec: 2 },
      { label: "DFT TS2", key: "dft_dE_TS2_kcal", dec: 2 },
      { label: "DFT dE_eff", key: "dft_dE_dag_eff_kcal", dec: 2 }
    ], () => "failrow");
    return out + '</div>';
  }

  function renderTableGroup(group) {
    const c = document.getElementById("tablesContainer");
    if (group === "opt1a") c.innerHTML = renderOpt1aTables();
    else if (group === "w5c") c.innerHTML = renderW5cTables();
    else if (group === "track5") c.innerHTML = renderTrack5Tables();
    else if (group === "qmmm") c.innerHTML = renderQmmmTables();
    else c.innerHTML = renderOpt1aTables() + renderW5cTables() + renderTrack5Tables() + renderQmmmTables();
  }
  document.querySelectorAll("#tableSubTabs [data-tgroup]").forEach(btn => {
    btn.addEventListener("click", () => {
      document.querySelectorAll("#tableSubTabs [data-tgroup]").forEach(b => b.classList.toggle("active", b === btn));
      renderTableGroup(btn.dataset.tgroup);
    });
  });
  renderTableGroup("opt1a");
})();
</script>
</body>
</html>
"""


def build_html(bundle_path: Path, out_path: Path) -> dict[str, Any]:
    raw_text = bundle_path.read_text(encoding="utf-8")
    bundle = json.loads(raw_text)
    _verify_no_nan_inf(bundle)

    compact_json = json.dumps(bundle, separators=(",", ":"), allow_nan=False)
    # Escape '</' inside JSON so HTML parser never mistakes embedded strings for closing tags
    safe_json = compact_json.replace("</", "<\\/")

    html = HTML_TEMPLATE.replace("__BUNDLE_JSON__", safe_json)
    out_path.parent.mkdir(parents=True, exist_ok=True)
    out_path.write_text(html, encoding="utf-8")
    return {
        "out_path": str(out_path),
        "bytes": len(html.encode("utf-8")),
        "mb": round(len(html.encode("utf-8")) / (1024 * 1024), 3),
        "n_structures": len(bundle.get("structures", {})),
        "n_movies": len(bundle.get("movies", {})),
        "n_tables": len(bundle.get("tables", {})),
    }


def main() -> None:
    ap = argparse.ArgumentParser(description="Build Option 1 Live Evidence HTML5 Dashboard")
    ap.add_argument("--bundle", default=str(DEFAULT_BUNDLE))
    ap.add_argument("--out", default=str(DEFAULT_OUT))
    args = ap.parse_args()
    info = build_html(Path(args.bundle), Path(args.out))
    print(json.dumps(info, indent=2))


if __name__ == "__main__":
    main()
