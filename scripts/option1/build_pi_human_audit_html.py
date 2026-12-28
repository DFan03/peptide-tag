#!/usr/bin/env python3
"""Build self-contained, zero-CDN Human PI Physical-Intuition Visual Audit HTML.

Reads the 100% geometry-verified JSON bundle:
  <HOME>/protein-design/peptide_tag/results/option1/pi_human_audit_bundle_2026-12-15.json
and emits:
  <HOME>/protein-design/peptide_tag/reports/peptide_tag_human_audit_2026-12-15.html
"""

from __future__ import annotations

import argparse
import json
import math
from pathlib import Path
from typing import Any


ROOT = Path("<HOME>/protein-design/peptide_tag")
DEFAULT_BUNDLE = ROOT / "results/option1/pi_human_audit_bundle_2026-12-15.json"
DEFAULT_OUT = ROOT / "reports/peptide_tag_human_audit_2026-12-15.html"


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
<title>peptide_tag &middot; PI Physical-Intuition Visual Audit</title>
<style>
:root {
  --bg: #f6f8fb;
  --surface: #ffffff;
  --subtle: #f1f5f9;
  --ink: #0f172a;
  --muted: #475569;
  --line: #cbd5e1;
  --line-soft: #e2e8f0;
  --teal: #0d9488;
  --teal-deep: #0f766e;
  --teal-bg: #f0fdfa;
  --coral: #dc2626;
  --coral-bg: #fef2f2;
  --amber: #d97706;
  --amber-bg: #fffbeb;
  --green: #16a34a;
  --green-bg: #f0fdf4;
  --blue: #2563eb;
  --blue-bg: #eff6ff;
  --violet: #7c3aed;
  --cyan: #0891b2;
  --slate: #64748b;
  --shadow: 0 2px 14px rgba(15, 23, 42, 0.06);
}
html[data-theme="dark"] {
  --bg: #0b1220;
  --surface: #131c2e;
  --subtle: #1d293f;
  --ink: #f1f5f9;
  --muted: #94a3b8;
  --line: #334155;
  --line-soft: #243146;
  --teal: #2dd4bf;
  --teal-deep: #14b8a6;
  --teal-bg: #0f2928;
  --coral: #fb7185;
  --coral-bg: #2c151d;
  --amber: #fbbf24;
  --amber-bg: #2a2010;
  --green: #4ade80;
  --green-bg: #112a1c;
  --blue: #60a5fa;
  --blue-bg: #13223a;
  --violet: #a78bfa;
  --cyan: #22d3ee;
  --slate: #94a3b8;
  --shadow: 0 4px 18px rgba(0, 0, 0, 0.42);
}
@media (prefers-color-scheme: dark) {
  html:not([data-theme="light"]) {
    --bg: #0b1220;
    --surface: #131c2e;
    --subtle: #1d293f;
    --ink: #f1f5f9;
    --muted: #94a3b8;
    --line: #334155;
    --line-soft: #243146;
    --teal: #2dd4bf;
    --teal-deep: #14b8a6;
    --teal-bg: #0f2928;
    --coral: #fb7185;
    --coral-bg: #2c151d;
    --amber: #fbbf24;
    --amber-bg: #2a2010;
    --green: #4ade80;
    --green-bg: #112a1c;
    --blue: #60a5fa;
    --blue-bg: #13223a;
    --violet: #a78bfa;
    --cyan: #22d3ee;
    --slate: #94a3b8;
    --shadow: 0 4px 18px rgba(0, 0, 0, 0.42);
  }
}
* { box-sizing: border-box; }
html { scroll-behavior: smooth; }
body {
  margin: 0;
  background: var(--bg);
  color: var(--ink);
  font-family: -apple-system, BlinkMacSystemFont, "Segoe UI", Roboto, Helvetica, Arial, sans-serif;
  line-height: 1.55;
  font-size: 14px;
}
.wrap { max-width: 1380px; margin: 0 auto; padding: 18px 20px 72px; }
h1, h2, h3, h4 {
  font-family: Georgia, "Times New Roman", serif;
  margin: 0 0 6px;
  letter-spacing: -0.012em;
  color: var(--ink);
}
.mono { font-family: "SF Mono", Menlo, Consolas, monospace; font-variant-numeric: tabular-nums; }
.small { font-size: 13px; }
.xs { font-size: 11.8px; }
.muted { color: var(--muted); }
.fw7 { font-weight: 700; }

.topbar {
  display: flex; flex-wrap: wrap; justify-content: space-between; align-items: center; gap: 10px;
  padding: 10px 16px; background: var(--surface); border: 1px solid var(--line-soft);
  border-radius: 12px; margin-bottom: 14px; box-shadow: var(--shadow);
}
.live-pill {
  display: inline-flex; align-items: center; gap: 7px; padding: 5px 12px;
  border-radius: 999px; background: var(--teal-bg); color: var(--teal);
  font-size: 12px; font-weight: 700; border: 1px solid rgba(13, 148, 136, 0.28);
}
.pulse { width: 8px; height: 8px; border-radius: 50%; background: var(--teal); }
.btn-ghost {
  cursor: pointer; padding: 6px 12px; border-radius: 8px; border: 1px solid var(--line);
  background: var(--subtle); color: var(--ink); font-size: 12px; font-weight: 600;
}
.btn-ghost:hover { border-color: var(--teal); }

.card {
  background: var(--surface); border: 1px solid var(--line-soft); border-radius: 16px;
  padding: 18px 20px; box-shadow: var(--shadow); margin-bottom: 18px;
}
.hero {
  background: linear-gradient(135deg, var(--surface) 0%, var(--teal-bg) 100%);
  border: 1px solid var(--line-soft);
}
.goal-strip {
  display: grid; grid-template-columns: repeat(auto-fit, minmax(220px, 1fr)); gap: 10px;
  margin-top: 12px; padding: 11px 14px; border-radius: 12px;
  background: var(--surface); border: 1px solid var(--line-soft);
}
.goal-item strong { display: block; font-size: 12.2px; color: var(--teal-deep); margin-bottom: 2px; }
.kpi-grid { display: grid; grid-template-columns: repeat(auto-fit, minmax(250px, 1fr)); gap: 12px; margin-top: 14px; }
.kpi {
  background: var(--surface); border: 1px solid var(--line-soft); border-radius: 12px;
  padding: 13px 15px; border-top: 3px solid var(--teal);
}
.kpi.warn { border-top-color: var(--amber); }
.kpi.blue { border-top-color: var(--blue); }
.kpi-val { font-size: 20px; font-weight: 800; color: var(--teal); margin: 4px 0; line-height: 1.2; }
.kpi.warn .kpi-val { color: var(--amber); }
.kpi.blue .kpi-val { color: var(--blue); }

.sec-head {
  display: flex; justify-content: space-between; align-items: flex-end;
  flex-wrap: wrap; gap: 10px; margin-bottom: 12px;
}
.sec-tag {
  display: inline-block; font-size: 11px; font-weight: 800; letter-spacing: 0.06em;
  text-transform: uppercase; color: var(--teal); margin-bottom: 3px;
}

.svg-flow-wrap {
  width: 100%; overflow-x: auto; border: 1px solid var(--line-soft);
  border-radius: 12px; background: var(--subtle); padding: 10px;
}

.graveyard-grid {
  display: grid; grid-template-columns: repeat(auto-fit, minmax(260px, 1fr)); gap: 10px; margin-top: 14px;
}
.dead-card {
  background: var(--coral-bg); border: 1px solid rgba(220, 38, 38, 0.25);
  border-left: 4px solid var(--coral); border-radius: 11px; padding: 11px 13px;
  display: flex; flex-direction: column; justify-content: space-between; gap: 8px;
}
.dead-card h4 { font-family: inherit; font-size: 13px; font-weight: 800; color: var(--coral); margin: 0 0 3px; }
.jump-btn {
  align-self: flex-start; cursor: pointer; padding: 5px 10px; border-radius: 7px;
  border: 1px solid var(--coral); background: var(--surface); color: var(--coral);
  font-size: 11.5px; font-weight: 700; transition: all 0.14s;
}
.jump-btn:hover { background: var(--coral); color: #fff; }

/* 3D Studio */
.studio-card { border: 1.5px solid rgba(13, 148, 136, 0.32); }
.scenario-tabs { display: grid; grid-template-columns: repeat(auto-fit, minmax(220px, 1fr)); gap: 7px; margin: 10px 0 12px; }
.scen-btn {
  cursor: pointer; text-align: left; padding: 9px 11px; border-radius: 10px;
  border: 1px solid var(--line); background: var(--subtle); color: var(--ink);
  font-size: 12px; font-weight: 700; transition: all 0.15s; line-height: 1.3;
}
.scen-btn:hover { border-color: var(--teal); }
.scen-btn.active { background: var(--teal); color: #fff; border-color: var(--teal); }
.scen-btn .sub { display: block; font-size: 11px; font-weight: 500; opacity: 0.86; margin-top: 2px; }

.intuition-box {
  background: var(--teal-bg); border: 1px solid rgba(13, 148, 136, 0.35);
  border-left: 5px solid var(--teal); border-radius: 12px; padding: 12px 15px; margin-bottom: 14px;
}
.intuition-head {
  display: flex; justify-content: space-between; align-items: center; flex-wrap: wrap; gap: 8px; margin-bottom: 6px;
}
.intuition-box ul { margin: 4px 0 0; padding-left: 18px; }
.intuition-box li { margin-bottom: 4px; font-size: 13px; }

.viewer-grid { display: grid; grid-template-columns: repeat(auto-fit, minmax(520px, 1fr)); gap: 14px; }
.viewer-pane {
  background: var(--surface); border: 1px solid var(--line-soft); border-radius: 14px;
  padding: 13px 14px; box-shadow: var(--shadow);
}
.pane-head { display: flex; justify-content: space-between; align-items: center; gap: 8px; flex-wrap: wrap; margin-bottom: 6px; }
.select-in {
  padding: 6px 10px; border-radius: 8px; border: 1px solid var(--line);
  background: var(--subtle); color: var(--ink); font-size: 12px; font-weight: 600;
  max-width: 100%; width: 100%;
}
.viewer-toolbar { display: flex; flex-wrap: wrap; gap: 5px; margin: 8px 0; align-items: center; }
.sep { width: 1px; height: 18px; background: var(--line); margin: 0 2px; }
.btn-xs {
  cursor: pointer; padding: 5px 9px; border-radius: 7px; border: 1px solid var(--line);
  background: var(--subtle); color: var(--ink); font-size: 11.5px; font-weight: 600;
}
.btn-xs:hover { border-color: var(--teal); }
.btn-xs.active { background: var(--teal); color: #fff; border-color: var(--teal); }
.btn-xs.play-on { background: var(--coral); color: #fff; border-color: var(--coral); }
.btn-xs.ph-toggle { border-color: var(--blue); color: var(--blue); background: var(--blue-bg); }
.btn-xs.ph-toggle.active { background: var(--blue); color: #fff; }
.canvas-wrap {
  width: 100%; height: 420px; border-radius: 11px; overflow: hidden;
  border: 1px solid var(--line-soft); background: var(--subtle); position: relative;
}
canvas { width: 100%; height: 100%; display: block; cursor: grab; }
canvas:active { cursor: grabbing; }
.scrubber-row { display: flex; align-items: center; gap: 8px; margin: 8px 0 6px; flex-wrap: wrap; }
.scrubber-row input[type=range] { flex: 1 1 160px; accent-color: var(--teal); cursor: pointer; }
.scrubber-row.hidden { display: none; }
.metric-strip { display: flex; flex-wrap: wrap; gap: 6px; margin: 7px 0; }
.mpill {
  display: inline-flex; align-items: center; gap: 4px; padding: 3px 8px;
  border-radius: 7px; background: var(--subtle); border: 1px solid var(--line-soft); font-size: 11.4px;
}
.mpill .k { color: var(--muted); font-weight: 600; }
.mpill .v { font-weight: 700; color: var(--ink); }
.legend-strip { display: flex; flex-wrap: wrap; gap: 10px; font-size: 11.4px; color: var(--muted); margin-top: 6px; }
.dot { display: inline-block; width: 9px; height: 9px; border-radius: 50%; margin-right: 4px; vertical-align: middle; }
.svg-wrap { width: 100%; border-radius: 10px; border: 1px solid var(--line-soft); background: var(--surface); padding: 6px; margin-top: 6px; }
.svg-wrap.hidden { display: none; }

/* Honest Ledger */
.ledger-grid { display: grid; grid-template-columns: repeat(auto-fit, minmax(460px, 1fr)); gap: 14px; }
.ledger-col { border-radius: 13px; padding: 15px 17px; border: 1px solid var(--line-soft); }
.ledger-green { background: var(--green-bg); border-color: rgba(22, 163, 74, 0.30); border-top: 4px solid var(--green); }
.ledger-amber { background: var(--amber-bg); border-color: rgba(217, 119, 6, 0.35); border-top: 4px solid var(--amber); }
.ledger-col h3 { font-family: inherit; font-size: 15px; font-weight: 800; margin-bottom: 10px; }
.ledger-green h3 { color: var(--green); }
.ledger-amber h3 { color: var(--amber); }
.ledger-list { margin: 0; padding-left: 18px; }
.ledger-list li { margin-bottom: 8px; font-size: 13px; }

/* Round 1 Plan & Roadmap */
.plan-grid { display: grid; grid-template-columns: repeat(auto-fit, minmax(260px, 1fr)); gap: 11px; margin-bottom: 16px; }
.plan-box { background: var(--subtle); border: 1px solid var(--line-soft); border-radius: 11px; padding: 12px 14px; }
.plan-box h4 { font-family: inherit; font-size: 13px; font-weight: 800; color: var(--teal-deep); margin-bottom: 6px; }
.plan-box ul { margin: 0; padding-left: 17px; font-size: 12.5px; }
.plan-box li { margin-bottom: 4px; }
.sprint-grid { display: grid; grid-template-columns: repeat(auto-fit, minmax(250px, 1fr)); gap: 11px; }
.sprint-card {
  background: var(--surface); border: 1px solid var(--line-soft); border-left: 4px solid var(--blue);
  border-radius: 11px; padding: 12px 14px;
}
.sprint-card .badge-eta {
  display: inline-block; padding: 2px 7px; border-radius: 6px; font-size: 11px; font-weight: 700;
  background: var(--blue-bg); color: var(--blue); margin-bottom: 5px;
}

/* Collapsible Raw Ledger */
details.raw-drawer {
  background: var(--surface); border: 1px solid var(--line-soft); border-radius: 14px; padding: 12px 16px;
}
details.raw-drawer summary { cursor: pointer; font-weight: 700; font-size: 13.5px; color: var(--teal-deep); }
.tbl-wrap { overflow-x: auto; max-height: 420px; border: 1px solid var(--line-soft); border-radius: 10px; margin-top: 10px; }
table { width: 100%; border-collapse: collapse; font-size: 11.8px; }
th, td { padding: 7px 9px; border-bottom: 1px solid var(--line-soft); text-align: left; white-space: nowrap; }
th { background: var(--subtle); font-weight: 700; position: sticky; top: 0; z-index: 2; }

@media (max-width: 720px) {
  .viewer-grid, .ledger-grid { grid-template-columns: 1fr; }
  .canvas-wrap { height: 340px; }
}
@media print {
  .topbar button, .scenario-tabs, .viewer-toolbar, .scrubber-row, .jump-btn { display: none; }
  .card, .viewer-pane { break-inside: avoid; }
}
</style>
</head>
<body>
<div class="wrap">
  <div class="topbar">
    <div>
      <strong>peptide_tag &middot; Human PI Physical-Intuition Visual Audit</strong>
      <span class="muted small"> &middot; 100% Geometry-Verified 3D Models &amp; Explicit-Water MD Movies</span>
    </div>
    <div style="display:flex;gap:10px;align-items:center;flex-wrap:wrap;">
      <span class="live-pill"><span class="pulse"></span><span id="bundleMetaBadge">Loading verified 3D bundle...</span></span>
      <button class="btn-ghost" id="themeToggle">Theme</button>
    </div>
  </div>

  <!-- 1. HEADER & EXECUTIVE SUMMARY -->
  <section class="card hero">
    <span class="sec-tag">Section 1 &middot; 30-Second Executive Summary</span>
    <h1 style="font-size:24px;">Patent-Free Spontaneous Covalent Mini-Tag &amp; Compact Catcher</h1>
    <p class="small" style="margin:4px 0 0;max-width:1050px;">
      We are engineering an IP-clean covalent protein-labeling pair that snaps together spontaneously in <strong>plain physiological PBS (pH 5.5&ndash;8.0, 4&ndash;37 &deg;C, 150 mM NaCl)</strong> without helper enzymes or buffer additives, expresses solubly in standard <em>E. coli</em>, and attaches fluorescent dyes 1:1 through a single engineered cysteine (<span class="mono">E61C</span>).
    </p>
    <div class="goal-strip small">
      <div class="goal-item"><strong>Round 1 Gene Cap (&le; 20 Genes)</strong>Tested at <strong>one optimal protein terminus</strong> per tag family, keeping <strong>&ge; 10/20</strong> low-risk &ldquo;beat-Spy at termini&rdquo; workhorses.</div>
      <div class="goal-item"><strong>Anti-Overfitting Verified In Silico</strong>Every ordered pair must pass <strong>both N- and C-termini</strong> across unrelated hosts (<span class="mono">sfGFP</span>, <span class="mono">MBP</span>, <span class="mono">IgG1 Fc</span>) with zero host dependence.</div>
      <div class="goal-item"><strong>Clean 1:1 Maleimide Dye Handle</strong>Backside <span class="mono">E61C</span> stays fully exposed in the open Catcher without causing homodimers (<span class="mono">0.000</span> dimer score) or blocking catalysis.</div>
      <div class="goal-item"><strong>Dual-Track Safety Strategy</strong>De novo &beta;-hairpin Catchers (<span class="mono">bb08_s1</span> lineage) lead on loop universality, backed by natural linear splits (<span class="mono">PF01345</span>) for reliable termini expression.</div>
    </div>

    <div class="kpi-grid">
      <div class="kpi">
        <div class="xs muted fw7">1. Plain-PBS Stability (<span class="mono">az21</span> Lead)</div>
        <div class="kpi-val">83&ndash;86% Open &middot; 0.0 H<sub>2</sub>O</div>
        <div class="xs muted">In explicit-water MD, empty <span class="mono">az21</span> stays open at <strong>pH 7.4</strong> (83.3% open, 0.98 &Aring; core) and <strong>pH 5.5</strong> (86.2% open, 1.09 &Aring; core, 4.51 &beta;3&ndash;&beta;4 H-bonds) with zero collapse.</div>
      </div>
      <div class="kpi warn">
        <div class="xs muted fw7">2. New Catalytic MD Catch (<span class="mono">az21</span> vs <span class="mono">res3</span>)</div>
        <div class="kpi-val">95.3% Y66 &middot; 16.2% Shuttle</div>
        <div class="xs muted"><span class="mono">az21</span> locks <span class="mono">Y66</span> oxyanion H-bonding (95.3%), dual reach (64.6%), and 0.0 pocket waters &mdash; but <span class="mono">Glu87</span> shuttling drops vs <span class="mono">res3</span> (53.5%), showing why trimming &beta;4 acidity matters.</div>
      </div>
      <div class="kpi blue">
        <div class="xs muted fw7">3. Linear Workhorse (<span class="mono">t5_r8</span>) &amp; <em>cis</em>-Pro Catch</div>
        <div class="kpi-val">11.1 kDa &middot; 0 <em>cis</em>-Pro Rule</div>
        <div class="xs muted">Dry natural pocket (0.005 waters, 99.8% triad H-bonds), but atomic inspection caught an obligate <span class="mono">Ser8&ndash;Pro9</span> <em>cis</em>-proline (~85&ndash;90% wrong <em>trans</em> isomer in water) &rarr; new <strong>0 <em>cis</em>-Pro</strong> mining filter.</div>
      </div>
      <div class="kpi">
        <div class="xs muted fw7">4. Pre-Order Verification ETA</div>
        <div class="kpi-val">~1.5&ndash;2 Days</div>
        <div class="xs muted">Four targeted sprints (fix termini Arm-2 ejection, mine 0 <em>cis</em>-Pro orthologs, run matched neutral DFT + pKa) before locking the 20 amino-acid gene sequences.</div>
      </div>
    </div>
  </section>

  <!-- 2. VISUAL DESIGN-FLOW & GRAVEYARD -->
  <section class="card">
    <div class="sec-head">
      <div>
        <span class="sec-tag">Section 2 &middot; End-to-End Engineering Architecture</span>
        <h2>How Designs Flow From Controls to the 20-Gene Wet-Lab Order</h2>
      </div>
      <span class="xs muted">Two parallel tracks funnel through strict physics gates before Round 1 synthesis and Round 2 loop/evolution expansion.</span>
    </div>

    <div class="svg-flow-wrap">
      <svg viewBox="0 0 1200 265" width="100%" style="min-width:860px;display:block;" role="img" aria-label="End-to-end peptide_tag design flow">
        <defs>
          <marker id="arr" viewBox="0 0 10 10" refX="8" refY="5" markerWidth="6" markerHeight="6" orient="auto-start-reverse">
            <path d="M 0 1 L 10 5 L 0 9 z" fill="#0d9488"/>
          </marker>
          <marker id="arrSlate" viewBox="0 0 10 10" refX="8" refY="5" markerWidth="6" markerHeight="6" orient="auto-start-reverse">
            <path d="M 0 1 L 10 5 L 0 9 z" fill="#64748b"/>
          </marker>
        </defs>

        <!-- Node 1: Goal & Controls -->
        <rect x="14" y="82" width="176" height="102" rx="12" fill="var(--surface)" stroke="#0d9488" stroke-width="2"/>
        <text x="102" y="106" text-anchor="middle" font-size="12" font-weight="800" fill="var(--teal)">Goal &amp; Benchmarks</text>
        <text x="102" y="126" text-anchor="middle" font-size="10.8" fill="var(--ink)">Plain PBS (pH 5.5&ndash;8.0)</text>
        <text x="102" y="143" text-anchor="middle" font-size="10.8" fill="var(--ink)">Spy003 (21.4 kcal/mol)</text>
        <text x="102" y="160" text-anchor="middle" font-size="10.8" fill="var(--muted)">Dog (39.1 kcal/mol ctrl)</text>
        <text x="102" y="176" text-anchor="middle" font-size="10" fill="var(--muted)">100% FTO-Clean</text>

        <!-- Split arrows -->
        <path d="M 190 118 C 216 118, 216 58, 244 58" fill="none" stroke="#0d9488" stroke-width="2" marker-end="url(#arr)"/>
        <path d="M 190 148 C 216 148, 216 204, 244 204" fill="none" stroke="#0d9488" stroke-width="2" marker-end="url(#arr)"/>

        <!-- Track 1: De Novo -->
        <rect x="248" y="16" width="276" height="96" rx="12" fill="var(--teal-bg)" stroke="#0d9488" stroke-width="1.8"/>
        <text x="386" y="38" text-anchor="middle" font-size="12" font-weight="800" fill="var(--teal-deep)">Track 1: De Novo &beta;-Hairpin</text>
        <text x="386" y="57" text-anchor="middle" font-size="10.8" fill="var(--ink)">bb08_s1 &rarr; res3 &rarr; az01 / az18 &rarr; az21</text>
        <text x="386" y="75" text-anchor="middle" font-size="10.5" fill="var(--muted)">E61C dye handle &middot; Loop-ready on GFP &amp; IgG1</text>
        <text x="386" y="92" text-anchor="middle" font-size="10.5" font-weight="700" fill="var(--amber)">Active Fix: T2_opt + &beta;4 tuning for termini</text>

        <!-- Track 2: Natural Linear -->
        <rect x="248" y="152" width="276" height="96" rx="12" fill="var(--blue-bg)" stroke="#2563eb" stroke-width="1.8"/>
        <text x="386" y="174" text-anchor="middle" font-size="12" font-weight="800" fill="var(--blue)">Track 2: Natural Linear (PF01345)</text>
        <text x="386" y="193" text-anchor="middle" font-size="10.8" fill="var(--ink)">t5_r8 (11.1 kDa, S50C) + E10K/R steering</text>
        <text x="386" y="211" text-anchor="middle" font-size="10.5" fill="var(--muted)">Charge-swap E2K/R + R15E/D (keep buried P11)</text>
        <text x="386" y="228" text-anchor="middle" font-size="10.5" font-weight="700" fill="var(--blue)">New Rule: Mine 0 cis-Pro natural orthologs</text>

        <!-- Merge arrows -->
        <path d="M 524 64 C 550 64, 550 118, 576 118" fill="none" stroke="#0d9488" stroke-width="2" marker-end="url(#arr)"/>
        <path d="M 524 200 C 550 200, 550 148, 576 148" fill="none" stroke="#0d9488" stroke-width="2" marker-end="url(#arr)"/>

        <!-- Physics Gates -->
        <rect x="580" y="54" width="224" height="158" rx="12" fill="var(--surface)" stroke="#7c3aed" stroke-width="2"/>
        <text x="692" y="78" text-anchor="middle" font-size="12" font-weight="800" fill="var(--violet)">4-Layer Physics Gates</text>
        <text x="692" y="100" text-anchor="middle" font-size="10.8" fill="var(--ink)">1. AF3 + Chai-1 (N/C/Loop, 0 dimer)</text>
        <text x="692" y="121" text-anchor="middle" font-size="10.8" fill="var(--ink)">2. pH 5.5 &amp; 7.4 Explicit-Water MD</text>
        <text x="692" y="142" text-anchor="middle" font-size="10.8" fill="var(--ink)">3. 2D Opening Energy Landscape</text>
        <text x="692" y="163" text-anchor="middle" font-size="10.8" fill="var(--ink)">4. Matched Neutral (q=0) DFT</text>
        <text x="692" y="185" text-anchor="middle" font-size="10.2" fill="var(--muted)">+ Host-independence guard</text>
        <text x="692" y="200" text-anchor="middle" font-size="10.2" fill="var(--muted)">(non-tag contact &le; 0.05)</text>

        <line x1="804" y1="133" x2="836" y2="133" stroke="#0d9488" stroke-width="2" marker-end="url(#arr)"/>

        <!-- Round 1 -->
        <rect x="840" y="72" width="168" height="122" rx="12" fill="var(--green-bg)" stroke="#16a34a" stroke-width="2"/>
        <text x="924" y="96" text-anchor="middle" font-size="12" font-weight="800" fill="var(--green)">Round 1 Order (&le;20)</text>
        <text x="924" y="116" text-anchor="middle" font-size="10.8" fill="var(--ink)">2 Controls (Spy003, Dog)</text>
        <text x="924" y="134" text-anchor="middle" font-size="10.8" fill="var(--ink)">&ge;10 Beat-Spy Workhorses</text>
        <text x="924" y="152" text-anchor="middle" font-size="10.8" fill="var(--ink)">3&ndash;4 Single-Terminus Tags</text>
        <text x="924" y="170" text-anchor="middle" font-size="10.8" fill="var(--ink)">2&ndash;3 Upside Shots</text>
        <text x="924" y="186" text-anchor="middle" font-size="10" fill="var(--muted)">AA-only &middot; E. coli BL21(DE3)</text>

        <line x1="1008" y1="133" x2="1034" y2="133" stroke="#64748b" stroke-width="2" marker-end="url(#arrSlate)"/>

        <!-- Round 2 -->
        <rect x="1038" y="82" width="148" height="102" rx="12" fill="var(--surface)" stroke="#64748b" stroke-width="1.8" stroke-dasharray="5 3"/>
        <text x="1112" y="106" text-anchor="middle" font-size="12" font-weight="800" fill="var(--slate)">Round 2 Winners</text>
        <text x="1112" y="126" text-anchor="middle" font-size="10.8" fill="var(--ink)">Internal Protein Loops</text>
        <text x="1112" y="144" text-anchor="middle" font-size="10.8" fill="var(--ink)">Directed Evolution</text>
        <text x="1112" y="162" text-anchor="middle" font-size="10.8" fill="var(--ink)">Truncation (&lt;9.5 kDa)</text>
        <text x="1112" y="178" text-anchor="middle" font-size="10" fill="var(--muted)">Only on confirmed hits</text>
      </svg>
    </div>

    <div style="margin-top:16px;">
      <h3 style="font-size:16px;">What We Tested &amp; Ruled Out (Graveyard of Dead Ends)</h3>
      <div class="xs muted">Click any button below to jump straight into the 3D Studio and inspect the structural failure firsthand.</div>
      <div class="graveyard-grid">
        <div class="dead-card">
          <div>
            <h4><span class="mono">bb04_v04</span> &middot; Water-Flooded Active Site</h4>
            <div class="xs muted">2.64 water molecules invade right around <span class="mono">Lys&ndash;Asp</span> in catalytic MD, collapsing dual reach &amp; proton shuttling to <strong>0.0%</strong>.</div>
          </div>
          <button class="jump-btn" data-jump-scen="8" data-jump-focus="triad">Inspect 3D Water Flood &rarr;</button>
        </div>
        <div class="dead-card">
          <div>
            <h4><span class="mono">v43_bb03</span> &middot; Closed Cleft Trap</h4>
            <div class="xs muted">Empty Catcher collapses shut in 50 ns MD (only <strong>3.4% open</strong>, 10.9 &Aring; wall distance, 33 rigid-tag clashes), blocking incoming tags.</div>
          </div>
          <button class="jump-btn" data-jump-scen="2" data-jump-focus="overview">Inspect 3D Collapse Movie &rarr;</button>
        </div>
        <div class="dead-card">
          <div>
            <h4><span class="mono">mpnn3</span> Lineage &middot; 5/5 Misfold &amp; 350 K Melt</h4>
            <div class="xs muted">All 5 anti-zipper variants flip &beta;3 180&deg; onto &beta;2 (3.23&ndash;3.76 &Aring; core RMSD), and its open state melts at 350 K (3.11 &Aring; RMSD).</div>
          </div>
          <button class="jump-btn" data-jump-scen="8" data-jump-focus="overview">Inspect 180&deg; Flip Misfold &rarr;</button>
        </div>
        <div class="dead-card">
          <div>
            <h4><span class="mono">PF24346</span> Family &middot; 0/14 Passed</h4>
            <div class="xs muted">All 14 screened natural candidates failed initial docking/monomer/FTO gates (0/14 productive Lys-Asn alignment). Retired in favor of <span class="mono">PF01345</span>.</div>
          </div>
          <button class="jump-btn" data-jump-scen="7" data-jump-focus="overview">Compare Winning PF01345 &rarr;</button>
        </div>
        <div class="dead-card">
          <div>
            <h4><span class="mono">D37C</span> Dye Handle &middot; Disulfide Dimer</h4>
            <div class="xs muted">Forms a ~2.0 &Aring; intermolecular Cys&ndash;Cys disulfide homodimer and kills catalysis (0/15). Replaced cleanly by backside <span class="mono">E61C</span>.</div>
          </div>
          <button class="jump-btn" data-jump-scen="6" data-jump-focus="exit">Inspect Clean E61C Handle &rarr;</button>
        </div>
        <div class="dead-card">
          <div>
            <h4><span class="mono">az18</span> &middot; Over-Acidic (-22) &beta;-Edge Fraying</h4>
            <div class="xs muted">Extreme negative charge (-22) unzips the &beta;3&ndash;&beta;4 sheet edge (&lt;1.8 H-bonds). Rebalanced in <span class="mono">az21</span> (-8.2 charge, 2.89&ndash;4.51 H-bonds).</div>
          </div>
          <button class="jump-btn" data-jump-left="movie:az18_apo_open_310K" data-jump-right="movie:az21_apo_open_pH74_310K" data-jump-note="az18">Compare az18 vs az21 MD &rarr;</button>
        </div>
        <div class="dead-card">
          <div>
            <h4>&lt;9.5 kDa Premature Round 1 Truncation</h4>
            <div class="xs muted">Chopping helices/loops before proving covalent conjugation risks misfolding and low expression. Deferred strictly to Round 2 confirmed hits.</div>
          </div>
          <button class="jump-btn" data-jump-left="struct:az21_holo" data-jump-right="struct:t5_r8__af3_holo" data-jump-note="trunc">Inspect Intact Compact Cores &rarr;</button>
        </div>
      </div>
    </div>
  </section>

  <!-- 3. HEART OF THE PAGE: DUAL INTERACTIVE 3D PHYSICAL-INTUITION STUDIO -->
  <section class="card studio-card" id="studio3d">
    <div class="sec-head">
      <div>
        <span class="sec-tag">Section 3 &middot; Interactive 3D Physical-Intuition Studio</span>
        <h2>Dual Side-by-Side 3D Molecular &amp; MD Movie Audit</h2>
      </div>
      <div style="display:flex;gap:6px;flex-wrap:wrap;">
        <button class="btn-xs" id="btnPlayBoth">Play Both Movies</button>
        <button class="btn-xs" id="btnPauseBoth">Pause Both</button>
      </div>
    </div>
    <p class="small muted" style="margin:0 0 8px;">
      Pick any of the <strong>8 Guided Audit Scenarios</strong> below to load exact contrasting 3D models or explicit-water MD movies, or use the dropdowns on either panel to inspect any of the <strong>48 static structures</strong> and <strong>12 MD movies</strong> freely. Drag to rotate, scroll to zoom.
    </p>

    <div class="scenario-tabs" id="scenarioTabs"></div>

    <div class="intuition-box" id="intuitionBox">
      <div class="intuition-head">
        <strong id="scenTitle" style="font-size:14.5px;color:var(--teal-deep);">Scenario</strong>
        <div id="scenQuickActions" style="display:flex;gap:6px;flex-wrap:wrap;"></div>
      </div>
      <div class="xs fw7 muted" style="text-transform:uppercase;letter-spacing:0.05em;">What to Check With Your Physical Intuition:</div>
      <ul id="scenBullets"></ul>
    </div>

    <div class="viewer-grid">
      <!-- LEFT VIEWER -->
      <div class="viewer-pane">
        <div class="pane-head">
          <span class="xs fw7 muted">LEFT 3D VIEWER</span>
          <span class="mono xs fw7" id="badgeL" style="color:var(--teal);"></span>
        </div>
        <select class="select-in mono" id="selL" aria-label="Select Left 3D Structure or MD Movie"></select>
        <div class="viewer-toolbar" id="toolsL">
          <button class="btn-xs" id="playBtnL">Play</button>
          <button class="btn-xs" data-spd="0.5">0.5&times;</button>
          <button class="btn-xs active" data-spd="1">1&times;</button>
          <button class="btn-xs" data-spd="2">2&times;</button>
          <span class="sep"></span>
          <button class="btn-xs active" data-cam="overview">Overview</button>
          <button class="btn-xs" data-cam="triad">Active Site</button>
          <button class="btn-xs" data-cam="exit">Highlights / Exit</button>
          <span class="sep"></span>
          <button class="btn-xs" data-tog="mode">Cartoon</button>
          <button class="btn-xs active" data-tog="host">Host: On</button>
          <button class="btn-xs active" data-tog="hb">H-Bonds</button>
          <button class="btn-xs active" data-tog="labels">Show Labels</button>
          <button class="btn-xs" data-tog="spin">Spin</button>
          <button class="btn-xs" id="resetBtnL">Reset View</button>
        </div>
        <div class="canvas-wrap"><canvas id="canvasL" width="600" height="420"></canvas></div>
        <div class="scrubber-row" id="scrubRowL">
          <button class="btn-xs" id="prevBtnL">&lsaquo;</button>
          <input type="range" id="scrubL" min="0" max="21" value="0">
          <button class="btn-xs" id="nextBtnL">&rsaquo;</button>
          <span class="mono xs fw7" id="frameLblL">Frame 1/22</span>
        </div>
        <div class="metric-strip mono" id="metricsL"></div>
        <div class="svg-wrap" id="svgTsL"></div>
        <div class="legend-strip">
          <span><i class="dot" style="background:#0d9488"></i>Catcher</span>
          <span><i class="dot" style="background:#d97706"></i>Tag</span>
          <span><i class="dot" style="background:#64748b"></i>Host / Linker</span>
          <span><i class="dot" style="background:#e11d48"></i>Triad</span>
          <span><i class="dot" style="background:#f59e0b"></i>Y66 Oxyanion</span>
          <span><i class="dot" style="background:#2563eb"></i>&beta;4 Patch</span>
          <span><i class="dot" style="background:#0891b2"></i>Cys Site</span>
          <span><i class="dot" style="background:#16a34a"></i>Arm 1</span>
          <span><i class="dot" style="background:#dc2626"></i>Arm 2 Ejected</span>
          <span><i class="dot" style="background:#ea580c"></i><em>cis</em>-Pro</span>
        </div>
      </div>

      <!-- RIGHT VIEWER -->
      <div class="viewer-pane">
        <div class="pane-head">
          <span class="xs fw7 muted">RIGHT 3D VIEWER</span>
          <span class="mono xs fw7" id="badgeR" style="color:var(--teal);"></span>
        </div>
        <select class="select-in mono" id="selR" aria-label="Select Right 3D Structure or MD Movie"></select>
        <div class="viewer-toolbar" id="toolsR">
          <button class="btn-xs" id="playBtnR">Play</button>
          <button class="btn-xs" data-spd="0.5">0.5&times;</button>
          <button class="btn-xs active" data-spd="1">1&times;</button>
          <button class="btn-xs" data-spd="2">2&times;</button>
          <span class="sep"></span>
          <button class="btn-xs active" data-cam="overview">Overview</button>
          <button class="btn-xs" data-cam="triad">Active Site</button>
          <button class="btn-xs" data-cam="exit">Highlights / Exit</button>
          <span class="sep"></span>
          <button class="btn-xs" data-tog="mode">Cartoon</button>
          <button class="btn-xs active" data-tog="host">Host: On</button>
          <button class="btn-xs active" data-tog="hb">H-Bonds</button>
          <button class="btn-xs active" data-tog="labels">Show Labels</button>
          <button class="btn-xs" data-tog="spin">Spin</button>
          <button class="btn-xs" id="resetBtnR">Reset View</button>
        </div>
        <div class="canvas-wrap"><canvas id="canvasR" width="600" height="420"></canvas></div>
        <div class="scrubber-row" id="scrubRowR">
          <button class="btn-xs" id="prevBtnR">&lsaquo;</button>
          <input type="range" id="scrubR" min="0" max="21" value="0">
          <button class="btn-xs" id="nextBtnR">&rsaquo;</button>
          <span class="mono xs fw7" id="frameLblR">Frame 1/22</span>
        </div>
        <div class="metric-strip mono" id="metricsR"></div>
        <div class="svg-wrap" id="svgTsR"></div>
        <div class="legend-strip">
          <span><i class="dot" style="background:#0d9488"></i>Catcher</span>
          <span><i class="dot" style="background:#d97706"></i>Tag</span>
          <span><i class="dot" style="background:#64748b"></i>Host / Linker</span>
          <span><i class="dot" style="background:#e11d48"></i>Triad</span>
          <span><i class="dot" style="background:#f59e0b"></i>Y66 Oxyanion</span>
          <span><i class="dot" style="background:#2563eb"></i>&beta;4 Patch</span>
          <span><i class="dot" style="background:#0891b2"></i>Cys Site</span>
          <span><i class="dot" style="background:#16a34a"></i>Arm 1</span>
          <span><i class="dot" style="background:#dc2626"></i>Arm 2 Ejected</span>
          <span><i class="dot" style="background:#ea580c"></i><em>cis</em>-Pro</span>
        </div>
      </div>
    </div>
  </section>

  <!-- 4. HONEST CERTAINTIES VS UNCERTAINTIES -->
  <section class="card">
    <div class="sec-head">
      <div>
        <span class="sec-tag">Section 4 &middot; Honest Scientific Audit Ledger</span>
        <h2>What We Know With High Confidence vs. What Is Still Uncertain</h2>
      </div>
    </div>
    <div class="ledger-grid">
      <div class="ledger-col ledger-green">
        <h3>High-Confidence Verified Facts</h3>
        <ul class="ledger-list">
          <li><strong>Plain-PBS stability across pH 5.5&ndash;7.4 (<span class="mono">az21</span>):</strong> Explicit-water MD proves empty <span class="mono">az21</span> stays open at both pH 7.4 (83.3% open, 0.98 &Aring; core) and pH 5.5 (86.2% open, 1.09 &Aring; core, 4.51 &beta;3&ndash;&beta;4 H-bonds) with zero closed-trap collapse.</li>
          <li><strong>Dry catalytic pocket &amp; <span class="mono">Y66</span> oxyanion lock (<span class="mono">az21</span>):</strong> Catalytic MD confirms <strong>0.000 pocket waters</strong> near <span class="mono">Lys95</span> (solving <span class="mono">bb04_v04</span>&rsquo;s 2.64-water flood) and <strong>95.3%</strong> <span class="mono">Y66</span> H-bonding to <span class="mono">Asp13:OD1</span>.</li>
          <li><strong>Unique 1:1 dye handle (<span class="mono">E61C</span>):</strong> <span class="mono">az21_E61C</span> keeps full docking (0.8845 median, 15/15 catalytic) with <strong>0.000</strong> homodimerization and 3.79 &Aring; Cys&ndash;Cys clearance, while <span class="mono">D37C</span> is cleanly eliminated (~2.0 &Aring; disulfide dimer).</li>
          <li><strong>Universal internal-loop clearance:</strong> <span class="mono">az21</span> docks productively into <span class="mono">sfGFP</span> internal loop 172 (0 body clashes, 4.45 &Aring; body clearance) and intact human <span class="mono">IgG1 Fc</span> (<span class="mono">S428</span>, 0 clashes, 3.28 &Aring; triad) while rejecting <span class="mono">SpyTag003</span>, <span class="mono">FLAG</span>, <span class="mono">HA</span>, and <span class="mono">GS</span> linkers.</li>
          <li><strong>Calibrated quantum chemistry controls:</strong> Neutral <span class="mono">q=0</span> DFT QM/MM cleanly ranks <span class="mono">Spy003</span> (21.44 kcal/mol) &lt; <span class="mono">4MLI/Spy001</span> (23.81) &lt;&lt; slow <span class="mono">Dog</span> control (39.12 kcal/mol).</li>
          <li><strong>Natural linear backup (<span class="mono">t5_r8</span>, 11.1 kDa):</strong> Holds a bone-dry active site (0.005 waters, 99.8% triad H-bonds), with every key contact atomically mapped (<span class="mono">E2&ndash;R15</span> salt bridge, free <span class="mono">E10</span>, 90% buried <span class="mono">P11</span>, <em>cis</em>-<span class="mono">Ser8&ndash;Pro9</span>).</li>
          <li><strong>Dead ends safely pruned:</strong> <span class="mono">mpnn3</span> (5/5 &beta;3-flip misfold, 350 K melting), <span class="mono">bb04_v04</span> (water flood), <span class="mono">v43_bb03</span> (closed trap), and <span class="mono">PF24346</span> (0/14) are permanently retired.</li>
        </ul>
      </div>

      <div class="ledger-col ledger-amber">
        <h3>Open Risks &amp; Active Validation Items</h3>
        <ul class="ledger-list">
          <li><strong>2D opening energy landscapes (PMFs) still finishing:</strong> Enhanced-sampling opening profiles for <span class="mono">Spy003</span> (94% forward pass), <span class="mono">az01</span>, <span class="mono">v43_bb03</span>, <span class="mono">az18</span>, and <span class="mono">res3</span> are actively running &mdash; we must confirm our de novo Catchers open as easily as <span class="mono">Spy003</span>.</li>
          <li><strong><span class="mono">az21</span> proton-shuttle drop (16.2% vs <span class="mono">res3</span> 53.5%) &amp; termini Arm-2 ejection:</strong> The 5-acid &beta;4 patch (<span class="mono">DEVEAEE</span>) pushes Arm 2 (<span class="mono">Asp13</span>) 29.0 &Aring; into water when flanked by a floppy <span class="mono">GS...GS</span> stem, and cuts <span class="mono">Glu87</span> shuttling. <em>Open test:</em> can Tag Arm-2 charge-rescue (<span class="mono">Q14K/Q16K</span>) + single-sided <span class="mono">GSG</span> spacer + surgical <span class="mono">D81N/S55Q</span> tuning restore &ge;45% shuttle and &ge;13/15 termini docking without re-zipping?</li>
          <li><strong>Matched neutral (<span class="mono">q=0</span>) DFT &amp; <span class="mono">Lys95</span> pKa at pH 5.5:</strong> Prior de novo DFT snapshots used a <span class="mono">q=-1</span> protonation state lacking the bulk-PBS proton-ejection cost (+2.3 to +4.9 kcal/mol at pH 5.5) and routed <span class="mono">Glu87</span> like <span class="mono">Spy003</span> even though <span class="mono">Glu87</span> sits 4.7&ndash;5.8 &Aring; away on the opposite face. Matched <span class="mono">q=0</span> Mechanism-A DFT (<span class="mono">Glu87-COOH</span> on the <span class="mono">NZ/OD2</span> face) + holo <span class="mono">PROPKA3</span> (<span class="mono">Lys95 pKa &le; 9.2</span>) must confirm fast pH 5.5&ndash;7.4 catalysis.</li>
          <li><strong>Mining 2&ndash;3 <em>cis</em>-Pro-free <span class="mono">PF01345</span> orthologs:</strong> Because <span class="mono">t5_r8</span>&rsquo;s tag relies on an obligate <em>cis</em>-<span class="mono">Ser8&ndash;Pro9</span> (~85&ndash;90% wrong <em>trans</em> isomer in water), finding natural <span class="mono">PF01345</span> pairs with <strong>0 <em>cis</em>-Pro</strong>, dry active sites, and zero dimerization will make our low-risk linear workhorse pool much faster and deeper.</li>
        </ul>
      </div>
    </div>
  </section>

  <!-- 5. LOCKED ROUND 1 20-GENE PLAN & 4-SPRINT ROADMAP -->
  <section class="card">
    <div class="sec-head">
      <div>
        <span class="sec-tag">Section 5 &middot; Round 1 Order Architecture &amp; Pre-Order Schedule</span>
        <h2>Locked 20-Gene Single-Optimal-Terminus Plan &amp; 4-Sprint Roadmap (~1.5&ndash;2 Days)</h2>
      </div>
    </div>

    <div class="plan-grid">
      <div class="plan-box">
        <h4>Controls (4 Genes)</h4>
        <ul>
          <li><strong>2 Control Catchers:</strong> <span class="mono">SpyCatcher003_S49C</span> and <span class="mono">DogCatcher_Cys</span></li>
          <li><strong>2 Single-Tag Reporters:</strong> <span class="mono">SpyTag003</span> and <span class="mono">DogTag</span> on one optimal unobstructed terminus</li>
        </ul>
      </div>
      <div class="plan-box">
        <h4>Single-Terminus Experimental Reporters (3&ndash;4 Genes)</h4>
        <ul>
          <li>One optimal terminus per tag family (<span class="mono">T2_opt</span>, <span class="mono">t5_r8_optTag</span>, <span class="mono">PF01345_hit2_Tag</span>, optional <span class="mono">T2_WT</span>) &mdash; zero duplicate N+C wet-lab genes</li>
          <li><strong>In-silico guard:</strong> every pair still verified across <strong>both N &amp; C termini</strong> on <span class="mono">sfGFP</span> &amp; <span class="mono">MBP/IgG1</span></li>
        </ul>
      </div>
      <div class="plan-box">
        <h4>&ge;10 Low-Risk &ldquo;Beat-Spy at Termini&rdquo; Catchers (10 Genes)</h4>
        <ul>
          <li><strong>5 Linear <span class="mono">PF01345</span>:</strong> <span class="mono">t5_r8_WT_S50C</span>, <span class="mono">E10K/R</span> steered <span class="mono">t5_r8</span>, charge-swapped <span class="mono">E2K/R+R15E/D</span>, + 2 new <em>cis</em>-Pro-free orthologs</li>
          <li><strong>5 De Novo (<span class="mono">res3</span> core, zero <span class="mono">mpnn3</span>):</strong> <span class="mono">res3_E61C</span>, <span class="mono">az32_qbal8_E61C</span>, <span class="mono">az21_E61C</span>, <span class="mono">az21_mildB4_E61C</span>, <span class="mono">az01_qbal_E61C</span></li>
        </ul>
      </div>
      <div class="plan-box">
        <h4>Higher-Upside Shots (2&ndash;3 Genes)</h4>
        <ul>
          <li><strong>Universal loop lead:</strong> <span class="mono">az21_univ_loop_E61C</span> (N/C + <span class="mono">sfGFP-172</span> + <span class="mono">IgG1 Fc</span>)</li>
          <li><strong>Chemistry upgrade:</strong> <span class="mono">t5_r8_N88D_D29E_S50C</span> (only if Lys-Asp MD passes)</li>
          <li><strong>Compact 9.5 kDa linear:</strong> <span class="mono">t5_r21_monomeric89_Cys</span> (only if monomer gate passes)</li>
        </ul>
      </div>
    </div>

    <div class="sprint-grid">
      <div class="sprint-card">
        <span class="badge-eta">Sprint 1 &middot; ~2&ndash;3 h (Day 0)</span>
        <h4 style="font-family:inherit;font-size:13.5px;">Harvest Finishing MD &amp; Baseline Termini</h4>
        <div class="xs muted">Collect remaining catalytic MD runs (<span class="mono">az21/az18/az31</span>) and 2D opening PMFs (<span class="mono">Spy003 &rarr; az01 &rarr; v43_bb03 &rarr; az18 &rarr; res3</span>); test <span class="mono">res3</span> &amp; <span class="mono">az32</span> on <span class="mono">sfGFP N/C stem20</span> to isolate &beta;4 charge effects.</div>
      </div>
      <div class="sprint-card">
        <span class="badge-eta">Sprint 2 &middot; ~2&ndash;3 h (Day 0&ndash;1, Blocker)</span>
        <h4 style="font-family:inherit;font-size:13.5px;">Cure Termini Arm-2 Ejection &amp; Shuttle</h4>
        <div class="xs muted">Screen <span class="mono">T2_opt</span> (<span class="mono">Q14K/Q16K</span>) + single-sided <span class="mono">GSG</span> spacer against <span class="mono">az21_E61C</span>, <span class="mono">az21_mildB4</span> (<span class="mono">D81N+S55Q</span>), and <span class="mono">az32_E61C</span> across N/C <span class="mono">sfGFP</span> &amp; <span class="mono">MBP</span>, then run 20 ns catalytic + pH 5.5/7.4 MD.</div>
      </div>
      <div class="sprint-card">
        <span class="badge-eta">Sprint 3 &middot; ~3&ndash;4 h (Day 1)</span>
        <h4 style="font-family:inherit;font-size:13.5px;">0 <em>cis</em>-Pro Linear Mining &amp; <span class="mono">t5_r8</span> Steering</h4>
        <div class="xs muted">Mine natural <span class="mono">PF01345</span> hits with <strong>0 <em>cis</em>-Pro</strong>, buried triad, and zero dimerization; run atomic-safe <span class="mono">t5_r8</span> maturation (<span class="mono">E10K/R</span>, <span class="mono">E2K/R+R15E/D</span>, 3-seed <span class="mono">S50C</span> check).</div>
      </div>
      <div class="sprint-card">
        <span class="badge-eta">Sprint 4 &middot; ~3&ndash;4 h (Day 1&ndash;2)</span>
        <h4 style="font-family:inherit;font-size:13.5px;">Matched <span class="mono">q=0</span> DFT, Reporter Check &amp; Lock</h4>
        <div class="xs muted">Run matched neutral (<span class="mono">q=0</span>) Mechanism-A DFT (&ge;10 snapshots) + <span class="mono">PROPKA3</span>, verify every single-tag reporter and full N/C multi-host matrix, pass final independent audit, and lock the 20 AA-only genes.</div>
      </div>
    </div>
  </section>

  <!-- COLLAPSIBLE RAW SUMMARY LEDGER -->
  <details class="raw-drawer">
    <summary>Appendix &middot; All 12 Verified MD Movies &amp; Calibrated Quantum Controls (Click to Expand Exact Numbers)</summary>
    <div id="appendixTables"></div>
  </details>
</div>

<script>
window.AUDIT_BUNDLE = __BUNDLE_JSON__;
</script>
<script>
/* KryptonCartoonViewer — Self-Contained Zero-CDN PyMOL-Style Cartoon 3D Engine (with Highlights & Links) */
(function (global) {
  "use strict";
  const ROLE_COLORS = {
    triad: "#e11d48",
    oxyanion: "#f59e0b",
    cys_site: "#06b6d4",
    cys_handle: "#0891b2",
    b4_patch: "#2563eb",
    arm1: "#16a34a",
    arm2_ejected: "#dc2626",
    b3_sticky: "#9333ea",
    cis_pro: "#ea580c",
    buried_pro: "#d97706",
    salt_bridge: "#0d9488",
    solv_free: "#6366f1"
  };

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
  function hexToRgba(hex, alpha) {
    const rgb = hexToRgb(hex);
    return "rgba(" + rgb[0] + "," + rgb[1] + "," + rgb[2] + "," + alpha + ")";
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
    this.showLabels = opts.showLabels !== undefined ? Boolean(opts.showLabels) : true;
    this.autoSpin = Boolean(opts.autoSpin);
    this.struct = null;
    this._cache = null;
    this.zoom = 1.0;
    this.rot = matMul(rotX(-0.18), rotY(0.35));
    this.center = [0, 0, 0];
    this.baseRadius = 26;
    this.w = (this.canvas && this.canvas.width) ? this.canvas.width : 600;
    this.h = (this.canvas && this.canvas.height) ? this.canvas.height : 420;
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
      self.zoom = Math.max(0.42, Math.min(5.0, self.zoom * (e.deltaY < 0 ? 1.11 : 0.90)));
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
      pts = tAtoms.length ? tAtoms.map(x => [x[0], x[1], x[2]]) : [];
      if (!pts.length && s.highlights && s.highlights.length) {
        pts = s.highlights.map(h => h.tip_pos || h.pos);
      }
      if (!pts.length && s.groove_center) pts = [s.groove_center];
      if (!pts.length) pts = caB.length ? caB : caA;
      this.center = centroidOf(pts);
      this.zoom = 1.62;
      this.rot = matMul(rotX(0.20), rotY(-0.55));
    } else if (mode === "exit") {
      if (s.highlights && s.highlights.length) {
        s.highlights.forEach(h => pts.push(h.tip_pos || h.pos));
      }
      for (let i = 0; i < caA.length; i++) if (String(caA[i][5]).toUpperCase() !== "HOST") pts.push(caA[i]);
      pts = pts.concat(caB);
      if (s.exit_marker && s.exit_marker.tip) pts.push(s.exit_marker.tip);
      if (s.cys_markers) s.cys_markers.forEach(m => pts.push(m.pos));
      if (!pts.length) pts = caA;
      this.center = centroidOf(pts);
      this.zoom = 1.24;
      this.rot = matMul(rotX(-0.20), rotY(1.65));
    } else {
      for (let i = 0; i < caA.length; i++) if (this.showHost || String(caA[i][5]).toUpperCase() !== "HOST") pts.push(caA[i]);
      pts = pts.concat(caB);
      if (s.exit_marker && s.exit_marker.tip) pts.push(s.exit_marker.tip);
      this.center = centroidOf(pts);
      this.zoom = 1.06;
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
    if (rw < 20 || rh < 20) { rw = this.canvas.clientWidth || this.w || 600; rh = this.canvas.clientHeight || this.h || 420; }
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
          const radiusA = this.renderMode === "tube" ? (isHost ? 0.34 : 0.48) : (run.dom === "TAG" ? 0.54 : (isHost ? 0.28 : 0.38));
          for (let k = 0; k < samples.length - 1; k++) {
            const p1 = self.project(samples[k].pos[0], samples[k].pos[1], samples[k].pos[2], w, h, scale);
            const p2 = self.project(samples[k + 1].pos[0], samples[k + 1].pos[1], samples[k + 1].pos[2], w, h, scale);
            if (!Number.isFinite(p1[0]) || !Number.isFinite(p2[0])) continue;
            const pxW = Math.max(1.4, radiusA * 2.0 * scale * ((p1[3] + p2[3]) * 0.5));
            const tCam = safeNorm(rotVec(self.rot, vecSub(samples[k + 1].pos, samples[k].pos)), [1, 0, 0]);
            const litRgb = shadeSurface(baseRgb, safeNorm([-tCam[1] * 0.3, tCam[0] * 0.3, 0.9], [0, 0, 1]), false, dark);
            prims.push({ kind: "tube", z: (p1[2] + p2[2]) * 0.5, x1: p1[0], y1: p1[1], x2: p2[0], y2: p2[1], col: rgbStr(litRgb), hiCol: rgbStr(mixRgb(litRgb, [255, 255, 255], 0.35)), width: pxW, alphaScale: isHost ? 0.54 : 1.0 });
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
            prims.push({ kind: "tri", z: zMid, pts: [[l0s[0], l0s[1]], [r0s[0], r0s[1]], [(l1s[0] + r1s[0]) * 0.5, (l1s[1] + r1s[1]) * 0.5]], col: rgbStr(lit), edgeCol: dark ? "rgba(15,23,42,0.58)" : "rgba(15,23,42,0.42)", edgeW: 0.55, alphaScale: isHost ? 0.54 : 1.0 });
          } else {
            prims.push({ kind: "quad", z: zMid, pts: [[l0s[0], l0s[1]], [r0s[0], r0s[1]], [r1s[0], r1s[1]], [l1s[0], l1s[1]]], col: rgbStr(lit), edgeCol: dark ? "rgba(15,23,42,0.48)" : "rgba(15,23,42,0.34)", edgeW: 0.55, outlineRails: true, outlineBarb: (ss === "S" && k === barbStart), alphaScale: isHost ? 0.54 : 1.0 });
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
    ctx.fillStyle = dark ? "#0f172a" : "#f8fafc";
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
        if (Number.isFinite(p1[0]) && Number.isFinite(p2[0])) prims.push({ kind: "dash", z: (p1[2] + p2[2]) * 0.5 + 1.2, x1: p1[0], y1: p1[1], x2: p2[0], y2: p2[1], col: dark ? "#38bdf8" : "#0284c7", width: 1.6 });
      }
    }

    const hasHighlights = Boolean(s.highlights && s.highlights.length);
    const hlLabelsSet = new Set();

    // Triad sticks & atoms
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
      prims.push({ kind: "atom", z: p[2] + 1.35, x: p[0], y: p[1], r: 3.4 * p[3], col: el === "N" ? "#2563eb" : (el === "O" ? "#dc2626" : cCol) });
      if (lbl && (!hasHighlights || isW1 || isW2)) {
        (roleGroups[lbl] = roleGroups[lbl] || []).push(p);
      }
    }
    for (let i = 0; i < (s.triad_links || []).length; i++) {
      const lk = s.triad_links[i], p1 = this.project(lk[0], lk[1], lk[2], w, h, scale), p2 = this.project(lk[3], lk[4], lk[5], w, h, scale);
      if (Number.isFinite(p1[0]) && Number.isFinite(p2[0])) prims.push({ kind: "dash", z: (p1[2] + p2[2]) * 0.5 + 1.8, x1: p1[0], y1: p1[1], x2: p2[0], y2: p2[1], col: hasWalls ? "#a855f7" : "#f59e0b", width: 2.3 });
    }

    // Highlight sticks, atoms, links & callout labels
    const ha = s.highlight_atoms || [];
    const projH = ha.map(pt => [pt, this.project(pt[0], pt[1], pt[2], w, h, scale)]);
    for (let i = 0; i < (s.highlight_bonds || []).length; i++) {
      const b = s.highlight_bonds[i];
      if (!projH[b[0]] || !projH[b[1]]) continue;
      const p1 = projH[b[0]][1], p2 = projH[b[1]][1];
      if (!Number.isFinite(p1[0]) || !Number.isFinite(p2[0])) continue;
      const role = String(projH[b[0]][0][7] || projH[b[1]][0][7] || "triad");
      const col = ROLE_COLORS[role] || "#f59e0b";
      prims.push({ kind: "stick", z: (p1[2] + p2[2]) * 0.5 + 1.5, x1: p1[0], y1: p1[1], x2: p2[0], y2: p2[1], col: col, width: 3.4, outline: true });
    }
    for (let i = 0; i < projH.length; i++) {
      const pt = projH[i][0], p = projH[i][1];
      if (!Number.isFinite(p[0])) continue;
      const el = String(pt[4] || "C").toUpperCase();
      const role = String(pt[7] || "triad");
      const cCol = ROLE_COLORS[role] || "#f59e0b";
      const aCol = el === "N" ? "#2563eb" : (el === "O" ? "#dc2626" : (el === "S" ? "#eab308" : cCol));
      prims.push({ kind: "atom", z: p[2] + 1.7, x: p[0], y: p[1], r: 3.5 * p[3], col: aCol });
    }
    for (let i = 0; i < (s.highlight_links || []).length; i++) {
      const lk = s.highlight_links[i];
      if (!lk.p1 || !lk.p2) continue;
      const p1 = this.project(lk.p1[0], lk.p1[1], lk.p1[2], w, h, scale);
      const p2 = this.project(lk.p2[0], lk.p2[1], lk.p2[2], w, h, scale);
      if (!Number.isFinite(p1[0]) || !Number.isFinite(p2[0])) continue;
      const ltxt = String(lk.label || "");
      const isBad = /eject|off-target/i.test(ltxt);
      const isSalt = /salt|triad/i.test(ltxt);
      const linkCol = isBad ? "#dc2626" : (isSalt ? "#0d9488" : "#f59e0b");
      prims.push({ kind: "dash", z: (p1[2] + p2[2]) * 0.5 + 2.2, x1: p1[0], y1: p1[1], x2: p2[0], y2: p2[1], col: linkCol, width: 2.6 });
      if (this.showLabels && ltxt) {
        let disp = ltxt;
        if (lk.dist_A != null && disp.indexOf(String(lk.dist_A)) < 0 && disp.indexOf("A") < 0) {
          disp += " (" + lk.dist_A + " \u00c5)";
        }
        const mx = (p1[0] + p2[0]) * 0.5, my = (p1[1] + p2[1]) * 0.5, mz = (p1[2] + p2[2]) * 0.5 + 3.6;
        const bw = Math.max(58, disp.length * 6.0 + 12);
        prims.push({ kind: "label", z: mz, x: mx - bw * 0.5, y: my - 8, w: bw, h: 15, bg: hexToRgba(linkCol, 0.94), text: disp, tx: mx, ty: my + 3, align: "center" });
      }
    }

    if (this.showLabels) {
      for (const lbl of Object.keys(roleGroups)) {
        const c = centroidOf(roleGroups[lbl]);
        if (Number.isFinite(c[0])) {
          const bw = Math.max(42, lbl.length * 6.3 + 10);
          const bg = lbl.startsWith("W1:") ? "rgba(124, 58, 237, 0.92)" : (lbl.startsWith("W2:") ? "rgba(192, 38, 211, 0.92)" : "rgba(190, 18, 60, 0.92)");
          prims.push({ kind: "label", z: c[2] + 3.2, x: c[0] - bw * 0.5, y: c[1] - 20, w: bw, h: 15, bg: bg, text: lbl, tx: c[0], ty: c[1] - 9, align: "center" });
        }
      }
      if (hasHighlights) {
        s.highlights.forEach(hl => {
          const tp = hl.tip_pos || hl.pos;
          if (!tp) return;
          const cp = this.project(tp[0], tp[1], tp[2], w, h, scale);
          if (!Number.isFinite(cp[0])) return;
          const col = hl.color || ROLE_COLORS[hl.role] || "#f59e0b";
          const lbl = String(hl.label || "");
          hlLabelsSet.add(lbl);
          const bw = Math.max(46, lbl.length * 6.1 + 12);
          prims.push({ kind: "label", z: cp[2] + 3.8, x: cp[0] - bw * 0.5, y: cp[1] - 22, w: bw, h: 15, bg: hexToRgba(col, 0.93), text: lbl, tx: cp[0], ty: cp[1] - 11, align: "center" });
        });
      }
    }

    if (s.cys_markers) {
      s.cys_markers.forEach(cm => {
        const cp = this.project(cm.pos[0], cm.pos[1], cm.pos[2], w, h, scale);
        if (Number.isFinite(cp[0])) {
          prims.push({ kind: "atom", z: cp[2] + 2.8, x: cp[0], y: cp[1], r: 6.8 * cp[3], col: "#06b6d4" });
          if (this.showLabels && !hlLabelsSet.has(cm.label)) {
            const bw = Math.max(62, cm.label.length * 6.1 + 12);
            prims.push({ kind: "label", z: cp[2] + 4.1, x: cp[0] - bw * 0.5, y: cp[1] + 10, w: bw, h: 16, bg: "rgba(8, 145, 178, 0.94)", text: cm.label, tx: cp[0], ty: cp[1] + 22, align: "center" });
          }
        }
      });
    }

    prims.sort((a, b) => a.z - b.z);

    // Lightweight 2D label de-collision & viewport clamp so labels never stack on top of each other
    const placedBoxes = [];
    for (let i = 0; i < prims.length; i++) {
      const pr = prims[i];
      if (pr.kind !== "label") continue;
      pr.x = Math.max(4, Math.min(w - pr.w - 4, pr.x));
      pr.y = Math.max(4, Math.min(h - pr.h - 4, pr.y));
      for (let attempt = 0; attempt < 8; attempt++) {
        let hit = false;
        for (let j = 0; j < placedBoxes.length; j++) {
          const b = placedBoxes[j];
          if (pr.x < b.x + b.w + 2 && pr.x + pr.w + 2 > b.x && pr.y < b.y + b.h + 2 && pr.y + pr.h + 2 > b.y) {
            hit = true;
            const shift = (attempt % 2 === 0 ? -1 : 1) * (Math.floor(attempt / 2) + 1) * (pr.h + 3);
            pr.y = Math.max(4, Math.min(h - pr.h - 4, pr.y + shift));
            break;
          }
        }
        if (!hit) break;
      }
      pr.tx = pr.x + pr.w * 0.5;
      pr.ty = pr.y + 11;
      placedBoxes.push({ x: pr.x, y: pr.y, w: pr.w, h: pr.h });
    }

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
        ctx.lineCap = "round";
        if (pr.outline) {
          ctx.strokeStyle = dark ? "rgba(15,23,42,0.7)" : "rgba(255,255,255,0.85)";
          ctx.lineWidth = pr.width + 1.4;
          ctx.beginPath(); ctx.moveTo(pr.x1, pr.y1); ctx.lineTo(pr.x2, pr.y2); ctx.stroke();
        }
        ctx.strokeStyle = pr.col; ctx.lineWidth = pr.width;
        ctx.beginPath(); ctx.moveTo(pr.x1, pr.y1); ctx.lineTo(pr.x2, pr.y2); ctx.stroke();
      } else if (pr.kind === "atom") {
        ctx.fillStyle = pr.col; ctx.beginPath(); ctx.arc(pr.x, pr.y, Math.max(2.2, pr.r), 0, Math.PI * 2); ctx.fill();
      } else if (pr.kind === "dash") {
        ctx.save(); ctx.globalAlpha = 0.94; ctx.strokeStyle = pr.col; ctx.lineWidth = pr.width; ctx.setLineDash([5, 3]);
        ctx.beginPath(); ctx.moveTo(pr.x1, pr.y1); ctx.lineTo(pr.x2, pr.y2); ctx.stroke(); ctx.restore();
      } else if (pr.kind === "label") {
        ctx.save(); ctx.globalAlpha = 1.0; ctx.fillStyle = pr.bg;
        ctx.fillRect(pr.x, pr.y, pr.w, pr.h);
        ctx.strokeStyle = "rgba(255,255,255,0.5)"; ctx.lineWidth = 0.6;
        ctx.strokeRect(pr.x, pr.y, pr.w, pr.h);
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

/* Interactive Audit Studio Controller */
(function () {
  if (typeof document === "undefined") return;
  const B = window.AUDIT_BUNDLE;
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

  document.getElementById("bundleMetaBadge").textContent =
    B.meta.n_structures + " 3D Structures \u00b7 " + B.meta.n_movies + " MD Movies (264 Frames) \u00b7 0 NaN";

  document.getElementById("themeToggle").addEventListener("click", () => {
    const cur = htmlEl.getAttribute("data-theme");
    htmlEl.setAttribute("data-theme", cur === "dark" ? "light" : "dark");
    allViewers.forEach(v => v.render());
  });
  window.addEventListener("resize", () => allViewers.forEach(v => v.resizeAndRender()));

  const MOVIE_LABELS = {
    v43_bb03_apo_open_310K: "v43_bb03 Empty Catcher MD (50 ns \u00b7 3.4% open \u00b7 collapses shut)",
    az21_apo_open_pH74_310K: "az21 Empty Catcher pH 7.4 MD (30 ns \u00b7 83.3% open \u00b7 0.98 \u00c5)",
    az21_apo_open_pH55_310K: "az21 Empty Catcher pH 5.5 MD (30 ns \u00b7 86.2% open \u00b7 1.09 \u00c5)",
    w5c_res3_ti_4h_rep1: "res3 Catalytic MD (20 ns \u00b7 53.5% shuttle \u00b7 80.3% dual \u00b7 0.117 H2O)",
    az21_ti_4h_rep1: "az21 Catalytic MD (20 ns \u00b7 16.2% shuttle \u00b7 95.3% Y66 \u00b7 0.000 H2O)",
    t5_r8_A0A016QLI0_478_ti_rep1: "t5_r8 Linear Catalytic MD (20 ns \u00b7 0.005 H2O \u00b7 99.8% triad HB)",
    w5b_bb04_v04_ti_4h_rep1: "bb04_v04 Water-Flooded MD (20 ns \u00b7 2.64 H2O \u00b7 0.0% catalysis)",
    az01_apo_open_310K: "az01 Empty Catcher Open MD (50 ns \u00b7 100% open \u00b7 21.55 \u00c5)",
    az18_apo_open_310K: "az18 Empty Catcher Open MD (32.5 ns \u00b7 live open trace)",
    res3_apo_closed_310K: "res3 Empty Catcher Closed MD (50 ns \u00b7 6.30 \u00c5 \u00b7 2.52 HBs)",
    w5c_mpnn3_ti_4h_rep1: "mpnn3 Catalytic MD (20 ns \u00b7 80.2% shuttle \u00b7 0.013 H2O)",
    spy003_apo_closed_310K: "Spy003 Empty Catcher Closed MD (50 ns \u00b7 6.54 \u00c5 \u00b7 6.43 HBs)"
  };

  const STRUCT_LABELS = {
    az21_holo: "az21 Bound Complex (AF3 Top, 0.9926)",
    az21_apo_af3_open: "az21 Empty Catcher Open (AF3, 13.19 \u00c5)",
    az21_apo_chai1: "az21 Empty Catcher Open (Chai-1, 10.89 \u00c5)",
    az21_E61C_holo: "az21_E61C Dye Handle Bound (0.000 dimer)",
    az21_sfGFP_Nterm_bare16: "az21 + sfGFP N-term bare16 (3.19 \u00c5 catalytic)",
    az21_sfGFP_Nterm_stem20: "az21 + sfGFP N-term stem20 (Arm-2 ejected 29.0 \u00c5!)",
    az21_sfGFP_172_loop22: "az21 + sfGFP Internal Loop 172 (0 clashes, 3.23 \u00c5)",
    az21_1HZH_CH3_S428_loop22: "az21 + IgG1 Fc Loop S428 (0 clashes, 3.28 \u00c5)",
    az21_tag_scr_v2: "az21 + Scrambled Peptide (non-catalytic \u03b23 edge)",
    t5_r8_holo_annotated: "t5_r8 Linear Complex (cis-Pro9, E2-R15, P11, S50/E60)",
    az04__af3_apo_misfold: "az04 (mpnn3) 180\u00b0 Flip-Zip Misfold (3.76 \u00c5 core)",
    Spy003__af3_holo: "Spy003 Control Bound Complex (AF3)",
    Dog__af3_holo: "DogCatcher Control Bound Complex (AF3)"
  };

  function StudioPane(side) {
    this.side = side;
    this.sel = document.getElementById("sel" + side);
    this.badge = document.getElementById("badge" + side);
    this.playBtn = document.getElementById("playBtn" + side);
    this.scrubRow = document.getElementById("scrubRow" + side);
    this.scrub = document.getElementById("scrub" + side);
    this.frameLbl = document.getElementById("frameLbl" + side);
    this.metricsEl = document.getElementById("metrics" + side);
    this.svgEl = document.getElementById("svgTs" + side);
    this.toolsEl = document.getElementById("tools" + side);
    this.viewer = new window.KryptonCartoonViewer("canvas" + side, { showHost: true, showHbonds: true, showLabels: true });
    allViewers.push(this.viewer);

    this.itemVal = null;
    this.isMovie = false;
    this.movieId = null;
    this.structId = null;
    this.frameIdx = 0;
    this.playing = false;
    this.speed = 1.0;
    this.timer = null;

    // Populate unified dropdown: 12 MD Movies + 48 Static Structures
    const grpM = document.createElement("optgroup");
    grpM.label = "Playable Explicit-Water MD Movies (" + Object.keys(B.movies).length + " \u00d7 22 frames)";
    Object.keys(B.movies).forEach(mk => {
      const opt = document.createElement("option");
      opt.value = "movie:" + mk;
      opt.textContent = "[MD] " + (MOVIE_LABELS[mk] || mk);
      grpM.appendChild(opt);
    });
    this.sel.appendChild(grpM);

    const grpS = document.createElement("optgroup");
    grpS.label = "Static 3D Structures (" + Object.keys(B.structures).length + " models)";
    const sKeys = Object.keys(B.structures);
    // Show annotated spotlight structures first, then the rest
    const priority = Object.keys(STRUCT_LABELS);
    const orderedS = priority.filter(k => B.structures[k]).concat(sKeys.filter(k => priority.indexOf(k) < 0));
    orderedS.forEach(sk => {
      const opt = document.createElement("option");
      opt.value = "struct:" + sk;
      opt.textContent = "[3D] " + (STRUCT_LABELS[sk] || sk);
      grpS.appendChild(opt);
    });
    this.sel.appendChild(grpS);

    const self = this;
    this.sel.addEventListener("change", () => self.loadItem(self.sel.value, "overview"));
    this.playBtn.addEventListener("click", () => self.togglePlay());
    this.scrub.addEventListener("input", () => self.setFrame(parseInt(self.scrub.value, 10) || 0));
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
    this.toolsEl.querySelectorAll("[data-cam]").forEach(btn => {
      btn.addEventListener("click", () => {
        self.setCamButton(btn.dataset.cam);
      });
    });
    this.toolsEl.querySelectorAll("[data-tog]").forEach(btn => {
      btn.addEventListener("click", () => {
        const k = btn.dataset.tog;
        if (k === "mode") {
          const m = self.viewer.toggle("renderMode");
          btn.textContent = m === "cartoon" ? "Cartoon" : "Tube";
          btn.classList.toggle("active", m === "tube");
        } else if (k === "host") {
          const on = self.viewer.toggle("showHost");
          btn.textContent = "Host: " + (on ? "On" : "Off");
          btn.classList.toggle("active", on);
        } else if (k === "hb") {
          btn.classList.toggle("active", self.viewer.toggle("showHbonds"));
        } else if (k === "labels") {
          btn.classList.toggle("active", self.viewer.toggle("showLabels"));
        } else if (k === "spin") {
          btn.classList.toggle("active", self.viewer.toggle("autoSpin"));
        }
      });
    });
  }

  StudioPane.prototype.setCamButton = function (camMode) {
    this.toolsEl.querySelectorAll("[data-cam]").forEach(b => b.classList.toggle("active", b.dataset.cam === camMode));
    this.viewer.setCamera(camMode);
  };

  StudioPane.prototype.nFrames = function () {
    const mv = this.movieId && B.movies[this.movieId];
    return mv && mv.frames ? mv.frames.length : 22;
  };

  StudioPane.prototype.loadItem = function (val, camMode) {
    this.stop();
    this.itemVal = val;
    this.sel.value = val;
    const parts = val.split(":");
    const kind = parts[0], id = parts.slice(1).join(":");
    if (kind === "movie" && B.movies[id]) {
      this.isMovie = true;
      this.movieId = id;
      this.structId = null;
      const mv = B.movies[id];
      this.frameIdx = 0;
      this.scrub.max = String(Math.max(0, mv.frames.length - 1));
      this.scrub.value = "0";
      this.scrubRow.classList.remove("hidden");
      this.svgEl.classList.remove("hidden");
      this.playBtn.disabled = false;
      this.badge.textContent = "MD MOVIE \u00b7 " + mv.frames.length + " FRAMES";
      this.viewer.load(mv.frames[0], { cam: camMode || "overview" });
      this.toolsEl.querySelectorAll("[data-cam]").forEach(b => b.classList.toggle("active", b.dataset.cam === (camMode || "overview")));
      this.renderTsSvg();
      this.updateMovieUI();
    } else if (kind === "struct" && B.structures[id]) {
      this.isMovie = false;
      this.movieId = null;
      this.structId = id;
      const st = B.structures[id];
      this.scrubRow.classList.add("hidden");
      this.svgEl.classList.add("hidden");
      this.svgEl.innerHTML = "";
      this.playBtn.disabled = true;
      this.badge.textContent = "STATIC 3D MODEL";
      this.viewer.load(st, { cam: camMode || "overview" });
      this.toolsEl.querySelectorAll("[data-cam]").forEach(b => b.classList.toggle("active", b.dataset.cam === (camMode || "overview")));
      this.updateStaticUI();
    }
  };

  StudioPane.prototype.updateStaticUI = function () {
    const st = B.structures[this.structId];
    if (!st) return;
    const meta = st.meta || {};
    let pills = '<span class="mpill"><span class="k">Model</span><span class="v">' + esc(this.structId) + '</span></span>';
    pills += '<span class="mpill"><span class="k">Chain A</span><span class="v">' + (st.ca_a ? st.ca_a.length : 0) + ' aa</span></span>';
    if (st.ca_b && st.ca_b.length) pills += '<span class="mpill"><span class="k">Chain B</span><span class="v">' + st.ca_b.length + ' aa</span></span>';
    if (st.highlights && st.highlights.length) pills += '<span class="mpill"><span class="k">Annotations</span><span class="v">' + st.highlights.length + ' residues</span></span>';
    if (meta.d_K95_D13_A != null) pills += '<span class="mpill"><span class="k">d(K95&ndash;D13)</span><span class="v" style="color:' + (meta.d_K95_D13_A <= 4.0 ? "var(--teal)" : "var(--coral)") + '">' + fmt(meta.d_K95_D13_A, 2) + ' &Aring;</span></span>';
    if (meta.body_clashes != null) pills += '<span class="mpill"><span class="k">Body Clashes</span><span class="v">' + fmt(meta.body_clashes, 0) + '</span></span>';
    if (meta.d_wall_A != null) pills += '<span class="mpill"><span class="k">Wall Gap</span><span class="v">' + fmt(meta.d_wall_A, 2) + ' &Aring;</span></span>';
    if (meta.ser8_pro9_omega_deg != null) pills += '<span class="mpill"><span class="k">Ser8&ndash;Pro9 &omega;</span><span class="v" style="color:var(--amber)">' + fmt(meta.ser8_pro9_omega_deg, 1) + '&deg; (cis)</span></span>';
    if (meta.med_core_rmsd_A != null) pills += '<span class="mpill"><span class="k">Core RMSD</span><span class="v" style="color:var(--coral)">' + fmt(meta.med_core_rmsd_A, 2) + ' &Aring;</span></span>';
    if (meta.med_ipsae != null) pills += '<span class="mpill"><span class="k">Scrambled ipSAE</span><span class="v">' + fmt(meta.med_ipsae, 3) + ' (0 cat)</span></span>';
    if (meta.model_source) pills += '<span class="mpill"><span class="k">Source</span><span class="v">' + esc(meta.model_source) + '</span></span>';
    this.metricsEl.innerHTML = pills;
  };

  StudioPane.prototype.setFrame = function (idx) {
    if (!this.isMovie) return;
    const mv = B.movies[this.movieId];
    if (!mv) return;
    this.frameIdx = Math.max(0, Math.min(mv.frames.length - 1, idx));
    this.scrub.value = String(this.frameIdx);
    this.viewer.loadFrame(mv.frames[this.frameIdx]);
    this.updateMovieUI();
  };

  StudioPane.prototype.updateMovieUI = function () {
    const mv = B.movies[this.movieId];
    if (!mv) return;
    const fr = mv.frames[this.frameIdx];
    const m = fr.m || {};
    const s = mv.summary || {};
    this.frameLbl.textContent = "Frame " + (this.frameIdx + 1) + "/" + mv.frames.length + " \u00b7 " + fmt(fr.t_ns, 2) + " ns";

    let pills = '<span class="mpill"><span class="k">Time</span><span class="v">' + fmt(fr.t_ns, 2) + ' ns</span></span>';
    if (!mv.is_holo) {
      const openState = m.is_open != null ? (m.is_open >= 0.5 ? "OPEN" : "CLOSED") : (m.d_wall_A != null ? (m.d_wall_A >= 12.22 ? "OPEN" : "CLOSED") : "\u2014");
      pills += '<span class="mpill"><span class="k">Wall Gap</span><span class="v">' + fmt(m.d_wall_A, 2) + ' &Aring;</span></span>';
      pills += '<span class="mpill"><span class="k">Cross HBs</span><span class="v">' + fmt(m.n_HB_cross, 2) + '</span></span>';
      pills += '<span class="mpill"><span class="k">Core RMSD</span><span class="v">' + fmt(m.core_rmsd_A, 2) + ' &Aring;</span></span>';
      if (s.p_open != null) pills += '<span class="mpill"><span class="k">Run Open %</span><span class="v">' + (s.p_open * 100).toFixed(1) + '%</span></span>';
      pills += '<span class="mpill"><span class="k">Frame State</span><span class="v" style="color:' + (openState === "OPEN" ? "var(--teal)" : "var(--coral)") + '">' + openState + '</span></span>';
    } else {
      pills += '<span class="mpill"><span class="k">d(NZ&ndash;CG)</span><span class="v">' + fmt(m.d_nz_cg_A, 2) + ' &Aring;</span></span>';
      pills += '<span class="mpill"><span class="k">Pocket H2O</span><span class="v">' + fmt(m.waters_4A_nz, 0) + '</span></span>';
      pills += '<span class="mpill"><span class="k">Core RMSD</span><span class="v">' + fmt(m.core_rmsd_A, 2) + ' &Aring;</span></span>';
      if (s.mean_p_dual_reach != null) pills += '<span class="mpill"><span class="k">Run Dual-Reach</span><span class="v">' + (s.mean_p_dual_reach * 100).toFixed(1) + '%</span></span>';
      if (s.mean_p_shuttle != null) pills += '<span class="mpill"><span class="k">Run Shuttle</span><span class="v">' + (s.mean_p_shuttle * 100).toFixed(1) + '%</span></span>';
      if (s.mean_n_hb_od1_prot != null) pills += '<span class="mpill"><span class="k">Y66 / OD1 HB</span><span class="v">' + (s.mean_n_hb_od1_prot * 100).toFixed(1) + '%</span></span>';
    }
    this.metricsEl.innerHTML = pills;

    const cursor = document.getElementById("cursor-" + this.side);
    if (cursor && this._tsMeta) {
      const x = this._tsMeta.px0 + ((fr.t_ns - this._tsMeta.xMin) / Math.max(1e-6, this._tsMeta.xMax - this._tsMeta.xMin)) * (this._tsMeta.px1 - this._tsMeta.px0);
      cursor.setAttribute("x1", x.toFixed(1));
      cursor.setAttribute("x2", x.toFixed(1));
    }
  };

  StudioPane.prototype.renderTsSvg = function () {
    const mv = B.movies[this.movieId];
    if (!mv || !mv.timeseries) return;
    const tArr = timeNsArr(mv);
    const ser = mv.timeseries.series || {};
    const W = 560, H = 150, px0 = 46, px1 = 516, py0 = 20, py1 = 120;
    const xMin = 0, xMax = tArr.length ? Math.max(tArr[tArr.length - 1], 1) : 20;
    this._tsMeta = { px0, px1, py0, py1, xMin, xMax };

    let svg = '<svg viewBox="0 0 ' + W + ' ' + H + '" width="100%" style="cursor:pointer;" id="tsSvgEl-' + this.side + '">';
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
      const yGate = py1 - (12.22 / yMaxL) * (py1 - py0);
      svg += '<line x1="' + px0 + '" y1="' + yGate.toFixed(1) + '" x2="' + px1 + '" y2="' + yGate.toFixed(1) + '" stroke="#0d9488" stroke-dasharray="4 3" stroke-width="1.1" opacity="0.7"/>';
      svg += '<polyline fill="none" stroke="#dc2626" stroke-width="1.6" opacity="0.82" points="' + makeSvgLinePath(tArr, hb, xMin, xMax, 0, yMaxR, px0, px1, py0, py1) + '"/>';
      svg += '<polyline fill="none" stroke="#0d9488" stroke-width="2.0" points="' + makeSvgLinePath(tArr, dw, xMin, xMax, 0, yMaxL, px0, px1, py0, py1) + '"/>';
      svg += '<text x="' + px0 + '" y="13" font-size="10" font-weight="700" fill="var(--teal)">Wall Distance (\u00c5, left)</text>';
      svg += '<text x="' + px1 + '" y="13" text-anchor="end" font-size="10" font-weight="700" fill="var(--coral)">Cross-Cleft H-Bonds (right)</text>';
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
      svg += '<text x="' + px0 + '" y="13" font-size="10" font-weight="700" fill="var(--teal)">d(NZ&ndash;CG) \u00c5</text>';
      svg += '<text x="' + (px0 + 95) + '" y="13" font-size="10" font-weight="700" fill="var(--violet)">Core RMSD \u00c5</text>';
      svg += '<text x="' + px1 + '" y="13" text-anchor="end" font-size="10" font-weight="700" fill="var(--blue)">Pocket Waters (right)</text>';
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

  StudioPane.prototype.play = function () {
    if (!this.isMovie || this.playing) return;
    this.playing = true;
    this.playBtn.textContent = "Pause";
    this.playBtn.classList.add("play-on");
    const self = this;
    const ms = Math.round(350 / (this.speed || 1));
    this.timer = setInterval(() => {
      self.setFrame((self.frameIdx + 1) % self.nFrames());
    }, ms);
  };
  StudioPane.prototype.stop = function () {
    this.playing = false;
    this.playBtn.textContent = "Play";
    this.playBtn.classList.remove("play-on");
    if (this.timer) { clearInterval(this.timer); this.timer = null; }
  };
  StudioPane.prototype.togglePlay = function () {
    if (this.playing) this.stop(); else this.play();
  };

  const paneL = new StudioPane("L");
  const paneR = new StudioPane("R");

  const SCENARIOS = [
    {
      id: "1",
      shortTitle: "1. Controls (Spy003 vs Dog)",
      sub: "Linear speed vs hairpin loop clearance",
      title: "Scenario 1 \u00b7 Positive Controls: Spy003 (Linear) vs. DogCatcher (\u03b2-Hairpin)",
      left: "struct:Spy003__af3_holo",
      right: "struct:Dog__af3_holo",
      camL: "overview",
      camR: "overview",
      bullets: [
        "<strong>Linear vs. Hairpin Geometry:</strong> On the left, <span class=\"mono\">SpyTag003</span> inserts as a straight single strand (<span class=\"mono\">21.44 kcal/mol</span> calibrated reaction barrier). On the right, <span class=\"mono\">DogTag</span> folds into a tight &beta;-hairpin (<span class=\"mono\">39.12 kcal/mol</span> barrier control), explaining why <span class=\"mono\">Dog</span> excels inside loops but struggles at free termini.",
        "<strong>Our Target Benchmark:</strong> Our de novo Catchers must match <span class=\"mono\">Spy003</span>&rsquo;s fast termini reaction speed while keeping <span class=\"mono\">Dog</span>-like internal-loop compatibility and 100% patent freedom.",
        "<strong>Check the Active-Site Triad:</strong> Click <em>Active Site</em> on both panels to compare how <span class=\"mono\">Spy003</span> positions its catalytic Glu right next to <span class=\"mono\">Asp10</span> vs. <span class=\"mono\">Dog</span>&rsquo;s slower <span class=\"mono\">Asn</span> leaving group."
      ]
    },
    {
      id: "2",
      shortTitle: "2. Empty Catcher MD (Trap vs Open)",
      sub: "v43_bb03 collapse vs az21 pH 7.4 / 5.5",
      title: "Scenario 2 \u00b7 Empty Catcher Dynamics: Closed Trap (v43_bb03) vs. Open Plain-PBS Lead (az21)",
      left: "movie:v43_bb03_apo_open_310K",
      right: "movie:az21_apo_open_pH74_310K",
      camL: "overview",
      camR: "overview",
      phToggle: true,
      bullets: [
        "<strong>Left (Dead-End Collapse):</strong> Starting open, empty <span class=\"mono\">v43_bb03</span> snaps shut almost immediately (only <strong>3.4% open</strong>, 10.93 &Aring; wall distance, 33 rigid-tag clashes), starving incoming tags of access.",
        "<strong>Right (Plain-PBS Open Readiness):</strong> <span class=\"mono\">az21</span> stays <strong>83.3% open at pH 7.4</strong> (0.98 &Aring; core RMSD) and <strong>86.2% open at pH 5.5</strong> (1.09 &Aring; core RMSD, 4.51 &beta;3&ndash;&beta;4 H-bonds) with zero closed-trap collapse.",
        "<strong>Use the 1-Click pH Toggle:</strong> Click <em>Switch Right to pH 5.5 MD</em> above to verify with your own eyes that protonating <span class=\"mono\">E53/E82</span> at acidic pH actually tightens the &beta;3&ndash;&beta;4 core while keeping the binding cleft open."
      ]
    },
    {
      id: "3",
      shortTitle: "3. Catalytic Active Site MD",
      sub: "res3 (53.5% shuttle) vs az21 (16.2%)",
      title: "Scenario 3 \u00b7 Catalytic Active-Site MD: res3 vs. az21 (Spot Glu87 on \u03b24!)",
      left: "movie:w5c_res3_ti_4h_rep1",
      right: "movie:az21_ti_4h_rep1",
      camL: "triad",
      camR: "triad",
      bullets: [
        "<strong>Dry Pocket &amp; Oxyanion Lock (Win):</strong> <span class=\"mono\">az21</span> achieves <strong>0.000 intrusive waters</strong> around <span class=\"mono\">Lys95</span> (even drier than <span class=\"mono\">res3</span>&rsquo;s 0.117 waters) and locks <span class=\"mono\">Y66</span> onto <span class=\"mono\">Asp13:OD1</span> <strong>95.3%</strong> of the time.",
        "<strong>Proton Shuttle Catch:</strong> <span class=\"mono\">az21</span> reaches dual-contact geometry <strong>64.6%</strong> of the time, but active <span class=\"mono\">Glu87</span> proton shuttling drops to <strong>16.2%</strong> (vs. <span class=\"mono\">res3</span>&rsquo;s <strong>53.5%</strong> shuttle and <strong>80.3%</strong> dual reach).",
        "<strong>Physical Intuition Check:</strong> Rotate around <span class=\"mono\">Glu87</span> on &beta;4 &mdash; the extra negative charges added to &beta;4 (<span class=\"mono\">D81/E82/E84</span>) shift <span class=\"mono\">Glu87</span>&rsquo;s conformational balance, proving why surgical &beta;4 tuning (<span class=\"mono\">D81N</span>) is a top Sprint 2 priority."
      ]
    },
    {
      id: "4",
      shortTitle: "4. Termini Failure Smoking Gun",
      sub: "bare16 (3.19 \u00c5) vs stem20 (29.0 \u00c5)",
      title: "Scenario 4 \u00b7 Termini Smoking Gun: bare16 (Catalytic) vs. stem20 (Arm-2 Ejected 29.0 \u00c5)",
      left: "struct:az21_sfGFP_Nterm_bare16",
      right: "struct:az21_sfGFP_Nterm_stem20",
      camL: "overview",
      camR: "overview",
      bullets: [
        "<strong>Left (Compact Tag Works):</strong> Without a floppy <span class=\"mono\">GS...GS</span> spacer, <span class=\"mono\">az21</span> docks cleanly onto N-terminal <span class=\"mono\">sfGFP</span> with a catalytic <span class=\"mono\">Lys95&ndash;Asp13</span> distance of <strong>3.19 &Aring;</strong> and 0 body clashes.",
        "<strong>Right (True Mechanism &mdash; NOT a 180&deg; Flip!):</strong> With the floppy <span class=\"mono\">stem20</span> spacer, Arm 1 stays locked in its exact native slot on &beta;2 (green sticks), while <strong>Arm 2 (<span class=\"mono\">Asp13</span>, red) is pushed 29.0 &Aring; out into water</strong> by &beta;4&rsquo;s 5-acid patch (<span class=\"mono\">D81/E82/E84/E86/E87</span>, blue)!",
        "<strong>Exact Fix Driven by This Geometry:</strong> Add positive charge to Arm 2 (<span class=\"mono\">T2_opt: Q14K/Q16K</span>) to salt-bridge directly onto <span class=\"mono\">E84/E82/D81</span>, drop the outer free-tip <span class=\"mono\">GS</span> tail, and test <span class=\"mono\">D81N/S55Q</span>."
      ]
    },
    {
      id: "5",
      shortTitle: "5. Universal Internal Loops",
      sub: "sfGFP-172 & human IgG1 Fc S428",
      title: "Scenario 5 \u00b7 Universal Internal-Loop Clearance: sfGFP-172 &amp; Intact Human IgG1 Fc",
      left: "struct:az21_sfGFP_172_loop22",
      right: "struct:az21_1HZH_CH3_S428_loop22",
      camL: "overview",
      camR: "overview",
      bullets: [
        "<strong>Clean GFP Internal Loop (Left):</strong> Inserted inside <span class=\"mono\">sfGFP</span> loop 172, <span class=\"mono\">az21</span> aligns <span class=\"mono\">Lys95&ndash;Asp13</span> at <strong>3.23 &Aring;</strong> with <strong>0 body clashes</strong> and <strong>4.45 &Aring;</strong> clearance from the GFP barrel.",
        "<strong>Intact Dimeric Antibody Loop (Right):</strong> Inserted at human <span class=\"mono\">IgG1 Fc S428</span>, the exact same single <span class=\"mono\">az21</span> Catcher docks cleanly at <strong>3.28 &Aring;</strong> with <strong>0 clashes</strong> against either antibody chain.",
        "<strong>Toggle Host On/Off:</strong> Use the <em>Host: On/Off</em> button to verify that the Catcher&rsquo;s backside exit projects cleanly away from both GFP and antibody surfaces."
      ]
    },
    {
      id: "6",
      shortTitle: "6. Dye Handle & Off-Target Stick",
      sub: "Clean E61C vs scrambled \u03b23 sticking",
      title: "Scenario 6 \u00b7 Backside 1-Cys Dye Handle (E61C) vs. Non-Catalytic Scrambled Peptide",
      left: "struct:az21_E61C_holo",
      right: "struct:az21_tag_scr_v2",
      camL: "exit",
      camR: "overview",
      bullets: [
        "<strong>Clean 1:1 Dye Handle (Left):</strong> <span class=\"mono\">C61</span> (cyan sphere) sits cleanly on the backside opposite the binding cleft, retaining <strong>15/15 catalytic docking</strong> and <strong>0.000 homodimer</strong> risk (<span class=\"mono\">3.79 &Aring;</span> Cys&ndash;Cys clearance).",
        "<strong>Why Scrambled Peptide Binds Without Reacting (Right):</strong> The arginine-rich scrambled peptide (<span class=\"mono\">tag_scr_v2</span>) sticks electrostatically along the acidic &beta;3 edge (purple sticks, <span class=\"mono\">0.649</span> score), yet achieves <strong>0/10 catalytic poses</strong> (<span class=\"mono\">28.1 &Aring;</span> from <span class=\"mono\">Lys95</span>, vacant &beta;4).",
        "<strong>Why Surgical <span class=\"mono\">S55Q</span> Helps:</strong> Softening the &beta;2/&beta;3 negative edge reduces non-specific Arg-peptide stickiness back toward <span class=\"mono\">res3</span>&rsquo;s ultra-clean <span class=\"mono\">0.193</span> background."
      ]
    },
    {
      id: "7",
      shortTitle: "7. Linear t5_r8 3D Anatomy",
      sub: "cis-Pro9, buried P11, E2-R15, dry MD",
      title: "Scenario 7 \u00b7 Natural Linear Workhorse t5_r8: Atomic Anatomy &amp; 20 ns Dry Catalytic MD",
      left: "struct:t5_r8_holo_annotated",
      right: "movie:t5_r8_A0A016QLI0_478_ti_rep1",
      camL: "exit",
      camR: "triad",
      bullets: [
        "<strong>Bombshell <span class=\"mono\">Ser8&ndash;Pro9</span> <em>cis</em>-Proline (Orange):</strong> Atomic dihedral measurement (<span class=\"mono\">&omega; = -11.1&deg;</span>) proves <span class=\"mono\">Pro9</span> is an obligate <em>cis</em>-proline. Free in water, ~85&ndash;90% of unbound tag sits in the wrong <em>trans</em> isomer, creating a kinetic drag.",
        "<strong>Two Design Traps Avoided:</strong> <span class=\"mono\">Tag P11</span> (amber) is <strong>90% buried</strong> anchoring the clasp (never mutate blindly), and <span class=\"mono\">Tag E2</span> forms a direct <strong>salt bridge to Catcher <span class=\"mono\">R15</span></strong> (teal) &mdash; whereas solvent-free <span class=\"mono\">Tag E10</span> (indigo) is 100% safe for immediate <span class=\"mono\">E10K/R</span> steering.",
        "<strong>Rock-Solid Dry Core (Right MD):</strong> In 20 ns explicit-water MD, <span class=\"mono\">t5_r8</span> holds <strong>0.005 pocket waters</strong> and <strong>99.8%</strong> triad H-bonding, with backside Cys sites <span class=\"mono\">S50</span>/<span class=\"mono\">E60</span> clearly exposed."
      ]
    },
    {
      id: "8",
      shortTitle: "8. 3D Graveyard (Why We Cut Them)",
      sub: "az04 180\u00b0 flip vs bb04_v04 water flood",
      title: "Scenario 8 \u00b7 3D Graveyard: mpnn3 Lineage Flip-Zip Misfold vs. bb04_v04 Water-Flooded Pocket",
      left: "struct:az04__af3_apo_misfold",
      right: "movie:w5b_bb04_v04_ti_4h_rep1",
      camL: "overview",
      camR: "triad",
      bullets: [
        "<strong>Left (<span class=\"mono\">az04</span> / <span class=\"mono\">mpnn3</span> Lineage Misfold):</strong> Attempting to block cleft zipping on the fragile <span class=\"mono\">mpnn3</span> core caused &beta;3&ndash;&beta;4 (blue/purple sticks) to flip <strong>180&deg;</strong> and zip onto &beta;2 (<span class=\"mono\">22.38 &Aring;</span> &beta;3&ndash;&beta;4 RMSD, <span class=\"mono\">3.76 &Aring;</span> core RMSD) in 5/5 variants.",
        "<strong>Right (<span class=\"mono\">bb04_v04</span> Water Flood):</strong> Press Play on the 20 ns catalytic MD &mdash; the blue Pocket Waters trace stays high (~<strong>2.64 waters</strong> inside 4 &Aring; of <span class=\"mono\">Lys</span>), pushing <span class=\"mono\">Glu</span> away and killing both dual reach (<strong>0.0%</strong>) and proton shuttling (<strong>0.0%</strong>).",
        "<strong>Takeaway:</strong> Visual 3D inspection confirms both families failed from fundamental structural defects, validating our decision to stay strictly on the <span class=\"mono\">res3</span> core and dry <span class=\"mono\">PF01345</span> linear splits."
      ]
    }
  ];

  const tabsEl = document.getElementById("scenarioTabs");
  SCENARIOS.forEach(sc => {
    const btn = document.createElement("button");
    btn.className = "scen-btn";
    btn.dataset.scen = sc.id;
    btn.innerHTML = esc(sc.shortTitle) + '<span class="sub">' + esc(sc.sub) + '</span>';
    btn.addEventListener("click", () => loadScenario(sc.id));
    tabsEl.appendChild(btn);
  });

  function loadScenario(scenId, overrideCam) {
    const sc = SCENARIOS.find(x => x.id === scenId) || SCENARIOS[0];
    document.querySelectorAll("#scenarioTabs .scen-btn").forEach(b => b.classList.toggle("active", b.dataset.scen === sc.id));
    document.getElementById("scenTitle").textContent = sc.title;
    document.getElementById("scenBullets").innerHTML = sc.bullets.map(b => "<li>" + b + "</li>").join("");

    const qa = document.getElementById("scenQuickActions");
    qa.innerHTML = "";
    if (sc.phToggle) {
      const b74 = document.createElement("button");
      b74.className = "btn-xs ph-toggle active";
      b74.textContent = "Right: pH 7.4 MD (83.3% open)";
      const b55 = document.createElement("button");
      b55.className = "btn-xs ph-toggle";
      b55.textContent = "Switch Right to pH 5.5 MD (86.2% open)";
      b74.addEventListener("click", () => {
        b74.classList.add("active"); b55.classList.remove("active");
        paneR.loadItem("movie:az21_apo_open_pH74_310K", "overview");
      });
      b55.addEventListener("click", () => {
        b55.classList.add("active"); b74.classList.remove("active");
        paneR.loadItem("movie:az21_apo_open_pH55_310K", "overview");
      });
      qa.appendChild(b74);
      qa.appendChild(b55);
    }

    paneL.loadItem(sc.left, overrideCam || sc.camL || "overview");
    paneR.loadItem(sc.right, overrideCam || sc.camR || "overview");
  }

  document.getElementById("btnPlayBoth").addEventListener("click", () => { paneL.play(); paneR.play(); });
  document.getElementById("btnPauseBoth").addEventListener("click", () => { paneL.stop(); paneR.stop(); });

  // Graveyard jump buttons
  document.querySelectorAll(".jump-btn").forEach(btn => {
    btn.addEventListener("click", () => {
      if (btn.dataset.jumpScen) {
        loadScenario(btn.dataset.jumpScen, btn.dataset.jumpFocus || null);
      } else if (btn.dataset.jumpLeft && btn.dataset.jumpRight) {
        document.querySelectorAll("#scenarioTabs .scen-btn").forEach(b => b.classList.remove("active"));
        document.getElementById("scenQuickActions").innerHTML = "";
        if (btn.dataset.jumpNote === "az18") {
          document.getElementById("scenTitle").textContent = "Graveyard Comparison \u00b7 Over-Acidic az18 (-22) vs. Rebalanced az21 (-8.2)";
          document.getElementById("scenBullets").innerHTML =
            "<li><strong>Left (az18):</strong> Extreme negative charge (-22) frays the &beta;3&ndash;&beta;4 sheet edge (&lt;1.8 H-bonds).</li>" +
            "<li><strong>Right (az21):</strong> Rebalanced -8.2 charge restores tight &beta;3&ndash;&beta;4 pairing (2.89 H-bonds at pH 7.4, 4.51 at pH 5.5) while keeping the cleft 83&ndash;86% open.</li>";
        } else {
          document.getElementById("scenTitle").textContent = "Graveyard Guardrail \u00b7 Why Intact Compact Cores Beat Premature Round 1 Chopping";
          document.getElementById("scenBullets").innerHTML =
            "<li><strong>Intact Compact Scaffolds:</strong> <span class=\"mono\">az21</span> (106 aa) and <span class=\"mono\">t5_r8</span> (11.1 kDa, already smaller than full-length <span class=\"mono\">Spy003</span>) preserve full hydrophobic core packing.</li>" +
            "<li><strong>Round 2 Truncation Plan:</strong> Systematic N/C deletion (&lt;9.5 kDa) will only be performed on Round 1 hits that already demonstrate covalent conjugation in the wet lab.</li>";
        }
        paneL.loadItem(btn.dataset.jumpLeft, "overview");
        paneR.loadItem(btn.dataset.jumpRight, "overview");
      }
      document.getElementById("studio3d").scrollIntoView({ behavior: "smooth", block: "start" });
    });
  });

  // Appendix summary tables from verified bundle
  (function buildAppendix() {
    let html = '<h4 style="margin-top:12px;">All 12 Verified Explicit-Water MD Trajectories</h4><div class="tbl-wrap"><table><thead><tr><th>Run ID</th><th>Type</th><th>Duration</th><th>Wall Gap / d(NZ&ndash;CG)</th><th>Open % / Dual Reach</th><th>Cross HBs / Shuttle</th><th>Core RMSD (&Aring;)</th><th>Pocket Waters</th></tr></thead><tbody>';
    Object.keys(B.movies).forEach(mk => {
      const mv = B.movies[mk], s = mv.summary || {}, ts = (mv.timeseries && mv.timeseries.series) || {};
      const tArr = timeNsArr(mv);
      const dur = s.sim_ns || s.duration_ns || (tArr.length ? tArr[tArr.length - 1] : null);
      const crm = s.mean_core_rmsd_A != null ? s.mean_core_rmsd_A : meanArr(ts.core_rmsd_A);
      if (!mv.is_holo) {
        const dw = s.mean_d_wall_A != null ? s.mean_d_wall_A : meanArr(ts.d_wall_A);
        const hb = s.mean_n_HB_cross != null ? s.mean_n_HB_cross : meanArr(ts.n_HB_cross);
        const w = s.mean_n_water_cleft != null ? s.mean_n_water_cleft : meanArr(ts.n_water_cleft);
        html += '<tr><td class="mono fw7">' + esc(mk) + '</td><td>Empty Catcher</td><td class="mono">' + fmt(dur, 1) + ' ns</td><td class="mono">' + fmt(dw, 2) + ' &Aring;</td><td class="mono">' + (s.p_open != null ? (s.p_open * 100).toFixed(1) + '% open' : "\u2014") + '</td><td class="mono">' + fmt(hb, 3) + '</td><td class="mono">' + fmt(crm, 3) + '</td><td class="mono">' + fmt(w, 1) + '</td></tr>';
      } else {
        html += '<tr><td class="mono fw7">' + esc(mk) + '</td><td>Catalytic (' + esc(s.variant || "TI") + ')</td><td class="mono">' + fmt(dur, 1) + ' ns</td><td class="mono">' + fmt(s.d_nz_cg_mean_A, 3) + ' &Aring;</td><td class="mono">' + (s.mean_p_dual_reach != null ? (s.mean_p_dual_reach * 100).toFixed(1) + '% dual' : "\u2014") + '</td><td class="mono">' + (s.mean_p_shuttle != null ? (s.mean_p_shuttle * 100).toFixed(1) + '% shuttle' : "\u2014") + '</td><td class="mono">' + fmt(crm, 3) + '</td><td class="mono">' + fmt(s.mean_waters_4A_nz, 3) + '</td></tr>';
      }
    });
    html += '</tbody></table></div>';

    const p1a = (B.tables && B.tables.p1a_controls_qmmm) || [];
    if (p1a.length) {
      html += '<h4 style="margin-top:16px;">Calibrated Neutral (q=0) Quantum Chemistry Controls</h4><div class="tbl-wrap"><table><thead><tr><th>Target</th><th>Variant</th><th>Valid Snapshots</th><th>DFT TS1 (kcal/mol)</th><th>DFT TI (kcal/mol)</th><th>DFT TS2 (kcal/mol)</th><th>Effective Barrier (kcal/mol)</th></tr></thead><tbody>';
      p1a.forEach(r => {
        html += '<tr><td class="mono fw7">' + esc(r.target_id) + '</td><td class="mono">' + esc(r.variant) + '</td><td class="mono">' + fmt(r.n_valid, 0) + '/' + fmt(r.n_snaps, 0) + '</td><td class="mono">' + fmt(r.dft_tb300k_TS1, 2) + '</td><td class="mono">' + fmt(r.dft_tb300k_TI, 2) + '</td><td class="mono">' + fmt(r.dft_tb300k_TS2, 2) + '</td><td class="mono fw7">' + fmt(r.dft_tb300k_dag_eff, 2) + '</td></tr>';
      });
      html += '</tbody></table></div>';
    }
    document.getElementById("appendixTables").innerHTML = html;
  })();

  // Initialize default scenario 4 or 1? Start on Scenario 1 (Controls) or Scenario 2; Scenario 1 is cleanly numbered first.
  loadScenario("1");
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
    ap = argparse.ArgumentParser(description="Build Human PI Physical-Intuition Visual Audit HTML")
    ap.add_argument("--bundle", default=str(DEFAULT_BUNDLE))
    ap.add_argument("--out", default=str(DEFAULT_OUT))
    args = ap.parse_args()
    info = build_html(Path(args.bundle), Path(args.out))
    print(json.dumps(info, indent=2))


if __name__ == "__main__":
    main()
