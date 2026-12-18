#!/usr/bin/env python3
"""PHACE Engine Simulator & Pipeline Workbench Server.

Serves:
- `/` or `/sim` : End-to-End Causal Engine Simulator (Stages 1 -> 2.1 -> 2.2 -> 3 -> 4/5)
- `/legacy`     : Legacy static card studio (kept for backward compatibility with run_pipeline.py)

Usage:
    python3 workbench/app.py [port]
"""

from __future__ import annotations

import argparse
import base64
import gzip
import http.server
import json
from pathlib import Path
import sys
import urllib.parse

REPO = Path(__file__).resolve().parents[1]
if str(REPO) not in sys.path:
    sys.path.insert(0, str(REPO))

from workbench import api_cache, sim_stage1, sim_stages2_5

WORKBENCH_DIR = REPO / "workbench"
STATIC_DIR = WORKBENCH_DIR / "static"


def build_simulator_html() -> str:
    """Build the clean End-to-End Engine Simulator HTML page."""
    return r"""<!DOCTYPE html>
<html lang="en">
<head>
  <meta charset="UTF-8">
  <meta name="viewport" content="width=device-width, initial-scale=1.0">
  <title>PHACE Engine Simulator — End-to-End Causal Pipeline Inspector</title>
  <link rel="stylesheet" href="/static/sim_stage1.css?v=4">
</head>
<body>
  <header class="sim-header">
    <div class="sim-brand">
      <span class="sim-badge">PHACE SIMULATOR</span>
      <div>
        <div class="sim-title">End-to-End Causal Pipeline Simulator: Homologs → MSA → Tree → Tolerance → WCCC → 3D Eval</div>
      </div>
    </div>

    <div class="top-selectors">
      <div class="ctrl-group">
        <label for="proteinSelect">Protein</label>
        <select id="proteinSelect" onchange="loadProteinRuns(this.value)"></select>
      </div>

      <div class="ctrl-group">
        <label for="runASelect" style="color:var(--blue);">Run A (Ref)</label>
        <select id="runASelect" onchange="onRunSelectionChanged()"></select>
      </div>

      <div class="ctrl-group">
        <label for="runBSelect" style="color:var(--green);">Run B (Exp)</label>
        <select id="runBSelect" onchange="onRunSelectionChanged()"></select>
        <select id="topRunBSeedSelect" title="Active Tree Seed on Run B" onchange="onRunBSeedChanged(this.value)" style="border-color:var(--green);font-size:11px;">
          <option value="">Seed: Orig</option>
        </select>
      </div>

      <div class="ctrl-group">
        <label for="pdbSelect" style="color:var(--gold);">3D PDB</label>
        <select id="pdbSelect" onchange="onPdbChanged(this.value)">
          <option value="">Best SIFTS PDB</option>
        </select>
        <button id="btnAlphafoldToggle" class="btn" style="padding:4px 9px;font-size:11px;border-color:var(--cyan);color:var(--cyan);" title="Switch between experimental PDB and AlphaFold DB structure (fetched on-demand &amp; cached locally)" onclick="toggleAlphafoldStructure()">🧬 AlphaFold</button>
      </div>
    </div>
  </header>

  <main class="sim-workspace">
    <div id="selectedEntityBar" class="selected-entity-bar" style="display:none;"></div>

    <!-- ================================================================== -->
    <!-- SECTION 1.1: HOMOLOG SELECTION KNOBS & PHASE SPACE                 -->
    <!-- ================================================================== -->
    <section class="stage-section">
      <div class="section-header">
        <div class="section-title">
          <span class="step-num">Stage 1.1</span>
          <span>Homolog Selection Thresholds &amp; Hit Pool Phase Space (Cached MMseqs2 Archive)</span>
        </div>
        <div class="legend-row">
          <span class="legend-item"><span class="dot" style="background:var(--blue);"></span>Shared (A ∩ B)</span>
          <span class="legend-item"><span class="dot" style="background:var(--green);"></span>Added in B (B \ A)</span>
          <span class="legend-item"><span class="dot" style="background:var(--orange);"></span>Dropped from A (A \ B)</span>
          <span class="legend-item"><span class="dot" style="background:#475569;"></span>Excluded</span>
        </div>
      </div>

      <div class="section-body">
        <div id="sec1Kpis" class="kpi-strip"></div>

        <div class="grid-2col">
          <!-- Left: Parameter Knobs & Execution -->
          <div class="knobs-panel">
            <div style="font-weight:700;font-size:13px;border-bottom:1px solid var(--border);padding-bottom:6px;">
              🎛️ Candidate Run B Pipeline Knobs
            </div>

            <div class="knob-row">
              <div class="knob-label-line">
                <span>Min Query Coverage (<code>--min-coverage</code>)</span>
                <span class="knob-val" id="covVal">80% (0.80)</span>
              </div>
              <div class="knob-slider-wrap">
                <input type="range" id="covSlider" min="0.20" max="0.98" step="0.02" value="0.80" oninput="onKnobInput()">
              </div>
              <div style="font-size:11px;color:var(--muted);">Query span covered: <code>(q_end - q_start + 1) / L</code></div>
            </div>

            <div class="knob-row">
              <div class="knob-label-line">
                <span>Min Sequence Identity (<code>--min-identity</code>)</span>
                <span class="knob-val" id="minIdVal">30% (0.30)</span>
              </div>
              <div class="knob-slider-wrap">
                <input type="range" id="minIdSlider" min="0.10" max="0.85" step="0.02" value="0.30" oninput="onKnobInput()">
              </div>
            </div>

            <div class="knob-row">
              <div class="knob-label-line">
                <span>Max Sequence Identity (<code>--max-identity</code>)</span>
                <span class="knob-val" id="maxIdVal">95% (0.95)</span>
              </div>
              <div class="knob-slider-wrap">
                <input type="range" id="maxIdSlider" min="0.50" max="1.00" step="0.01" value="0.95" oninput="onKnobInput()">
              </div>
            </div>

            <div style="display:grid;grid-template-columns:1fr 1fr;gap:8px;">
              <div class="knob-row">
                <div class="knob-label-line"><span>Tree Builder</span></div>
                <select id="treeMethodSelect" onchange="onKnobInput()" style="width:100%;padding:5px;">
                  <option value="fasttree">FastTree (-lg, ~30s)</option>
                  <option value="iqtree">IQ-TREE (LG+R4, ~3m)</option>
                </select>
              </div>
              <div class="knob-row">
                <div class="knob-label-line"><span>Stage 2 ASR Model</span></div>
                <select id="asrModelSelect" style="width:100%;padding:5px;">
                  <option value="LG+G4">LG+G4 (Fast ASR, ~65s)</option>
                  <option value="LG+R4">LG+R4 (Full FreeRate)</option>
                </select>
              </div>
            </div>

            <div style="display:grid;grid-template-columns:1fr 1fr;gap:8px;margin-top:6px;">
              <div class="knob-row">
                <div class="knob-label-line"><span>Capping Strategy (Run B)</span></div>
                <select id="capStrategySelect" onchange="onKnobInput()" style="width:100%;padding:5px;">
                  <option value="cluster" selected>Cluster Round-Robin (New Capping / Neff Boost)</option>
                  <option value="evalue">Top E-value (Baseline Method)</option>
                </select>
              </div>
              <div class="knob-row">
                <div class="knob-label-line"><span>Redundancy Filter</span></div>
                <select id="maxPairwiseIdSelect" onchange="onKnobInput()" style="width:100%;padding:5px;">
                  <option value="0.90" selected>90% Pairwise ID (hhfilter -id 90)</option>
                  <option value="0.95">95% Pairwise ID</option>
                  <option value="0.80">80% Pairwise ID</option>
                  <option value="1.00">No Filter (100%)</option>
                </select>
              </div>
            </div>

            <div style="display:flex;flex-direction:column;gap:7px;margin-top:4px;">
              <button id="runSimBtn" class="btn" style="padding:8px 12px;border-color:var(--blue);" onclick="executeRunB(false)">
                ▶ Run Stage 1 Only (MAFFT + Masking + Tree)
              </button>
              <button id="runFullBtn" class="btn btn-primary" style="padding:9px 12px;" onclick="executeRunB(true)">
                ⚡ Run Full Pipeline (Stage 1 + Stage 2 PHACE + Eval)
              </button>
            </div>
            <div id="runStatusText" style="font-size:11px;font-family:var(--font-mono);color:var(--muted);min-height:16px;">
              Drag sliders to preview hit selection in &lt;10ms, or execute Stage 1 / Full Pipeline.
            </div>
          </div>

          <!-- Right: 2D Selection Gate vs UMAP Sequence Manifold -->
          <div class="canvas-box">
            <div class="canvas-header" style="display:flex;justify-content:space-between;align-items:center;flex-wrap:wrap;gap:8px;">
              <div style="display:flex;align-items:center;gap:10px;">
                <span id="homologCanvasTitle" style="font-weight:700;">2D Selection Gate: Query Coverage vs. Sequence Identity</span>
                <div class="btn-group" style="display:inline-flex;background:#090d16;border:1px solid var(--border);border-radius:5px;padding:2px;">
                  <button id="viewGateBtn" class="btn btn-sm" onclick="setHomologViewMode('gate')" style="padding:2px 8px;font-size:11px;background:var(--blue);color:#fff;">🎯 Query Gate</button>
                  <button id="viewUmapBtn" class="btn btn-sm" onclick="setHomologViewMode('umap')" style="padding:2px 8px;font-size:11px;background:transparent;color:var(--text);">🌐 UMAP (Neff Clusters)</button>
                  <button id="viewPcaBtn" class="btn btn-sm" onclick="setHomologViewMode('pca')" style="padding:2px 8px;font-size:11px;background:transparent;color:var(--text);">📈 PCA (Eigenvalues)</button>
                </div>
              </div>
              <div id="umapToolbarControls" style="display:none;align-items:center;gap:8px;">
                <label style="font-size:11px;color:var(--muted);">MSA Set:</label>
                <select id="umapMsaFilterSelect" onchange="setUmapMsaFilter(this.value)" style="background:#090d16;color:var(--text);border:1px solid var(--border);border-radius:4px;padding:2px 6px;font-size:11px;">
                  <option value="run_b" selected>Run B MSA (Chosen Seqs)</option>
                  <option value="run_a">Run A MSA (Baseline Seqs)</option>
                  <option value="both">Both (A ∪ B Comparison)</option>
                </select>
                <label style="font-size:11px;color:var(--muted);">Color By:</label>
                <select id="umapColorSelect" onchange="setUmapColor(this.value)" style="background:#090d16;color:var(--text);border:1px solid var(--border);border-radius:4px;padding:2px 6px;font-size:11px;">
                  <option value="status">Run Status (Shared / Added / Dropped)</option>
                  <option value="neff_weight">Neff Redundancy Weight (Blue ➔ Red)</option>
                  <option value="cluster">Discrete Cluster ID (≥80% ID)</option>
                </select>
                <button class="btn btn-sm" onclick="reloadUmapData(true)" style="padding:2px 6px;font-size:11px;" title="Recompute UMAP">↺ Recompute</button>
              </div>
              <span id="homologCanvasSubtitle" style="font-size:11px;color:var(--muted);">Dashed Cyan = Run A Gate | Solid Green = Candidate B Gate | Click any dot to trace</span>
            </div>
            <canvas id="hitScatterCanvas"></canvas>
            <div id="umapKpiBar" style="display:none;padding:7px 12px;background:rgba(15,23,42,0.7);border-top:1px solid var(--border);font-size:11px;font-family:var(--font-mono);display:none;justify-content:space-between;align-items:center;flex-wrap:wrap;gap:6px;">
            </div>
          </div>
        </div>
      </div>
    </section>

    <!-- ================================================================== -->
    <!-- SECTION 1.2: ALIGNMENT & MASKING EFFECT (RUN A vs RUN B)           -->
    <!-- ================================================================== -->
    <section class="stage-section">
      <div class="section-header">
        <div class="section-title">
          <span class="step-num">Stage 1.2</span>
          <span>Effect on MAFFT Alignment &amp; <code>MSA_Masking.R</code> (Composition vs. Shared-Sequence Realignment)</span>
        </div>
        <div class="legend-row">
          <span class="legend-item"><span class="dot" style="background:var(--blue);"></span>Run A</span>
          <span class="legend-item"><span class="dot" style="background:var(--green);"></span>Run B</span>
          <span class="legend-item"><span class="dot" style="background:var(--purple);"></span>MAFFT Shift on Shared Seq (A∩B)</span>
          <span class="legend-item"><span class="dot" style="background:var(--orange);"></span>MSA_Masking.R Flip on Shared Seq</span>
          <button id="btnToggleStage12Details" class="btn" style="padding:3px 9px;font-size:11px;border-color:var(--blue);color:var(--blue);margin-left:6px;" onclick="toggleStage12Details()">👁️ Show Stage 1.2 Details &amp; Cell Viewport</button>
        </div>
      </div>

      <div class="section-body">
        <div class="canvas-box" style="margin-bottom:8px;">
          <div class="canvas-header">
            <span id="msaMinimapTitle">Global Bird's-Eye Alignment Minimap (All Rows × All Columns) — Drag or Click Viewport Box to Navigate</span>
            <span>Purple = MAFFT Shift | Orange = Mask Flip | Rose = Binary C↔A Flip | Green = Added | Amber = Dropped</span>
          </div>
          <canvas id="msaMinimapCanvas"></canvas>
        </div>

        <div id="stage12OptionalWrap" style="display:none;margin-top:12px;">
          <div id="sec2Kpis" class="kpi-strip"></div>

          <div class="canvas-box" style="margin-bottom:14px;">
            <div class="canvas-header">
              <span>Per-Column Alignment &amp; Shift Tracks along Query Sequence (Positions 1 .. L)</span>
              <span>Click any column position to scroll the cell-by-cell alignment inspector below</span>
            </div>
            <canvas id="msaTracksCanvas"></canvas>
          </div>

          <div style="display:flex;justify-content:space-between;align-items:center;margin-bottom:8px;flex-wrap:wrap;gap:8px;">
            <div style="font-weight:700;font-size:12px;">
              Full Alignment Inspector (Virtualized 60-FPS Canvas — 100% of Homologs Matched by SHA256 Across Run A &amp; Run B)
            </div>
            <div style="display:flex;gap:8px;align-items:center;flex-wrap:wrap;">
              <input type="text" id="msaSearchInput" placeholder="Search target / SHA..." oninput="setMsaSearch(this.value)"
                     style="background:#090d16;color:var(--text);border:1px solid var(--border);border-radius:5px;padding:4px 8px;font-size:11px;width:150px;">
              <label style="font-size:11px;color:var(--muted);">Filter:</label>
              <select id="msaFilterSelect" onchange="setMsaFilter(this.value)">
                <option value="all">All Sequences in A ∪ B (Full Alignment)</option>
                <option value="shifted">Shared (A∩B) with MAFFT / Mask / MSA1 Flips</option>
                <option value="shared">All Shared Homologs (A∩B)</option>
                <option value="added">Added in Run B (B \ A)</option>
                <option value="dropped">Dropped from Run A (A \ B)</option>
              </select>
              <label style="font-size:11px;color:var(--muted);">Sort:</label>
              <select id="msaSortSelect" onchange="setMsaSort(this.value)">
                <option value="tree_b">Phylogenetic Tree Tip Order (Run B Clades)</option>
                <option value="tree_a">Phylogenetic Tree Tip Order (Run A Clades)</option>
                <option value="diffs">Most Alignment / Mask / MSA1 Flips</option>
                <option value="identity">Sequence Identity (High → Low)</option>
              </select>
              <label style="font-size:11px;color:var(--muted);">Layer:</label>
              <select id="msaModeSelect" onchange="setMsaMode(this.value)">
                <option value="masked">Post-Masking (MaskedMSA.fasta — 20 AAs)</option>
                <option value="trimmed">Pre-Masking (trimmed.fasta from MAFFT)</option>
                <option value="msa1">Stage 2.1 Binary MSA1.fasta ('C'=Tolerated vs 'A'=Alt)</option>
              </select>
              <label style="font-size:11px;color:var(--muted);">Col Width:</label>
              <input type="range" id="msaColWidthSlider" min="6" max="22" step="1" value="14" oninput="setMsaColWidth(this.value)" style="width:75px;">
            </div>
          </div>

          <div class="canvas-box">
            <div class="canvas-header">
              <span id="msaViewportTitle">Cell-by-Cell Virtualized Alignment Viewport (Wheel to Scroll Rows, Shift+Wheel or Drag Minimap to Pan Columns)</span>
              <span>Click Column = Set Pos i | Shift+Click Column = Set Pos j | Click Row = Trace Homolog Across Simulator</span>
            </div>
            <canvas id="msaVirtualCanvas"></canvas>
          </div>
        </div>
      </div>
    </section>

    <!-- ================================================================== -->
    <!-- SECTION 1.3: GENERAL PHYLOGENETIC TREES (RUN A vs RUN B)           -->
    <!-- ================================================================== -->
    <section class="stage-section">
      <div class="section-header">
        <div class="section-title">
          <span class="step-num">Stage 1.3</span>
          <span>General Phylogenetic Trees (Run A vs Run B — Topology, Splits &amp; Branch Lengths)</span>
        </div>
        <div style="display:flex;align-items:center;gap:8px;flex-wrap:wrap;">
          <span style="font-size:11px;font-weight:700;color:var(--muted);">Zoom:</span>
          <button class="btn" style="padding:2px 7px;font-size:11px;" onclick="setTreeZoom(1)">1× Full</button>
          <button class="btn" style="padding:2px 7px;font-size:11px;" onclick="setTreeZoom(4)">4× Clade</button>
          <button class="btn" style="padding:2px 7px;font-size:11px;" onclick="setTreeZoom(10)">10× Subtree</button>
          <button class="btn" style="padding:2px 7px;font-size:11px;" onclick="setTreeZoom(20)">20× Detail</button>
          <button class="btn" style="padding:2px 7px;font-size:11px;" onclick="setTreeZoom(1)">Reset</button>
          <select onchange="setBranchScatterMode(this.value)" style="margin-left:6px;">
            <option value="terminal">Scatter: Terminal Branch Length (b_A vs b_B)</option>
            <option value="rtt">Scatter: Root-to-Tip Distance (d_A vs d_B)</option>
          </select>
        </div>
      </div>

      <div class="section-body">
        <div id="sec3Kpis" class="kpi-strip"></div>

        <div class="tree-Resolution-toolbar" style="margin-bottom:10px;">
          <div style="display:flex;align-items:center;gap:8px;flex-wrap:wrap;">
            <span style="font-size:11px;font-weight:700;color:var(--green);">🌱 Run B Tree Seed (Re-infer Tree &amp; Downstream):</span>
            <select id="runBSeedSelect" onchange="onRunBSeedChanged(this.value)" style="padding:2px 6px;font-size:11px;border-color:var(--green);">
              <option value="">Original Run B Tree</option>
            </select>
            <span style="font-size:11px;color:var(--muted);">New Seed:</span>
            <input type="number" id="runBSeedInput" min="1" max="999999" value="42" style="width:72px;padding:2px 6px;font-size:11px;background:#090d16;border:1px solid var(--border);color:#fff;border-radius:4px;">
            <button id="runBSeedBtn" class="btn" style="padding:3px 9px;font-size:11px;border-color:var(--green);color:var(--green);" title="Re-infer IQ-TREE with this seed on Run B's existing MSA and run downstream PHACE (Stages 2–5)" onclick="executeRunBTreeSeed()">▶ Run Seed Tree + Downstream</button>
            <span id="runBSeedStatus" style="font-size:11px;font-family:var(--font-mono);color:var(--muted);"></span>
          </div>
          <div style="display:flex;align-items:center;gap:12px;flex-wrap:wrap;margin-top:6px;font-size:11px;color:var(--muted);">
            <span><span style="color:#64748b;">■</span> Preserved Split</span>
            <span><span style="color:#f43f5e;">■</span> Rearranged Split</span>
            <span><span style="color:#22c55e;">■</span> Added Taxon (Run B)</span>
            <span><span style="color:#f97316;">■</span> Dropped Taxon (Run A)</span>
          </div>
        </div>

        <div class="grid-tree" id="gridGeneralTreeContainer">
          <div class="canvas-box" id="genTreeABox">
            <div class="canvas-header" id="genTreeAHeader"><span>🌿 General Tree A (Run A)</span></div>
            <canvas id="genTreeACanvas"></canvas>
          </div>
          <div class="canvas-box" id="genTreeBBox">
            <div class="canvas-header" id="genTreeBHeader"><span>🌿 General Tree B (Run B)</span></div>
            <canvas id="genTreeBCanvas"></canvas>
          </div>
          <div class="canvas-box" id="genTreeScatterBox">
            <div class="canvas-header" id="genTreeScatterHeader"><span>Shared Leaf Branch Length / RTT Scatter</span></div>
            <canvas id="genBranchScatterCanvas"></canvas>
          </div>
        </div>
      </div>
    </section>

    <!-- ================================================================== -->
    <!-- SECTION 2.1: ANCESTRAL TOLERANCE & MSA1/MSA2 BINARY RECODING       -->
    <!-- ================================================================== -->
    <section class="stage-section">
      <div class="section-header">
        <div class="section-title">
          <span class="step-num">Stage 2.1</span>
          <span>Ancestral 20-AA Tolerance Matrix (<code>ToleranceScore.R</code>) &amp; Binary <code>MSA1</code> Recoding (<code>C</code>=Tolerated vs <code>A</code>=Alternative)</span>
        </div>
        <div style="display:flex;align-items:center;gap:10px;">
          <label style="font-size:11px;color:var(--muted);">Heatmap View:</label>
          <select onchange="setToleranceViewMode(this.value)">
            <option value="diff">Run B Tolerance + Highlight C↔A Flips (Rose Outline) &amp; Dom AA (Gold)</option>
            <option value="delta">Δ Tolerance Score (T_B - T_A)</option>
            <option value="run_a">Run A Tolerance + Dominant AA</option>
          </select>
          <button id="btnToggleStage21" class="btn" style="padding:3px 9px;font-size:11px;border-color:var(--blue);color:var(--blue);" onclick="toggleStage21()">👁️ Show Stage 2.1 Tolerance</button>
        </div>
      </div>

      <div class="section-body" id="sec2_1Body" style="display:none;">
        <div id="sec2_1Kpis" class="kpi-strip"></div>
        <div class="canvas-box" style="margin-bottom:12px;">
          <div class="canvas-header">
            <span>L × 20 Amino Acid Tolerance Matrix &amp; MSA1 Binary Recoding (C vs A) along Query Positions 1 .. L</span>
            <span>Gold dot = Dominant AA (a_dom) | Cyan dot = Tolerated ('C') | Rose border = Flipped C↔A between Run A &amp; Run B</span>
          </div>
          <canvas id="toleranceHeatmapCanvas"></canvas>
        </div>
        <div class="canvas-box">
          <div class="canvas-header">
            <span>Per-Position MSA1 Recoded Sequence Fractions: Tolerated 'C' (Run A Blue vs Run B Green) &amp; Alternative 'A'</span>
            <span>Shows how tolerance shifts alter the binary input fed into Part 1 ASR</span>
          </div>
          <canvas id="msa1TrackCanvas"></canvas>
        </div>
      </div>
    </section>

    <!-- ================================================================== -->
    <!-- SECTION 2.2a: RESIDUE-LEVEL TREE & BRANCH RESOLUTION (PHACE ASR)   -->
    <!-- ================================================================== -->
    <section class="stage-section">
      <div class="section-header">
        <div class="section-title">
          <span class="step-num">Stage 2.2a</span>
          <span>Residue-Level Tree &amp; Branch Resolution (PHACE ASR / WCCC Co-Change)</span>
        </div>
        <div style="display:flex;align-items:center;gap:10px;flex-wrap:wrap;">
          <label style="font-size:11px;color:var(--gold);font-weight:700;">Branch Overlay Mode:</label>
          <select id="treeBranchModeSelect" onchange="setTreeBranchMode(this.value)" style="border-color:var(--gold);">
            <option value="single_col">🧬 Single Column: Reconstructed Ancestral States &amp; Mutations (Parent → Child)</option>
            <option value="pair_wccc">🔬 Pair (i, j) PHACE WCCC Co-Change &amp; Singleton/Gap Zeroing</option>
            <option value="pos1_asr">Pos i Only (Legacy ASR)</option>
            <option value="pos2_asr">Pos j Only (Legacy ASR)</option>
            <option value="tol_weight">⚖️ ToleranceScore.R Midpoint Root &amp; Gaussian Weight w_n = exp(-d_n²/d̄²)</option>
            <option value="topology">🌿 Upstream Clade Topology (Preserved vs Rearranged Splits &amp; Added/Dropped Taxa)</option>
          </select>
          <button id="btnToggleStage22a" class="btn" style="padding:3px 9px;font-size:11px;border-color:var(--blue);color:var(--blue);" onclick="toggleStage22a()">👁️ Show Stage 2.2a Residue Tree</button>
        </div>
      </div>

      <div class="section-body" id="sec2_2aBody" style="display:none;">
        <div class="tree-Resolution-toolbar">
          <div style="display:flex;align-items:center;gap:12px;flex-wrap:wrap;justify-content:space-between;">
            <div style="display:flex;align-items:center;gap:8px;flex-wrap:wrap;">
              <div style="display:flex;align-items:center;gap:4px;">
                <span style="font-size:11px;font-weight:700;color:var(--gold);">🎯 Col i:</span>
                <button class="btn" style="padding:2px 6px;font-size:11px;" onclick="stepTreeCol1(-1)">◀</button>
                <input type="number" id="treeInspectColInput" min="1" max="500" value="15" onchange="setTreeInspectCol1(parseInt(this.value))" style="width:48px;padding:2px 4px;font-size:11px;background:#090d16;border:1px solid var(--gold);color:#fff;border-radius:4px;text-align:center;">
                <button class="btn" style="padding:2px 6px;font-size:11px;" onclick="stepTreeCol1(1)">▶</button>
                <span id="treeInspectColBadge" style="font-size:11px;font-family:var(--font-mono);font-weight:700;color:var(--gold);"></span>
              </div>

              <div id="treeCol2Container" style="display:flex;align-items:center;gap:4px;">
                <span style="font-size:11px;font-weight:700;color:var(--cyan);margin-left:4px;">🎯 Col j:</span>
                <button class="btn" style="padding:2px 6px;font-size:11px;" onclick="stepTreeCol2(-1)">◀</button>
                <input type="number" id="treeInspectCol2Input" min="1" max="500" value="45" onchange="setTreeInspectCol2(parseInt(this.value))" style="width:48px;padding:2px 4px;font-size:11px;background:#090d16;border:1px solid var(--cyan);color:#fff;border-radius:4px;text-align:center;">
                <button class="btn" style="padding:2px 6px;font-size:11px;" onclick="stepTreeCol2(1)">▶</button>
                <span id="treeInspectCol2Badge" style="font-size:11px;font-family:var(--font-mono);font-weight:700;color:var(--cyan);"></span>
                <button class="btn" style="padding:2px 6px;font-size:11px;color:var(--muted);margin-left:2px;" title="Swap Col i and Col j" onclick="swapTreeColumns()">⇄</button>
              </div>

              <span id="treePairMetricBadge" style="font-size:11px;font-family:var(--font-mono);color:var(--muted);margin-left:4px;"></span>
            </div>

            <div style="display:flex;align-items:center;gap:6px;flex-wrap:wrap;">
              <span style="font-size:11px;font-weight:700;color:var(--muted);">Layout:</span>
              <button id="treeLayoutColCompBtn" class="btn active" style="padding:2px 8px;font-size:11px;" onclick="setTreeLayoutView('col_compare')">👥 Col i vs Col j (Direct)</button>
              <button id="treeLayoutSingleBtn" class="btn" style="padding:2px 8px;font-size:11px;" onclick="setTreeLayoutView('single')">🔍 Single Col i</button>
              <button id="treeLayoutRunCompBtn" class="btn" style="padding:2px 8px;font-size:11px;" onclick="setTreeLayoutView('run_compare')">🌿 Run A vs Run B</button>
            </div>
          </div>

          <div id="treeActiveCladesBar" style="display:flex;align-items:center;gap:6px;flex-wrap:wrap;margin-top:8px;"></div>
        </div>

        <div class="grid-tree" id="gridTreeContainer">
          <div class="canvas-box" id="treeABox">
            <div class="canvas-header" id="treeAHeader"><span>Tree: Column i</span></div>
            <canvas id="treeACanvas"></canvas>
          </div>
          <div class="canvas-box" id="treeBBox">
            <div class="canvas-header" id="treeBHeader"><span>Tree: Column j</span></div>
            <canvas id="treeBCanvas"></canvas>
          </div>
          <div class="canvas-box" id="treeScatterBox">
            <div class="canvas-header" id="treeScatterHeader"><span>Branch Co-Mutation Scatter</span></div>
            <canvas id="branchScatterCanvas"></canvas>
          </div>
        </div>

        <div id="treeBranchInspector" class="canvas-box" style="margin-top:12px;padding:12px;"></div>
      </div>
    </section>

    <!-- ================================================================== -->
    <!-- SECTION 2.2: BRANCH EVOLUTIONARY CHANGE & PAIRWISE WCCC MATRIX     -->
    <!-- ================================================================== -->
    <section class="stage-section">
      <div class="section-header">
        <div class="section-title">
          <span class="step-num">Stage 2.2</span>
          <span>Per-Branch Evolutionary Change (<code>TotalChange</code>) &amp; Pairwise WCCC Coevolution Engine (<code>PHACE.R</code>)</span>
        </div>
        <div style="display:flex;align-items:center;gap:10px;">
          <label style="font-size:11px;color:var(--muted);">L×L Matrix View:</label>
          <select onchange="setWcccMatrixMode(this.value)">
            <option value="split">Split Triangle (Upper-Left = Run A, Lower-Right = Run B)</option>
            <option value="delta">Δ WCCC Difference (PHACE_B - PHACE_A)</option>
          </select>
        </div>
      </div>

      <div class="section-body">
        <div id="sec2_2Kpis" class="kpi-strip"></div>

        <div class="canvas-box" style="margin-bottom:14px;">
          <div class="canvas-header">
            <span>Per-Position Total Branch Change Activity (Σ_b C_{b,i}) &amp; Singleton/Indel Branch Counts (1 .. L)</span>
            <span>Run A (Blue) vs Run B (Green) | Positions with max(C_b) &lt; 0.5 or Σ C_b &lt; 1 get gated to PHACE = -1</span>
          </div>
          <canvas id="branchChangeTrackCanvas"></canvas>
        </div>

        <div class="grid-equal">
          <!-- Left: L x L WCCC Heatmap -->
          <div class="canvas-box">
            <div class="canvas-header">
              <span>L × L Pairwise WCCC Coevolution Matrix</span>
              <span>Click any cell (i, j) to inspect its exact branch-by-branch WCCC equation on the right</span>
            </div>
            <canvas id="wcccMatrixCanvas"></canvas>
          </div>

          <!-- Right: Click-Any-Pair Exact Branch WCCC Inspector -->
          <div class="canvas-box" id="pairWcccInspectorBox">
            <div class="canvas-header">
              <span>🔬 Exact Pair (i, j) Branch-by-Branch WCCC Equation Decomposition (Run A vs Run B)</span>
              <span id="pairInspectorTitle" style="color:var(--gold);">Click any pair in the matrix or evaluation charts</span>
            </div>
            <div id="pairWcccStats"></div>
            <canvas id="pairBranchScatterCanvas" style="margin-top:8px;"></canvas>
          </div>
        </div>
      </div>
    </section>

    <!-- ================================================================== -->
    <!-- SECTION 3: 3D PROTEIN STRUCTURE VIEWER & CONSECUTIVE C_BETA GATE   -->
    <!-- ================================================================== -->
    <section class="stage-section">
      <div class="section-header">
        <div class="section-title">
          <span class="step-num">Stage 3</span>
          <span>Interactive 3D Protein Structure &amp; Coevolution Contact Viewer + Consecutive Cβ–Cβ Bond Geometry Gate (3.0–7.0 Å)</span>
        </div>
        <div style="display:flex;align-items:center;gap:10px;flex-wrap:wrap;">
          <label style="font-size:11px;color:var(--muted);">3D Residue Color:</label>
          <select id="struct3dColorSelect" onchange="setStruct3dColorMode(this.value)">
            <option value="branch_change">Run B Branch Change Activity (Σ_b C_{b,i})</option>
            <option value="delta_change">Δ Branch Change (Run B − Run A)</option>
            <option value="spectrum">N → C Rainbow Spectrum</option>
            <option value="tolerance">Stage 2.1 Tolerated AA Count</option>
            <option value="depth">Stage 1.2 Alignment Depth (MaskedMSA)</option>
            <option value="plddt">🧬 AlphaFold pLDDT Confidence (0–100)</option>
          </select>
          <label style="font-size:11px;color:var(--muted);">3D Contact Cylinders:</label>
          <select id="struct3dContactsSelect" onchange="setStruct3dContactsMode(this.value)" style="border-color:var(--gold);font-weight:600;">
            <optgroup label="Direct Prediction Tracks">
              <option value="top_b">🟢 Our PHACE (Run B / Current)</option>
              <option value="top_a">🔵 Our PHACE (Run A / Baseline)</option>
              <option value="seq_sep">📏 Sequence Separation Baseline (-|i-j|)</option>
              <option value="paper_phace">📜 Paper PHACE (Published)</option>
              <option value="our_dca">⚡ Our DCA (GaussDCA on our MSA)</option>
              <option value="paper_gauss_dca">🔬 Paper GaussDCA (Published)</option>
              <option value="paper_dca">🧪 Paper plmDCA (Published)</option>
            </optgroup>
            <optgroup label="⚖️ Compare Methods (Agreements &amp; Disagreements)">
              <option value="diff_our_paper_phace">⚖️ Compare: Our PHACE vs Paper PHACE</option>
              <option value="diff_ab">⚖️ Compare: Run B vs Run A (Simulation Runs)</option>
              <option value="diff_our_phace_seq_sep">⚡ Diff: Our PHACE vs Sequence Separation</option>
              <option value="diff_our_phace_our_dca">⚡ Diff: Our PHACE vs Our DCA</option>
              <option value="diff_our_phace_paper_dca">⚡ Diff: Our PHACE vs Paper GaussDCA</option>
              <option value="diff_our_phace_paper_plmdca">⚡ Diff: Our PHACE vs Paper plmDCA</option>
              <option value="diff_our_dca_paper_dca">⚡ Diff: Our DCA vs Paper GaussDCA</option>
            </optgroup>
            <optgroup label="Pair Focus">
              <option value="pair_only">🎯 Selected Pair (i, j) Only</option>
            </optgroup>
          </select>
          <label style="font-size:11px;color:var(--muted);">Score Gradient:</label>
          <select id="struct3dPredGradientSelect" onchange="setStruct3dPredGradient(this.value)" style="border-color:var(--cyan);font-weight:600;font-size:11px;padding:3px 6px;">
            <option value="green_red" selected>🟢🟡🔴 Green ➔ Red (Green [Max Score] ➔ Yellow ➔ Red [Min Score])</option>
            <option value="spectrum">🌈 Light Spectrum (Blue [Max] ➔ Cyan ➔ Green ➔ Yellow ➔ Red [Min])</option>
            <option value="thermal">🔥 Thermal (Red [Max] ➔ Yellow ➔ Cyan ➔ Blue [Min])</option>
            <option value="distance">📏 Spatial Distance (Legacy: ≤8Å Green, 8–16Å Yellow, ≥16Å Red)</option>
          </select>
          <button id="btn3dAgreementsOnly" class="btn" style="padding:3px 8px;font-size:11px;color:var(--green);border-color:var(--green);" title="Toggle to show ONLY pairs where both compared methods agree (both in Top-K)" onclick="toggleStruct3dAgreementsOnly()">🤝 Agreements Only</button>
          <button id="btn3dDisagreementsOnly" class="btn" style="padding:3px 8px;font-size:11px;color:var(--gold);" title="Toggle to hide shared predictions and show only where methods disagree" onclick="toggleStruct3dDisagreementsOnly()">⚡ Disagreements Only</button>
          <button id="btn3dSharedFPsPreset" class="btn" style="padding:3px 8px;font-size:11px;color:#f472b6;border-color:#f472b6;font-weight:700;" title="One-click preset: Compare Our PHACE vs Paper PHACE -> Shared Agreements Only -> False Positives (>8Å / ≥16Å) colored by average score gradient" onclick="presetSharedFalsePositives()">🔥 Shared FPs (Our ∩ Paper)</button>
          <button class="btn" style="padding:3px 8px;font-size:11px;" onclick="focus3dOnSelectedPair()">🎯 Center on Pair (i, j)</button>
          <button class="btn" style="padding:3px 8px;font-size:11px;" onclick="reset3dCamera()">↺ Reset 3D View</button>
        </div>
      </div>

      <div class="section-body">
        <div id="sec3StructKpis" class="kpi-strip"></div>
        <div class="grid-equal">
          <!-- Left: Interactive Zero-Crash 3D Cα/Cβ Ribbon & Contact Viewer -->
          <div class="canvas-box">
            <div class="canvas-header" style="flex-direction:column;align-items:stretch;gap:6px;">
              <div style="display:flex;justify-content:space-between;align-items:center;flex-wrap:wrap;gap:8px;">
                <span id="struct3dHeaderTitle" style="font-weight:700;">Interactive 3D Protein Structure &amp; Coevolution Predictions</span>
                <span id="struct3dStatsBadge" class="status-pill status-same" style="font-size:11px;">Loading predictions...</span>
              </div>
              <div style="display:flex;align-items:center;justify-content:space-between;flex-wrap:wrap;gap:8px;padding-top:4px;border-top:1px solid rgba(255,255,255,0.06);">
                <div style="display:flex;align-items:center;gap:4px;flex-wrap:wrap;">
                  <span style="font-size:11px;color:var(--muted);font-weight:600;">Predictions:</span>
                  <div class="btn-group" id="group3dPredPresets">
                    <button class="btn" id="btn3dPredL10" onclick="setStruct3dTopKPreset('L10')">Top L/10</button>
                    <button class="btn active" id="btn3dPredL5" onclick="setStruct3dTopKPreset('L5')">Top L/5</button>
                    <button class="btn" id="btn3dPredL2" onclick="setStruct3dTopKPreset('L2')">Top L/2</button>
                    <button class="btn" id="btn3dPredL" onclick="setStruct3dTopKPreset('L')">Top L</button>
                    <button class="btn" id="btn3dPred2L" onclick="setStruct3dTopKPreset('2L')">Top 2L</button>
                    <button class="btn" id="btn3dPredAll" onclick="setStruct3dTopKPreset('all')">All (300+)</button>
                    <button class="btn" id="btn3dPredNone" onclick="setStruct3dTopKPreset('none')">Hide</button>
                  </div>
                </div>
                <div style="display:flex;align-items:center;gap:6px;">
                  <label for="struct3dCountSlider" style="font-size:11px;color:var(--muted);">Count:</label>
                  <input type="range" id="struct3dCountSlider" min="1" max="300" value="28" style="width:105px;accent-color:var(--query);cursor:pointer;" oninput="onStruct3dCountSlider(this.value)">
                  <span id="struct3dCountDisplay" style="font-family:JetBrains Mono, monospace;font-size:11px;color:var(--query);font-weight:700;min-width:28px;">28</span>
                </div>
                <div style="display:flex;align-items:center;gap:6px;">
                  <span style="font-size:11px;color:var(--muted);font-weight:600;">Filter Dist:</span>
                  <label style="font-size:11px;color:#22c55e;cursor:pointer;display:inline-flex;align-items:center;gap:3px;" title="Include pairs with 3D Cβ distance ≤ 8.0 Å (True Positives)">
                    <input type="checkbox" id="chk3dTP" checked onchange="toggleStruct3dFilter('tp', this.checked)"> ≤8Å TP
                  </label>
                  <label style="font-size:11px;color:#facc15;cursor:pointer;display:inline-flex;align-items:center;gap:3px;" title="Include pairs with 3D Cβ distance between 8.0 and 16.0 Å (Near Contacts)">
                    <input type="checkbox" id="chk3dNear" checked onchange="toggleStruct3dFilter('near', this.checked)"> 8–16Å Near
                  </label>
                  <label style="font-size:11px;color:#f43f5e;cursor:pointer;display:inline-flex;align-items:center;gap:3px;" title="Include pairs with 3D Cβ distance ≥ 16.0 Å (Non-contacts / False Positives)">
                    <input type="checkbox" id="chk3dFP" checked onchange="toggleStruct3dFilter('fp', this.checked)"> ≥16Å FP
                  </label>
                </div>
              </div>
            </div>
            <canvas id="structure3dCanvas"></canvas>
          </div>

          <!-- Right: Second 3D Viewer for AlphaFold Multimer Structures & Inter-chain Predicted Contacts -->
          <div class="canvas-box" id="multimer3dBox">
            <div class="canvas-header" style="flex-direction:column;align-items:stretch;gap:6px;">
              <div style="display:flex;justify-content:space-between;align-items:center;flex-wrap:wrap;gap:8px;">
                <span id="multimer3dHeaderTitle" style="font-weight:700;">🧬 AlphaFold Multimer 3D Viewer &amp; Inter-chain Contacts</span>
                <span id="multimer3dStatsBadge" class="status-pill status-same" style="font-size:11px;">On-demand (Click Fetch Multimers)</span>
              </div>
              <div style="display:flex;align-items:center;justify-content:space-between;flex-wrap:wrap;gap:6px;padding-top:4px;border-top:1px solid rgba(255,255,255,0.06);">
                <div style="display:flex;align-items:center;gap:5px;flex-wrap:wrap;">
                  <button id="btnFetchMultimers" class="btn" style="padding:3px 8px;font-size:11px;border-color:var(--cyan);color:var(--cyan);" title="Query 3D-Beacons (AlphaFold DB / LevyLab / ModelArchive) for multimer complexes and cache locally" onclick="fetchAfMultimers(false)">🔍 Fetch Multimers</button>
                  <select id="afMultimerSelect" onchange="loadAfMultimer(this.value)" style="max-width:255px;font-size:11px;padding:2px 6px;">
                    <option value="">No multimer loaded yet...</option>
                  </select>
                </div>
                <div style="display:flex;align-items:center;gap:6px;flex-wrap:wrap;">
                  <select id="multimerColorSelect" onchange="setMultimerColorMode(this.value)" style="font-size:11px;padding:2px 5px;" title="Multimer backbone coloring">
                    <option value="chain">Color: By Chain</option>
                    <option value="plddt">Color: pLDDT (0–100)</option>
                  </select>
                  <select id="multimerInterModeSelect" onchange="setMultimerInterMode(this.value)" style="font-size:11px;padding:2px 5px;border-color:#f472b6;" title="How to display inter-chain predicted coevolution contacts">
                    <option value="all_inter" selected>🔗 All Active Inter-chain (Score Gradient)</option>
                    <option value="closer_intra">✨ Inter-chain Closer than Intra (d_inter &lt; d_intra)</option>
                    <option value="contacts_8">🎯 Inter-chain ≤8Å (+Rescued)</option>
                    <option value="closer_16">🔗 Inter-chain ≤16Å (Closer)</option>
                    <option value="none">Hide Inter-chain</option>
                  </select>
                  <label style="font-size:11px;color:var(--cyan);cursor:pointer;display:inline-flex;align-items:center;gap:3px;" title="Overlay intra-chain predicted connections on query chain(s) using the active Score Gradient">
                    <input type="checkbox" id="chkMultimerIntra" checked onchange="toggleMultimerIntra(this.checked)"> Intra
                  </label>
                  <label style="font-size:11px;color:#f472b6;cursor:pointer;display:inline-flex;align-items:center;gap:3px;" title="Highlight partner-binding interface residues (≤8Å to other chain)">
                    <input type="checkbox" id="chkMultimerInterface" checked onchange="toggleMultimerInterface(this.checked)"> Interface
                  </label>
                  <button class="btn" style="padding:2px 7px;font-size:11px;" onclick="resetMultimer3dCamera()" title="Reset multimer 3D camera">↺</button>
                </div>
              </div>
              <div style="display:flex;align-items:center;justify-content:space-between;flex-wrap:wrap;gap:6px;padding-top:4px;border-top:1px solid rgba(255,255,255,0.06);">
                <div style="display:flex;align-items:center;gap:5px;flex-wrap:wrap;">
                  <button class="btn" style="padding:2px 7px;font-size:10.5px;color:#f472b6;border-color:#f472b6;font-weight:700;" title="Show strongly shared False Positives (>8Å) between Our PHACE &amp; Paper PHACE colored by average score gradient" onclick="presetSharedFalsePositives()">🔥 Shared FPs (Our ∩ Paper)</button>
                  <button class="btn" style="padding:2px 7px;font-size:10.5px;color:var(--green);border-color:var(--green);" title="Show all shared predictions (TP + Near + FP) between Our PHACE &amp; Paper PHACE" onclick="presetAllSharedOurPaper()">🤝 All Shared (Our ∩ Paper)</button>
                </div>
                <div style="display:flex;align-items:center;gap:6px;">
                  <label for="multimer3dCountSlider" style="font-size:11px;color:var(--muted);">Slide Connections (Top-K):</label>
                  <input type="range" id="multimer3dCountSlider" min="1" max="300" value="28" style="width:120px;accent-color:#f472b6;cursor:pointer;" oninput="onStruct3dCountSlider(this.value)">
                  <span id="multimer3dCountDisplay" style="font-family:JetBrains Mono, monospace;font-size:11px;color:#f472b6;font-weight:700;min-width:28px;">28</span>
                </div>
              </div>
            </div>
            <canvas id="multimer3dCanvas"></canvas>
            <div id="multimerChainLegend" style="display:flex;align-items:center;gap:10px;flex-wrap:wrap;padding:6px 10px;font-size:11px;color:var(--muted);border-top:1px solid rgba(255,255,255,0.06);background:#070b14;">
              <span>Click <b>🔍 Fetch Multimers</b> to query AlphaFold DB &amp; LevyLab homomer/heteromer models (cached locally).</span>
            </div>
          </div>
        </div>

        <!-- Bottom Row: 1:1 Coordinate Mapping & Consecutive Cβ-Cβ Geometry Gate + PDB Candidates -->
        <div class="grid-equal" style="margin-top:12px;">
          <div class="canvas-box">
            <div class="canvas-header">
              <span>1:1 Sequence-to-PDB Coordinate Mapping &amp; Consecutive Cβ–Cβ Distance d(i, i+1) (3.0–7.0 Å Gate)</span>
              <span>Click any position to highlight in 3D &amp; Tree</span>
            </div>
            <canvas id="geometryTrackCanvas"></canvas>
          </div>
          <div class="canvas-box">
            <div class="canvas-header">
              <span>SIFTS / PDB Experimental Candidate Structures Screened by Stage 3</span>
              <span>Click any passed PDB row to switch 3D structure &amp; re-evaluate</span>
            </div>
            <div id="pdbCandidatesTableWrap" style="max-height:195px;overflow:auto;"></div>
          </div>
        </div>
      </div>
    </section>

    <!-- ================================================================== -->
    <!-- SECTION 4 & 5: PAIR TABLE & FINAL CONTACT BENCHMARK EVALUATION     -->
    <!-- ================================================================== -->
    <section class="stage-section">
      <div class="section-header">
        <div class="section-title">
          <span class="step-num">Stage 4 &amp; 5</span>
          <span>Final Structural Contact &amp; Distance Benchmark Evaluation (Run A vs Run B | Sequence Separation |i − j| ≥ 6)</span>
        </div>
        <div style="display:flex;align-items:center;gap:12px;">
          <select onchange="setEvalCurveMode(this.value)">
            <option value="prec">Left Chart: Precision @ Top-K (k = 1 .. L)</option>
            <option value="roc_excl">Left Chart: ROC Curve (Ambiguous 8–16 Å Excluded)</option>
            <option value="roc_all">Left Chart: ROC Curve (All Pairs ≤8 Å vs &gt;8 Å)</option>
          </select>
          <select id="evalScatterModeSelect" onchange="setEvalScatterMode(this.value)">
            <option value="score_vs_dist">Right Chart: PHACE_B Score vs 3D Distance (Å)</option>
            <option value="score_b_vs_paper">Right Chart: Our PHACE vs Paper PHACE (All Pairs)</option>
            <option value="score_b_vs_paper_noncontact">Right Chart: Our PHACE vs Paper PHACE (Non-Contacts &gt;8Å Focus)</option>
            <option value="score_a_vs_b">Right Chart: Run A vs Run B (All Pairs)</option>
            <option value="score_a_vs_b_noncontact">Right Chart: Run A vs Run B (Non-Contacts &gt;8Å Focus)</option>
          </select>
        </div>
      </div>

      <div class="section-body">
        <div id="seedEffectsWrap" class="canvas-box" style="display:none;margin-bottom:14px;padding:10px;"></div>
        <div id="sec4EvalKpis" class="kpi-strip"></div>
        <div id="sec4AgreementBar" class="kpi-strip" style="margin-top:8px;"></div>

        <!-- Benchmark Comparison Table + 3 Visual Canvases -->
        <div class="grid-tree" style="margin-bottom:14px;">
          <div class="canvas-box">
            <div class="canvas-header">
              <span id="evalCurveTitle">Precision @ Top-K (≤8.0 Å) — Run A (Blue) vs Run B (Green) vs Prior</span>
            </div>
            <canvas id="evalCurveCanvas"></canvas>
          </div>

          <div class="canvas-box">
            <div class="canvas-header">
              <span id="contactMapTitle">2D Split Contact Map (Upper=Run A, Lower=Run B, Gray=True ≤8Å)</span>
              <select id="contactMapModeSelect" onchange="setContactMapMode(this.value)" style="font-size:11px;padding:2px 6px;">
                <option value="run_ab">Split: Run A (Upper) vs Run B (Lower)</option>
                <option value="our_paper">Split: Our PHACE (Upper) vs Paper PHACE (Lower)</option>
                <option value="agree_our_paper">🤝 Shared Only: Our PHACE ∩ Paper PHACE</option>
                <option value="agree_ab">🤝 Shared Only: Run A ∩ Run B</option>
              </select>
            </div>
            <canvas id="contactMapCanvas"></canvas>
          </div>

          <div class="canvas-box">
            <div class="canvas-header">
              <span id="evalScatterTitle">PHACE Score vs True 3D Cβ–Cβ Distance (Å)</span>
            </div>
            <canvas id="evalScatterCanvas"></canvas>
          </div>
        </div>

        <div class="grid-equal">
          <!-- Left: Complete Metric Comparison Table -->
          <div class="canvas-box">
            <div class="canvas-header">
              <span>Quantitative Benchmark Comparison Table (Run A vs Run B vs Class-Prior / Dummy Baseline)</span>
            </div>
            <div id="evalComparisonTableWrap"></div>
          </div>

          <!-- Right: Top-L/5 Predicted Residue Pairs Audit Table -->
          <div class="canvas-box">
            <div class="canvas-header" style="flex-wrap:wrap;gap:6px;">
              <span>Top Predicted Co-Evolving Pairs Audit (Click row to inspect)</span>
              <div style="display:flex;align-items:center;gap:6px;flex-wrap:wrap;">
                <select id="topPairsTableRunSelect" onchange="setTopPairsTableRun(this.value)" style="font-size:11px;padding:2px 6px;">
                  <optgroup label="🤝 Agreements (Shared High-Score / Top-K)">
                    <option value="agree_our_paper_reg">🧪 Regulated Shared FPs: Our ∩ Paper (APC + d + |i-j| Reshaped)</option>
                    <option value="agree_our_paper">🤝 Raw Agreements: Our PHACE ∩ Paper PHACE (Top Cut)</option>
                    <option value="agree_our_paper_high">🤝 High-Score Agreements: Our PHACE &amp; Paper PHACE</option>
                    <option value="agree_ab_reg">🧪 Regulated Shared FPs: Run A ∩ Run B (APC + d + |i-j| Reshaped)</option>
                    <option value="agree_ab">🤝 Raw Agreements: Run A ∩ Run B (Top Cut)</option>
                    <option value="agree_ab_high">🤝 High-Score Agreements: Run A &amp; Run B</option>
                  </optgroup>
                  <optgroup label="Ranked Methods">
                    <option value="b" selected>Sorted by Our PHACE (Run B)</option>
                    <option value="a">Sorted by Our PHACE (Run A)</option>
                    <option value="seq_sep">Sorted by Sequence Separation (-|i-j|)</option>
                    <option value="paper_phace">Sorted by Paper PHACE (Published)</option>
                    <option value="our_dca">Sorted by Our DCA (GaussDCA)</option>
                    <option value="paper_gauss_dca">Sorted by Paper GaussDCA</option>
                    <option value="paper_dca">Sorted by Paper plmDCA</option>
                  </optgroup>
                  <optgroup label="⚡ Disagreement Filters">
                    <option value="diff_our_phace_seq_sep">⚡ Disagreements: Our PHACE vs Sequence Separation</option>
                    <option value="diff_paper_phace">⚡ Disagreements: Our PHACE vs Paper PHACE</option>
                    <option value="diff_our_dca">⚡ Disagreements: Our PHACE vs Our DCA</option>
                    <option value="our_exclusive_tp">🌟 Our True Discoveries (≤8Å missed by Paper)</option>
                  </optgroup>
                </select>
                <select id="topPairsDistFilter" onchange="setTopPairsDistFilter(this.value)" style="font-size:11px;padding:2px 6px;" title="Filter pairs by 3D distance class">
                  <option value="all">All Distances</option>
                  <option value="noncontact_gt8">Non-Contacts (&gt;8 Å)</option>
                  <option value="noncontact_16">Strict Non-Contacts (≥16 Å)</option>
                  <option value="near">Near Contacts (8–16 Å)</option>
                  <option value="contact">True Contacts (≤8 Å)</option>
                </select>
                <select id="topPairsMinScoreFilter" onchange="setTopPairsMinScoreFilter(this.value)" style="font-size:11px;padding:2px 6px;" title="Minimum score filter">
                  <option value="0">Min Score: Any</option>
                  <option value="0.15">Score ≥ 0.15</option>
                  <option value="0.25">Score ≥ 0.25</option>
                  <option value="0.35">Score ≥ 0.35</option>
                  <option value="0.50">Score ≥ 0.50</option>
                </select>
              </div>
            </div>
            <div id="topPairsTableWrap" style="max-height:310px;overflow:auto;"></div>
          </div>
        </div>
      </div>
    </section>
  </main>

  <div id="simTooltip" class="sim-tooltip"></div>
  <script src="/static/sim_stage1.js?v=19"></script>
</body>
</html>
"""


def _data_block(block_id: str, mime: str, text: str) -> str:
    safe = text.replace("</", "<\\/")
    return f'<script type="{mime}" id="{block_id}">{safe}</script>'


def build_index_html(inline_standalone: bool = False) -> str:
    """Legacy studio builder kept for run_pipeline.py backward compatibility."""
    from workbench import payload
    from workbench.adapters.phace_adapter import get_pipeline_comparison
    css_text = (STATIC_DIR / "workbench.css").read_text(encoding="utf-8")
    js_text = (STATIC_DIR / "workbench.js").read_text(encoding="utf-8")

    preload_script = ""
    if inline_standalone:
        proteins = payload.list_proteins_cached()
        blocks = []
        for p in proteins:
            pid = p["id"]
            try:
                slim_text = payload.get_slim_bytes(pid).decode("utf-8")
                blocks.append(_data_block(f"bg-manifest-{pid}", "application/json", slim_text))
                for name in json.loads(slim_text).get("blobs", {}):
                    b64 = base64.b64encode(payload.get_blob_bytes(pid, name)).decode("ascii")
                    blocks.append(_data_block(f"bg-blob-{pid}-{name}", "application/octet-stream", b64))
            except Exception as exc:
                print(f"[export] skipping {pid}: {exc}", file=sys.stderr)
        if (REPO / "boring_runs" / "O15392" / "Dist_PDB_O15392.RData").is_file():
            try:
                blocks.append(_data_block("bg-comparison-O15392", "application/json",
                                          json.dumps(get_pipeline_comparison("O15392"))))
            except Exception:
                pass
        preload_script = (
            f"<script>window.PRELOADED_PROTEINS = {json.dumps(proteins)};</script>\n"
            + "\n".join(blocks) + "\n"
        )

    style_block = f"<style>\n{css_text}\n</style>" if inline_standalone else '<link rel="stylesheet" href="/static/workbench.css">'
    script_block = f"<script>\n{js_text}\n</script>" if inline_standalone else '<script src="/static/workbench.js"></script>'

    return f"""<!DOCTYPE html>
<html lang="en">
<head>
  <meta charset="UTF-8">
  <title>PHACE Legacy Studio</title>
  <script>window.OffscreenCanvas = undefined;</script>
  <script src="https://3dmol.org/build/3Dmol-min.js"></script>
  {style_block}
</head>
<body>
  <header>
    <div class="logo"><span class="logo-badge">PHACE</span><span>Studio</span></div>
    <div class="entity-bus-banner" id="entityBusBanner"><span>🎯 Initializing...</span></div>
    <div class="header-controls">
      <select class="protein-select" id="proteinSelect" onchange="loadProtein(this.value)"></select>
    </div>
  </header>
  <div class="stepper-bar" id="stepperBar"></div>
  <div class="main-container"><div class="content-area" id="contentArea"></div></div>
  {preload_script}
  {script_block}
</body>
</html>"""


class WorkbenchHandler(http.server.BaseHTTPRequestHandler):
    def do_GET(self):
        url = urllib.parse.urlparse(self.path)
        query = urllib.parse.parse_qs(url.query)

        if url.path in ("/", "/index.html", "/sim"):
            self._send(200, "text/html; charset=utf-8", build_simulator_html().encode("utf-8"))
            return

        if url.path == "/legacy":
            self._send(200, "text/html; charset=utf-8", build_index_html(inline_standalone=False).encode("utf-8"))
            return

        if url.path.startswith("/static/"):
            rel = url.path[len("/static/"):]
            target = (STATIC_DIR / rel).resolve()
            if target.is_file() and str(target).startswith(str(STATIC_DIR.resolve())):
                st = target.stat()
                etag = f'"{st.st_mtime_ns}-{st.st_size}"'
                if self.headers.get("If-None-Match") == etag:
                    self.send_response(304)
                    self.send_header("ETag", etag)
                    self.send_header("Cache-Control", "no-cache")
                    self.end_headers()
                    return
                mime = "text/css; charset=utf-8" if target.suffix == ".css" else "application/javascript; charset=utf-8"
                payload_bytes = target.read_bytes()
                accepts_gzip = "gzip" in (self.headers.get("Accept-Encoding") or "")
                gzipped = False
                if accepts_gzip and len(payload_bytes) > 4096:
                    payload_bytes = gzip.compress(payload_bytes, compresslevel=5)
                    gzipped = True
                self.send_response(200)
                self.send_header("Content-Type", mime)
                self.send_header("ETag", etag)
                self.send_header("Cache-Control", "no-cache")
                if gzipped:
                    self.send_header("Content-Encoding", "gzip")
                    self.send_header("Vary", "Accept-Encoding")
                self.send_header("Content-Length", str(len(payload_bytes)))
                self.end_headers()
                try:
                    self.wfile.write(payload_bytes)
                except (BrokenPipeError, ConnectionResetError):
                    pass
                return

        # ------------------------------------------------------------------
        # END-TO-END ENGINE SIMULATOR API
        # ------------------------------------------------------------------
        if url.path == "/api/sim/proteins":
            try:
                data = sim_stage1.list_proteins()
                self._send(200, "application/json; charset=utf-8", json.dumps(data).encode("utf-8"))
            except Exception as e:
                self._send(500, "application/json; charset=utf-8", json.dumps({"error": str(e)}).encode("utf-8"))
            return

        if url.path == "/api/sim/runs":
            acc = query.get("accession", ["O15392"])[0]
            try:
                data = sim_stage1.list_runs(acc)
                self._send(200, "application/json; charset=utf-8", json.dumps(data).encode("utf-8"))
            except Exception as e:
                self._send(500, "application/json; charset=utf-8", json.dumps({"error": str(e)}).encode("utf-8"))
            return

        if url.path == "/api/sim/preview":
            acc = query.get("accession", ["O15392"])[0]
            params = {
                "cov_a": float(query.get("cov_a", [0.80])[0]),
                "min_id_a": float(query.get("min_id_a", [0.30])[0]),
                "max_id_a": float(query.get("max_id_a", [0.95])[0]),
                "cov_b": float(query.get("cov_b", [0.80])[0]),
                "min_id_b": float(query.get("min_id_b", [0.30])[0]),
                "max_id_b": float(query.get("max_id_b", [0.95])[0]),
                "cap_strategy_a": str(query.get("cap_strategy_a", ["cluster"])[0]),
                "cap_strategy_b": str(query.get("cap_strategy_b", ["cluster"])[0]),
                "max_pairwise_id_a": float(query.get("max_pairwise_id_a", [0.90])[0]),
                "max_pairwise_id_b": float(query.get("max_pairwise_id_b", [0.90])[0]),
            }
            self._send_cached_json(
                "preview",
                acc,
                params,
                lambda: sim_stage1.preview_thresholds(acc, **params),
            )
            return

        if url.path == "/api/sim/compare":
            acc = query.get("accession", ["O15392"])[0]
            run_a = query.get("run_a", ["baseline"])[0]
            run_b = query.get("run_b", ["baseline"])[0]
            seed_b_raw = query.get("seed_b", [""])[0]
            seed_b = int(seed_b_raw) if seed_b_raw.strip().isdigit() else None
            params = {"run_a": run_a, "run_b": run_b, "seed_b": seed_b}
            self._send_cached_json(
                "compare",
                acc,
                params,
                lambda: sim_stage1.compare_runs(acc, run_a_id=run_a, run_b_id=run_b, seed_b=seed_b),
            )
            return

        if url.path == "/api/sim/compare_stages2_5":
            acc = query.get("accession", ["O15392"])[0]
            run_a = query.get("run_a", ["baseline"])[0]
            run_b = query.get("run_b", ["baseline"])[0]
            pdb_id = query.get("pdb_id", [""])[0] or None
            seed_b_raw = query.get("seed_b", [""])[0]
            seed_b = int(seed_b_raw) if seed_b_raw.strip().isdigit() else None
            params = {"run_a": run_a, "run_b": run_b, "pdb_id": pdb_id, "seed_b": seed_b}
            self._send_cached_json(
                "compare_stages2_5",
                acc,
                params,
                lambda: sim_stages2_5.compare_stages2_to_5(acc, run_a_id=run_a, run_b_id=run_b, pdb_id=pdb_id, seed_b=seed_b),
            )
            return

        if url.path == "/api/sim/pair_wccc":
            acc = query.get("accession", ["O15392"])[0]
            pos1 = int(query.get("pos1", [1])[0])
            pos2 = int(query.get("pos2", [2])[0])
            run_a = query.get("run_a", ["baseline"])[0]
            run_b = query.get("run_b", ["baseline"])[0]
            seed_b_raw = query.get("seed_b", [""])[0]
            seed_b = int(seed_b_raw) if seed_b_raw.strip().isdigit() else None
            try:
                data = sim_stages2_5.inspect_pair_wccc(acc, pos1, pos2, run_a_id=run_a, run_b_id=run_b, seed_b=seed_b)
                self._send(200, "application/json; charset=utf-8", json.dumps(data).encode("utf-8"))
            except Exception as e:
                self._send(500, "application/json; charset=utf-8", json.dumps({"error": str(e)}).encode("utf-8"))
            return

        if url.path == "/api/sim/seed_effects":
            acc = query.get("accession", ["O15392"])[0]
            run_a = query.get("run_a", ["baseline"])[0]
            run_b = query.get("run_b", ["baseline"])[0]
            pdb_id = query.get("pdb_id", [""])[0] or None
            try:
                data = sim_stages2_5.summarize_seed_effects(acc, run_a_id=run_a, run_b_id=run_b, pdb_id=pdb_id)
                self._send(200, "application/json; charset=utf-8", json.dumps(data).encode("utf-8"))
            except Exception as e:
                self._send(500, "application/json; charset=utf-8", json.dumps({"error": str(e)}).encode("utf-8"))
            return

        if url.path == "/api/sim/af_multimers":
            acc = query.get("accession", query.get("protein", ["O15392"]))[0]
            refresh = query.get("refresh", ["0"])[0] in ("1", "true", "True")
            cache_only = query.get("cache_only", ["0"])[0] in ("1", "true", "True")
            try:
                data = sim_stages2_5.list_af_multimers(acc, refresh=refresh, cache_only=cache_only)
                self._send(200, "application/json; charset=utf-8", json.dumps(data).encode("utf-8"))
            except Exception as e:
                self._send(500, "application/json; charset=utf-8", json.dumps({"error": str(e)}).encode("utf-8"))
            return

        if url.path == "/api/sim/af_multimer_structure":
            acc = query.get("accession", query.get("protein", ["O15392"]))[0]
            model_id = query.get("model_id", [""])[0]
            try:
                data = sim_stages2_5.load_af_multimer_structure(acc, model_id)
                self._send(200, "application/json; charset=utf-8", json.dumps(data).encode("utf-8"))
            except Exception as e:
                self._send(500, "application/json; charset=utf-8", json.dumps({"error": str(e)}).encode("utf-8"))
            return

        if url.path == "/api/sim/umap":
            acc = query.get("accession", ["O15392"])[0]
            run_a = query.get("run_a", ["baseline"])[0]
            run_b = query.get("run_b", ["baseline"])[0]
            theta = float(query.get("theta", [0.80])[0])
            force = query.get("force", ["0"])[0] in ("1", "true", "True")
            cov_b = float(query.get("cov_b", [0.80])[0]) if "cov_b" in query else None
            min_id_b = float(query.get("min_id_b", [0.30])[0]) if "min_id_b" in query else None
            max_id_b = float(query.get("max_id_b", [0.95])[0]) if "max_id_b" in query else None
            cap_strategy_b = query.get("cap_strategy_b", ["cluster"])[0]
            max_pairwise_id_b = float(query.get("max_pairwise_id_b", [0.90])[0])
            try:
                data = sim_stage1.compute_or_load_msa_umap(
                    acc,
                    run_a_id=run_a,
                    run_b_id=run_b,
                    theta=theta,
                    force_recompute=force,
                    cov_b=cov_b,
                    min_id_b=min_id_b,
                    max_id_b=max_id_b,
                    cap_strategy_b=cap_strategy_b,
                    max_pairwise_id_b=max_pairwise_id_b,
                )
                self._send(200, "application/json; charset=utf-8", json.dumps(data).encode("utf-8"))
            except Exception as e:
                self._send(500, "application/json; charset=utf-8", json.dumps({"error": str(e)}).encode("utf-8"))
            return

        self.send_response(404)
        self.end_headers()

    def do_POST(self):
        url = urllib.parse.urlparse(self.path)
        if url.path == "/api/sim/run":
            length = int(self.headers.get("Content-Length", 0))
            body = self.rfile.read(length)
            try:
                req = json.loads(body.decode("utf-8"))
                acc = req["accession"]
                meta = sim_stage1.execute_run(
                    accession=acc,
                    min_coverage=float(req.get("min_coverage", 0.80)),
                    min_identity=float(req.get("min_identity", 0.30)),
                    max_identity=float(req.get("max_identity", 0.95)),
                    tree_method=str(req.get("tree_method", "fasttree")),
                    cap_strategy=str(req.get("cap_strategy", "cluster")),
                    max_pairwise_id=float(req.get("max_pairwise_id", 0.90)),
                    cluster_id=float(req.get("cluster_id", 0.65)),
                    max_homologs=int(req.get("max_homologs", 999)),
                )
                if req.get("run_phace"):
                    asr_model = str(req.get("asr_model", "LG+G4"))
                    ph_res = sim_stages2_5.execute_phace_for_run(
                        accession=acc,
                        run_id=meta["run_id"],
                        base_model=asr_model,
                    )
                    meta["has_phace"] = ph_res.get("available", False)
                    meta["phace_elapsed_sec"] = ph_res.get("elapsed_sec", 0.0)
                self._send(200, "application/json; charset=utf-8", json.dumps(meta).encode("utf-8"))
            except Exception as e:
                self._send(500, "application/json; charset=utf-8", json.dumps({"error": str(e)}).encode("utf-8"))
            return

        if url.path == "/api/sim/run_phace":
            length = int(self.headers.get("Content-Length", 0))
            body = self.rfile.read(length)
            try:
                req = json.loads(body.decode("utf-8"))
                res = sim_stages2_5.execute_phace_for_run(
                    accession=req["accession"],
                    run_id=req["run_id"],
                    base_model=str(req.get("asr_model", "LG+G4")),
                )
                self._send(200, "application/json; charset=utf-8", json.dumps(res).encode("utf-8"))
            except Exception as e:
                self._send(500, "application/json; charset=utf-8", json.dumps({"error": str(e)}).encode("utf-8"))
            return

        if url.path == "/api/sim/run_tree_seed":
            length = int(self.headers.get("Content-Length", 0))
            body = self.rfile.read(length)
            try:
                req = json.loads(body.decode("utf-8"))
                res = sim_stages2_5.execute_tree_seed_for_run(
                    accession=req["accession"],
                    run_id=req["run_id"],
                    seed=int(req["seed"]),
                    base_model=str(req.get("asr_model", "LG+G4")),
                )
                self._send(200, "application/json; charset=utf-8", json.dumps(res).encode("utf-8"))
            except Exception as e:
                self._send(500, "application/json; charset=utf-8", json.dumps({"error": str(e)}).encode("utf-8"))
            return

        self.send_response(404)
        self.end_headers()

    def _send(self, status: int, content_type: str, payload_bytes: bytes, gzipped: bool = False,
              cacheable: bool = False):
        """Send a response, gzip-compressing large bodies when the client accepts it.

        `gzipped=True` means payload_bytes is already gzip-compressed (from api_cache).
        """
        accepts_gzip = "gzip" in (self.headers.get("Accept-Encoding") or "")
        if gzipped and not accepts_gzip:
            payload_bytes = gzip.decompress(payload_bytes)
            gzipped = False
        elif not gzipped and accepts_gzip and len(payload_bytes) > 4096:
            payload_bytes = gzip.compress(payload_bytes, compresslevel=5)
            gzipped = True
        self.send_response(status)
        self.send_header("Content-Type", content_type)
        if cacheable:
            self.send_header("Cache-Control", "no-cache")  # revalidate, but allow ETag reuse
        else:
            self.send_header("Cache-Control", "no-store, no-cache, must-revalidate")
        if gzipped:
            self.send_header("Content-Encoding", "gzip")
            self.send_header("Vary", "Accept-Encoding")
        self.send_header("Content-Length", str(len(payload_bytes)))
        self.end_headers()
        try:
            self.wfile.write(payload_bytes)
        except (BrokenPipeError, ConnectionResetError):
            pass  # client navigated away / aborted a stale request

    def _send_cached_json(self, kind: str, accession: str, params: dict, compute):
        try:
            gz = api_cache.get_or_compute(kind, accession, params, compute)
            self._send(200, "application/json; charset=utf-8", gz, gzipped=True)
        except Exception as e:
            self._send(500, "application/json; charset=utf-8", json.dumps({"error": str(e)}).encode("utf-8"))

    def log_message(self, fmt, *args):
        sys.stderr.write(f"[PHACE Sim] {args[0]} -> {args[1]}\n")


def run_server(port: int = 8080):
    http.server.ThreadingHTTPServer.allow_reuse_address = True
    http.server.ThreadingHTTPServer.daemon_threads = True
    with http.server.ThreadingHTTPServer(("", port), WorkbenchHandler) as httpd:
        print("\n==================================================================")
        print("🚀 PHACE End-to-End Engine Simulator is running at:")
        print(f"   http://localhost:{port}")
        print("==================================================================\n")
        try:
            httpd.serve_forever()
        except KeyboardInterrupt:
            print("\nShutting down server.")


def main():
    parser = argparse.ArgumentParser(description="PHACE Engine Simulator & Pipeline Workbench")
    parser.add_argument("port", nargs="?", type=int, default=8080, help="HTTP port to serve on (default: 8080)")
    parser.add_argument("--export-html", type=Path, default=None, help="Export legacy standalone HTML")
    args = parser.parse_args()

    if args.export_html:
        html = build_index_html(inline_standalone=True)
        args.export_html.parent.mkdir(parents=True, exist_ok=True)
        args.export_html.write_text(html, encoding="utf-8")
        print(f"✅ Exported standalone dashboard to: {args.export_html}")
        return

    run_server(args.port)


if __name__ == "__main__":
    main()
