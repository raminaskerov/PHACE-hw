/**
 * PHACE End-to-End Engine Simulator Frontend
 * Inspects the complete causal chain between Run A and Run B:
 *   Stage 1.1: Homolog Selection Thresholds (Coverage, Identity)
 *   Stage 1.2: MAFFT Alignment & MSA_Masking.R
 *   Stage 1.3: Phylogenetic Tree Topology (RF) & Branch Lengths
 *   Stage 2.1: Ancestral 20-AA Tolerance Matrix & MSA1/MSA2 Binary Recoding (C vs A)
 *   Stage 2.2: Per-Branch Evolutionary Change (TotalChange) & Pairwise WCCC Coevolution
 *   Stage 3:   Experimental 3D Structure Mapping (SIFTS/PDB) & Consecutive Cβ Geometry Gate
 *   Stage 4/5: Final Structural Contact & Distance Benchmark Evaluation
 */

const state = {
  accession: "O15392",
  proteins: [],
  runs: [],
  runAId: "baseline",
  runBId: "baseline",
  pdbId: "",
  knobsB: {
    min_coverage: 0.80,
    min_identity: 0.30,
    max_identity: 0.95,
    tree_method: "fasttree",
    asr_model: "LG+G4",
  },
  previewData: null,
  compareData: null,
  stages25Data: null,
  pairWcccData: null,
  umapData: null,
  umapLoading: false,
  homologViewMode: "gate", // "gate" | "umap"
  umapColorMode: "status",  // "status" | "neff_weight" | "cluster"
  umapMsaFilter: "run_b",   // "run_b" | "run_a" | "both"
  selectedSha: null,
  selectedCol: null,
  selectedPair: [15, 48],
  // Virtualized Full Alignment state
  msaFilter: "all",
  msaSort: "tree_b",
  msaMode: "masked",
  msaSearch: "",
  msaColWidth: 14,
  msaScrollRow: 0,
  msaScrollCol: 0,
  msaFilteredRows: [],
  // Residue-Level Tree Resolution state
  treeBranchMode: "pair_wccc", // "pair_wccc" | "single_col" | "pos1_asr" | "pos2_asr" | "tol_weight" | "topology"
  treeFocusColumn: 15,
  treeLayoutView: "col_compare", // "col_compare" | "single" | "run_compare"
  treeHoveredBranch: null,
  treeZoom: 1.0,
  treePanX: 0.0,
  treePanY: 0.0,
  treeResMapA: null,
  treeResMapB: null,
  selectedTreeBranch: null,    // { run: "b"|"a", id: "Node68" | "expanded0001" }
  // 3D Structure Viewer state
  struct3dColorMode: "branch_change", // "branch_change" | "delta_change" | "spectrum" | "tolerance" | "depth"
  struct3dContactsMode: "top_b",      // "top_b" | "top_a" | "diff_ab" | "pair_only"
  struct3dPredGradient: "green_red",  // "green_red" | "spectrum" | "thermal" | "distance"
  struct3dTopK: "L5",                 // "L10" | "L5" | "L2" | "L" | "2L" | "all" | "none" | "custom"
  struct3dCustomK: 28,                // custom count
  struct3dFilterTP: true,             // show <= 8.0 A true contacts
  struct3dFilterNear: true,           // show 8.0 - 16.0 A near contacts
  struct3dFilterFP: true,             // show >= 16.0 A non-contacts / FP
  struct3dAgreementsOnly: false,      // show only pairs where both compared methods agree (in Top K)
  struct3dDisagreementsOnly: false,   // show only pairs where methods disagree (hide shared)
  cam3d: { rotX: -0.35, rotY: 0.55, zoom: 1.0, panX: 0, panY: 0, dragging: false, dragMoved: false, lastX: 0, lastY: 0 },
  // AlphaFold Multimer Second 3D Viewer state
  multimerList: [],
  multimerModelId: "",
  multimerData: null,
  multimerColorMode: "chain",         // "chain" | "plddt"
  multimerInterMode: "all_inter",     // "all_inter" | "closer_intra" | "contacts_8" | "closer_16" | "none"
  multimerShowIntra: true,
  multimerShowInterface: true,
  camMultimer: { rotX: -0.35, rotY: 0.55, zoom: 1.0, panX: 0, panY: 0, dragging: false, dragMoved: false, lastX: 0, lastY: 0 },
  treeColorSplit: true,
  branchScatterMode: "terminal",
  tolViewMode: "diff",       // "diff" | "delta" | "run_a"
  wcccMatrixMode: "split",   // "split" | "delta"
  evalCurveMode: "prec",     // "prec" | "roc_excl" | "roc_all"
  contactMapMode: "run_ab",  // "run_ab" | "our_paper" | "agree_our_paper" | "agree_ab"
  evalScatterMode: "score_vs_dist", // "score_vs_dist" | "score_b_vs_paper" | "score_b_vs_paper_noncontact" | "score_a_vs_b" | "score_a_vs_b_noncontact"
  topPairsSortMode: "b",
  topPairsDistFilter: "all", // "all" | "noncontact_gt8" | "noncontact_16" | "near" | "contact"
  topPairsMinScore: 0,       // 0 | 0.15 | 0.25 | 0.35 | 0.50
};

const COLORS = {
  query: "#facc15",
  shared: "#38bdf8",
  added: "#22c55e",
  dropped: "#f97316",
  excluded: "rgba(100, 116, 139, 0.32)",
  preserved: "#334155",
  rearranged: "#f43f5e",
  mafftShift: "#a855f7",
  maskFlip: "#f97316",
};

const AA_COLORS = {
  A: "#84cc16", V: "#10b981", L: "#059669", I: "#047857", M: "#0d9488",
  F: "#8b5cf6", W: "#7c3aed", Y: "#a855f7",
  K: "#3b82f6", R: "#2563eb", H: "#0284c7",
  D: "#ef4444", E: "#dc2626",
  S: "#f59e0b", T: "#d97706", N: "#ea580c", Q: "#f97316",
  C: "#eab308", G: "#94a3b8", P: "#d946ef",
  "-": "#475569",
};

function escapeHtml(val) {
  return String(val ?? "")
    .replace(/&/g, "&amp;")
    .replace(/</g, "&lt;")
    .replace(/>/g, "&gt;")
    .replace(/"/g, "&quot;")
    .replace(/'/g, "&#39;");
}

function showTooltip(evt, html) {
  const el = document.getElementById("simTooltip");
  if (!el) return;
  el.innerHTML = html;
  el.style.display = "block";
  const pad = 14;
  let x = evt.clientX + pad;
  let y = evt.clientY + pad;
  if (x + 350 > window.innerWidth) x = evt.clientX - 350;
  if (y + 200 > window.innerHeight) y = evt.clientY - 200;
  el.style.left = `${Math.max(8, x)}px`;
  el.style.top = `${Math.max(8, y)}px`;
}

function hideTooltip() {
  const el = document.getElementById("simTooltip");
  if (el) el.style.display = "none";
}

function selectEntitySha(sha) {
  state.selectedSha = state.selectedSha === sha ? null : sha;
  renderSelectedBanner();
  drawHitScatter();
  renderMsaMatrix();
  drawTreesAndScatter();
}

async function selectResiduePair(pos1, pos2) {
  const p1 = Math.min(pos1, pos2);
  const p2 = Math.max(pos1, pos2);
  if (p1 === p2) return;
  state.selectedPair = [p1, p2];
  drawAlignmentTracks();
  drawMsaMinimap();
  drawMsaVirtualCanvas();
  drawBranchChangeTrack();
  drawWcccMatrix();
  drawStructure3D();
  drawMultimer3D();
  drawGeometryTrack();
  drawContactMap();
  drawEvalScatter();
  await loadPairWcccInspector(p1, p2);
}

function renderSelectedBanner() {
  const bar = document.getElementById("selectedEntityBar");
  if (!bar) return;
  if (!state.selectedSha || !state.previewData) {
    bar.style.display = "none";
    return;
  }
  const hit = state.previewData.hits.find((h) => h.sha256 === state.selectedSha);
  const scatterPt = state.compareData?.tree_diff?.shared_leaf_scatter?.find(
    (s) => s.sha === state.selectedSha
  );
  const msaRow = state.compareData?.alignment_diff?.msa_rows?.find(
    (r) => r.sha === state.selectedSha
  );

  const target = hit?.target || scatterPt?.target || msaRow?.target || state.selectedSha;
  const status = (hit?.status || scatterPt?.status || msaRow?.status || "shared").toUpperCase();
  const idPct = (((hit?.identity ?? scatterPt?.identity ?? 1) * 100)).toFixed(1);
  const covPct = (((hit?.coverage ?? scatterPt?.coverage ?? 1) * 100)).toFixed(1);
  let extra = "";
  if (msaRow && msaRow.status === "shared") {
    extra += ` | MAFFT shifted cols: <b>${msaRow.mafft_diffs}</b>, Mask flips: <b>${msaRow.mask_flips}</b>`;
  }
  if (scatterPt) {
    extra += ` | Term branch A→B: <b>${scatterPt.terminal_a.toFixed(4)} → ${scatterPt.terminal_b.toFixed(4)}</b> | Root-to-Tip A→B: <b>${scatterPt.rtt_a.toFixed(3)} → ${scatterPt.rtt_b.toFixed(3)}</b>`;
  }

  bar.style.display = "flex";
  bar.innerHTML = `
    <div>
      <span class="status-pill status-${status.toLowerCase()}">${status}</span>
      <strong style="margin-left:8px; color:#fff;">${target}</strong>
      <span style="color:var(--muted); margin-left:8px;">(sha:${state.selectedSha.slice(0, 10)})</span>
      <span style="margin-left:10px;">Identity: <b>${idPct}%</b>, Coverage: <b>${covPct}%</b>${extra}</span>
    </div>
    <button class="btn" style="padding:2px 8px; font-size:11px;" onclick="selectEntitySha('${state.selectedSha}')">✕ Clear Selection</button>
  `;
}

// ============================================================================
// INITIALIZATION & DATA LOADING
// ============================================================================
async function initSimulator() {
  const res = await fetch("/api/sim/proteins");
  state.proteins = await res.json();

  const pSel = document.getElementById("proteinSelect");
  pSel.innerHTML = state.proteins
    .map(
      (p) =>
        `<option value="${p.accession}" ${p.accession === state.accession ? "selected" : ""}>
          ${p.accession} (L=${p.query_length}, M=${p.baseline_homologs}, ${p.run_count} runs)
        </option>`
    )
    .join("");

  await loadProteinRuns(state.accession);
}

async function loadProteinRuns(accession) {
  state.accession = accession;
  state.selectedSha = null;
  state.pdbId = "";
  state.seedB = "";
  const res = await fetch(`/api/sim/runs?accession=${encodeURIComponent(accession)}`);
  state.runs = await res.json();

  state.runAId = "baseline";
  const phaceRuns = state.runs.filter((r) => r.has_phace && r.run_id !== "baseline");
  if (phaceRuns.length > 0) {
    state.runBId = phaceRuns[0].run_id;
  } else if (state.runs.length > 1) {
    state.runBId = state.runs[state.runs.length - 1].run_id;
  } else {
    state.runBId = "baseline";
  }

  syncRunSelectors();
  syncKnobsFromRunB();
  resetMultimerStateForProtein();
  await Promise.all([refreshPreview(), refreshComparison(), refreshStages25()]);
}

function syncRunSelectors() {
  const selA = document.getElementById("runASelect");
  const selB = document.getElementById("runBSelect");
  const opts = state.runs
    .map((r) => `<option value="${r.run_id}">${r.label}</option>`)
    .join("");
  selA.innerHTML = opts;
  selB.innerHTML = opts;

  selA.value = state.runAId;
  selB.value = state.runBId;
}

function syncKnobsFromRunB() {
  const runB = state.runs.find((r) => r.run_id === state.runBId) || state.runs[0];
  if (!runB) return;
  state.knobsB.min_coverage = runB.min_coverage ?? 0.80;
  state.knobsB.min_identity = runB.min_identity ?? 0.30;
  state.knobsB.max_identity = runB.max_identity ?? 0.95;
  state.knobsB.tree_method = runB.tree_method ?? "fasttree";

  document.getElementById("covSlider").value = state.knobsB.min_coverage;
  document.getElementById("covVal").textContent = `${Math.round(state.knobsB.min_coverage * 100)}% (${state.knobsB.min_coverage.toFixed(2)})`;

  document.getElementById("minIdSlider").value = state.knobsB.min_identity;
  document.getElementById("minIdVal").textContent = `${Math.round(state.knobsB.min_identity * 100)}% (${state.knobsB.min_identity.toFixed(2)})`;

  document.getElementById("maxIdSlider").value = state.knobsB.max_identity;
  document.getElementById("maxIdVal").textContent = `${Math.round(state.knobsB.max_identity * 100)}% (${state.knobsB.max_identity.toFixed(2)})`;

  document.getElementById("treeMethodSelect").value = state.knobsB.tree_method;
  const capSel = document.getElementById("capStrategySelect");
  if (capSel && runB.cap_strategy) capSel.value = runB.cap_strategy;
  const pwSel = document.getElementById("maxPairwiseIdSelect");
  if (pwSel && runB.max_pairwise_id !== undefined) pwSel.value = Number(runB.max_pairwise_id).toFixed(2);
}

async function onRunSelectionChanged() {
  state.runAId = document.getElementById("runASelect").value;
  state.runBId = document.getElementById("runBSelect").value;
  state.seedB = "";
  syncKnobsFromRunB();
  await Promise.all([refreshPreview(), refreshComparison(), refreshStages25()]);
}

function syncRunBSeedSelector() {
  const seeds = state.compareData?.available_seeds_b || [];
  const cur = String(state.seedB || "");
  const sel = document.getElementById("runBSeedSelect");
  if (sel) {
    sel.innerHTML =
      `<option value="" ${cur === "" ? "selected" : ""}>Original Run B Tree</option>` +
      seeds
        .map(
          (s) =>
            `<option value="${s.seed}" ${cur === String(s.seed) ? "selected" : ""}>Seed ${s.seed} (${s.tree_method || "iqtree"}${s.has_phace ? ", PHACE ✓" : ""})</option>`
        )
        .join("");
  }
  const topSel = document.getElementById("topRunBSeedSelect");
  if (topSel) {
    topSel.innerHTML =
      `<option value="" ${cur === "" ? "selected" : ""}>Seed: Orig</option>` +
      seeds
        .map((s) => `<option value="${s.seed}" ${cur === String(s.seed) ? "selected" : ""}>Seed: ${s.seed}</option>`)
        .join("");
  }
}

function toggleStage12Details() {
  const wrap = document.getElementById("stage12OptionalWrap");
  const btn = document.getElementById("btnToggleStage12Details");
  if (!wrap) return;
  const showing = wrap.style.display === "none";
  wrap.style.display = showing ? "block" : "none";
  if (btn) {
    btn.textContent = showing
      ? "🙈 Hide Stage 1.2 Details & Cell Viewport"
      : "👁️ Show Stage 1.2 Details & Cell Viewport";
  }
  if (showing) {
    renderSection2();
  }
}

function toggleStage21() {
  const body = document.getElementById("sec2_1Body");
  const btn = document.getElementById("btnToggleStage21");
  if (!body) return;
  const showing = body.style.display === "none";
  body.style.display = showing ? "block" : "none";
  if (btn) {
    btn.textContent = showing ? "🙈 Hide Stage 2.1 Tolerance" : "👁️ Show Stage 2.1 Tolerance";
  }
  if (showing) {
    renderStage2_1();
  }
}

function toggleStage22a() {
  const body = document.getElementById("sec2_2aBody");
  const btn = document.getElementById("btnToggleStage22a");
  if (!body) return;
  const showing = body.style.display === "none";
  body.style.display = showing ? "block" : "none";
  if (btn) {
    btn.textContent = showing ? "🙈 Hide Stage 2.2a Residue Tree" : "👁️ Show Stage 2.2a Residue Tree";
  }
  if (showing) {
    renderTreeActiveCladesBar();
    drawTreesAndScatter();
    renderTreeBranchInspector();
    if (
      state.stages25Data?.stage2_2_wccc?.available_a &&
      state.stages25Data?.stage2_2_wccc?.available_b &&
      state.selectedPair
    ) {
      loadPairWcccInspector(state.selectedPair[0], state.selectedPair[1]);
    }
  }
}

async function loadSeedEffectsTable() {
  const wrap = document.getElementById("seedEffectsWrap");
  if (!wrap) return;
  const seeds = state.compareData?.available_seeds_b || [];
  if (!seeds.length) {
    wrap.style.display = "none";
    wrap.innerHTML = "";
    return;
  }
  const q = new URLSearchParams({
    accession: state.accession,
    run_a: state.runAId,
    run_b: state.runBId,
    pdb_id: state.pdbId || "",
  });
  try {
    const res = await fetch(`/api/sim/seed_effects?${q.toString()}`);
    if (!res.ok) return;
    const data = await res.json();
    const rows = data.rows || [];
    if (rows.length <= 1) {
      wrap.style.display = "none";
      return;
    }
    const cur = String(state.seedB || "");
    const pct = (v) => (v != null ? `${(v * 100).toFixed(1)}%` : "—");
    const num = (v) => (v != null ? Number(v).toFixed(4) : "—");
    wrap.style.display = "block";
    wrap.innerHTML = `
      <div style="display:flex;justify-content:space-between;align-items:center;margin-bottom:6px;flex-wrap:wrap;gap:8px;">
        <span style="font-size:12px;font-weight:700;color:var(--green);">🌱 Run B Tree Seed Downstream Effects (Click any row to inspect)</span>
        <span style="font-size:11px;color:var(--muted);">Comparing Original Run B vs seeded IQ-TREE topologies on the same MSA</span>
      </div>
      <div style="overflow:auto;">
        <table class="sim-table">
          <thead>
            <tr>
              <th>Tree Variant</th>
              <th>WCCC r (vs A)</th>
              <th>Tol Flips</th>
              <th>P@L/10</th>
              <th>P@L/5</th>
              <th>P@L/2</th>
              <th>P@L</th>
              <th>ROC-AUC</th>
              <th>AUPR</th>
            </tr>
          </thead>
          <tbody>
            ${rows
              .map((r) => {
                const val = r.seed == null ? "" : String(r.seed);
                const active = val === cur;
                return `
                  <tr style="cursor:pointer;${active ? "background:rgba(34,197,94,0.14);" : ""}" onclick="onRunBSeedChanged('${val}')">
                    <td><strong style="color:${active ? "var(--green)" : "var(--text)"};">${escapeHtml(r.label)}${active ? " ★" : ""}</strong></td>
                    <td>${num(r.wccc_r_vs_a)}</td>
                    <td>${r.tol_flipped_cells ?? "—"}</td>
                    <td>${pct(r.prec_l10)}</td>
                    <td>${pct(r.prec_l5)}</td>
                    <td>${pct(r.prec_l2)}</td>
                    <td>${pct(r.prec_l)}</td>
                    <td>${num(r.roc_auc_excl)}</td>
                    <td>${num(r.aupr_excl)}</td>
                  </tr>`;
              })
              .join("")}
          </tbody>
        </table>
      </div>
    `;
  } catch (err) {
    console.warn("seed_effects error:", err);
  }
}

async function onRunBSeedChanged(val) {
  state.seedB = val ? String(val) : "";
  await Promise.all([refreshComparison(), refreshStages25()]);
}

async function executeRunBTreeSeed() {
  const seedInput = document.getElementById("runBSeedInput");
  const btn = document.getElementById("runBSeedBtn");
  const statusEl = document.getElementById("runBSeedStatus");
  const seed = parseInt(seedInput?.value || "42", 10);
  if (!Number.isFinite(seed) || seed < 1) {
    if (statusEl) statusEl.textContent = "Enter a valid positive integer seed.";
    return;
  }
  const asrModel = document.getElementById("asrModelSelect")?.value || "LG+G4";
  if (btn) btn.disabled = true;
  if (statusEl) statusEl.textContent = `⏳ Inferring IQ-TREE (seed=${seed}) & running downstream PHACE on Run B...`;
  try {
    const res = await fetch("/api/sim/run_tree_seed", {
      method: "POST",
      headers: { "Content-Type": "application/json" },
      body: JSON.stringify({
        accession: state.accession,
        run_id: state.runBId,
        seed,
        asr_model: asrModel,
      }),
    });
    const data = await res.json();
    if (!res.ok || data.error) {
      throw new Error(data.error || `HTTP ${res.status}`);
    }
    state.seedB = String(seed);
    if (statusEl) {
      statusEl.textContent = `✅ Seed ${seed} done (tree ${data.elapsed_tree_sec}s + PHACE ${data.elapsed_phace_sec}s)`;
    }
    await Promise.all([refreshComparison(), refreshStages25()]);
  } catch (err) {
    if (statusEl) statusEl.textContent = `❌ ${err.message}`;
  } finally {
    if (btn) btn.disabled = false;
  }
}

async function onPdbChanged(pdbId) {
  if (pdbId && pdbId !== "ALPHAFOLD") {
    state.lastExpPdb = pdbId;
  }
  state.pdbId = pdbId;
  await refreshStages25();
}

async function toggleAlphafoldStructure() {
  const cur = state.stages25Data?.stage3_structure?.chosen_pdb || state.pdbId;
  if (cur === "ALPHAFOLD") {
    await onPdbChanged(state.lastExpPdb || "");
  } else {
    if (cur && cur !== "ALPHAFOLD") state.lastExpPdb = cur;
    await onPdbChanged("ALPHAFOLD");
  }
}

let previewTimer = null;
let umapTimer = null;
function onKnobInput() {
  const cov = parseFloat(document.getElementById("covSlider").value);
  let minId = parseFloat(document.getElementById("minIdSlider").value);
  let maxId = parseFloat(document.getElementById("maxIdSlider").value);
  if (minId >= maxId - 0.02) {
    minId = Math.max(0.05, maxId - 0.05);
    document.getElementById("minIdSlider").value = minId;
  }
  state.knobsB.min_coverage = cov;
  state.knobsB.min_identity = minId;
  state.knobsB.max_identity = maxId;
  state.knobsB.tree_method = document.getElementById("treeMethodSelect").value;

  document.getElementById("covVal").textContent = `${Math.round(cov * 100)}% (${cov.toFixed(2)})`;
  document.getElementById("minIdVal").textContent = `${Math.round(minId * 100)}% (${minId.toFixed(2)})`;
  document.getElementById("maxIdVal").textContent = `${Math.round(maxId * 100)}% (${maxId.toFixed(2)})`;

  if (previewTimer) clearTimeout(previewTimer);
  previewTimer = setTimeout(refreshPreview, 180);

  if (state.homologViewMode === "umap" || state.homologViewMode === "pca") {
    if (umapTimer) clearTimeout(umapTimer);
    umapTimer = setTimeout(() => loadUmapData(false), 350);
  }
}

let previewAbort = null;
async function refreshPreview() {
  if (previewAbort) previewAbort.abort();
  previewAbort = new AbortController();
  const runA = state.runs.find((r) => r.run_id === state.runAId) || {
    min_coverage: 0.80,
    min_identity: 0.30,
    max_identity: 0.95,
    cap_strategy: "evalue",
    max_pairwise_id: 1.00,
  };
  const capStrategyA = runA.cap_strategy || (runA.run_id === "baseline" ? "evalue" : "cluster");
  const maxPairwiseIdA = runA.max_pairwise_id != null ? runA.max_pairwise_id : (runA.run_id === "baseline" ? 1.00 : 0.90);

  const capStrategyB = document.getElementById("capStrategySelect")?.value || "cluster";
  const maxPairwiseIdB = parseFloat(document.getElementById("maxPairwiseIdSelect")?.value || "0.90");
  const q = new URLSearchParams({
    accession: state.accession,
    cov_a: runA.min_coverage,
    min_id_a: runA.min_identity,
    max_id_a: runA.max_identity,
    cov_b: state.knobsB.min_coverage,
    min_id_b: state.knobsB.min_identity,
    max_id_b: state.knobsB.max_identity,
    cap_strategy_a: capStrategyA,
    cap_strategy_b: capStrategyB,
    max_pairwise_id_a: maxPairwiseIdA,
    max_pairwise_id_b: maxPairwiseIdB,
  });
  try {
    const res = await fetch(`/api/sim/preview?${q.toString()}`, { signal: previewAbort.signal });
    state.previewData = await res.json();
    renderSection1();
  } catch (err) {
    if (err.name !== "AbortError") throw err;
  }
}

async function executeRunB(runPhace = false) {
  const btn1 = document.getElementById("runSimBtn");
  const btn2 = document.getElementById("runFullBtn");
  const statusEl = document.getElementById("runStatusText");
  btn1.disabled = true;
  btn2.disabled = true;
  const asrModel = document.getElementById("asrModelSelect")?.value || "LG+G4";

  statusEl.textContent = runPhace
    ? `⏳ Running Stage 1 (${state.knobsB.tree_method}) + Stage 2 PHACE (${asrModel})...`
    : `⏳ Running Stage 1 (MAFFT + Masking + ${state.knobsB.tree_method})...`;

  try {
    const res = await fetch("/api/sim/run", {
      method: "POST",
      headers: { "Content-Type": "application/json" },
      body: JSON.stringify({
        accession: state.accession,
        min_coverage: state.knobsB.min_coverage,
        min_identity: state.knobsB.min_identity,
        max_identity: state.knobsB.max_identity,
        tree_method: state.knobsB.tree_method,
        cap_strategy: document.getElementById("capStrategySelect")?.value || "cluster",
        max_pairwise_id: parseFloat(document.getElementById("maxPairwiseIdSelect")?.value || "0.90"),
        run_phace: runPhace,
        asr_model: asrModel,
      }),
    });
    const meta = await res.json();
    if (meta.error) throw new Error(meta.error);

    statusEl.textContent = `✅ Completed ${meta.run_id} (Stage 1: ${meta.elapsed_sec ?? 0}s${
      meta.phace_elapsed_sec ? `, PHACE: ${meta.phace_elapsed_sec}s` : ""
    })`;

    const runsRes = await fetch(`/api/sim/runs?accession=${encodeURIComponent(state.accession)}`);
    state.runs = await runsRes.json();
    state.runBId = meta.run_id;
    syncRunSelectors();
    await Promise.all([refreshPreview(), refreshComparison(), refreshStages25()]);
  } catch (err) {
    statusEl.textContent = `❌ Error: ${err.message}`;
  } finally {
    btn1.disabled = false;
    btn2.disabled = false;
  }
}

async function computePhaceForRun(runId) {
  const asrModel = document.getElementById("asrModelSelect")?.value || "LG+G4";
  const statusEl = document.getElementById("runStatusText");
  statusEl.textContent = `⏳ Running Stage 2 PHACE (${asrModel}) for ${runId}...`;
  try {
    const res = await fetch("/api/sim/run_phace", {
      method: "POST",
      headers: { "Content-Type": "application/json" },
      body: JSON.stringify({
        accession: state.accession,
        run_id: runId,
        asr_model: asrModel,
      }),
    });
    const out = await res.json();
    if (out.error) throw new Error(out.error);
    statusEl.textContent = `✅ PHACE completed for ${runId} in ${out.elapsed_sec}s`;
    const runsRes = await fetch(`/api/sim/runs?accession=${encodeURIComponent(state.accession)}`);
    state.runs = await runsRes.json();
    syncRunSelectors();
    await refreshStages25();
  } catch (err) {
    statusEl.textContent = `❌ Error: ${err.message}`;
  }
}

let compareAbort = null;
async function refreshComparison() {
  if (compareAbort) compareAbort.abort();
  compareAbort = new AbortController();
  const q = new URLSearchParams({
    accession: state.accession,
    run_a: state.runAId,
    run_b: state.runBId,
    seed_b: state.seedB || "",
  });
  try {
    const res = await fetch(`/api/sim/compare?${q.toString()}`, { signal: compareAbort.signal });
    state.compareData = await res.json();
    syncRunBSeedSelector();
    renderSelectedBanner();
    renderSection2();
    renderSection3();
    if (state.homologViewMode === "umap" || state.homologViewMode === "pca") {
      loadUmapData();
    } else {
      state.umapData = null;
    }
  } catch (err) {
    if (err.name !== "AbortError") throw err;
  }
}

let stages25Abort = null;
async function refreshStages25() {
  if (stages25Abort) stages25Abort.abort();
  stages25Abort = new AbortController();
  const q = new URLSearchParams({
    accession: state.accession,
    run_a: state.runAId,
    run_b: state.runBId,
    pdb_id: state.pdbId,
    seed_b: state.seedB || "",
  });
  const afBtn = document.getElementById("btnAlphafoldToggle");
  if (afBtn && state.pdbId === "ALPHAFOLD") {
    afBtn.textContent = "🧬 Loading AF...";
    afBtn.disabled = true;
  }
  let res;
  try {
    res = await fetch(`/api/sim/compare_stages2_5?${q.toString()}`, { signal: stages25Abort.signal });
    const data = await res.json();
    if (!res.ok || data.error) {
      alert(data.error || `Failed to load structure (${res.status})`);
      if (state.pdbId === "ALPHAFOLD") {
        state.pdbId = state.lastExpPdb || "";
      }
      return;
    }
    state.stages25Data = data;
  } catch (err) {
    if (err.name === "AbortError") return;
    throw err;
  } finally {
    if (afBtn) {
      afBtn.disabled = false;
    }
  }

  // Populate PDB dropdown from structure candidates (including AlphaFold DB)
  const cands = (state.stages25Data?.stage3_structure?.candidates || []).filter(
    (c) => (c.status === "passed" && c.has_rdata) || c.is_alphafold
  );
  const chosenPdb = state.stages25Data?.stage3_structure?.chosen_pdb || "";
  if (chosenPdb && chosenPdb !== "ALPHAFOLD") {
    state.lastExpPdb = chosenPdb;
  }
  if (afBtn) {
    const isAf = chosenPdb === "ALPHAFOLD";
    afBtn.classList.toggle("active", isAf);
    afBtn.style.background = isAf ? "rgba(34, 211, 238, 0.22)" : "";
    afBtn.textContent = isAf ? "🧬 AlphaFold (Active)" : "🧬 AlphaFold";
  }
  const pdbSel = document.getElementById("pdbSelect");
  if (pdbSel && cands.length > 0) {
    pdbSel.innerHTML = cands
      .map((c) => {
        if (c.is_alphafold) {
          const info = c.cached
            ? `cov ${(c.coverage * 100).toFixed(0)}%, pLDDT ${c.resolution}`
            : "fetch on demand";
          return `<option value="ALPHAFOLD" ${chosenPdb === "ALPHAFOLD" ? "selected" : ""}>🧬 ALPHAFOLD (${info})</option>`;
        }
        return `<option value="${c.pdb_id}" ${c.pdb_id === chosenPdb ? "selected" : ""}>
            ${c.pdb_id}:${c.chain} (cov ${(c.coverage * 100).toFixed(0)}%, ${c.resolution}Å)
          </option>`;
      })
      .join("");
  }

  // Pick top-ranked pair in Run B as default inspected pair
  const topB = state.stages25Data?.stage4_5_eval?.top_l5_b;
  if (topB && topB.length > 0) {
    state.selectedPair = [topB[0].pos1, topB[0].pos2];
  }

  renderStage2_1();
  renderStage2_2();
  renderStage3Struct();
  renderStage4_5Eval();
  loadSeedEffectsTable();

  if (
    state.stages25Data?.stage2_2_wccc?.available_a &&
    state.stages25Data?.stage2_2_wccc?.available_b
  ) {
    await loadPairWcccInspector(state.selectedPair[0], state.selectedPair[1]);
  }
}

// ============================================================================
// SECTION 1.1: HOMOLOG SELECTION PHASE SPACE
// ============================================================================
function renderSection1() {
  const d = state.previewData;
  if (!d) return;

  const kpiEl = document.getElementById("sec1Kpis");
  kpiEl.innerHTML = `
    <div class="kpi-card">
      <div class="kpi-label">Run A Selected</div>
      <div class="kpi-value">${d.summary_a.selected_count} <span style="font-size:12px;color:var(--muted);">/ ${d.summary_a.qualifying_unique} pass</span></div>
      <div class="kpi-sub">Mean ID: ${(d.summary_a.mean_identity * 100).toFixed(1)}% | Cov: ${(d.summary_a.mean_coverage * 100).toFixed(1)}%</div>
    </div>
    <div class="kpi-card">
      <div class="kpi-label">Candidate B Selected</div>
      <div class="kpi-value" style="color:var(--green);">${d.summary_b.selected_count} <span style="font-size:12px;color:var(--muted);">/ ${d.summary_b.qualifying_unique} pass</span></div>
      <div class="kpi-sub">Mean ID: ${(d.summary_b.mean_identity * 100).toFixed(1)}% | Cov: ${(d.summary_b.mean_coverage * 100).toFixed(1)}%</div>
    </div>
    <div class="kpi-card">
      <div class="kpi-label">Shared Homologs (A ∩ B)</div>
      <div class="kpi-value" style="color:var(--blue);">${d.diff.shared_count}</div>
      <div class="kpi-sub">Jaccard Similarity: ${(d.diff.jaccard * 100).toFixed(1)}%</div>
    </div>
    <div class="kpi-card">
      <div class="kpi-label">Added in B (B \\ A)</div>
      <div class="kpi-value" style="color:var(--green);">+${d.diff.added_count}</div>
      <div class="kpi-sub">${d.diff.added_by_threshold} by threshold, ${d.diff.added_by_cap_shift} by 999-cap rank</div>
    </div>
    <div class="kpi-card">
      <div class="kpi-label">Dropped from A (A \\ B)</div>
      <div class="kpi-value" style="color:var(--orange);">-${d.diff.dropped_count}</div>
      <div class="kpi-sub">${d.diff.dropped_by_threshold} by threshold, ${d.diff.dropped_by_cap_shift} displaced by 999-cap</div>
    </div>
  `;

  drawHitScatter();
}

function drawHitScatter() {
  if (state.homologViewMode === "umap" || state.homologViewMode === "pca") {
    drawUmapCanvas();
    return;
  }
  const d = state.previewData;
  const canvas = document.getElementById("hitScatterCanvas");
  if (!d || !canvas) return;

  const dpr = window.devicePixelRatio || 1;
  const rect = canvas.getBoundingClientRect();
  const W = Math.max(480, rect.width || 720);
  const H = 370;
  canvas.width = W * dpr;
  canvas.height = H * dpr;
  canvas.style.height = `${H}px`;

  const ctx = canvas.getContext("2d");
  ctx.scale(dpr, dpr);
  ctx.clearRect(0, 0, W, H);

  const pad = { l: 52, r: 20, t: 18, b: 38 };
  const pw = W - pad.l - pad.r;
  const ph = H - pad.t - pad.b;

  const xOf = (cov) => pad.l + Math.max(0, Math.min(1, cov)) * pw;
  const yOf = (id) => pad.t + (1 - Math.max(0, Math.min(1, id))) * ph;

  ctx.strokeStyle = "rgba(148, 163, 184, 0.12)";
  ctx.lineWidth = 1;
  ctx.font = "10px JetBrains Mono, monospace";
  ctx.fillStyle = "#94a3b8";

  for (let v = 0; v <= 1.001; v += 0.2) {
    const x = xOf(v);
    ctx.beginPath();
    ctx.moveTo(x, pad.t);
    ctx.lineTo(x, pad.t + ph);
    ctx.stroke();
    ctx.fillText(`${Math.round(v * 100)}%`, x - 12, H - 18);

    const y = yOf(v);
    ctx.beginPath();
    ctx.moveTo(pad.l, y);
    ctx.lineTo(pad.l + pw, y);
    ctx.stroke();
    ctx.fillText(`${Math.round(v * 100)}%`, 12, y + 3);
  }

  ctx.fillStyle = "#cbd5e1";
  ctx.fillText("Query Coverage (q_end - q_start + 1) / L →", pad.l + pw / 2 - 110, H - 4);
  ctx.save();
  ctx.translate(11, pad.t + ph / 2 + 50);
  ctx.rotate(-Math.PI / 2);
  ctx.fillText("Sequence Identity →", 0, 0);
  ctx.restore();

  const pa = d.params_a;
  ctx.save();
  ctx.strokeStyle = "rgba(56, 189, 248, 0.85)";
  ctx.lineWidth = 1.5;
  ctx.setLineDash([5, 4]);
  const ax1 = xOf(pa.min_coverage);
  const ay1 = yOf(pa.max_identity);
  ctx.strokeRect(ax1, ay1, xOf(1.0) - ax1, yOf(pa.min_identity) - ay1);
  ctx.restore();

  const pb = d.params_b;
  ctx.save();
  ctx.strokeStyle = "#22c55e";
  ctx.fillStyle = "rgba(34, 197, 94, 0.05)";
  ctx.lineWidth = 2;
  const bx1 = xOf(pb.min_coverage);
  const by1 = yOf(pb.max_identity);
  const bw = xOf(1.0) - bx1;
  const bh = yOf(pb.min_identity) - by1;
  ctx.fillRect(bx1, by1, bw, bh);
  ctx.strokeRect(bx1, by1, bw, bh);
  ctx.restore();

  const order = { excluded: 0, shared: 1, dropped: 2, added: 3 };
  const sortedHits = [...d.hits].sort((a, b) => (order[a.status] ?? 0) - (order[b.status] ?? 0));

  const hitCoords = [];
  for (const h of sortedHits) {
    const cx = xOf(h.coverage);
    const cy = yOf(h.identity);
    const isSel = h.sha256 === state.selectedSha;
    const r = isSel ? 6 : h.status === "excluded" ? 2.0 : 3.2;

    ctx.beginPath();
    ctx.arc(cx, cy, r, 0, Math.PI * 2);
    ctx.fillStyle = isSel ? COLORS.query : COLORS[h.status] || COLORS.shared;
    ctx.fill();
    if (isSel) {
      ctx.lineWidth = 2;
      ctx.strokeStyle = "#ffffff";
      ctx.stroke();
    }
    hitCoords.push({ cx, cy, h });
  }

  canvas.onmousemove = (evt) => {
    const r = canvas.getBoundingClientRect();
    const mx = evt.clientX - r.left;
    const my = evt.clientY - r.top;
    let best = null;
    let bestD2 = 64;
    for (let i = hitCoords.length - 1; i >= 0; i--) {
      const pt = hitCoords[i];
      const d2 = (pt.cx - mx) ** 2 + (pt.cy - my) ** 2;
      if (d2 < bestD2) {
        bestD2 = d2;
        best = pt.h;
      }
    }
    if (best) {
      const reasonText = best.reason
        ? `<div style="color:#facc15;margin-top:3px;">Reason: ${best.reason.replace("_", " ")}</div>`
        : "";
      showTooltip(
        evt,
        `<div><strong>${best.target}</strong> <span class="status-pill status-${best.status}">${best.status.toUpperCase()}</span></div>
         <div>Source: ${best.source} | Len: ${best.seq_length} aa</div>
         <div>Identity: <b>${(best.identity * 100).toFixed(1)}%</b> | Coverage: <b>${(best.coverage * 100).toFixed(1)}%</b></div>
         <div>E-value: ${best.evalue} | Rank A: ${best.rank_a ?? "—"} | Rank B: ${best.rank_b ?? "—"}</div>
         ${reasonText}`
      );
    } else {
      hideTooltip();
    }
  };
  canvas.onmouseleave = hideTooltip;
  canvas.onclick = (evt) => {
    const r = canvas.getBoundingClientRect();
    const mx = evt.clientX - r.left;
    const my = evt.clientY - r.top;
    for (let i = hitCoords.length - 1; i >= 0; i--) {
      const pt = hitCoords[i];
      if ((pt.cx - mx) ** 2 + (pt.cy - my) ** 2 < 64) {
        selectEntitySha(pt.h.sha256);
        return;
      }
    }
  };
}

// ============================================================================
// STAGE 1.1 UMAP SEQUENCE MANIFOLD & NEFF CLUSTER VISUALIZER
// ============================================================================
function setHomologViewMode(mode) {
  state.homologViewMode = mode;
  const gateBtn = document.getElementById("viewGateBtn");
  const umapBtn = document.getElementById("viewUmapBtn");
  const pcaBtn = document.getElementById("viewPcaBtn");
  const titleEl = document.getElementById("homologCanvasTitle");
  const subEl = document.getElementById("homologCanvasSubtitle");
  const tbEl = document.getElementById("umapToolbarControls");
  const kpiEl = document.getElementById("umapKpiBar");

  if (gateBtn) {
    gateBtn.style.background = mode === "gate" ? "var(--blue)" : "transparent";
    gateBtn.style.color = mode === "gate" ? "#ffffff" : "var(--text)";
  }
  if (umapBtn) {
    umapBtn.style.background = mode === "umap" ? "var(--purple)" : "transparent";
    umapBtn.style.color = mode === "umap" ? "#ffffff" : "var(--text)";
  }
  if (pcaBtn) {
    pcaBtn.style.background = mode === "pca" ? "var(--cyan)" : "transparent";
    pcaBtn.style.color = mode === "pca" ? "#000000" : "var(--text)";
    pcaBtn.style.fontWeight = mode === "pca" ? "700" : "400";
  }

  if (mode === "gate") {
    if (titleEl) titleEl.textContent = "2D Selection Gate: Query Coverage vs. Sequence Identity";
    if (subEl) subEl.textContent = "Dashed Cyan = Run A Gate | Solid Green = Candidate B Gate | Click any dot to trace";
    if (tbEl) tbEl.style.display = "none";
    if (kpiEl) kpiEl.style.display = "none";
    drawHitScatter();
  } else if (mode === "pca") {
    if (titleEl) titleEl.textContent = "2D PCA of Chosen MSA Sequences (Principal Coordinates of Evolutionary Space)";
    if (subEl) subEl.textContent = "Linear projection onto orthogonal axes of maximum variance | Distances reflect global evolutionary divergence";
    if (tbEl) tbEl.style.display = "inline-flex";
    if (kpiEl) kpiEl.style.display = "flex";

    if ((!state.umapData && !state.umapLoading) || state.runBId === "candidate") {
      loadUmapData(false);
    } else {
      updateUmapKpiBar();
      drawUmapCanvas();
    }
  } else {
    // mode === "umap"
    if (titleEl) titleEl.textContent = "2D UMAP of Chosen MSA Sequences (Used in MAFFT & Tree, θ=0.80)";
    if (subEl) subEl.textContent = "Each dot is an aligned sequence in the MSA | Clumps = Redundant duplicate sequences | Gold Diamond = Query";
    if (tbEl) tbEl.style.display = "inline-flex";
    if (kpiEl) kpiEl.style.display = "flex";

    if ((!state.umapData && !state.umapLoading) || state.runBId === "candidate") {
      loadUmapData(false);
    } else {
      updateUmapKpiBar();
      drawUmapCanvas();
    }
  }
}

function setUmapColor(mode) {
  state.umapColorMode = mode;
  drawUmapCanvas();
}

function setUmapMsaFilter(mode) {
  state.umapMsaFilter = mode;
  updateUmapKpiBar();
  drawUmapCanvas();
}

async function reloadUmapData(force = true) {
  await loadUmapData(force);
}

async function loadUmapData(force = false) {
  state.umapLoading = true;
  drawUmapCanvas();
  try {
    const q = new URLSearchParams({
      accession: state.accession,
      run_a: state.runAId,
      run_b: state.runBId,
      theta: "0.80",
      force: force ? "1" : "0",
    });
    if (state.runBId === "candidate") {
      q.set("cov_b", state.knobsB.min_coverage);
      q.set("min_id_b", state.knobsB.min_identity);
      q.set("max_id_b", state.knobsB.max_identity);
      q.set("cap_strategy_b", document.getElementById("capStrategySelect")?.value || "cluster");
      q.set("max_pairwise_id_b", document.getElementById("maxPairwiseIdSelect")?.value || "0.90");
    }
    const res = await fetch(`/api/sim/umap?${q.toString()}`);
    if (!res.ok) throw new Error(`HTTP ${res.status}`);
    state.umapData = await res.json();
    updateUmapKpiBar();
  } catch (err) {
    console.error("Failed to load UMAP/PCA data:", err);
  } finally {
    state.umapLoading = false;
    drawUmapCanvas();
  }
}

function updateUmapKpiBar() {
  const d = state.umapData;
  const bar = document.getElementById("umapKpiBar");
  if (!d || !bar) return;

  const isPca = (state.homologViewMode === "pca");
  const mode = state.umapMsaFilter || "run_b";
  const isDiffRun = d.run_b_id !== d.run_a_id;
  const dNeff = d.delta_neff || 0;
  const dColor = dNeff >= 0 ? "var(--green)" : "var(--orange)";
  const pcaStr = (isPca && d.pca_variance_ratio)
    ? ` | PCA Variance: <b style="color:var(--cyan);">${(d.pca_variance_ratio[0] + d.pca_variance_ratio[1]).toFixed(1)}%</b> (PC1: <b>${d.pca_variance_ratio[0]}%</b>, PC2: <b>${d.pca_variance_ratio[1]}%</b>)`
    : "";

  if (mode === "run_b") {
    const seqsB = d.points.filter((p) => p.in_b || p.status === "query");
    const countB = seqsB.length;
    const neffB = d.neff_b;
    const wastedB = Math.max(0, countB - neffB);
    const wastedPct = countB > 0 ? ((wastedB / countB) * 100).toFixed(1) : "0.0";
    bar.innerHTML = `
      <span>Run B Chosen MSA: <b>${countB} seqs</b> | N<sub>eff</sub>: <b style="color:var(--cyan);">${neffB}</b> (N<sub>eff</sub>/L: <b>${(neffB / Math.max(1, d.query_length)).toFixed(3)}</b>) | Redundant Duplicate Slots: <b style="color:var(--orange);">${wastedB.toFixed(0)} (${wastedPct}%)</b>${pcaStr}</span>
      <span>Clusters Covered: <b style="color:var(--green);">${d.clusters_covered_b} / ${d.total_clusters}</b> clusters (Largest island: <b>${d.largest_cluster_size}</b> seqs)</span>
      ${isDiffRun ? `<span>vs Run A: <b>${d.neff_a}</b> N<sub>eff</sub> [<b style="color:${dColor};">ΔN<sub>eff</sub>: ${dNeff >= 0 ? '+' : ''}${dNeff}</b>]</span>` : ''}
    `;
  } else if (mode === "run_a") {
    const seqsA = d.points.filter((p) => p.in_a || p.status === "query");
    const countA = seqsA.length;
    const neffA = d.neff_a;
    const wastedA = Math.max(0, countA - neffA);
    const wastedPct = countA > 0 ? ((wastedA / countA) * 100).toFixed(1) : "0.0";
    bar.innerHTML = `
      <span>Run A Chosen MSA: <b>${countA} seqs</b> | N<sub>eff</sub>: <b style="color:var(--cyan);">${neffA}</b> (N<sub>eff</sub>/L: <b>${(neffA / Math.max(1, d.query_length)).toFixed(3)}</b>) | Redundant Duplicate Slots: <b style="color:var(--orange);">${wastedA.toFixed(0)} (${wastedPct}%)</b>${pcaStr}</span>
      <span>Clusters Covered: <b style="color:var(--green);">${d.clusters_covered_a} / ${d.total_clusters}</b> clusters (Largest island: <b>${d.largest_cluster_size}</b> seqs)</span>
    `;
  } else {
    bar.innerHTML = `
      <span>Union of Both MSAs: <b>${d.total_sequences} seqs</b> | Total Clusters: <b style="color:var(--green);">${d.total_clusters}</b>${pcaStr}</span>
      <span>Run A: <b>${d.neff_a}</b> N<sub>eff</sub> (${d.clusters_covered_a} clusters) vs Run B: <b>${d.neff_b}</b> N<sub>eff</sub> (${d.clusters_covered_b} clusters) [<b style="color:${dColor};">ΔN<sub>eff</sub>: ${dNeff >= 0 ? '+' : ''}${dNeff}</b>]</span>
    `;
  }
}

function getUmapPointColor(pt, mode) {
  if (pt.status === "query") return "#ffd700"; // Gold

  if (mode === "neff_weight") {
    // Continuous redundancy color based on local cluster size
    // Size 1 (singleton, weight 1.0) -> Royal Sky Blue rgb(56, 189, 248)
    // Size 3-5 (weight 0.2-0.33) -> Emerald Green rgb(34, 197, 94)
    // Size 8-15 (weight 0.07-0.12) -> Yellow rgb(234, 179, 8)
    // Size 25-50 -> Orange rgb(249, 115, 22)
    // Size >= 60+ (giant redundant clump, weight <= 0.016) -> Crimson Red rgb(239, 68, 68)
    const sz = Math.max(1, pt.cluster_size || 1);
    const t = Math.min(1.0, Math.max(0.0, Math.log10(sz) / Math.log10(50)));
    if (t < 0.25) {
      const f = t / 0.25;
      return `rgb(${Math.round(56 + f * (34 - 56))}, ${Math.round(189 + f * (197 - 189))}, ${Math.round(248 + f * (94 - 248))})`;
    } else if (t < 0.6) {
      const f = (t - 0.25) / 0.35;
      return `rgb(${Math.round(34 + f * (234 - 34))}, ${Math.round(197 + f * (179 - 197))}, ${Math.round(94 + f * (8 - 94))})`;
    } else {
      const f = (t - 0.6) / 0.4;
      return `rgb(${Math.round(234 + f * (239 - 234))}, ${Math.round(179 + f * (68 - 179))}, ${Math.round(8 + f * (68 - 8))})`;
    }
  } else if (mode === "cluster") {
    if (pt.cluster_size === 1) return "rgba(148, 163, 184, 0.45)"; // Singletons = subtle slate
    const hue = Math.round(((pt.cluster_id || 0) * 137.508) % 360);
    return `hsl(${hue}, 80%, 58%)`;
  } else {
    // Run status mode
    if (pt.status === "shared") return "#38bdf8"; // Cyan
    if (pt.status === "added") return "#22c55e";  // Bright Green
    if (pt.status === "dropped") return "#f97316"; // Orange
    return "rgba(100, 116, 139, 0.35)"; // Excluded
  }
}

function drawUmapCanvas() {
  const canvas = document.getElementById("hitScatterCanvas");
  if (!canvas) return;

  const dpr = window.devicePixelRatio || 1;
  const rect = canvas.getBoundingClientRect();
  const W = Math.max(480, rect.width || 720);
  const H = 370;
  canvas.width = W * dpr;
  canvas.height = H * dpr;
  canvas.style.height = `${H}px`;

  const ctx = canvas.getContext("2d");
  ctx.scale(dpr, dpr);
  ctx.clearRect(0, 0, W, H);

  // Background gradient
  const bgGrad = ctx.createLinearGradient(0, 0, 0, H);
  bgGrad.addColorStop(0, "rgba(15, 23, 42, 0.85)");
  bgGrad.addColorStop(1, "rgba(9, 13, 22, 0.95)");
  ctx.fillStyle = bgGrad;
  ctx.fillRect(0, 0, W, H);

  const isPca = (state.homologViewMode === "pca");
  if (state.umapLoading) {
    ctx.fillStyle = isPca ? "var(--cyan)" : "#38bdf8";
    ctx.font = "13px JetBrains Mono, monospace";
    ctx.textAlign = "center";
    ctx.fillText(isPca ? "⚡ Computing / Loading 2D PCA Sequence Space (Eigenvalues & Neff)..." : "⚡ Computing / Loading UMAP Sequence Manifold (Neff clusters, θ=0.80)...", W / 2, H / 2);
    ctx.fillStyle = "#94a3b8";
    ctx.font = "11px Inter, sans-serif";
    ctx.fillText("Calculating exact non-gap pairwise similarity matrix & connected components", W / 2, H / 2 + 22);
    ctx.textAlign = "left";
    return;
  }

  const d = state.umapData;
  if (!d || !d.points || d.points.length === 0) {
    ctx.fillStyle = "#94a3b8";
    ctx.font = "12px JetBrains Mono, monospace";
    ctx.textAlign = "center";
    ctx.fillText(isPca ? "No PCA projection loaded. Click ↺ Recompute to generate." : "No UMAP embedding loaded. Click ↺ Recompute to generate manifold.", W / 2, H / 2);
    ctx.textAlign = "left";
    return;
  }

  const pad = { l: 45, r: 25, t: 25, b: 35 };
  const pw = W - pad.l - pad.r;
  const ph = H - pad.t - pad.b;

  const xOf = (nx) => pad.l + Math.max(0, Math.min(1, nx)) * pw;
  const yOf = (ny) => pad.t + (1 - Math.max(0, Math.min(1, ny))) * ph;

  // Grid lines
  ctx.strokeStyle = "rgba(148, 163, 184, 0.08)";
  ctx.lineWidth = 1;
  ctx.font = "10px JetBrains Mono, monospace";
  ctx.fillStyle = "rgba(148, 163, 184, 0.4)";

  for (let v = 0.2; v <= 0.801; v += 0.2) {
    const gx = xOf(v);
    ctx.beginPath();
    ctx.moveTo(gx, pad.t);
    ctx.lineTo(gx, pad.t + ph);
    ctx.stroke();

    const gy = yOf(v);
    ctx.beginPath();
    ctx.moveTo(pad.l, gy);
    ctx.lineTo(pad.l + pw, gy);
    ctx.stroke();
  }

  // Axes labels
  ctx.fillStyle = "#64748b";
  ctx.font = "10px JetBrains Mono, monospace";
  if (isPca) {
    const pc1Var = d.pca_variance_ratio ? `${d.pca_variance_ratio[0]}%` : "";
    const pc2Var = d.pca_variance_ratio ? `${d.pca_variance_ratio[1]}%` : "";
    ctx.fillText(`PC1 (Principal Coordinate 1) → ${pc1Var ? `[${pc1Var} Variance]` : ""}`, pad.l + pw / 2 - 120, H - 10);
    ctx.save();
    ctx.translate(14, pad.t + ph / 2 + 50);
    ctx.rotate(-Math.PI / 2);
    ctx.fillText(`PC2 (Principal Coordinate 2) → ${pc2Var ? `[${pc2Var} Variance]` : ""}`, 0, 0);
    ctx.restore();
  } else {
    ctx.fillText("UMAP Dimension 1 → (Sequence Manifold Embedding)", pad.l + pw / 2 - 130, H - 10);
    ctx.save();
    ctx.translate(14, pad.t + ph / 2 + 50);
    ctx.rotate(-Math.PI / 2);
    ctx.fillText("UMAP Dimension 2 →", 0, 0);
    ctx.restore();
  }

  const colorMode = state.umapColorMode || "status";
  const filterMode = state.umapMsaFilter || "run_b";
  const points = d.points;
  const hitCoords = [];
  let queryPt = null;
  let selectedPt = null;

  // Render normal points
  for (const pt of points) {
    if (filterMode === "run_b" && !pt.in_b && pt.status !== "query") continue;
    if (filterMode === "run_a" && !pt.in_a && pt.status !== "query") continue;

    const nx = isPca ? (pt.x_pca ?? pt.x) : (pt.x_umap ?? pt.x);
    const ny = isPca ? (pt.y_pca ?? pt.y) : (pt.y_umap ?? pt.y);
    const cx = xOf(nx);
    const cy = yOf(ny);
    const isSel = (pt.full_sha === state.selectedSha || pt.sha256 === state.selectedSha);

    if (pt.status === "query") {
      queryPt = { cx, cy, pt };
      continue;
    }
    if (isSel) {
      selectedPt = { cx, cy, pt };
      continue;
    }

    const r = pt.cluster_size > 1 ? 3.0 : 2.4;
    ctx.beginPath();
    ctx.arc(cx, cy, r, 0, Math.PI * 2);
    ctx.fillStyle = getUmapPointColor(pt, colorMode);
    ctx.fill();

    hitCoords.push({ cx, cy, pt });
  }

  // Render selected point if any
  if (selectedPt) {
    const { cx, cy, pt } = selectedPt;
    ctx.beginPath();
    ctx.arc(cx, cy, 6.5, 0, Math.PI * 2);
    ctx.fillStyle = getUmapPointColor(pt, colorMode);
    ctx.fill();
    ctx.lineWidth = 2.5;
    ctx.strokeStyle = "#ffffff";
    ctx.stroke();

    ctx.fillStyle = "#ffffff";
    ctx.font = "bold 10px JetBrains Mono, monospace";
    ctx.fillText(`● Selected: ${pt.target}`, cx + 9, cy + 3);
    hitCoords.push(selectedPt);
  }

  // Render Query point on top (Golden Diamond)
  if (queryPt) {
    const { cx, cy, pt } = queryPt;
    ctx.save();
    ctx.translate(cx, cy);

    // Glowing halo
    ctx.beginPath();
    ctx.arc(0, 0, 11, 0, Math.PI * 2);
    ctx.fillStyle = "rgba(250, 204, 21, 0.22)";
    ctx.fill();

    // Diamond
    ctx.beginPath();
    ctx.moveTo(0, -8);
    ctx.lineTo(7, 0);
    ctx.lineTo(0, 8);
    ctx.lineTo(-7, 0);
    ctx.closePath();
    ctx.fillStyle = "#facc15";
    ctx.fill();
    ctx.lineWidth = 1.8;
    ctx.strokeStyle = "#ffffff";
    ctx.stroke();
    ctx.restore();

    ctx.fillStyle = "#facc15";
    ctx.font = "bold 10px JetBrains Mono, monospace";
    ctx.fillText(`📍 Query (${state.accession})`, cx + 11, cy + 3);

    hitCoords.push(queryPt);
  }

  // Render HUD Legend in bottom-left corner
  drawUmapHudLegend(ctx, colorMode, d);

  // Mouse interaction
  canvas.onmousemove = (evt) => {
    const r = canvas.getBoundingClientRect();
    const mx = evt.clientX - r.left;
    const my = evt.clientY - r.top;
    let best = null;
    let bestD2 = 64;

    for (let i = hitCoords.length - 1; i >= 0; i--) {
      const hc = hitCoords[i];
      const d2 = (hc.cx - mx) ** 2 + (hc.cy - my) ** 2;
      if (d2 < bestD2) {
        bestD2 = d2;
        best = hc.pt;
      }
    }

    if (best) {
      const reasonText = best.status === "added" ? '<div style="color:var(--green);font-size:11px;">Added in Run B</div>'
        : best.status === "dropped" ? '<div style="color:var(--orange);font-size:11px;">Dropped from Run A (Displaced by Cap)</div>'
        : best.status === "query" ? '<div style="color:var(--gold);font-weight:700;">Reference Query Sequence</div>'
        : '<div style="color:var(--blue);font-size:11px;">Shared across Run A & B</div>';

      const coordStr = isPca
        ? `<div>PC1: <b>${(((best.x_pca ?? best.x) - 0.05) / 0.90 * 100).toFixed(1)}%</b> | PC2: <b>${(((best.y_pca ?? best.y) - 0.05) / 0.90 * 100).toFixed(1)}%</b></div>`
        : `<div>UMAP-1: <b>${((best.x_umap ?? best.x) * 100).toFixed(1)}%</b> | UMAP-2: <b>${((best.y_umap ?? best.y) * 100).toFixed(1)}%</b></div>`;

      showTooltip(
        evt,
        `<div><strong>${best.target}</strong> <span class="status-pill status-${best.status}">${best.status.toUpperCase()}</span></div>
         <div>Source: <b>${best.source}</b> | E-value: ${best.evalue || "0.0"}</div>
         <div>Identity to Query: <b>${(best.identity * 100).toFixed(1)}%</b> | Coverage: <b>${(best.coverage * 100).toFixed(1)}%</b></div>
         ${coordStr}
         <div style="margin-top:5px;padding-top:4px;border-top:1px solid rgba(255,255,255,0.12);">
           <span style="color:var(--cyan);font-weight:700;font-size:12px;">N<sub>eff</sub> Weight: ${best.neff_weight.toFixed(4)}</span>
           <span style="color:#94a3b8;font-size:11px;">(Cluster #${best.cluster_id}: <b>${best.cluster_size}</b> ${best.cluster_size === 1 ? 'singleton' : 'seqs with ≥80% ID'})</span>
         </div>
         ${best.in_a != null ? `<div style="font-size:10px;color:#94a3b8;margin-top:3px;">Present in Run A: <b>${best.in_a ? 'Yes' : 'No'}</b> | In Run B: <b>${best.in_b ? 'Yes' : 'No'}</b></div>` : ''}
         ${reasonText}`
      );
    } else {
      hideTooltip();
    }
  };

  canvas.onmouseleave = hideTooltip;

  canvas.onclick = (evt) => {
    const r = canvas.getBoundingClientRect();
    const mx = evt.clientX - r.left;
    const my = evt.clientY - r.top;
    for (let i = hitCoords.length - 1; i >= 0; i--) {
      const hc = hitCoords[i];
      if ((hc.cx - mx) ** 2 + (hc.cy - my) ** 2 < 64) {
        selectEntitySha(hc.pt.full_sha || hc.pt.sha256);
        return;
      }
    }
  };
}

function drawUmapHudLegend(ctx, colorMode, d) {
  const lx = 50;
  const ly = 32;

  ctx.save();
  ctx.fillStyle = "rgba(15, 23, 42, 0.88)";
  ctx.strokeStyle = "rgba(148, 163, 184, 0.25)";
  ctx.lineWidth = 1;

  if (colorMode === "neff_weight") {
    // Gradient bar
    const lw = 220;
    const lh = 44;
    ctx.fillRect(lx, ly, lw, lh);
    ctx.strokeRect(lx, ly, lw, lh);

    ctx.fillStyle = "#94a3b8";
    ctx.font = "10px JetBrains Mono, monospace";
    ctx.fillText("Neff Redundancy (Island Size):", lx + 8, ly + 14);

    const grad = ctx.createLinearGradient(lx + 8, 0, lx + lw - 16, 0);
    grad.addColorStop(0, "rgb(56, 189, 248)"); // Sky blue (size 1)
    grad.addColorStop(0.35, "rgb(34, 197, 94)"); // Green (size 3)
    grad.addColorStop(0.65, "rgb(234, 179, 8)"); // Yellow (size 10)
    grad.addColorStop(1, "rgb(239, 68, 68)");   // Red (size >= 50)

    ctx.fillStyle = grad;
    ctx.fillRect(lx + 8, ly + 20, lw - 16, 8);

    ctx.fillStyle = "#cbd5e1";
    ctx.font = "9px JetBrains Mono, monospace";
    ctx.fillText("Single (w=1)", lx + 8, ly + 38);
    ctx.fillText("Medium", lx + 90, ly + 38);
    ctx.fillText(`Clump (≤${(1 / Math.max(1, d.largest_cluster_size)).toFixed(3)})`, lx + lw - 75, ly + 38);
  } else if (colorMode === "cluster") {
    const lw = 230;
    const lh = 30;
    ctx.fillRect(lx, ly, lw, lh);
    ctx.strokeRect(lx, ly, lw, lh);

    ctx.font = "10px JetBrains Mono, monospace";
    ctx.fillStyle = "#38bdf8";
    ctx.fillText("●", lx + 8, ly + 18);
    ctx.fillStyle = "#cbd5e1";
    ctx.fillText(`325 Cluster Islands (≥80%)`, lx + 20, ly + 18);

    ctx.fillStyle = "#64748b";
    ctx.fillText("●", lx + 160, ly + 18);
    ctx.fillStyle = "#94a3b8";
    ctx.fillText(`Singletons`, lx + 172, ly + 18);
  } else {
    // Status mode
    const lw = 270;
    const lh = 30;
    ctx.fillRect(lx, ly, lw, lh);
    ctx.strokeRect(lx, ly, lw, lh);

    ctx.font = "10px JetBrains Mono, monospace";
    ctx.fillStyle = "#38bdf8";
    ctx.fillText("●", lx + 8, ly + 18);
    ctx.fillStyle = "#cbd5e1";
    ctx.fillText("Shared", lx + 20, ly + 18);

    ctx.fillStyle = "#22c55e";
    ctx.fillText("●", lx + 75, ly + 18);
    ctx.fillStyle = "#cbd5e1";
    ctx.fillText("+Added", lx + 87, ly + 18);

    ctx.fillStyle = "#f97316";
    ctx.fillText("●", lx + 140, ly + 18);
    ctx.fillStyle = "#cbd5e1";
    ctx.fillText("-Dropped", lx + 152, ly + 18);

    ctx.fillStyle = "#facc15";
    ctx.fillText("◆", lx + 215, ly + 18);
    ctx.fillStyle = "#facc15";
    ctx.fillText("Query", lx + 227, ly + 18);
  }
  ctx.restore();
}


// ============================================================================
// SECTION 1.2: ALIGNMENT & MASKING EFFECT (RUN A vs RUN B)
// ============================================================================
function renderSection2() {
  const c = state.compareData;
  const kpiEl = document.getElementById("sec2Kpis");
  if (!c || c.error || !c.alignment_diff) {
    if (kpiEl) {
      kpiEl.innerHTML = `<div class="kpi-card" style="grid-column: 1 / -1;"><div class="kpi-label">Alignment Comparison</div><div class="kpi-value">${c?.error || "Alignment data not available"}</div></div>`;
    }
    return;
  }
  const ad = c.alignment_diff;
  const isCandidate = Boolean(c.is_candidate_pending || state.runBId === "candidate");
  const candidateBanner = isCandidate ? `
    <div class="kpi-card" style="grid-column: 1 / -1; display:flex; align-items:center; justify-content:space-between; background:rgba(56,189,248,0.08); border-color:var(--blue);">
      <div>
        <div class="kpi-label" style="color:var(--blue); font-weight:700;">✨ Candidate B Knobs Staged (Showing Run A Baseline Reference Alignment)</div>
        <div class="kpi-sub">Adjust knobs in Stage 1.1 above and click <b>"⚡ Run Stage 1 Candidate"</b> to execute MAFFT + Masking for Candidate B.</div>
      </div>
    </div>
  ` : "";

  kpiEl.innerHTML = `
    ${candidateBanner}
    <div class="kpi-card">
      <div class="kpi-label">Untrimmed MAFFT Columns</div>
      <div class="kpi-value">${ad.untrimmed_cols_a} → ${isCandidate ? "Pending" : ad.untrimmed_cols_b}</div>
      <div class="kpi-sub">Trimmed to Query L = ${ad.trimmed_cols}</div>
    </div>
    <div class="kpi-card">
      <div class="kpi-label">Mean Masked Depth (Non-Gap)</div>
      <div class="kpi-value">${(ad.mean_depth_masked_a * 100).toFixed(1)}% → ${isCandidate ? "Pending" : (ad.mean_depth_masked_b * 100).toFixed(1) + "%"}</div>
      <div class="kpi-sub">${isCandidate ? "Run Candidate to compare" : "Δ Depth: " + ((ad.mean_depth_masked_b - ad.mean_depth_masked_a) * 100).toFixed(2) + "%"}</div>
    </div>
    <div class="kpi-card">
      <div class="kpi-label">Shared Seqs MAFFT Shift (A ∩ B)</div>
      <div class="kpi-value" style="color:var(--purple);">${isCandidate ? "Pending execution" : ad.shared_sequences_with_mafft_shift + " / " + ad.shared_homolog_count + " seqs"}</div>
      <div class="kpi-sub">${isCandidate ? "Calculated after MAFFT alignment" : ad.shared_mafft_shifted_cells + " cells (" + ad.shared_mafft_shift_pct + "%) realigned differently"}</div>
    </div>
    <div class="kpi-card">
      <div class="kpi-label">Shared Seqs Masking Flip</div>
      <div class="kpi-value" style="color:var(--orange);">${isCandidate ? "Pending execution" : ad.shared_sequences_with_mask_flip + " seqs (" + ad.shared_mask_flipped_cells + " cells)"}</div>
      <div class="kpi-sub">${isCandidate ? "Calculated after MSA_Masking.R" : "Same MAFFT AA, different MSA_Masking.R decision"}</div>
    </div>
    <div class="kpi-card">
      <div class="kpi-label">Mean Column Entropy (Bits)</div>
      <div class="kpi-value">${ad.mean_entropy_a.toFixed(2)} → ${isCandidate ? "Pending" : ad.mean_entropy_b.toFixed(2)}</div>
      <div class="kpi-sub">${isCandidate ? "Calculated after alignment" : "Mean AA Distribution Shift (TVD): " + (ad.mean_tvd_ab * 100).toFixed(1) + "%"}</div>
    </div>
  `;

  drawAlignmentTracks();
  renderMsaMatrix();
}

function drawAlignmentTracks() {
  const optWrap = document.getElementById("stage12OptionalWrap");
  if (optWrap && optWrap.style.display === "none") return;
  const c = state.compareData;
  const canvas = document.getElementById("msaTracksCanvas");
  if (!c || !canvas) return;

  const cols = c.alignment_diff.columns;
  const L = c.query_length;
  const dpr = window.devicePixelRatio || 1;
  const rect = canvas.getBoundingClientRect();
  const W = Math.max(600, rect.width || 900);
  const H = 280;
  canvas.width = W * dpr;
  canvas.height = H * dpr;
  canvas.style.height = `${H}px`;

  const ctx = canvas.getContext("2d");
  ctx.scale(dpr, dpr);
  ctx.clearRect(0, 0, W, H);

  const padL = 135;
  const padR = 16;
  const pw = W - padL - padR;
  const xOf = (i) => padL + ((i + 0.5) / L) * pw;
  const barW = Math.max(1.5, pw / L);

  const tracks = [
    { title: "1. Non-Gap Depth", sub: "Run A (blue) vs B (green)", top: 8, h: 50, maxVal: 1.0 },
    { title: "2. Shared MAFFT Shift", sub: "% of A∩B shifted at col i", top: 74, h: 50, maxVal: Math.max(0.05, ...cols.shared_mafft_shift, ...cols.shared_mask_flip) },
    { title: "3. Shannon Entropy H_i", sub: "Bits (0..4.3) A vs B", top: 140, h: 50, maxVal: 4.32 },
    { title: "4. AA Dist Shift (TVD)", sub: "0.5 * Σ|p_A - p_B|", top: 206, h: 48, maxVal: Math.max(0.15, ...cols.tvd_ab) },
  ];

  ctx.font = "11px JetBrains Mono, monospace";
  for (const tr of tracks) {
    ctx.fillStyle = "rgba(30, 41, 59, 0.45)";
    ctx.fillRect(padL, tr.top, pw, tr.h);
    ctx.strokeStyle = "rgba(148, 163, 184, 0.2)";
    ctx.strokeRect(padL, tr.top, pw, tr.h);

    ctx.fillStyle = "#e2e8f0";
    ctx.fillText(tr.title, 8, tr.top + 19);
    ctx.fillStyle = "#64748b";
    ctx.font = "10px Inter, sans-serif";
    ctx.fillText(tr.sub, 8, tr.top + 34);
    ctx.font = "11px JetBrains Mono, monospace";
  }

  const drawLine = (arr, tr, color) => {
    ctx.beginPath();
    ctx.strokeStyle = color;
    ctx.lineWidth = 1.6;
    for (let i = 0; i < L; i++) {
      const x = xOf(i);
      const y = tr.top + tr.h - (Math.min(tr.maxVal, arr[i]) / tr.maxVal) * (tr.h - 4) - 2;
      if (i === 0) ctx.moveTo(x, y);
      else ctx.lineTo(x, y);
    }
    ctx.stroke();
  };
  drawLine(cols.depth_masked_a, tracks[0], COLORS.shared);
  drawLine(cols.depth_masked_b, tracks[0], COLORS.added);

  const t2 = tracks[1];
  for (let i = 0; i < L; i++) {
    const x = xOf(i) - barW / 2;
    const sh = (cols.shared_mafft_shift[i] / t2.maxVal) * (t2.h - 4);
    if (sh > 0) {
      ctx.fillStyle = COLORS.mafftShift;
      ctx.fillRect(x, t2.top + t2.h - sh - 2, barW, sh);
    }
    const fh = (cols.shared_mask_flip[i] / t2.maxVal) * (t2.h - 4);
    if (fh > 0) {
      ctx.fillStyle = COLORS.maskFlip;
      ctx.fillRect(x, t2.top + t2.h - sh - fh - 2, barW, fh);
    }
  }

  drawLine(cols.entropy_a, tracks[2], COLORS.shared);
  drawLine(cols.entropy_b, tracks[2], COLORS.added);

  const t4 = tracks[3];
  for (let i = 0; i < L; i++) {
    const x = xOf(i) - barW / 2;
    const h = (cols.tvd_ab[i] / t4.maxVal) * (t4.h - 4);
    ctx.fillStyle = "rgba(56, 189, 248, 0.7)";
    ctx.fillRect(x, t4.top + t4.h - h - 2, barW, h);
  }

  ctx.fillStyle = "#94a3b8";
  ctx.font = "10px JetBrains Mono, monospace";
  const step = L > 400 ? 50 : L > 180 ? 25 : 10;
  for (let pos = 1; pos <= L; pos += step) {
    ctx.fillText(`${pos}`, xOf(pos - 1) - 6, H - 5);
  }

  canvas.onmousemove = (evt) => {
    const r = canvas.getBoundingClientRect();
    const mx = evt.clientX - r.left;
    if (mx < padL || mx > W - padR) {
      hideTooltip();
      return;
    }
    const idx = Math.max(0, Math.min(L - 1, Math.floor(((mx - padL) / pw) * L)));
    const qaa = c.query_sequence[idx] || "?";
    showTooltip(
      evt,
      `<div><strong>Column ${idx + 1} (Query: ${qaa}${idx + 1})</strong></div>
       <div>Masked Depth A → B: <b>${(cols.depth_masked_a[idx] * 100).toFixed(1)}% → ${(cols.depth_masked_b[idx] * 100).toFixed(1)}%</b></div>
       <div style="color:#c084fc;">Shared Homolog MAFFT Shift: <b>${(cols.shared_mafft_shift[idx] * 100).toFixed(2)}%</b></div>
       <div style="color:#fb923c;">Shared Homolog Mask Flip: <b>${(cols.shared_mask_flip[idx] * 100).toFixed(2)}%</b></div>
       <div>Shannon Entropy A → B: <b>${cols.entropy_a[idx].toFixed(2)} → ${cols.entropy_b[idx].toFixed(2)} bits</b> (TVD: ${(cols.tvd_ab[idx] * 100).toFixed(1)}%)</div>`
    );
  };
  canvas.onmouseleave = hideTooltip;
  canvas.onclick = (evt) => {
    const r = canvas.getBoundingClientRect();
    const mx = evt.clientX - r.left;
    if (mx < padL || mx > W - padR) return;
    const idx = Math.max(0, Math.min(L - 1, Math.floor(((mx - padL) / pw) * L)));
    const pos = idx + 1;
    if (evt.shiftKey) {
      selectResiduePair(state.selectedPair[0], pos);
    } else {
      selectResiduePair(pos, state.selectedPair[1] === pos ? Math.min(L, pos + 10) : state.selectedPair[1]);
    }
    state.msaScrollCol = Math.max(0, idx - 18);
    drawMsaMinimap();
    drawMsaVirtualCanvas();
  };
}

// ============================================================================
// VIRTUALIZED 60-FPS FULL ALIGNMENT ENGINE (MINIMAP + VIEWPORT CANVAS)
// ============================================================================
function setMsaFilter(val) {
  state.msaFilter = val;
  state.msaScrollRow = 0;
  renderMsaMatrix();
}

function setMsaSort(val) {
  state.msaSort = val;
  state.msaScrollRow = 0;
  renderMsaMatrix();
}

function setMsaMode(val) {
  state.msaMode = val;
  renderMsaMatrix();
}

function setMsaSearch(val) {
  state.msaSearch = (val || "").trim().toLowerCase();
  state.msaScrollRow = 0;
  renderMsaMatrix();
}

function setMsaColWidth(val) {
  state.msaColWidth = Math.max(6, Math.min(22, parseInt(val, 10) || 14));
  drawMsaMinimap();
  drawMsaVirtualCanvas();
}

function renderMsaMatrix() {
  const c = state.compareData;
  if (!c) return;
  const rows = c.alignment_diff.msa_rows || [];
  const q = state.msaSearch;

  const filtered = rows.filter((r) => {
    if (r.status === "query") return true;
    if (q) {
      const match =
        (r.target || "").toLowerCase().includes(q) ||
        (r.sha || "").toLowerCase().includes(q) ||
        (r.seq_id_a || "").toLowerCase().includes(q) ||
        (r.seq_id_b || "").toLowerCase().includes(q);
      if (!match) return false;
    }
    if (state.msaFilter === "shifted") {
      return r.status === "shared" && (r.mafft_diffs > 0 || r.mask_flips > 0 || (r.msa1_flips || 0) > 0);
    }
    if (state.msaFilter === "shared") return r.status === "shared";
    if (state.msaFilter === "added") return r.status === "added";
    if (state.msaFilter === "dropped") return r.status === "dropped";
    return true;
  });

  const queryRows = filtered.filter((r) => r.status === "query");
  const homRows = filtered.filter((r) => r.status !== "query");

  if (state.msaSort === "tree_b") {
    homRows.sort((a, b) => (a.tip_idx_b ?? 9999) - (b.tip_idx_b ?? 9999) || (a.tip_idx_a ?? 9999) - (b.tip_idx_a ?? 9999));
  } else if (state.msaSort === "tree_a") {
    homRows.sort((a, b) => (a.tip_idx_a ?? 9999) - (b.tip_idx_a ?? 9999) || (a.tip_idx_b ?? 9999) - (b.tip_idx_b ?? 9999));
  } else if (state.msaSort === "identity") {
    homRows.sort((a, b) => b.identity - a.identity);
  } else {
    homRows.sort(
      (a, b) =>
        b.mafft_diffs + b.mask_flips + (b.msa1_flips || 0) - (a.mafft_diffs + a.mask_flips + (a.msa1_flips || 0)) ||
        b.identity - a.identity
    );
  }

  state.msaFilteredRows = [...queryRows, ...homRows];
  state.msaScrollRow = Math.max(0, Math.min(state.msaScrollRow, Math.max(0, state.msaFilteredRows.length - 10)));

  const mmTitle = document.getElementById("msaMinimapTitle");
  if (mmTitle) {
    mmTitle.textContent = `Global Bird's-Eye Alignment Minimap (${state.msaFilteredRows.length} / ${rows.length} Sequences × ${c.query_length} Columns) — Drag Box to Navigate`;
  }

  drawMsaMinimap();
  drawMsaVirtualCanvas();
}

function drawMsaMinimap() {
  const c = state.compareData;
  const canvas = document.getElementById("msaMinimapCanvas");
  if (!c || !canvas) return;
  const rows = state.msaFilteredRows || [];
  const M = Math.max(1, rows.length);
  const L = Math.max(1, c.query_length);

  const dpr = window.devicePixelRatio || 1;
  const rect = canvas.getBoundingClientRect();
  const W = Math.max(500, rect.width || 900);
  const H = 76;
  canvas.width = W * dpr;
  canvas.height = H * dpr;
  canvas.style.height = `${H}px`;

  const ctx = canvas.getContext("2d");
  ctx.scale(dpr, dpr);
  ctx.fillStyle = "#080c14";
  ctx.fillRect(0, 0, W, H);

  const padL = 250;
  const padR = 14;
  const pw = Math.max(100, W - padL - padR);

  // Left summary box on minimap
  ctx.fillStyle = "#94a3b8";
  ctx.font = "11px JetBrains Mono, monospace";
  ctx.fillText(`Rows: ${rows.length} | Cols: ${L}`, 10, 22);
  ctx.fillStyle = "#64748b";
  ctx.font = "10px Inter, sans-serif";
  ctx.fillText(`Showing rows ${Math.floor(state.msaScrollRow) + 1}..${Math.min(rows.length, Math.floor(state.msaScrollRow) + 20)}`, 10, 40);
  ctx.fillText(`Selected Pair: Pos ${state.selectedPair[0]} & Pos ${state.selectedPair[1]}`, 10, 58);

  // Sample up to H rows across M sequences so minimap renders in <1ms
  const rowStep = Math.max(1, M / H);
  const colW = pw / L;

  for (let py = 0; py < H; py++) {
    const rIdx = Math.min(M - 1, Math.floor(py * rowStep));
    const r = rows[rIdx];
    if (!r) continue;
    const isShared = r.status === "shared";
    const sA = state.msaMode === "msa1" ? r.msa1_a : state.msaMode === "trimmed" ? r.trim_a : r.seq_a;
    const sB = state.msaMode === "msa1" ? r.msa1_b : state.msaMode === "trimmed" ? r.trim_b : r.seq_b;
    const disp = r.status === "dropped" ? sA : sB;

    for (let i = 0; i < L; i++) {
      const ch = disp ? disp[i] || "-" : "-";
      let color = null;
      if (isShared) {
        if (state.msaMode === "msa1") {
          const ca = (r.msa1_a && r.msa1_a[i]) || "-";
          const cb = (r.msa1_b && r.msa1_b[i]) || "-";
          if (ca !== cb) color = "#f43f5e";
          else if (cb === "A") color = "rgba(249, 115, 22, 0.55)";
          else if (cb === "C") color = "rgba(56, 189, 248, 0.25)";
        } else {
          const ta = r.trim_a[i] || "-";
          const tb = r.trim_b[i] || "-";
          const ma = r.seq_a[i] || "-";
          const mb = r.seq_b[i] || "-";
          if (ta !== tb) color = "#a855f7";
          else if (ma !== mb) color = "#f97316";
          else if (ch !== "-") color = "rgba(56, 189, 248, 0.28)";
        }
      } else if (r.status === "added" && ch !== "-") {
        color = "rgba(34, 197, 94, 0.38)";
      } else if (r.status === "dropped" && ch !== "-") {
        color = "rgba(249, 115, 22, 0.38)";
      } else if (r.status === "query" && ch !== "-") {
        color = "#facc15";
      }
      if (color) {
        ctx.fillStyle = color;
        ctx.fillRect(padL + i * colW, py, Math.ceil(colW), 1.3);
      }
    }
  }

  // Highlight selectedPair columns on minimap
  for (const [idx, pos] of state.selectedPair.entries()) {
    const x = padL + (pos - 0.5) * colW;
    ctx.strokeStyle = idx === 0 ? "#38bdf8" : "#facc15";
    ctx.lineWidth = 1.5;
    ctx.beginPath();
    ctx.moveTo(x, 0);
    ctx.lineTo(x, H);
    ctx.stroke();
  }

  // Draw current viewport rectangle on minimap
  const visRows = 19;
  const visCols = Math.max(10, Math.floor(pw / state.msaColWidth));
  const vx = padL + (state.msaScrollCol / L) * pw;
  const vw = Math.min(pw - (vx - padL), (visCols / L) * pw);
  const vy = (state.msaScrollRow / M) * H;
  const vh = Math.max(6, Math.min(H - vy, (visRows / M) * H));

  ctx.strokeStyle = "#facc15";
  ctx.lineWidth = 1.6;
  ctx.strokeRect(vx, vy, vw, vh);
  ctx.fillStyle = "rgba(250, 204, 21, 0.08)";
  ctx.fillRect(vx, vy, vw, vh);

  const navFromEvent = (evt) => {
    const r = canvas.getBoundingClientRect();
    const mx = evt.clientX - r.left;
    const my = evt.clientY - r.top;
    if (mx < padL) return;
    const colFrac = Math.max(0, Math.min(1, (mx - padL) / pw));
    const rowFrac = Math.max(0, Math.min(1, my / H));
    state.msaScrollCol = Math.max(0, Math.min(Math.max(0, L - visCols), Math.floor(colFrac * L - visCols / 2)));
    state.msaScrollRow = Math.max(0, Math.min(Math.max(0, M - visRows), Math.floor(rowFrac * M - visRows / 2)));
    drawMsaMinimap();
    drawMsaVirtualCanvas();
  };

  canvas.onmousedown = (evt) => {
    navFromEvent(evt);
    const onMove = (e2) => navFromEvent(e2);
    const onUp = () => {
      window.removeEventListener("mousemove", onMove);
      window.removeEventListener("mouseup", onUp);
    };
    window.addEventListener("mousemove", onMove);
    window.addEventListener("mouseup", onUp);
  };
}

function drawMsaVirtualCanvas() {
  const optWrap = document.getElementById("stage12OptionalWrap");
  if (optWrap && optWrap.style.display === "none") return;
  const c = state.compareData;
  const canvas = document.getElementById("msaVirtualCanvas");
  if (!c || !canvas) return;

  const rows = state.msaFilteredRows || [];
  const M = rows.length;
  const L = c.query_length;
  const cw = state.msaColWidth;
  const rh = 19;
  const headerH = 26;
  const padL = 250;

  const dpr = window.devicePixelRatio || 1;
  const rect = canvas.getBoundingClientRect();
  const W = Math.max(500, rect.width || 900);
  const H = 390;
  canvas.width = W * dpr;
  canvas.height = H * dpr;
  canvas.style.height = `${H}px`;

  const ctx = canvas.getContext("2d");
  ctx.scale(dpr, dpr);
  ctx.fillStyle = "#080c14";
  ctx.fillRect(0, 0, W, H);

  const gridW = W - padL - 10;
  const visCols = Math.max(1, Math.floor(gridW / cw));
  const visRows = Math.max(1, Math.floor((H - headerH - 8) / rh));

  const startCol = Math.max(0, Math.min(Math.max(0, L - visCols), Math.floor(state.msaScrollCol)));
  const endCol = Math.min(L, startCol + visCols + 1);
  const startRow = Math.max(0, Math.min(Math.max(0, M - visRows), Math.floor(state.msaScrollRow)));
  const endRow = Math.min(M, startRow + visRows);

  // 1. Top Column Header Bar
  ctx.fillStyle = "#111827";
  ctx.fillRect(0, 0, W, headerH);
  ctx.strokeStyle = "#2e3c51";
  ctx.beginPath();
  ctx.moveTo(0, headerH);
  ctx.lineTo(W, headerH);
  ctx.stroke();

  ctx.fillStyle = "#94a3b8";
  ctx.font = "bold 11px JetBrains Mono, monospace";
  ctx.fillText(`Homolog (${startRow + 1}..${endRow} of ${M})`, 8, 17);
  ctx.fillText(state.msaMode === "msa1" ? "C↔A" : "m/f", padL - 44, 17);

  ctx.font = "10px JetBrains Mono, monospace";
  for (let col = startCol; col < endCol; col++) {
    const x = padL + (col - startCol) * cw;
    const pos = col + 1;
    const isP1 = pos === state.selectedPair[0];
    const isP2 = pos === state.selectedPair[1];
    if (isP1 || isP2) {
      ctx.fillStyle = isP1 ? "rgba(56, 189, 248, 0.32)" : "rgba(250, 204, 21, 0.32)";
      ctx.fillRect(x, 0, cw, headerH);
    }
    if (pos % 5 === 0 || isP1 || isP2 || cw >= 16) {
      ctx.fillStyle = isP1 ? "#38bdf8" : isP2 ? "#facc15" : "#94a3b8";
      if (cw >= 14 && (pos % 5 === 0 || isP1 || isP2)) {
        ctx.fillText(`${pos}`, x + 1, 11);
      }
    }
    if (cw >= 10) {
      const qaa = c.query_sequence[col] || "";
      ctx.fillStyle = isP1 || isP2 ? "#ffffff" : "#cbd5e1";
      ctx.fillText(qaa, x + Math.max(1, (cw - 6) / 2), 22);
    }
  }

  // 2. Visible Alignment Rows
  for (let rIdx = startRow; rIdx < endRow; rIdx++) {
    const r = rows[rIdx];
    const y = headerH + (rIdx - startRow) * rh;
    const isSel = r.sha === state.selectedSha;

    if (isSel) {
      ctx.fillStyle = "rgba(250, 204, 21, 0.16)";
      ctx.fillRect(0, y, W, rh);
    } else if (rIdx % 2 === 1) {
      ctx.fillStyle = "rgba(30, 41, 59, 0.25)";
      ctx.fillRect(0, y, W, rh);
    }

    // Left sticky metadata column
    ctx.fillStyle = isSel ? "#1e293b" : "#0b0f17";
    ctx.fillRect(0, y, padL, rh - 1);

    const stColor =
      r.status === "query"
        ? "#facc15"
        : r.status === "added"
        ? "#22c55e"
        : r.status === "dropped"
        ? "#f97316"
        : "#38bdf8";
    ctx.fillStyle = stColor;
    ctx.font = "bold 10px JetBrains Mono, monospace";
    ctx.fillText(r.status[0].toUpperCase(), 7, y + 13);

    ctx.fillStyle = isSel ? "#facc15" : "#e2e8f0";
    ctx.font = "11px JetBrains Mono, monospace";
    const lbl = (r.target || "").slice(0, 21);
    ctx.fillText(lbl, 22, y + 13);

    // Right-aligned row diff counter
    ctx.font = "10px JetBrains Mono, monospace";
    if (r.status === "shared") {
      if (state.msaMode === "msa1") {
        const cf = r.msa1_flips || 0;
        ctx.fillStyle = cf > 0 ? "#f43f5e" : "#64748b";
        ctx.fillText(`${cf}c`, padL - 36, y + 13);
      } else if (r.mafft_diffs > 0 || r.mask_flips > 0) {
        ctx.fillStyle = "#c084fc";
        ctx.fillText(`${r.mafft_diffs}m/${r.mask_flips}f`, padL - 52, y + 13);
      } else {
        ctx.fillStyle = "#64748b";
        ctx.fillText(`${Math.round(r.identity * 100)}%`, padL - 36, y + 13);
      }
    } else {
      ctx.fillStyle = stColor;
      ctx.fillText(`${Math.round(r.identity * 100)}%`, padL - 36, y + 13);
    }

    // Sequence cells for startCol .. endCol
    const sA = state.msaMode === "msa1" ? r.msa1_a : state.msaMode === "trimmed" ? r.trim_a : r.seq_a;
    const sB = state.msaMode === "msa1" ? r.msa1_b : state.msaMode === "trimmed" ? r.trim_b : r.seq_b;
    const disp = r.status === "dropped" ? sA : sB;

    for (let col = startCol; col < endCol; col++) {
      const x = padL + (col - startCol) * cw;
      const ch = disp ? disp[col] || "-" : "-";
      const pos = col + 1;
      const isPairCol = pos === state.selectedPair[0] || pos === state.selectedPair[1];

      let bg = null;
      let fg = ch === "-" ? "#475569" : "#cbd5e1";
      let border = null;

      if (state.msaMode === "msa1") {
        const ca = (r.msa1_a && r.msa1_a[col]) || "-";
        const cb = (r.msa1_b && r.msa1_b[col]) || "-";
        if (ch === "C") {
          bg = "rgba(56, 189, 248, 0.16)";
          fg = "#38bdf8";
        } else if (ch === "A") {
          bg = "rgba(249, 115, 22, 0.25)";
          fg = "#fb923c";
        }
        if (r.status === "shared" && ca !== cb) {
          bg = "rgba(244, 63, 94, 0.38)";
          fg = "#ffffff";
          border = "#f43f5e";
        }
      } else if (r.status === "shared") {
        const ta = r.trim_a[col] || "-";
        const tb = r.trim_b[col] || "-";
        const ma = r.seq_a[col] || "-";
        const mb = r.seq_b[col] || "-";
        if (ta !== tb) {
          bg = "rgba(168, 85, 247, 0.36)";
          fg = "#f3e8ff";
          border = "#a855f7";
        } else if (ma !== mb) {
          bg = "rgba(249, 115, 22, 0.34)";
          fg = "#ffedd5";
          border = "#f97316";
        }
      } else if (r.status === "added" && ch !== "-") {
        bg = "rgba(34, 197, 94, 0.12)";
        fg = "#86efac";
      } else if (r.status === "dropped" && ch !== "-") {
        bg = "rgba(249, 115, 22, 0.12)";
        fg = "#fdba74";
      }

      if (bg) {
        ctx.fillStyle = bg;
        ctx.fillRect(x + 0.5, y + 0.5, cw - 1, rh - 1);
      } else if (isPairCol) {
        ctx.fillStyle = "rgba(250, 204, 21, 0.08)";
        ctx.fillRect(x + 0.5, y + 0.5, cw - 1, rh - 1);
      }

      if (border) {
        ctx.strokeStyle = border;
        ctx.lineWidth = 1;
        ctx.strokeRect(x + 0.5, y + 0.5, cw - 1, rh - 1);
      }

      if (cw >= 9) {
        ctx.fillStyle = fg;
        ctx.font = border ? "bold 10px JetBrains Mono, monospace" : "10px JetBrains Mono, monospace";
        ctx.fillText(ch, x + Math.max(1, (cw - 6) / 2), y + 13);
      }
    }
  }

  // Divider line after metadata column + vertical pair markers
  ctx.strokeStyle = "#2e3c51";
  ctx.lineWidth = 1;
  ctx.beginPath();
  ctx.moveTo(padL, 0);
  ctx.lineTo(padL, H);
  ctx.stroke();

  for (const [idx, pos] of state.selectedPair.entries()) {
    const col = pos - 1;
    if (col >= startCol && col < endCol) {
      const x = padL + (col - startCol) * cw;
      ctx.strokeStyle = idx === 0 ? "rgba(56, 189, 248, 0.75)" : "rgba(250, 204, 21, 0.75)";
      ctx.lineWidth = 1.4;
      ctx.strokeRect(x, headerH, cw, H - headerH);
    }
  }

  // Right vertical scrollbar track
  if (M > visRows) {
    const sbH = Math.max(20, (visRows / M) * (H - headerH));
    const sbY = headerH + (startRow / Math.max(1, M - visRows)) * (H - headerH - sbH);
    ctx.fillStyle = "rgba(148, 163, 184, 0.35)";
    ctx.fillRect(W - 6, sbY, 4, sbH);
  }

  canvas.onwheel = (evt) => {
    evt.preventDefault();
    if (evt.shiftKey || Math.abs(evt.deltaX) > Math.abs(evt.deltaY)) {
      const dCol = (evt.deltaX || evt.deltaY) > 0 ? 4 : -4;
      state.msaScrollCol = Math.max(0, Math.min(Math.max(0, L - visCols), state.msaScrollCol + dCol));
    } else {
      const dRow = evt.deltaY > 0 ? 3 : -3;
      state.msaScrollRow = Math.max(0, Math.min(Math.max(0, M - visRows), state.msaScrollRow + dRow));
    }
    drawMsaMinimap();
    drawMsaVirtualCanvas();
  };

  canvas.onmousemove = (evt) => {
    const rect2 = canvas.getBoundingClientRect();
    const mx = evt.clientX - rect2.left;
    const my = evt.clientY - rect2.top;
    if (my < headerH || mx < padL) {
      hideTooltip();
      return;
    }
    const rIdx = startRow + Math.floor((my - headerH) / rh);
    const col = startCol + Math.floor((mx - padL) / cw);
    if (rIdx < 0 || rIdx >= M || col < 0 || col >= L) {
      hideTooltip();
      return;
    }
    const r = rows[rIdx];
    const ta = (r.trim_a && r.trim_a[col]) || "-";
    const tb = (r.trim_b && r.trim_b[col]) || "-";
    const ma = (r.seq_a && r.seq_a[col]) || "-";
    const mb = (r.seq_b && r.seq_b[col]) || "-";
    const m1a = (r.msa1_a && r.msa1_a[col]) || "-";
    const m1b = (r.msa1_b && r.msa1_b[col]) || "-";
    showTooltip(
      evt,
      `<div><strong>${r.target}</strong> <span class="status-pill status-${r.status}">${r.status.toUpperCase()}</span></div>
       <div>Pos <b>${col + 1}</b> (Query: <b>${c.query_sequence[col]}</b>) | Tree Tip A: #${r.tip_idx_a ?? "—"}, B: #${r.tip_idx_b ?? "—"}</div>
       <div>Pre-Masking (MAFFT): Run A = <b>'${ta}'</b> → Run B = <b>'${tb}'</b></div>
       <div>Post-Masking (MaskedMSA): Run A = <b>'${ma}'</b> → Run B = <b>'${mb}'</b></div>
       <div>Binary Recoded (MSA1): Run A = <b>'${m1a}'</b> → Run B = <b>'${m1b}'</b></div>`
    );
  };
  canvas.onmouseleave = hideTooltip;

  canvas.onclick = (evt) => {
    const rect2 = canvas.getBoundingClientRect();
    const mx = evt.clientX - rect2.left;
    const my = evt.clientY - rect2.top;
    if (my <= headerH && mx >= padL) {
      const col = startCol + Math.floor((mx - padL) / cw);
      if (col >= 0 && col < L) {
        const pos = col + 1;
        if (evt.shiftKey) selectResiduePair(state.selectedPair[0], pos);
        else selectResiduePair(pos, state.selectedPair[1] === pos ? Math.min(L, pos + 10) : state.selectedPair[1]);
      }
      return;
    }
    const rIdx = startRow + Math.floor((my - headerH) / rh);
    if (rIdx >= 0 && rIdx < M) {
      selectEntitySha(rows[rIdx].sha);
    }
  };
}

// ============================================================================
// SECTION 1.3 × 2.2: RESIDUE-LEVEL PHYLOGENETIC TREE BRANCH RESOLUTION STUDIO
// ============================================================================
function buildTreeResolutionMap(resObj) {
  if (!resObj || !resObj.available) return null;
  const branchesById = {};
  const br = resObj.branches;
  if (br && br.id) {
    for (let i = 0; i < br.id.length; i++) {
      branchesById[br.id[i]] = {
        id: br.id[i],
        parent: br.parent[i],
        len: br.len[i],
        d_root: br.d_root[i],
        w_tol: br.w_tol[i],
        w_base: br.w_base[i],
        c1_raw: br.c1_raw[i],
        c2_raw: br.c2_raw[i],
        c1_eff: br.c1_eff[i],
        c2_eff: br.c2_eff[i],
        aa1: br.aa1[i],
        aa2: br.aa2[i],
        aff1: br.aff1[i],
        aff2: br.aff2[i],
        sing1: br.sing1[i],
        sing2: br.sing2[i],
        z_flag: br.z_flag[i],
        W: br.W[i],
        cov: br.cov[i],
      };
    }
  }
  const nodesById = {};
  const nd = resObj.nodes;
  if (nd && nd.id) {
    for (let i = 0; i < nd.id.length; i++) {
      nodesById[nd.id[i]] = {
        id: nd.id[i],
        d_root: nd.d_root[i],
        w_tol: nd.w_tol[i],
        b1_aa: nd.b1_aa[i] || "?",
        b1_p: nd.b1_p[i] ?? 0,
        b1_2: nd.b1_2[i] || "",
        m1_s1: nd.m1_s1[i] || "C",
        m1_pC1: nd.m1_pC1[i] ?? 1,
        m2_pG1: nd.m2_pG1[i] ?? 0,
        b2_aa: nd.b2_aa[i] || "?",
        b2_p: nd.b2_p[i] ?? 0,
        b2_2: nd.b2_2[i] || "",
        m1_s2: nd.m1_s2[i] || "C",
        m1_pC2: nd.m1_pC2[i] ?? 1,
        m2_pG2: nd.m2_pG2[i] ?? 0,
      };
    }
  }
  const leavesById = {};
  const lf = resObj.leaves;
  if (lf && lf.id) {
    for (let i = 0; i < lf.id.length; i++) {
      leavesById[lf.id[i]] = {
        id: lf.id[i],
        d_root: lf.d_root[i],
        w_tol: lf.w_tol[i],
        aa1: lf.aa1[i] || "-",
        m1_1: lf.m1_1[i] || "-",
        aa2: lf.aa2[i] || "-",
        m1_2: lf.m1_2[i] || "-",
      };
    }
  }
  return {
    root_label: resObj.root_label,
    root_mid_label: resObj.root_mid_label,
    mean_d_root: resObj.mean_d_root,
    branchesById,
    nodesById,
    leavesById,
  };
}

function setTreeBranchMode(mode) {
  state.treeBranchMode = mode;
  renderTreeActiveCladesBar();
  drawTreesAndScatter();
  renderTreeBranchInspector();
}

function getResidueDistance(p1, p2) {
  const s3 = state.stages25Data?.stage3_structure;
  if (!s3?.mapping) return null;
  const u = s3.mapping.find((r) => (r.alignment_position ?? r.pos) === p1);
  const v = s3.mapping.find((r) => (r.alignment_position ?? r.pos) === p2);
  if (!u || !v) return null;
  const ux = u.cb_x != null ? u.cb_x : u.ca_x;
  const uy = u.cb_y != null ? u.cb_y : u.ca_y;
  const uz = u.cb_z != null ? u.cb_z : u.ca_z;
  const vx = v.cb_x != null ? v.cb_x : v.ca_x;
  const vy = v.cb_y != null ? v.cb_y : v.ca_y;
  const vz = v.cb_z != null ? v.cb_z : v.ca_z;
  if (ux == null || vx == null) return null;
  return Math.hypot(vx - ux, vy - uy, vz - uz);
}

function setTreeInspectCol1(col) {
  const L = state.stages25Data?.query_length || state.compareData?.query_length || 142;
  const c = Math.max(1, Math.min(L, Number(col) || 1));
  state.treeFocusColumn = c;
  const p2 = state.selectedPair[1] || (c > 1 ? c - 1 : c + 1);
  selectResiduePair(c, p2);
}

function setTreeInspectCol2(col) {
  const L = state.stages25Data?.query_length || state.compareData?.query_length || 142;
  const c = Math.max(1, Math.min(L, Number(col) || 1));
  const p1 = state.selectedPair[0] || (c > 1 ? c - 1 : c + 1);
  selectResiduePair(p1, c);
}

function stepTreeCol1(delta) {
  setTreeInspectCol1((state.selectedPair[0] || 1) + delta);
}

function stepTreeCol2(delta) {
  setTreeInspectCol2((state.selectedPair[1] || 2) + delta);
}

function swapTreeColumns() {
  const [p1, p2] = state.selectedPair;
  selectResiduePair(p2, p1);
}

function setTreeInspectColumn(col) {
  setTreeInspectCol1(col);
}

function stepTreeColumn(delta) {
  stepTreeCol1(delta);
}

function setTreeLayoutView(view) {
  state.treeLayoutView = view;
  const container = document.getElementById("gridTreeContainer");
  const aBox = document.getElementById("treeABox");
  const bBox = document.getElementById("treeBBox");
  const sBox = document.getElementById("treeScatterBox");
  const btnColComp = document.getElementById("treeLayoutColCompBtn");
  const btnSingle = document.getElementById("treeLayoutSingleBtn");
  const btnRunComp = document.getElementById("treeLayoutRunCompBtn");

  if (btnColComp) btnColComp.classList.toggle("active", view === "col_compare");
  if (btnSingle) btnSingle.classList.toggle("active", view === "single");
  if (btnRunComp) btnRunComp.classList.toggle("active", view === "run_compare" || view === "split");

  if (view === "single") {
    if (aBox) aBox.style.display = "none";
    if (bBox) bBox.style.display = "block";
    if (sBox) sBox.style.display = "block";
    if (container) container.style.gridTemplateColumns = "1fr 340px";
  } else {
    if (aBox) aBox.style.display = "block";
    if (bBox) bBox.style.display = "block";
    if (sBox) sBox.style.display = "block";
    if (container) container.style.gridTemplateColumns = "1fr 1fr 360px";
  }
  renderTreeActiveCladesBar();
  drawTreesAndScatter();
}

function clampTreePan(pan, zoom) {
  const z = Math.max(1.0, zoom || 1.0);
  const maxPan = Math.max(0, 0.5 - 0.5 / z);
  return Math.max(-maxPan, Math.min(maxPan, pan || 0));
}
const clampTreePanY = clampTreePan;

function setTreeZoom(z) {
  const nextZ = Math.max(1, Math.min(25, Number(z) || 1));
  state.treeZoom = nextZ;
  if (nextZ <= 1.01) {
    state.treePanX = 0;
    state.treePanY = 0;
  } else {
    // If a branch or leaf is selected, center on it when clicking a zoom preset button
    const td = state.compareData?.tree_diff;
    const selBr = state.selectedTreeBranch;
    const root = selBr?.run === "a" ? td?.tree_a : td?.tree_b || td?.tree_a;
    if (root && (selBr?.id || state.selectedSha)) {
      let found = null;
      function walk(n) {
        if ((selBr?.id && n.name === selBr.id) || (state.selectedSha && n.sha === state.selectedSha)) {
          found = n;
        }
        if (n.children) for (const ch of n.children) walk(ch);
      }
      walk(root);
      if (found && typeof found._normY === "number" && !Number.isNaN(found._normY)) {
        state.treePanY = 0.5 - found._normY;
        if (typeof found._normX === "number" && !Number.isNaN(found._normX)) {
          state.treePanX = 0.5 - found._normX;
        }
      }
    }
    state.treePanX = clampTreePan(state.treePanX, nextZ);
    state.treePanY = clampTreePan(state.treePanY, nextZ);
  }
  drawTreesAndScatter();
}

function focusTreeOnBranch(runKey, branchId) {
  state.selectedTreeBranch = { run: runKey, id: branchId };
  const td = state.compareData?.tree_diff;
  const root = runKey === "a" ? td?.tree_a : td?.tree_b;
  if (root) {
    let found = null;
    function walk(n) {
      if (n.name === branchId) found = n;
      if (n.children) for (const ch of n.children) walk(ch);
    }
    walk(root);
    if (found && typeof found._normY === "number" && !Number.isNaN(found._normY)) {
      state.treeZoom = Math.max(6, state.treeZoom || 1);
      state.treePanX = clampTreePan(0.5 - (typeof found._normX === "number" ? found._normX : 0.5), state.treeZoom);
      state.treePanY = clampTreePan(0.5 - found._normY, state.treeZoom);
    }
  }
  renderTreeActiveCladesBar();
  drawTreesAndScatter();
  renderTreeBranchInspector();
}

function renderTreeActiveCladesBar() {
  const body22a = document.getElementById("sec2_2aBody");
  if (body22a && body22a.style.display === "none") return;
  const bar = document.getElementById("treeActiveCladesBar");
  if (!bar) return;
  const mapB = state.treeResMapB;
  const mapA = state.treeResMapA;
  if (!mapB && !mapA) {
    bar.innerHTML = `<span style="font-size:11px;color:var(--muted);">Select any residue pair (i, j) to unlock Residue-Level Tree Branch Resolution.</span>`;
    return;
  }

  const [p1, p2] = state.selectedPair;
  const qseq = state.stages25Data?.query_sequence || state.compareData?.query_sequence || "";
  const qAa1 = qseq[p1 - 1] || "";
  const qAa2 = qseq[p2 - 1] || "";
  const activeMap = mapB || mapA;
  const runKey = mapB ? "b" : "a";
  const allBr = Object.values(activeMap.branchesById || {});

  // SINGLE COLUMN FOCUS VIEW
  if (state.treeLayoutView === "single" || state.treeBranchMode === "single_col" || state.treeBranchMode === "pos1_asr") {
    const col = state.treeFocusColumn || p1 || 1;
    const queryAa = qseq[col - 1] || "";
    const mutationBranches = allBr.filter((b) => {
      const tr = b.aa1 || "--";
      return (tr !== "--" && tr !== "") || (b.c1_raw != null && b.c1_raw >= 0.1);
    });
    mutationBranches.sort((a, b) => (b.c1_raw || 0) - (a.c1_raw || 0) || (b.aff1 || 0) - (a.aff1 || 0));

    const pills = mutationBranches.slice(0, 10).map((b) => {
      const isSel = state.selectedTreeBranch?.id === b.id;
      const tr = b.aa1 || "--";
      const fromAa = tr[0] || "?";
      const toAa = tr[1] || "?";
      const cVal = (b.c1_raw || b.c1_eff || 0).toFixed(2);
      const aff = b.aff1 || 1;
      return `<button class="clade-pill ${isSel ? "active" : ""}" style="border-color:#facc15;" onclick="focusTreeOnBranch('${runKey}','${b.id}')">
        ⚡ <b>${b.parent} → ${b.id}</b>: <span style="color:#38bdf8;">${fromAa}</span> → <span style="color:#facc15;">${toAa}</span> (C=${cVal}, ${aff} ${aff === 1 ? "leaf" : "leaves"})
      </button>`;
    });

    const badge = document.getElementById("treeInspectColBadge");
    if (badge) {
      badge.textContent = `${queryAa}${col} | ${mutationBranches.length} branch muts`;
    }

    bar.innerHTML = `
      <span style="font-size:11px;font-weight:700;color:var(--gold);">
        Column ${queryAa}${col} Substitutions (${mutationBranches.length} total):
      </span>
      ${pills.length ? pills.join("") : `<span style="font-size:11px;color:var(--muted);">Invariant across tree — 0 substitutions on branches for site ${queryAa}${col}.</span>`}
    `;
    return;
  }

  // DUAL COLUMN DIRECT COMPARISON (Col i vs Col j) & PAIR WCCC
  const mutBranches1 = allBr.filter((b) => (b.aa1 && b.aa1 !== "--") || (b.c1_raw != null && b.c1_raw >= 0.15));
  const mutBranches2 = allBr.filter((b) => (b.aa2 && b.aa2 !== "--") || (b.c2_raw != null && b.c2_raw >= 0.15));

  const coBranches = allBr
    .filter((b) => b.c1_eff >= 0.2 && b.c2_eff >= 0.2)
    .sort((a, b) => (b.cov || 0) - (a.cov || 0) || (b.c1_eff + b.c2_eff) - (a.c1_eff + a.c2_eff));

  const single1 = allBr
    .filter((b) => b.z_flag === 0 && b.c1_eff >= 0.3 && b.c2_eff < 0.2)
    .sort((a, b) => b.c1_eff - a.c1_eff)
    .slice(0, 3);

  const single2 = allBr
    .filter((b) => b.z_flag === 0 && b.c2_eff >= 0.3 && b.c1_eff < 0.2)
    .sort((a, b) => b.c2_eff - a.c2_eff)
    .slice(0, 3);

  const zeroedBranches = allBr.filter((b) => b.z_flag > 0).slice(0, 3);

  // Update input badges
  const b1 = document.getElementById("treeInspectColBadge");
  if (b1) b1.textContent = `${qAa1}${p1} (${mutBranches1.length} muts)`;
  const b2 = document.getElementById("treeInspectCol2Badge");
  if (b2) b2.textContent = `${qAa2}${p2} (${mutBranches2.length} muts)`;

  const pills = [];
  // 1. Co-Change pills (green)
  for (const b of coBranches.slice(0, 5)) {
    const isSel = state.selectedTreeBranch?.id === b.id;
    pills.push(
      `<button class="clade-pill ${isSel ? "active" : ""}" style="border-color:#22c55e;color:#86efac;" onclick="focusTreeOnBranch('${runKey}','${b.id}')">
        🔗 Co-Mut <b>${b.id}</b>: (${b.aa1 || "?"} &amp; ${b.aa2 || "?"}) Cov=+${(b.cov || 0).toFixed(2)} (${b.aff1}L)
      </button>`
    );
  }
  // 2. Col i only pills (gold)
  for (const b of single1) {
    const isSel = state.selectedTreeBranch?.id === b.id;
    pills.push(
      `<button class="clade-pill ${isSel ? "active" : ""}" style="border-color:#facc15;color:#fef08a;" onclick="focusTreeOnBranch('${runKey}','${b.id}')">
        ⚡ Col i <b>${b.id}</b>: ${b.aa1 || "?"} (C=${(b.c1_raw || 0).toFixed(2)})
      </button>`
    );
  }
  // 3. Col j only pills (cyan)
  for (const b of single2) {
    const isSel = state.selectedTreeBranch?.id === b.id;
    pills.push(
      `<button class="clade-pill ${isSel ? "active" : ""}" style="border-color:#38bdf8;color:#bae6fd;" onclick="focusTreeOnBranch('${runKey}','${b.id}')">
        ⚡ Col j <b>${b.id}</b>: ${b.aa2 || "?"} (C=${(b.c2_raw || 0).toFixed(2)})
      </button>`
    );
  }
  // 4. Zeroed pills (orange)
  for (const b of zeroedBranches) {
    const isSel = state.selectedTreeBranch?.id === b.id;
    const zLbl = b.z_flag <= 2 ? "Singleton" : "Gap Incomp";
    pills.push(
      `<button class="clade-pill ${isSel ? "active" : ""}" style="border-color:#f97316;color:#fdba74;" onclick="focusTreeOnBranch('${runKey}','${b.id}')">
        🟠 ${zLbl} <b>${b.id}</b> (C=${(b.c1_raw || 0).toFixed(1)}/${(b.c2_raw || 0).toFixed(1)}→0)
      </button>`
    );
  }

  bar.innerHTML = `
    <span style="font-size:11px;font-weight:700;color:var(--gold);">
      Pair (${qAa1}${p1}, ${qAa2}${p2}) Substitutions [${coBranches.length} Co-mutations across tree]:
    </span>
    ${pills.length ? pills.join("") : `<span style="font-size:11px;color:var(--muted);">No major mutations for this pair</span>`}
  `;
}

function renderSection3() {
  const c = state.compareData;
  if (!c) return;
  const td = c.tree_diff;
  const kpiEl = document.getElementById("sec3Kpis");

  if (!td || !td.available) {
    kpiEl.innerHTML = `<div class="kpi-card"><div class="kpi-label">Tree Comparison</div><div class="kpi-value">Tree file missing for one of the runs</div></div>`;
    return;
  }

  const [p1, p2] = state.selectedPair;
  const qseq = state.stages25Data?.query_sequence || state.compareData?.query_sequence || "";
  const qAa1 = qseq[p1 - 1] || "";
  const qAa2 = qseq[p2 - 1] || "";

  const inp1 = document.getElementById("treeInspectColInput");
  if (inp1) inp1.value = p1;
  const inp2 = document.getElementById("treeInspectCol2Input");
  if (inp2) inp2.value = p2;

  const b1 = document.getElementById("treeInspectColBadge");
  if (b1) b1.textContent = `${qAa1}${p1}`;
  const b2 = document.getElementById("treeInspectCol2Badge");
  if (b2) b2.textContent = `${qAa2}${p2}`;

  const dist = getResidueDistance(p1, p2);
  const sep = Math.abs(p2 - p1);
  const pBadge = document.getElementById("treePairMetricBadge");
  if (pBadge) {
    let dTxt = "";
    if (dist != null) {
      const isContact = dist <= 8.0;
      const isNon = dist >= 16.0;
      const col = isContact ? "var(--green)" : isNon ? "var(--rose)" : "var(--gold)";
      const tag = isContact ? "Contact ≤ 8Å" : isNon ? "Non-contact ≥ 16Å" : "Ambiguous 8-16Å";
      dTxt = ` | 3D: <b style="color:${col};">${dist.toFixed(1)} Å</b> <span style="font-size:10px;color:${col};">(${tag})</span>`;
    }
    pBadge.innerHTML = `|i−j| = <b>${sep}</b> res${dTxt}`;
  }

  const keptPct = ((1 - td.norm_rf) * 100).toFixed(1);
  const midA = state.treeResMapA?.root_mid_label || "—";
  const midB = state.treeResMapB?.root_mid_label || "—";

  kpiEl.innerHTML = `
    <div class="kpi-card">
      <div class="kpi-label">Shared Taxa Topology (RF)</div>
      <div class="kpi-value" style="color:${td.norm_rf > 0.2 ? "var(--rose)" : "var(--green)"};">nRF = ${(td.norm_rf * 100).toFixed(1)}%</div>
      <div class="kpi-sub">RF = ${td.rf_distance} / ${td.max_rf} (${td.shared_taxa_count} shared leaves)</div>
    </div>
    <div class="kpi-card">
      <div class="kpi-label">Preserved Clade Splits (A ∩ B)</div>
      <div class="kpi-value" style="color:var(--blue);">${td.shared_splits_common} / ${td.shared_splits_a} (${keptPct}%)</div>
      <div class="kpi-sub">Exact bipartitions unchanged between A & B</div>
    </div>
    <div class="kpi-card">
      <div class="kpi-label">Total Tree Length (Σ b)</div>
      <div class="kpi-value">${td.stats_a.total_length.toFixed(1)} → ${td.stats_b.total_length.toFixed(1)}</div>
      <div class="kpi-sub">Mean branch: ${td.stats_a.mean_branch.toFixed(4)} → ${td.stats_b.mean_branch.toFixed(4)}</div>
    </div>
    <div class="kpi-card">
      <div class="kpi-label">Tolerance Midpoint Root (r_mid)</div>
      <div class="kpi-value" style="color:var(--gold);">${midA} → ${midB}</div>
      <div class="kpi-sub">Gaussian weight w_n = exp(-d_n² / d̄²)</div>
    </div>
    <div class="kpi-card">
      <div class="kpi-label">Root-to-Tip Correlation</div>
      <div class="kpi-value">r = ${td.root_to_tip_corr.toFixed(3)}</div>
      <div class="kpi-sub">Term branch r = ${td.terminal_branch_corr.toFixed(3)}</div>
    </div>
  `;

  renderTreeActiveCladesBar();
  drawTreesAndScatter();
  renderTreeBranchInspector();
}

function toggleTreeSplitColor(checked) {
  state.treeColorSplit = checked;
  drawTreesAndScatter();
}

function setBranchScatterMode(mode) {
  state.branchScatterMode = mode;
  drawTreesAndScatter();
}

function drawTreesAndScatter() {
  const td = state.compareData?.tree_diff;
  if (!td || !td.available) return;

  // 1. General Phylogenetic Trees (Stage 1.3): always two side-by-side windows (Run A vs Run B)
  const genHA = document.getElementById("genTreeAHeader");
  const genHB = document.getElementById("genTreeBHeader");
  const genHS = document.getElementById("genTreeScatterHeader");
  const seedTag = state.seedB ? ` [Seed ${state.seedB}]` : "";
  if (genHA) genHA.innerHTML = `<span>🌿 General Tree A (${escapeHtml(state.runAId)}) — ${td.stats_a?.leaves ?? "?"} leaves</span>`;
  if (genHB) genHB.innerHTML = `<span>🌿 General Tree B (${escapeHtml(state.runBId)}${seedTag}) — ${td.stats_b?.leaves ?? "?"} leaves</span>`;
  if (genHS) genHS.innerHTML = `<span>Shared Leaf Branch Length / RTT Scatter</span>`;

  drawSinglePhylogram("genTreeACanvas", td.tree_a, td.stats_a, `Tree A (${state.runAId})`, null, "a", 1, "topology");
  drawSinglePhylogram("genTreeBCanvas", td.tree_b, td.stats_b, `Tree B (${state.runBId}${seedTag})`, null, "b", 2, "topology");
  drawBranchScatter("genBranchScatterCanvas", td.shared_leaf_scatter);

  // 2. Residue-Level Tree & Branch Resolution (Stage 2.2a — optional, skip when collapsed)
  const body22a = document.getElementById("sec2_2aBody");
  if (body22a && body22a.style.display === "none") return;

  const view = state.treeLayoutView || "col_compare";
  const [p1, p2] = state.selectedPair;
  const qseq = state.stages25Data?.query_sequence || state.compareData?.query_sequence || "";
  const qAa1 = qseq[p1 - 1] || "";
  const qAa2 = qseq[p2 - 1] || "";

  const activeTree = td.tree_b || td.tree_a;
  const activeStats = td.stats_b || td.stats_a;
  const activeMap = state.treeResMapB || state.treeResMapA;

  const hA = document.getElementById("treeAHeader");
  const hB = document.getElementById("treeBHeader");
  const hS = document.getElementById("treeScatterHeader");

  if (view === "col_compare") {
    if (hA) hA.innerHTML = `<span>🧬 Column i: <b>${qAa1}${p1}</b> Reconstructed Ancestral States &amp; Mutations</span>`;
    if (hB) hB.innerHTML = `<span>🧬 Column j: <b>${qAa2}${p2}</b> Reconstructed Ancestral States &amp; Mutations</span>`;
    if (hS) hS.innerHTML = `<span>🔬 Branch Co-Mutation Scatter: C_{b,${p1}} vs C_{b,${p2}}</span>`;

    drawSinglePhylogram("treeACanvas", activeTree, activeStats, `Col i (${qAa1}${p1})`, activeMap, "active", 1);
    drawSinglePhylogram("treeBCanvas", activeTree, activeStats, `Col j (${qAa2}${p2})`, activeMap, "active", 2);
    drawBranchCoMutationScatter("branchScatterCanvas", activeMap);
  } else if (view === "single") {
    if (hB) hB.innerHTML = `<span>🧬 Column i: <b>${qAa1}${p1}</b> Focused Ancestral Tree &amp; Substitutions</span>`;
    if (hS) hS.innerHTML = `<span>🔬 Branch Co-Mutation Scatter: C_{b,${p1}} vs C_{b,${p2}}</span>`;

    drawSinglePhylogram("treeBCanvas", activeTree, activeStats, `Col i (${qAa1}${p1})`, activeMap, "active", 1);
    drawBranchCoMutationScatter("branchScatterCanvas", activeMap);
  } else {
    // run_compare
    if (hA) hA.innerHTML = `<span>🌿 Tree A (${state.runAId}) Residue Overlay</span>`;
    if (hB) hB.innerHTML = `<span>🌿 Tree B (${state.runBId}${seedTag}) Residue Overlay</span>`;
    if (hS) hS.innerHTML = `<span>Shared Leaf Branch Length / RTT Scatter</span>`;

    drawSinglePhylogram("treeACanvas", td.tree_a, td.stats_a, `Tree A (${state.runAId})`, state.treeResMapA, "a", 1);
    drawSinglePhylogram("treeBCanvas", td.tree_b, td.stats_b, `Tree B (${state.runBId})`, state.treeResMapB, "b", 2);
    drawBranchScatter("branchScatterCanvas", td.shared_leaf_scatter);
  }
}

function drawSinglePhylogram(canvasId, rootNode, stats, label, resMap, runKey, colIndex = 1, forceMode = null) {
  const canvas = document.getElementById(canvasId);
  if (!canvas || !rootNode) return;

  const dpr = window.devicePixelRatio || 1;
  const rect = canvas.getBoundingClientRect();
  const W = Math.max(360, rect.width || 480);
  const H = 435;
  canvas.width = W * dpr;
  canvas.height = H * dpr;
  canvas.style.height = `${H}px`;

  const ctx = canvas.getContext("2d");
  ctx.scale(dpr, dpr);
  ctx.fillStyle = "#080c14";
  ctx.fillRect(0, 0, W, H);

  const pad = { l: 14, r: 95, t: 26, b: 18 };
  const pw = W - pad.l - pad.r;
  const ph = H - pad.t - pad.b;

  let leafIdx = 0;
  const nLeaves = Math.max(1, stats.n_tips);
  const maxDepth = Math.max(1e-6, stats.max_root_to_tip);
  const clickableNodes = [];

  // 1. Normalized layout in [0..1] space, then transformed by proportional 2D zoom (treeZoom) & clamped 2D pan (treePanX, treePanY)
  const z = Math.max(1.0, state.treeZoom || 1.0);
  state.treePanX = clampTreePan(state.treePanX, z);
  state.treePanY = clampTreePan(state.treePanY, z);
  const panX = state.treePanX;
  const panY = state.treePanY;
  const tx = (nx) => pad.l + ((nx - 0.5 + panX) * z + 0.5) * pw;
  const ty = (ny) => pad.t + ((ny - 0.5 + panY) * z + 0.5) * ph;

  function layout(node, nxStart) {
    const nxEnd = node.depth / maxDepth;
    node._normX0 = nxStart;
    node._normX = nxEnd;
    node._x0 = tx(nxStart);
    node._x1 = tx(nxEnd);
    if (!node.children || node.children.length === 0) {
      const ny = (leafIdx + 0.5) / nLeaves;
      node._normY = ny;
      node._y = ty(ny);
      node._yMin = node._y;
      node._yMax = node._y;
      node._normYMin = ny;
      node._normYMax = ny;
      node._subtreeYMin = node._y;
      node._subtreeYMax = node._y;
      leafIdx++;
      return ny;
    }
    let nySum = 0;
    let yMin = Infinity;
    let yMax = -Infinity;
    let nYMin = Infinity;
    let nYMax = -Infinity;
    let subYMin = Infinity;
    let subYMax = -Infinity;
    for (const ch of node.children) {
      const chNy = layout(ch, nxEnd);
      nySum += chNy;
      if (ch._y < yMin) yMin = ch._y;
      if (ch._y > yMax) yMax = ch._y;
      if (ch._normY < nYMin) nYMin = ch._normY;
      if (ch._normY > nYMax) nYMax = ch._normY;
      if (ch._subtreeYMin < subYMin) subYMin = ch._subtreeYMin;
      if (ch._subtreeYMax > subYMax) subYMax = ch._subtreeYMax;
    }
    const ny = nySum / node.children.length;
    node._normY = ny;
    node._y = ty(ny);
    node._yMin = yMin;
    node._yMax = yMax;
    node._normYMin = nYMin;
    node._normYMax = nYMax;
    node._subtreeYMin = subYMin;
    node._subtreeYMax = subYMax;
    return ny;
  }

  layout(rootNode, 0);

  // Branch color & width resolver for the Residue-Level modes
  function branchStyle(node, isLeaf) {
    const br = resMap?.branchesById?.[node.name];
    const nd = resMap?.nodesById?.[node.name];
    const lf = resMap?.leavesById?.[node.name];
    const isSelBr = state.selectedTreeBranch && state.selectedTreeBranch.id === node.name;
    const isSelSha = isLeaf && node.sha === state.selectedSha;
    const isHov = state.treeHoveredBranch === node.name;

    if (isSelBr || isSelSha || isHov) {
      return { stroke: isHov ? "#38bdf8" : "#facc15", width: 3.2, dash: [], glow: true, isMut: true };
    }

    const mode = forceMode || state.treeBranchMode;
    const view = forceMode ? "run_compare" : (state.treeLayoutView || "col_compare");

    // Column comparison mode OR single column mode
    if (mode !== "topology" && (view === "col_compare" || view === "single" || mode === "single_col" || mode === "pos1_asr" || mode === "pos2_asr")) {
      const isP2 = colIndex === 2 || mode === "pos2_asr";
      const cEff = br ? (isP2 ? br.c2_eff : br.c1_eff) : 0;
      const cRaw = br ? (isP2 ? (br.c2_raw ?? br.c2_eff) : (br.c1_raw ?? br.c1_eff)) : 0;
      const aaTr = br ? (isP2 ? br.aa2 : br.aa1) : "--";
      const isMut = (aaTr !== "--" && aaTr !== "") || cRaw >= 0.15;

      const otherTr = br ? (isP2 ? br.aa1 : br.aa2) : "--";
      const otherCRaw = br ? (isP2 ? (br.c1_raw ?? br.c1_eff) : (br.c2_raw ?? br.c2_eff)) : 0;
      const otherMut = (otherTr !== "--" && otherTr !== "") || otherCRaw >= 0.15;
      const isCoMut = isMut && otherMut && (br ? br.c1_eff >= 0.2 && br.c2_eff >= 0.2 : false);

      if (br && br.z_flag > 0) {
        return { stroke: "#f97316", width: 2.2, dash: [3, 2], glow: true, isMut: true, label: "Zeroed" };
      }
      if (aaTr === "X-") {
        return { stroke: "#f97316", width: 2.5, dash: [3, 2], glow: true, isMut: true, label: "Indel Gap (X-)" };
      }
      if (isCoMut) {
        const fromAa = aaTr[0] || "?";
        const toAa = aaTr[1] || "?";
        return {
          stroke: "#22c55e",
          width: 3.2,
          dash: [],
          glow: true,
          isMut: true,
          isCoMut: true,
          label: `🔗 ${fromAa} → ${toAa} (Co-Mut)`,
        };
      }
      if (isMut) {
        const fromAa = aaTr[0] || "?";
        const toAa = aaTr[1] || "?";
        return {
          stroke: isP2 ? "#38bdf8" : "#facc15",
          width: 2.8,
          dash: [],
          glow: true,
          isMut: true,
          label: `${fromAa} → ${toAa} (C=${cRaw.toFixed(1)})`,
        };
      }
      return { stroke: "rgba(100, 116, 139, 0.32)", width: 0.9, dash: [], glow: false, isMut: false };
    }

    if (mode === "pair_wccc" && br) {
      if (br.z_flag > 0) return { stroke: "#f97316", width: 2.2, dash: [3, 2], glow: true };
      if (br.c1_eff >= 0.2 && br.c2_eff >= 0.2) return { stroke: "#22c55e", width: 1.8 + Math.max(br.c1_eff, br.c2_eff) * 2.0, dash: [], glow: true };
      if (br.c1_eff >= 0.2) return { stroke: "#38bdf8", width: 1.4 + br.c1_eff * 1.4, dash: [], glow: false };
      if (br.c2_eff >= 0.2) return { stroke: "#a855f7", width: 1.4 + br.c2_eff * 1.4, dash: [], glow: false };
      return { stroke: "rgba(100, 116, 139, 0.28)", width: 0.85, dash: [], glow: false };
    }

    if (mode === "tol_weight" && resMap) {
      const w = br?.w_tol ?? nd?.w_tol ?? lf?.w_tol ?? 0.5;
      const r = Math.round(56 + w * 194);
      const g = Math.round(110 + w * 94);
      const b = Math.round(248 - w * 220);
      return { stroke: `rgba(${r}, ${g}, ${b}, ${0.35 + w * 0.6})`, width: 0.9 + w * 1.2, dash: [], glow: false };
    }

    if (isLeaf) {
      const col = node.status === "added" ? "rgba(34, 197, 94, 0.72)" : node.status === "dropped" ? "rgba(249, 115, 22, 0.72)" : "rgba(148, 163, 184, 0.35)";
      return { stroke: col, width: 0.9, dash: [], glow: false };
    }
    const rearranged = node.split_status === "rearranged";
    return { stroke: rearranged ? "rgba(244, 63, 94, 0.85)" : "rgba(100, 116, 139, 0.55)", width: rearranged ? 1.5 : 1.0, dash: [], glow: false };
  }

  ctx.save();
  ctx.beginPath();
  ctx.rect(0, pad.t - 4, W, H - pad.t);
  ctx.clip();

  function renderNode(node, isRoot) {
    const isLeaf = !node.children || node.children.length === 0;
    const inSubtreeY = (node._subtreeYMax ?? node._y) >= pad.t - 30 && (node._subtreeYMin ?? node._y) <= H + 30;
    const inBarY = (node._yMax ?? node._y) >= pad.t - 30 && (node._yMin ?? node._y) <= H + 30;
    const inNodeY = node._y >= pad.t - 30 && node._y <= H + 30;
    const inNodeX = Math.max(node._x0, node._x1) >= -30 && Math.min(node._x0, node._x1) <= W + 30;
    const inBarX = node._x1 >= -30 && node._x1 <= W + 30;

    if (!isRoot && inNodeY && inNodeX) {
      const st = branchStyle(node, isLeaf);
      ctx.beginPath();
      ctx.setLineDash(st.dash);
      ctx.moveTo(node._x0, node._y);
      ctx.lineTo(node._x1, node._y);
      ctx.strokeStyle = st.stroke;
      ctx.lineWidth = st.width;
      ctx.stroke();
      ctx.setLineDash([]);

      if (node._y >= pad.t - 10 && node._y <= H + 10 && Math.max(node._x0, node._x1) >= -10 && Math.min(node._x0, node._x1) <= W + 10) {
        clickableNodes.push({ x: node._x1, x0: node._x0, y: node._y, node, isLeaf });
      }

      // Draw mutation badge/label
      if (st.glow && node._y >= pad.t && node._y <= H) {
        const mx = (node._x0 + node._x1) * 0.5;
        ctx.beginPath();
        ctx.arc(mx, node._y, 3.4, 0, Math.PI * 2);
        ctx.fillStyle = st.stroke;
        ctx.fill();
        ctx.strokeStyle = "#080c14";
        ctx.lineWidth = 1;
        ctx.stroke();

        const br = resMap?.branchesById?.[node.name];
        if (br && (z >= 2.0 || st.isMut)) {
          ctx.fillStyle = "#ffffff";
          ctx.font = "bold 9.5px JetBrains Mono, monospace";
          const lbl = st.label || (
            colIndex === 2
              ? `${br.aa2}(${br.c2_eff.toFixed(1)})`
              : `${br.aa1}(${br.c1_eff.toFixed(1)})`
          );
          ctx.fillText(lbl, mx - 12, node._y - 5);
        }
      }
    }

    if (!isLeaf && inSubtreeY && node._x0 <= W + 30) {
      if (inBarY && inBarX) {
        const st = branchStyle(node, false);
        ctx.beginPath();
        ctx.moveTo(node._x1, Math.max(pad.t - 20, node._yMin));
        ctx.lineTo(node._x1, Math.min(H + 20, node._yMax));
        ctx.strokeStyle = st.stroke;
        ctx.lineWidth = Math.max(0.9, st.width * 0.8);
        ctx.stroke();
      }

      if (inNodeY && inBarX && resMap && node.name === resMap.root_mid_label) {
        ctx.beginPath();
        ctx.arc(node._x1, node._y, 5.5, 0, Math.PI * 2);
        ctx.fillStyle = "#facc15";
        ctx.fill();
        ctx.strokeStyle = "#ffffff";
        ctx.lineWidth = 1.5;
        ctx.stroke();
        ctx.fillStyle = "#facc15";
        ctx.font = "bold 10px JetBrains Mono, monospace";
        ctx.fillText(`★ MidRoot (${node.name})`, node._x1 + 7, node._y + 3);
      } else if (inNodeY && inBarX && resMap) {
        const nd = resMap.nodesById?.[node.name];
        if (nd) {
          const isP2 = colIndex === 2 || state.treeBranchMode === "pos2_asr";
          const aa = isP2 ? nd.b2_aa : nd.b1_aa;
          const pVal = isP2 ? nd.b2_p : nd.b1_p;
          const aaCol = AA_COLORS[aa] || "#94a3b8";

          ctx.beginPath();
          ctx.arc(node._x1, node._y, z >= 4 ? 4.5 : 3.0, 0, Math.PI * 2);
          ctx.fillStyle = aaCol;
          ctx.fill();
          ctx.strokeStyle = "#080c14";
          ctx.lineWidth = 0.8;
          ctx.stroke();

          if (z >= 3.0 && aa) {
            ctx.fillStyle = "#ffffff";
            ctx.font = "bold 9px JetBrains Mono, monospace";
            const pTxt = z >= 6 && pVal != null ? `(${Math.round(pVal * 100)}%)` : "";
            ctx.fillText(`${aa}${pTxt}`, node._x1 + 4, node._y - 2);
          }
        }
      }

      for (const ch of node.children) renderNode(ch, false);
    }

    if (isLeaf && node._y >= pad.t - 5 && node._y <= H + 5) {
      const isSel = node.sha === state.selectedSha || state.selectedTreeBranch?.id === node.name || state.treeHoveredBranch === node.name;
      const lf = resMap?.leavesById?.[node.name];
      const isP2 = colIndex === 2 || state.treeBranchMode === "pos2_asr";
      const leafAa = isP2 ? (lf?.aa2 || "-") : (lf?.aa1 || "-");
      const r = isSel ? 5.2 : node.status === "query" ? 4.5 : z >= 4 ? 3.0 : 1.8;

      ctx.beginPath();
      ctx.arc(node._x1, node._y, r, 0, Math.PI * 2);
      ctx.fillStyle = isSel ? COLORS.query : (AA_COLORS[leafAa] || COLORS[node.status] || COLORS.shared);
      ctx.fill();

      if (z >= 5 || isSel || node.status === "query") {
        ctx.font = isSel || node.status === "query" ? "bold 10px JetBrains Mono, monospace" : "9.5px JetBrains Mono, monospace";
        ctx.fillStyle = isSel || node.status === "query" ? "#facc15" : "#cbd5e1";
        const aaTag = leafAa && leafAa !== "-" ? `[${leafAa}] ` : "";
        ctx.fillText(`${aaTag}${(node.target || node.name).slice(0, 16)}`, node._x1 + 6, node._y + 3);
      }
    }
  }

  renderNode(rootNode, true);
  ctx.restore();

  // Top Header Overlay on Tree Canvas
  ctx.fillStyle = "#111827";
  ctx.fillRect(0, 0, W, 22);
  ctx.fillStyle = "#cbd5e1";
  ctx.font = "11px JetBrains Mono, monospace";
  const [p1, p2] = state.selectedPair;
  const qseq = state.stages25Data?.query_sequence || state.compareData?.query_sequence || "";
  const qAa1 = qseq[p1 - 1] || "";
  const qAa2 = qseq[p2 - 1] || "";
  const activeCol = colIndex === 2 ? `${qAa2}${p2}` : `${qAa1}${p1}`;
  ctx.fillText(
    `${label} — Site ${activeCol} | Zoom ${z.toFixed(1)}× | MidRoot: ${resMap?.root_mid_label || "—"}`,
    10,
    15
  );

  // Embedded Interactive Bird's-Eye Tree Minimap (bottom-left corner)
  const mmW = Math.min(132, Math.max(88, Math.round(W * 0.22)));
  const mmH = Math.min(82, Math.max(58, Math.round(H * 0.22)));
  const mmX = 10;
  const mmY = H - mmH - 10;
  const mmPad = 5;
  const mmIW = mmW - mmPad * 2;
  const mmIH = mmH - mmPad * 2;

  if (
    !canvas._mmCache ||
    canvas._mmCache.root !== rootNode ||
    canvas._mmCache.w !== mmW ||
    canvas._mmCache.h !== mmH ||
    canvas._mmCache.dpr !== dpr
  ) {
    const off = document.createElement("canvas");
    off.width = Math.round(mmW * dpr);
    off.height = Math.round(mmH * dpr);
    const octx = off.getContext("2d");
    octx.scale(dpr, dpr);
    octx.fillStyle = "rgba(8, 12, 20, 0.92)";
    octx.fillRect(0, 0, mmW, mmH);
    octx.strokeStyle = "#334155";
    octx.lineWidth = 1;
    octx.strokeRect(0.5, 0.5, mmW - 1, mmH - 1);

    function drawMiniNode(n, isR) {
      const mx0 = mmPad + (n._normX0 ?? 0) * mmIW;
      const mx1 = mmPad + (n._normX ?? 0) * mmIW;
      const my = mmPad + (n._normY ?? 0.5) * mmIH;
      if (!isR) {
        octx.beginPath();
        octx.moveTo(mx0, my);
        octx.lineTo(mx1, my);
        octx.strokeStyle = n.split_status === "rearranged" ? "rgba(244, 63, 94, 0.75)" : "#475569";
        octx.lineWidth = 0.75;
        octx.stroke();
      }
      if (n.children && n.children.length > 0) {
        const y0 = mmPad + (n._normYMin ?? n._normY ?? 0.5) * mmIH;
        const y1 = mmPad + (n._normYMax ?? n._normY ?? 0.5) * mmIH;
        octx.beginPath();
        octx.moveTo(mx1, y0);
        octx.lineTo(mx1, y1);
        octx.strokeStyle = n.split_status === "rearranged" ? "rgba(244, 63, 94, 0.75)" : "#475569";
        octx.lineWidth = 0.75;
        octx.stroke();
        for (const ch of n.children) drawMiniNode(ch, false);
      } else if (n.status === "query") {
        octx.beginPath();
        octx.arc(mx1, my, 2.2, 0, Math.PI * 2);
        octx.fillStyle = "#facc15";
        octx.fill();
      }
    }
    drawMiniNode(rootNode, true);
    canvas._mmCache = { root: rootNode, w: mmW, h: mmH, dpr, canvas: off };
  }

  ctx.drawImage(canvas._mmCache.canvas, mmX, mmY, mmW, mmH);
  // Viewport rectangle on minimap
  const vx0 = Math.max(0, Math.min(1, 0.5 - panX - 0.5 / z));
  const vx1 = Math.max(0, Math.min(1, 0.5 - panX + 0.5 / z));
  const vy0 = Math.max(0, Math.min(1, 0.5 - panY - 0.5 / z));
  const vy1 = Math.max(0, Math.min(1, 0.5 - panY + 0.5 / z));
  const rx = mmX + mmPad + vx0 * mmIW;
  const ry = mmY + mmPad + vy0 * mmIH;
  const rw = Math.max(4, (vx1 - vx0) * mmIW);
  const rh = Math.max(4, (vy1 - vy0) * mmIH);
  ctx.fillStyle = "rgba(56, 189, 248, 0.16)";
  ctx.fillRect(rx, ry, rw, rh);
  ctx.strokeStyle = z > 1.01 ? "#38bdf8" : "rgba(148, 163, 184, 0.6)";
  ctx.lineWidth = 1.4;
  ctx.strokeRect(rx, ry, rw, rh);
  ctx.fillStyle = "#94a3b8";
  ctx.font = "9px JetBrains Mono, monospace";
  ctx.fillText(z > 1.01 ? `${z.toFixed(1)}×` : "MAP", mmX + 5, mmY + 11);

  const hitMinimap = (px, py) => px >= mmX && px <= mmX + mmW && py >= mmY && py <= mmY + mmH;
  const panFromMinimap = (px, py) => {
    const nx = Math.max(0, Math.min(1, (px - (mmX + mmPad)) / mmIW));
    const ny = Math.max(0, Math.min(1, (py - (mmY + mmPad)) / mmIH));
    if ((state.treeZoom || 1) <= 1.01) state.treeZoom = 4.0;
    state.treePanX = clampTreePan(0.5 - nx, state.treeZoom);
    state.treePanY = clampTreePan(0.5 - ny, state.treeZoom);
    drawTreesAndScatter();
  };

  // Proportional 2D Wheel Zoom & Drag Pan on Tree Canvas + Minimap Navigation
  canvas.onwheel = (evt) => {
    evt.preventDefault();
    const r = canvas.getBoundingClientRect();
    const rawX = evt.clientX - r.left;
    const rawY = evt.clientY - r.top;
    const prevZ = Math.max(1.0, state.treeZoom || 1.0);
    const factor = evt.deltaY < 0 ? 1.25 : 0.8;
    const nextZ = Math.max(1.0, Math.min(25.0, prevZ * factor));

    if (hitMinimap(rawX, rawY)) {
      const nx = Math.max(0, Math.min(1, (rawX - (mmX + mmPad)) / mmIW));
      const ny = Math.max(0, Math.min(1, (rawY - (mmY + mmPad)) / mmIH));
      state.treeZoom = nextZ;
      if (nextZ <= 1.01) {
        state.treePanX = 0;
        state.treePanY = 0;
      } else {
        state.treePanX = clampTreePan(0.5 - nx, nextZ);
        state.treePanY = clampTreePan(0.5 - ny, nextZ);
      }
      drawTreesAndScatter();
      return;
    }

    const mx = Math.max(pad.l, Math.min(W - pad.r, rawX));
    const my = Math.max(pad.t, Math.min(H - pad.b, rawY));
    const screenFracX = (mx - pad.l) / pw;
    const screenFracY = (my - pad.t) / ph;
    const anchorNx = (screenFracX - 0.5) / prevZ + 0.5 - (state.treePanX || 0);
    const anchorNy = (screenFracY - 0.5) / prevZ + 0.5 - (state.treePanY || 0);
    state.treeZoom = nextZ;
    if (nextZ <= 1.01) {
      state.treePanX = 0;
      state.treePanY = 0;
    } else {
      const nextPanX = (screenFracX - 0.5) / nextZ + 0.5 - anchorNx;
      const nextPanY = (screenFracY - 0.5) / nextZ + 0.5 - anchorNy;
      state.treePanX = clampTreePan(nextPanX, nextZ);
      state.treePanY = clampTreePan(nextPanY, nextZ);
    }
    drawTreesAndScatter();
  };

  let dragMoved = false;
  canvas.onmousedown = (evt) => {
    dragMoved = false;
    const r = canvas.getBoundingClientRect();
    const downX = evt.clientX - r.left;
    const downY = evt.clientY - r.top;

    if (hitMinimap(downX, downY)) {
      dragMoved = true;
      panFromMinimap(downX, downY);
      const onMmMove = (e2) => {
        panFromMinimap(e2.clientX - r.left, e2.clientY - r.top);
      };
      const onMmUp = () => {
        window.removeEventListener("mousemove", onMmMove);
        window.removeEventListener("mouseup", onMmUp);
      };
      window.addEventListener("mousemove", onMmMove);
      window.addEventListener("mouseup", onMmUp);
      return;
    }

    const startX = evt.clientX;
    const startY = evt.clientY;
    const origPanX = state.treePanX || 0;
    const origPanY = state.treePanY || 0;
    const onMove = (e2) => {
      const dx = e2.clientX - startX;
      const dy = e2.clientY - startY;
      if (Math.abs(dx) > 3 || Math.abs(dy) > 3) dragMoved = true;
      const curZ = Math.max(1, state.treeZoom);
      state.treePanX = clampTreePan(origPanX + dx / (pw * curZ), state.treeZoom);
      state.treePanY = clampTreePan(origPanY + dy / (ph * curZ), state.treeZoom);
      drawTreesAndScatter();
    };
    const onUp = () => {
      window.removeEventListener("mousemove", onMove);
      window.removeEventListener("mouseup", onUp);
    };
    window.addEventListener("mousemove", onMove);
    window.addEventListener("mouseup", onUp);
  };

  canvas.onmousemove = (evt) => {
    if (evt.buttons > 0) return;
    const r = canvas.getBoundingClientRect();
    const mx = evt.clientX - r.left;
    const my = evt.clientY - r.top;
    if (hitMinimap(mx, my)) {
      canvas.style.cursor = (state.treeZoom || 1) > 1.01 ? "grab" : "zoom-in";
      hideTooltip();
      return;
    }
    let best = null;
    let bestD2 = 100;
    for (const item of clickableNodes) {
      const dNode2 = (item.x - mx) ** 2 + (item.y - my) ** 2;
      let dSeg2 = dNode2;
      if (mx >= Math.min(item.x0, item.x) && mx <= Math.max(item.x0, item.x)) {
        dSeg2 = (item.y - my) ** 2;
      }
      const d2 = Math.min(dNode2, dSeg2);
      if (d2 < bestD2) {
        bestD2 = d2;
        best = item;
      }
    }
    const nextHover = best ? best.node.name : null;
    if (state.treeHoveredBranch !== nextHover) {
      state.treeHoveredBranch = nextHover;
      drawTreesAndScatter();
    }
    if (best) {
      canvas.style.cursor = "pointer";
      const n = best.node;
      const br = resMap?.branchesById?.[n.name];
      const nd = resMap?.nodesById?.[n.name];
      const lf = resMap?.leavesById?.[n.name];
      const [pos1, pos2] = state.selectedPair;
      let phaceHtml = "";
      if (br) {
        const zTxt =
          br.z_flag === 1
            ? "Zeroed (Pos i Singleton)"
            : br.z_flag === 2
            ? "Zeroed (Pos j Singleton)"
            : br.z_flag >= 3
            ? "Zeroed (Incompatible Gap)"
            : "Active";
        phaceHtml = `
          <div style="margin-top:4px;border-top:1px solid #334155;padding-top:4px;">
            <div style="color:#facc15;">Branch <b>${br.parent} → ${br.id}</b> (b=${br.len}, w_tol=${br.w_tol})</div>
            <div>Pos ${pos1}: <b>${br.aa1}</b> | C_raw=${br.c1_raw} → C_eff=<b>${br.c1_eff}</b> (aff=${br.aff1})</div>
            <div>Pos ${pos2}: <b>${br.aa2}</b> | C_raw=${br.c2_raw} → C_eff=<b>${br.c2_eff}</b> (aff=${br.aff2})</div>
            <div>WCCC Weight W_b=<b>${br.W}</b> | Cov Contrib=<b>${br.cov}</b> (${zTxt})</div>
          </div>`;
      }
      if (nd) {
        phaceHtml += `<div style="color:#38bdf8;">ASR Node ${nd.id}: Pos ${pos1}=${nd.b1_aa}(${nd.b1_p}) | Pos ${pos2}=${nd.b2_aa}(${nd.b2_p})</div>`;
      } else if (lf) {
        phaceHtml += `<div style="color:#22c55e;">Leaf AA: Pos ${pos1}='${lf.aa1}' | Pos ${pos2}='${lf.aa2}'</div>`;
      }
      showTooltip(
        evt,
        `<div><strong>${best.isLeaf ? n.target : `Internal Clade ${n.name}`}</strong></div>
         <div>${
           best.isLeaf
             ? `Tip ID: ${n.name} | Identity: ${(n.identity * 100).toFixed(1)}%`
             : `Clade Leaves: ${n.n_leaves} (${n.n_shared} shared) | Split: ${(n.split_status || "").toUpperCase()}`
         }</div>
         ${phaceHtml}
         <div style="color:var(--gold);margin-top:3px;">Click to inspect full branch details ↓</div>`
      );
    } else {
      canvas.style.cursor = "default";
      hideTooltip();
    }
  };

  canvas.onmouseleave = () => {
    hideTooltip();
    if (state.treeHoveredBranch) {
      state.treeHoveredBranch = null;
      drawTreesAndScatter();
    }
  };

  canvas.onclick = (evt) => {
    if (dragMoved) return;
    const r = canvas.getBoundingClientRect();
    const mx = evt.clientX - r.left;
    const my = evt.clientY - r.top;
    let best = null;
    let bestD2 = 100;
    for (const item of clickableNodes) {
      const dNode2 = (item.x - mx) ** 2 + (item.y - my) ** 2;
      let dSeg2 = dNode2;
      if (mx >= Math.min(item.x0, item.x) && mx <= Math.max(item.x0, item.x)) {
        dSeg2 = (item.y - my) ** 2;
      }
      const d2 = Math.min(dNode2, dSeg2);
      if (d2 < bestD2) {
        bestD2 = d2;
        best = item;
      }
    }
    if (best) {
      state.selectedTreeBranch = { run: runKey, id: best.node.name, node: best.node };
      if (best.isLeaf && best.node.sha) {
        state.selectedSha = best.node.sha;
        renderSelectedBanner();
        drawHitScatter();
        drawMsaVirtualCanvas();
      }
      renderTreeActiveCladesBar();
      drawTreesAndScatter();
      renderTreeBranchInspector();
    }
  };
}

function drawBranchCoMutationScatter(canvasId, resMap) {
  const canvas = document.getElementById(canvasId);
  if (!canvas) return;

  const dpr = window.devicePixelRatio || 1;
  const rect = canvas.getBoundingClientRect();
  const W = Math.max(300, rect.width || 340);
  const H = 435;
  canvas.width = W * dpr;
  canvas.height = H * dpr;
  canvas.style.height = `${H}px`;

  const ctx = canvas.getContext("2d");
  ctx.scale(dpr, dpr);
  ctx.fillStyle = "#080c14";
  ctx.fillRect(0, 0, W, H);

  const [p1, p2] = state.selectedPair;
  const qseq = state.stages25Data?.query_sequence || state.compareData?.query_sequence || "";
  const qAa1 = qseq[p1 - 1] || "";
  const qAa2 = qseq[p2 - 1] || "";

  const pad = { l: 46, r: 16, t: 30, b: 38 };
  const pw = W - pad.l - pad.r;
  const ph = H - pad.t - pad.b;

  const maxVal = 1.05;
  const xOf = (v) => pad.l + (Math.max(0, Math.min(maxVal, v)) / maxVal) * pw;
  const yOf = (v) => pad.t + ph - (Math.max(0, Math.min(maxVal, v)) / maxVal) * ph;

  // 1. Shaded Co-Change Quadrant: C1 >= 0.2 and C2 >= 0.2
  const xCut = xOf(0.2);
  const yCut = yOf(0.2);
  const x1 = xOf(1.0);
  const y1 = yOf(1.0);

  ctx.fillStyle = "rgba(34, 197, 94, 0.10)";
  ctx.fillRect(xCut, y1, x1 - xCut, yCut - y1);
  ctx.strokeStyle = "rgba(34, 197, 94, 0.45)";
  ctx.setLineDash([3, 3]);
  ctx.strokeRect(xCut, y1, x1 - xCut, yCut - y1);
  ctx.setLineDash([]);

  ctx.fillStyle = "rgba(34, 197, 94, 0.75)";
  ctx.font = "9.5px JetBrains Mono, monospace";
  ctx.fillText("Co-Change Core", xCut + 6, y1 + 14);

  // 2. Cutoff lines at 0.2
  ctx.strokeStyle = "rgba(148, 163, 184, 0.25)";
  ctx.setLineDash([2, 3]);
  ctx.beginPath();
  ctx.moveTo(xCut, pad.t);
  ctx.lineTo(xCut, pad.t + ph);
  ctx.moveTo(pad.l, yCut);
  ctx.lineTo(pad.l + pw, yCut);
  ctx.stroke();
  ctx.setLineDash([]);

  // Plot area border
  ctx.strokeStyle = "rgba(148, 163, 184, 0.2)";
  ctx.strokeRect(pad.l, pad.t, pw, ph);

  // Grid tick marks
  ctx.fillStyle = "#94a3b8";
  ctx.font = "9.5px JetBrains Mono, monospace";
  ctx.textAlign = "center";
  [0.0, 0.2, 0.5, 0.8, 1.0].forEach((v) => {
    ctx.fillText(v.toFixed(1), xOf(v), pad.t + ph + 13);
  });
  ctx.textAlign = "right";
  [0.0, 0.2, 0.5, 0.8, 1.0].forEach((v) => {
    ctx.fillText(v.toFixed(1), pad.l - 6, yOf(v) + 3);
  });

  // Axis labels
  ctx.fillStyle = "#facc15";
  ctx.textAlign = "center";
  ctx.fillText(`C_{b,${p1}} (${qAa1}${p1}) →`, pad.l + pw / 2, H - 8);

  ctx.save();
  ctx.translate(14, pad.t + ph / 2);
  ctx.rotate(-Math.PI / 2);
  ctx.fillStyle = "#38bdf8";
  ctx.fillText(`C_{b,${p2}} (${qAa2}${p2}) →`, 0, 0);
  ctx.restore();

  // 3. Plot branches
  const branches = Object.values(resMap?.branchesById || {});
  const scatterPts = [];

  for (const b of branches) {
    const c1 = b.c1_raw || 0;
    const c2 = b.c2_raw || 0;
    const sx = xOf(c1);
    const sy = yOf(c2);
    const isCo = c1 >= 0.2 && c2 >= 0.2;
    const isZeroed = b.z_flag > 0;
    const isSel = state.selectedTreeBranch?.id === b.id || state.treeHoveredBranch === b.id;

    scatterPts.push({ sx, sy, b, isCo, isZeroed, isSel });

    // Invariant branches clustered near 0
    if (c1 < 0.05 && c2 < 0.05) {
      ctx.beginPath();
      ctx.arc(sx, sy, 1.2, 0, Math.PI * 2);
      ctx.fillStyle = "rgba(100, 116, 139, 0.35)";
      ctx.fill();
      continue;
    }

    ctx.beginPath();
    const r = isSel ? 6.5 : isCo ? 4.5 : isZeroed ? 3.5 : 3.0;
    ctx.arc(sx, sy, r, 0, Math.PI * 2);

    if (isZeroed) {
      ctx.fillStyle = "rgba(249, 115, 22, 0.85)";
      ctx.fill();
      ctx.strokeStyle = "#ffffff";
      ctx.lineWidth = 1;
      ctx.stroke();
    } else if (isCo) {
      ctx.fillStyle = "#22c55e";
      ctx.fill();
      ctx.strokeStyle = "#ffffff";
      ctx.lineWidth = isSel ? 2 : 1;
      ctx.stroke();
    } else if (c1 >= 0.2) {
      ctx.fillStyle = "#facc15";
      ctx.fill();
    } else {
      ctx.fillStyle = "#38bdf8";
      ctx.fill();
    }

    if (isSel) {
      ctx.strokeStyle = "#ffffff";
      ctx.lineWidth = 2;
      ctx.beginPath();
      ctx.arc(sx, sy, 8.5, 0, Math.PI * 2);
      ctx.stroke();
    }
  }

  // Header Title
  ctx.fillStyle = "#cbd5e1";
  ctx.textAlign = "left";
  ctx.font = "bold 10.5px JetBrains Mono, monospace";
  const nCo = branches.filter((b) => b.c1_eff >= 0.2 && b.c2_eff >= 0.2).length;
  ctx.fillText(`Co-Mutations: ${nCo} branches (Green)`, 10, 16);

  // Mouse interaction
  canvas.onmousemove = (evt) => {
    const r = canvas.getBoundingClientRect();
    const mx = evt.clientX - r.left;
    const my = evt.clientY - r.top;
    let closest = null;
    let minDist = 12;
    for (const pt of scatterPts) {
      const d = Math.hypot(pt.sx - mx, pt.sy - my);
      if (d < minDist) {
        minDist = d;
        closest = pt;
      }
    }
    if (closest) {
      canvas.style.cursor = "pointer";
      canvas.title = `Branch ${closest.b.parent} → ${closest.b.id}\nC_${p1}=${closest.b.c1_raw.toFixed(2)}, C_${p2}=${closest.b.c2_raw.toFixed(2)}\nCov: ${closest.b.cov.toFixed(3)}\n${closest.isZeroed ? "Zeroed by PHACE gate" : closest.isCo ? "Co-Change Branch" : "Single Mutation"}`;
      if (state.treeHoveredBranch !== closest.b.id) {
        state.treeHoveredBranch = closest.b.id;
        drawTreesAndScatter();
      }
    } else {
      canvas.style.cursor = "default";
      canvas.title = "";
      if (state.treeHoveredBranch) {
        state.treeHoveredBranch = null;
        drawTreesAndScatter();
      }
    }
  };

  canvas.onclick = (evt) => {
    const r = canvas.getBoundingClientRect();
    const mx = evt.clientX - r.left;
    const my = evt.clientY - r.top;
    for (const pt of scatterPts) {
      if (Math.hypot(pt.sx - mx, pt.sy - my) < 12) {
        focusTreeOnBranch("b", pt.b.id);
        break;
      }
    }
  };
}

function renderTreeBranchInspector() {
  const body22a = document.getElementById("sec2_2aBody");
  if (body22a && body22a.style.display === "none") return;
  const box = document.getElementById("treeBranchInspector");
  if (!box) return;
  const mapB = state.treeResMapB;
  const mapA = state.treeResMapA;
  if (!mapB && !mapA) {
    box.innerHTML = `<div style="color:var(--muted);font-size:11px;">Click any branch or internal node on Tree A or Tree B to inspect the exact intersection of Upstream Parameters and PHACE Ancestral Reconstruction / WCCC Math.</div>`;
    return;
  }

  // Default to highest co-changing branch in Run B if none selected yet
  if (!state.selectedTreeBranch || !(mapB?.branchesById?.[state.selectedTreeBranch.id] || mapA?.branchesById?.[state.selectedTreeBranch.id])) {
    const activeMap = mapB || mapA;
    const runKey = mapB ? "b" : "a";
    const allBr = Object.values(activeMap.branchesById || {});
    allBr.sort((a, b) => (b.cov || 0) - (a.cov || 0) || (b.c1_eff + b.c2_eff) - (a.c1_eff + a.c2_eff));
    if (allBr.length > 0) {
      state.selectedTreeBranch = { run: runKey, id: allBr[0].id };
    }
  }

  const sel = state.selectedTreeBranch;
  if (!sel) return;
  const resMap = sel.run === "a" ? mapA : mapB;
  if (!resMap) return;

  const br = resMap.branchesById[sel.id];
  if (!br) {
    box.innerHTML = `<div style="color:var(--muted);">Selected root node <b>${sel.id}</b> (Midpoint Root = <b>${resMap.root_mid_label}</b>). Click any child branch or internal node to inspect branch transition equations.</div>`;
    return;
  }

  const parentNd = resMap.nodesById[br.parent];
  const childNd = resMap.nodesById[br.id];
  const childLf = resMap.leavesById[br.id];
  const [p1, p2] = state.selectedPair;
  const qseq = state.stages25Data?.query_sequence || state.compareData?.query_sequence || "";

  // Find tree node metadata (split_status, n_leaves, n_shared, target)
  const td = state.compareData?.tree_diff;
  const treeRoot = sel.run === "a" ? td?.tree_a : td?.tree_b;
  let treeNode = null;
  function findN(n) {
    if (n.name === sel.id) treeNode = n;
    if (n.children) for (const c of n.children) findN(c);
  }
  if (treeRoot) findN(treeRoot);

  const isLeaf = !!childLf;
  const zReason =
    br.z_flag === 1
      ? `ZEROED BY PHACE.R: Pos ${p1} is a terminal singleton & C₁ − C₂ ≥ 0.5`
      : br.z_flag === 2
      ? `ZEROED BY PHACE.R: Pos ${p2} is a terminal singleton & C₂ − C₁ ≥ 0.5`
      : br.z_flag === 3
      ? `ZEROED BY PHACE.R: Pos ${p1} has incompatible indel gap ('X-') while Pos ${p2} has amino acid substitution`
      : br.z_flag === 4
      ? `ZEROED BY PHACE.R: Pos ${p2} has incompatible indel gap ('X-') while Pos ${p1} has amino acid substitution`
      : "ACTIVE IN WCCC (Passed Singleton & Indel Compatibility Gates)";

  const p1Parent20 = parentNd ? `${parentNd.b1_aa} (${parentNd.b1_p.toFixed(2)})${parentNd.b1_2 ? `, ${parentNd.b1_2}` : ""}` : "—";
  const p1Child20 = childNd
    ? `${childNd.b1_aa} (${childNd.b1_p.toFixed(2)})${childNd.b1_2 ? `, ${childNd.b1_2}` : ""}`
    : childLf
    ? `'${childLf.aa1}' (Observed Leaf AA)`
    : "—";
  const p1ParentM1 = parentNd ? `'${parentNd.m1_s1}' (p_C=${parentNd.m1_pC1.toFixed(3)}, p_A=${(1 - parentNd.m1_pC1).toFixed(3)})` : "—";
  const p1ChildM1 = childNd
    ? `'${childNd.m1_s1}' (p_C=${childNd.m1_pC1.toFixed(3)}, p_A=${(1 - childNd.m1_pC1).toFixed(3)})`
    : childLf
    ? `'${childLf.m1_1}' (Leaf MSA1 Recoded)`
    : "—";

  const p2Parent20 = parentNd ? `${parentNd.b2_aa} (${parentNd.b2_p.toFixed(2)})${parentNd.b2_2 ? `, ${parentNd.b2_2}` : ""}` : "—";
  const p2Child20 = childNd
    ? `${childNd.b2_aa} (${childNd.b2_p.toFixed(2)})${childNd.b2_2 ? `, ${childNd.b2_2}` : ""}`
    : childLf
    ? `'${childLf.aa2}' (Observed Leaf AA)`
    : "—";
  const p2ParentM1 = parentNd ? `'${parentNd.m1_s2}' (p_C=${parentNd.m1_pC2.toFixed(3)}, p_A=${(1 - parentNd.m1_pC2).toFixed(3)})` : "—";
  const p2ChildM1 = childNd
    ? `'${childNd.m1_s2}' (p_C=${childNd.m1_pC2.toFixed(3)}, p_A=${(1 - childNd.m1_pC2).toFixed(3)})`
    : childLf
    ? `'${childLf.m1_2}' (Leaf MSA1 Recoded)`
    : "—";

  const isSingleCol = state.treeLayoutView === "single" || state.treeBranchMode === "single_col" || state.treeBranchMode === "pos1_asr";
  const col = state.treeFocusColumn || state.selectedPair[0] || 1;
  const colAa = qseq[col - 1] || "";

  let col2Html = "";
  let col3Html = "";

  if (isSingleCol) {
    const isMut = (br.aa1 && br.aa1 !== "--" && br.aa1 !== "");
    col2Html = `
      <div class="intersect-card">
        <div style="font-weight:700;color:var(--gold);margin-bottom:6px;border-bottom:1px solid var(--border);padding-bottom:4px;">
          2. Residue Site ${colAa}${col} Ancestral Reconstruction
        </div>
        <div>Ancestral 20-AA State (<code>_BASE.state</code>): <b>${p1Parent20} → ${p1Child20}</b></div>
        <div>Binary <code>MSA1</code> State (<code>_MSA1.state</code>): <b>${p1ParentM1} → ${p1ChildM1}</b></div>
        <div>Indel <code>MSA2</code> p(Gap): <b>${parentNd ? parentNd.m2_pG1.toFixed(3) : "—"} → ${childNd ? childNd.m2_pG1.toFixed(3) : childLf?.aa1 === "-" ? "1.000" : "0.000"}</b></div>
        <div style="margin-top:5px;border-top:1px dashed var(--border);padding-top:5px;">
          <div>Substitution Event: <b style="color:${isMut ? "var(--gold)" : "var(--green)"};">${isMut ? `MUTATION (${br.aa1[0]} → ${br.aa1[1]})` : "INVARIANT (Conserved)"}</b></div>
          <div>Discrete Transition: <code>${br.aa1 || "--"}</code></div>
        </div>
      </div>
    `;

    col3Html = `
      <div class="intersect-card">
        <div style="font-weight:700;color:var(--green);margin-bottom:6px;border-bottom:1px solid var(--border);padding-bottom:4px;">
          3. Substitution Severity &amp; Clade Evolutionary Impact
        </div>
        <div><code>TotalChange</code> Score C_{b,${col}}: Raw <b>${br.c1_raw.toFixed(4)}</b> → Effective <b>${br.c1_eff.toFixed(4)}</b></div>
        <div>Descendant Clade Size: <b>${br.aff1} ${br.aff1 === 1 ? "leaf" : "leaves"}</b> ${br.sing1 ? '<span style="color:var(--orange);font-weight:700;">(Terminal Singleton)</span>' : ""}</div>
        <div>Branch Mutation Fraction: <b>${((br.aff1 / (treeNode?.n_leaves || 1)) * 100).toFixed(1)}%</b> of subtree</div>
        <div style="margin-top:5px;border-top:1px dashed var(--border);padding-top:5px;">
          <div>Tolerance Weight w_n = exp(-d_n²/d̄²): <b>${br.w_tol.toFixed(4)}</b></div>
          <div>Branch Weight w_base: <b>${br.w_base.toFixed(3)}</b></div>
        </div>
      </div>
    `;
  } else {
    const dist3D = getResidueDistance(p1, p2);
    let dist3DHtml = "—";
    if (dist3D != null) {
      const isContact = dist3D <= 8.0;
      const isNon = dist3D >= 16.0;
      const col = isContact ? "var(--green)" : isNon ? "var(--rose)" : "var(--gold)";
      const tag = isContact ? "True Contact (≤ 8.0 Å)" : isNon ? "Non-contact (≥ 16.0 Å)" : "Ambiguous Zone (8-16 Å)";
      dist3DHtml = `<b style="color:${col};">${dist3D.toFixed(1)} Å</b> <span style="font-size:10px;color:${col};">(${tag})</span>`;
    }

    col2Html = `
      <div class="intersect-card">
        <div style="font-weight:700;color:var(--gold);margin-bottom:6px;border-bottom:1px solid var(--border);padding-bottom:4px;">
          2. Residue Pos ${p1} (Query ${qseq[p1 - 1] || ""}${p1}) on Branch ${br.parent} → ${br.id}
        </div>
        <div>20-AA ASR (<code>_BASE.state</code>): <b>${p1Parent20} → ${p1Child20}</b></div>
        <div>Binary <code>MSA1</code> (<code>_MSA1.state</code>): <b>${p1ParentM1} → ${p1ChildM1}</b></div>
        <div>Indel <code>MSA2</code> p(Gap): <b>${parentNd ? parentNd.m2_pG1.toFixed(3) : "—"} → ${childNd ? childNd.m2_pG1.toFixed(3) : childLf?.aa1 === "-" ? "1.000" : "0.000"}</b></div>
        <div style="margin-top:5px;border-top:1px dashed var(--border);padding-top:5px;">
          <div>Discrete Transition (<code>aa_change</code>): <b style="color:var(--gold);">${br.aa1}</b> | Clade Size: <b>${br.aff1}</b> ${br.sing1 ? '<span style="color:var(--orange);">(Singleton!)</span>' : ""}</div>
          <div><code>TotalChange</code> C_{b,${p1}}: Raw <b>${br.c1_raw.toFixed(4)}</b> → Effective <b>${br.c1_eff.toFixed(4)}</b></div>
        </div>
      </div>
    `;

    col3Html = `
      <div class="intersect-card">
        <div style="font-weight:700;color:var(--green);margin-bottom:6px;border-bottom:1px solid var(--border);padding-bottom:4px;">
          3. Residue Pos ${p2} (Query ${qseq[p2 - 1] || ""}${p2}) &amp; Pair WCCC Synthesis
        </div>
        <div>20-AA ASR (<code>_BASE.state</code>): <b>${p2Parent20} → ${p2Child20}</b></div>
        <div>Binary <code>MSA1</code> (<code>_MSA1.state</code>): <b>${p2ParentM1} → ${p2ChildM1}</b></div>
        <div>Discrete Transition (<code>aa_change</code>): <b style="color:var(--cyan);">${br.aa2}</b> | Clade Size: <b>${br.aff2}</b> ${br.sing2 ? '<span style="color:var(--orange);">(Singleton!)</span>' : ""}</div>
        <div><code>TotalChange</code> C_{b,${p2}}: Raw <b>${br.c2_raw.toFixed(4)}</b> → Effective <b>${br.c2_eff.toFixed(4)}</b></div>
        <div style="margin-top:5px;border-top:1px dashed var(--border);padding-top:5px;">
          <div>Pair Branch Weight W_b = √(w_b · max(C₁, C₂)): <b>${br.W.toFixed(4)}</b></div>
          <div>Exact WCCC Covariance Term: <b style="color:${br.cov >= 0 ? "var(--green)" : "var(--rose)"};">${br.cov >= 0 ? "+" : ""}${br.cov.toFixed(4)}</b></div>
          <div style="margin-top:3px;">Pair 3D Distance (C_β−C_β): ${dist3DHtml}</div>
        </div>
      </div>
    `;
  }

  box.innerHTML = `
    <div style="display:flex;justify-content:space-between;align-items:center;margin-bottom:8px;flex-wrap:wrap;gap:8px;">
      <div style="font-weight:700;font-size:12.5px;color:var(--gold);">
        🔬 Upstream ↔ PHACE Branch Intersection Inspector — Run ${sel.run.toUpperCase()} Branch <code>${br.parent} → ${br.id}</code>
        ${isLeaf && treeNode?.target ? `<span style="color:var(--text);">(${treeNode.target})</span>` : ""}
      </div>
      <div style="font-size:11px;font-family:var(--font-mono);color:${br.z_flag > 0 ? "var(--orange)" : "var(--green)"};font-weight:700;">
        ${zReason}
      </div>
    </div>

    <div class="intersection-grid">
      <!-- Column 1: Upstream Controlled Parameters -->
      <div class="intersect-card">
        <div style="font-weight:700;color:var(--blue);margin-bottom:6px;border-bottom:1px solid var(--border);padding-bottom:4px;">
          1. Upstream Parameters (Homologs → MSA → Tree)
        </div>
        <div>Branch Edge: <b>${br.parent} → ${br.id}</b> (${isLeaf ? "Terminal Leaf" : "Internal Clade"})</div>
        <div>Branch Length (b_e): <b>${br.len.toFixed(5)}</b> subs/site</div>
        <div>Clade Composition: <b>${treeNode?.n_leaves ?? 1} leaves</b> (${treeNode?.n_shared ?? (treeNode?.status === "shared" ? 1 : 0)} shared in A∩B)</div>
        <div>Topology Status: <b style="color:${treeNode?.split_status === "rearranged" ? "var(--rose)" : "var(--green)"};">${
          isLeaf ? (treeNode?.status || "shared").toUpperCase() : (treeNode?.split_status || "preserved").toUpperCase()
        }</b></div>
        <div style="margin-top:5px;border-top:1px dashed var(--border);padding-top:5px;">
          <div>Dist to Midpoint Root (${resMap.root_mid_label}): <b>d_n = ${br.d_root.toFixed(3)}</b> (d̄ = ${resMap.mean_d_root})</div>
          <div><code>ToleranceScore.R</code> Weight: <b>w_n = exp(-d_n²/d̄²) = ${br.w_tol.toFixed(4)}</b></div>
          <div><code>PHACE.R</code> Baseline Weight: <b>w_base = 1/(C̄_b/C̄) = ${br.w_base.toFixed(3)}</b></div>
        </div>
      </div>

      <!-- Column 2 -->
      ${col2Html}

      <!-- Column 3 -->
      ${col3Html}
    </div>
  `;
}

function drawBranchScatter(canvasId, points) {
  const canvas = document.getElementById(canvasId);
  if (!canvas || !points) return;

  const dpr = window.devicePixelRatio || 1;
  const rect = canvas.getBoundingClientRect();
  const W = Math.max(300, rect.width || 350);
  const H = 435;
  canvas.width = W * dpr;
  canvas.height = H * dpr;
  canvas.style.height = `${H}px`;

  const ctx = canvas.getContext("2d");
  ctx.scale(dpr, dpr);
  ctx.clearRect(0, 0, W, H);

  const isTerm = state.branchScatterMode === "terminal";
  const xs = points.map((p) => (isTerm ? p.terminal_a : p.rtt_a));
  const ys = points.map((p) => (isTerm ? p.terminal_b : p.rtt_b));
  const maxVal = Math.max(0.05, ...xs, ...ys) * 1.05;

  const pad = { l: 48, r: 16, t: 28, b: 36 };
  const pw = W - pad.l - pad.r;
  const ph = H - pad.t - pad.b;

  const xOf = (v) => pad.l + (v / maxVal) * pw;
  const yOf = (v) => pad.t + ph - (v / maxVal) * ph;

  ctx.strokeStyle = "rgba(148, 163, 184, 0.35)";
  ctx.setLineDash([4, 4]);
  ctx.beginPath();
  ctx.moveTo(xOf(0), yOf(0));
  ctx.lineTo(xOf(maxVal), yOf(maxVal));
  ctx.stroke();
  ctx.setLineDash([]);

  ctx.strokeStyle = "rgba(148, 163, 184, 0.2)";
  ctx.strokeRect(pad.l, pad.t, pw, ph);

  ctx.fillStyle = "#cbd5e1";
  ctx.font = "11px JetBrains Mono, monospace";
  ctx.fillText(
    isTerm ? "Shared Leaves: Terminal b_A vs b_B" : "Shared Leaves: Root-to-Tip d_A vs d_B",
    pad.l,
    16
  );

  const spots = [];
  for (const p of points) {
    const xv = isTerm ? p.terminal_a : p.rtt_a;
    const yv = isTerm ? p.terminal_b : p.rtt_b;
    const cx = xOf(xv);
    const cy = yOf(yv);
    const isSel = p.sha === state.selectedSha;
    const isQ = p.status === "query";

    ctx.beginPath();
    ctx.arc(cx, cy, isSel ? 6 : isQ ? 5 : 2.8, 0, Math.PI * 2);
    ctx.fillStyle = isSel || isQ ? COLORS.query : "rgba(56, 189, 248, 0.72)";
    ctx.fill();
    spots.push({ cx, cy, p });
  }

  canvas.onmousemove = (evt) => {
    const r = canvas.getBoundingClientRect();
    const mx = evt.clientX - r.left;
    const my = evt.clientY - r.top;
    let best = null;
    let bestD2 = 64;
    for (const sp of spots) {
      const d2 = (sp.cx - mx) ** 2 + (sp.cy - my) ** 2;
      if (d2 < bestD2) {
        bestD2 = d2;
        best = sp.p;
      }
    }
    if (best) {
      showTooltip(
        evt,
        `<div><strong>${best.target}</strong></div>
         <div>Terminal branch A → B: <b>${best.terminal_a.toFixed(5)} → ${best.terminal_b.toFixed(5)}</b></div>
         <div>Root-to-Tip A → B: <b>${best.rtt_a.toFixed(4)} → ${best.rtt_b.toFixed(4)}</b></div>`
      );
    } else {
      hideTooltip();
    }
  };
  canvas.onmouseleave = hideTooltip;
  canvas.onclick = (evt) => {
    const r = canvas.getBoundingClientRect();
    const mx = evt.clientX - r.left;
    const my = evt.clientY - r.top;
    for (const sp of spots) {
      if ((sp.cx - mx) ** 2 + (sp.cy - my) ** 2 < 64) {
        selectEntitySha(sp.p.sha);
        return;
      }
    }
  };
}

// ============================================================================
// SECTION 2.1: ANCESTRAL TOLERANCE & MSA1/MSA2 BINARY RECODING
// ============================================================================
function setToleranceViewMode(mode) {
  state.tolViewMode = mode;
  drawToleranceHeatmap();
}

function renderStage2_1() {
  const bodyEl = document.getElementById("sec2_1Body");
  if (bodyEl && bodyEl.style.display === "none") return;
  const s21 = state.stages25Data?.stage2_1_tolerance;
  const kpiEl = document.getElementById("sec2_1Kpis");
  if (!s21 || (!s21.available_a && !s21.available_b)) {
    if (kpiEl) {
      kpiEl.innerHTML = `<div class="kpi-card" style="grid-column: 1 / -1;"><div class="kpi-label">Stage 2.1 Tolerance</div><div class="kpi-value">Tolerance scores not computed yet.</div></div>`;
    }
    return;
  }

  const missingId = !s21.available_a ? state.runAId : (!s21.available_b ? state.runBId : null);
  const pendingBanner = missingId ? `
    <div class="kpi-card" style="grid-column: 1 / -1; display:flex; align-items:center; justify-content:space-between; background:rgba(56,189,248,0.08); border-color:var(--blue);">
      <div>
        <div class="kpi-label" style="color:var(--blue); font-weight:700;">Stage 2 PHACE Not Yet Computed for <b>${missingId}</b></div>
        <div class="kpi-sub">Showing Run A reference tolerance below. Click the button to run IQ-TREE ASR + Tolerance + MSA1/MSA2 + WCCC.</div>
      </div>
      <button class="btn btn-primary" onclick="computePhaceForRun('${missingId}')">⚡ Compute Stage 2–5 PHACE for ${missingId}</button>
    </div>
  ` : "";

  kpiEl.innerHTML = `
    ${pendingBanner}
    <div class="kpi-card">
      <div class="kpi-label">Dominant AA Changes</div>
      <div class="kpi-value">${s21.dom_changed_cols ?? 0} / ${state.stages25Data.query_length} cols</div>
      <div class="kpi-sub">Columns where most frequent AA changed</div>
    </div>
    <div class="kpi-card">
      <div class="kpi-label">Tolerated (C↔A) Class Flips</div>
      <div class="kpi-value" style="color:var(--rose);">${s21.tol_class_flipped_cells ?? 0} / ${s21.total_tol_cells ?? (state.stages25Data.query_length * 20)}</div>
      <div class="kpi-sub">(Pos, AA) cells that flipped C ↔ A in MSA1</div>
    </div>
    <div class="kpi-card">
      <div class="kpi-label">Mean Tolerated AAs / Site</div>
      <div class="kpi-value">${(s21.mean_tolerated_aas_a ?? 0).toFixed(1)} → ${(s21.mean_tolerated_aas_b ?? s21.mean_tolerated_aas_a ?? 0).toFixed(1)}</div>
      <div class="kpi-sub">Out of 20 standard amino acids</div>
    </div>
    <div class="kpi-card">
      <div class="kpi-label">MSA1 Tolerated 'C' Fraction</div>
      <div class="kpi-value" style="color:var(--blue);">${((s21.mean_c_frac_a ?? 0) * 100).toFixed(1)}% → ${((s21.mean_c_frac_b ?? s21.mean_c_frac_a ?? 0) * 100).toFixed(1)}%</div>
      <div class="kpi-sub">Residues recoded as 'C' (Tolerated)</div>
    </div>
    <div class="kpi-card">
      <div class="kpi-label">MSA1 Alternative 'A' Fraction</div>
      <div class="kpi-value" style="color:var(--orange);">${((s21.mean_a_frac_a ?? 0) * 100).toFixed(1)}% → ${((s21.mean_a_frac_b ?? s21.mean_a_frac_a ?? 0) * 100).toFixed(1)}%</div>
      <div class="kpi-sub">Residues recoded as 'A' (Alternative)</div>
    </div>
  `;

  drawToleranceHeatmap();
  drawMsa1Track();
}

function drawToleranceHeatmap() {
  const s21 = state.stages25Data?.stage2_1_tolerance;
  const canvas = document.getElementById("toleranceHeatmapCanvas");
  if (!s21 || (!s21.available_a && !s21.available_b) || !canvas) return;

  const L = state.stages25Data.query_length;
  const aas = s21.aa_order;
  const dpr = window.devicePixelRatio || 1;
  const rect = canvas.getBoundingClientRect();
  const W = Math.max(600, rect.width || 900);
  const H = 260;
  canvas.width = W * dpr;
  canvas.height = H * dpr;
  canvas.style.height = `${H}px`;

  const ctx = canvas.getContext("2d");
  ctx.scale(dpr, dpr);
  ctx.clearRect(0, 0, W, H);

  const pad = { l: 36, r: 14, t: 10, b: 22 };
  const pw = W - pad.l - pad.r;
  const ph = H - pad.t - pad.b;
  const cw = pw / L;
  const ch = ph / 20;

  // AA labels on left
  ctx.font = "10px JetBrains Mono, monospace";
  ctx.fillStyle = "#94a3b8";
  for (let a = 0; a < 20; a++) {
    ctx.fillText(aas[a], 14, pad.t + (a + 0.78) * ch);
  }

  for (let i = 0; i < L; i++) {
    const x = pad.l + i * cw;
    for (let a = 0; a < 20; a++) {
      const y = pad.t + a * ch;
      const ta = s21.run_a.tol_matrix[i][a];
      const tb = s21.run_b.tol_matrix[i][a];
      const clsA = s21.run_a.tol_class[i][a];
      const clsB = s21.run_b.tol_class[i][a];

      if (state.tolViewMode === "delta") {
        const d = tb - ta;
        if (d >= 0) {
          const alpha = Math.min(1, Math.abs(d) * 2.5);
          ctx.fillStyle = `rgba(34, 197, 94, ${alpha})`;
        } else {
          const alpha = Math.min(1, Math.abs(d) * 2.5);
          ctx.fillStyle = `rgba(244, 63, 94, ${alpha})`;
        }
      } else {
        const v = state.tolViewMode === "run_a" ? ta : tb;
        ctx.fillStyle = `rgba(56, 189, 248, ${Math.max(0.04, v * 0.85)})`;
      }
      ctx.fillRect(x, y, Math.ceil(cw), Math.ceil(ch));

      // Mark Dominant AA & Tolerated ('C') class & C<->A flips
      const domAA = state.tolViewMode === "run_a" ? s21.run_a.dom_aa[i] : s21.run_b.dom_aa[i];
      const cls = state.tolViewMode === "run_a" ? clsA : clsB;
      if (aas[a] === domAA) {
        ctx.fillStyle = COLORS.query;
        ctx.fillRect(x + cw * 0.25, y + ch * 0.25, Math.max(2, cw * 0.5), Math.max(2, ch * 0.5));
      } else if (cls === "C") {
        ctx.fillStyle = "#22c55e";
        ctx.fillRect(x + cw * 0.32, y + ch * 0.32, Math.max(1.5, cw * 0.36), Math.max(1.5, ch * 0.36));
      }

      if (state.tolViewMode === "diff" && clsA !== clsB) {
        ctx.strokeStyle = COLORS.rearranged;
        ctx.lineWidth = 1.2;
        ctx.strokeRect(x + 0.5, y + 0.5, Math.max(2, cw - 1), Math.max(2, ch - 1));
      }
    }
  }

  canvas.onmousemove = (evt) => {
    const r = canvas.getBoundingClientRect();
    const mx = evt.clientX - r.left;
    const my = evt.clientY - r.top;
    if (mx < pad.l || mx > W - pad.r || my < pad.t || my > H - pad.b) {
      hideTooltip();
      return;
    }
    const i = Math.max(0, Math.min(L - 1, Math.floor(((mx - pad.l) / pw) * L)));
    const a = Math.max(0, Math.min(19, Math.floor(((my - pad.t) / ph) * 20)));
    const aa = aas[a];
    const ta = s21.run_a.tol_matrix[i][a];
    const tb = s21.run_b.tol_matrix[i][a];
    const ca = s21.run_a.tol_class[i][a];
    const cb = s21.run_b.tol_class[i][a];
    showTooltip(
      evt,
      `<div><strong>Pos ${i + 1} (Query: ${state.stages25Data.query_sequence[i]}), Amino Acid: ${aa}</strong></div>
       <div>Dominant AA: Run A = <b>${s21.run_a.dom_aa[i]}</b> | Run B = <b>${s21.run_b.dom_aa[i]}</b></div>
       <div>Log-Tolerance Score A → B: <b>${ta.toFixed(3)} → ${tb.toFixed(3)}</b> (Δ=${(tb - ta).toFixed(3)})</div>
       <div>MSA1 Binary Class A → B: <b>'${ca}' → '${cb}'</b> ${ca !== cb ? '<span style="color:#f43f5e;">(FLIPPED!)</span>' : ""}</div>`
    );
  };
  canvas.onmouseleave = hideTooltip;
}

function drawMsa1Track() {
  const s21 = state.stages25Data?.stage2_1_tolerance;
  const canvas = document.getElementById("msa1TrackCanvas");
  if (!s21 || !s21.available_a || !s21.available_b || !canvas) return;

  const L = state.stages25Data.query_length;
  const dpr = window.devicePixelRatio || 1;
  const rect = canvas.getBoundingClientRect();
  const W = Math.max(600, rect.width || 900);
  const H = 95;
  canvas.width = W * dpr;
  canvas.height = H * dpr;
  canvas.style.height = `${H}px`;

  const ctx = canvas.getContext("2d");
  ctx.scale(dpr, dpr);
  ctx.clearRect(0, 0, W, H);

  const pad = { l: 36, r: 14, t: 10, b: 18 };
  const pw = W - pad.l - pad.r;
  const ph = H - pad.t - pad.b;
  const xOf = (i) => pad.l + ((i + 0.5) / L) * pw;

  ctx.strokeStyle = "rgba(148, 163, 184, 0.2)";
  ctx.strokeRect(pad.l, pad.t, pw, ph);

  const drawCurve = (arr, color, dash = []) => {
    ctx.beginPath();
    ctx.setLineDash(dash);
    ctx.strokeStyle = color;
    ctx.lineWidth = 1.6;
    for (let i = 0; i < L; i++) {
      const x = xOf(i);
      const y = pad.t + ph - arr[i] * (ph - 4) - 2;
      if (i === 0) ctx.moveTo(x, y);
      else ctx.lineTo(x, y);
    }
    ctx.stroke();
    ctx.setLineDash([]);
  };

  drawCurve(s21.run_a.msa1_c_frac, COLORS.shared);
  drawCurve(s21.run_b.msa1_c_frac, COLORS.added);
  drawCurve(s21.run_a.msa1_a_frac, "rgba(249, 115, 22, 0.55)", [3, 3]);
  drawCurve(s21.run_b.msa1_a_frac, COLORS.dropped);
}

// ============================================================================
// SECTION 2.2: PER-BRANCH CHANGE & PAIRWISE WCCC COEVOLUTION MATRIX
// ============================================================================
function setWcccMatrixMode(mode) {
  state.wcccMatrixMode = mode;
  drawWcccMatrix();
}

function renderStage2_2() {
  const s22 = state.stages25Data?.stage2_2_wccc;
  const kpiEl = document.getElementById("sec2_2Kpis");
  if (!s22 || (!s22.available_a && !s22.available_b)) {
    if (kpiEl) {
      kpiEl.innerHTML = `<div class="kpi-card"><div class="kpi-label">Stage 2.2 WCCC</div><div class="kpi-value">Compute Stage 2 PHACE above to inspect WCCC</div></div>`;
    }
    return;
  }

  const missingId = !s22.available_a ? state.runAId : (!s22.available_b ? state.runBId : null);
  const pendingBanner = missingId ? `
    <div class="kpi-card" style="grid-column: 1 / -1; display:flex; align-items:center; justify-content:space-between; background:rgba(56,189,248,0.08); border-color:var(--blue);">
      <div>
        <div class="kpi-label" style="color:var(--blue); font-weight:700;">Stage 2.2 WCCC Not Yet Computed for <b>${missingId}</b></div>
        <div class="kpi-sub">Showing Run A reference WCCC matrix below.</div>
      </div>
    </div>
  ` : "";

  kpiEl.innerHTML = `
    ${pendingBanner}
    <div class="kpi-card">
      <div class="kpi-label">Pairwise WCCC Correlation (A vs B)</div>
      <div class="kpi-value" style="color:var(--blue);">r = ${(s22.wccc_pearson_r ?? 1.0).toFixed(3)}</div>
      <div class="kpi-sub">Across active co-evolving residue pairs</div>
    </div>
    <div class="kpi-card">
      <div class="kpi-label">Active Pairs (PHACE &gt; -1)</div>
      <div class="kpi-value">${s22.active_pairs_a ?? 0} → ${s22.active_pairs_b ?? s22.active_pairs_a ?? 0}</div>
      <div class="kpi-sub">Gated (-1): ${s22.gated_pairs_a ?? 0} → ${s22.gated_pairs_b ?? s22.gated_pairs_a ?? 0}</div>
    </div>
    <div class="kpi-card">
      <div class="kpi-label">Tree Branches Evaluated</div>
      <div class="kpi-value">${s22.n_branches_a ?? 0} → ${s22.n_branches_b ?? s22.n_branches_a ?? 0}</div>
      <div class="kpi-sub">2M - 1 branches in rooted tree</div>
    </div>
    <div class="kpi-card">
      <div class="kpi-label">Mean Branch Change (C̄)</div>
      <div class="kpi-value">${(s22.general_mean_change_a ?? 0).toFixed(4)} → ${(s22.general_mean_change_b ?? s22.general_mean_change_a ?? 0).toFixed(4)}</div>
      <div class="kpi-sub">Controls baseline branch weight w_b</div>
    </div>
    <div class="kpi-card">
      <div class="kpi-label">Mean Active WCCC Score</div>
      <div class="kpi-value">${(s22.mean_active_wccc_a ?? 0).toFixed(4)} → ${(s22.mean_active_wccc_b ?? s22.mean_active_wccc_a ?? 0).toFixed(4)}</div>
      <div class="kpi-sub">Before pair distance filtering</div>
    </div>
  `;

  drawBranchChangeTrack();
  drawWcccMatrix();
}

function drawBranchChangeTrack() {
  const s22 = state.stages25Data?.stage2_2_wccc;
  const canvas = document.getElementById("branchChangeTrackCanvas");
  if (!s22 || (!s22.available_a && !s22.available_b) || !canvas) return;

  const L = state.stages25Data.query_length;
  const dpr = window.devicePixelRatio || 1;
  const rect = canvas.getBoundingClientRect();
  const W = Math.max(600, rect.width || 900);
  const H = 115;
  canvas.width = W * dpr;
  canvas.height = H * dpr;
  canvas.style.height = `${H}px`;

  const ctx = canvas.getContext("2d");
  ctx.scale(dpr, dpr);
  ctx.clearRect(0, 0, W, H);

  const pad = { l: 42, r: 14, t: 10, b: 20 };
  const pw = W - pad.l - pad.r;
  const ph = H - pad.t - pad.b;
  const xOf = (i) => pad.l + ((i + 0.5) / L) * pw;

  const maxTot = Math.max(10, ...s22.pos_total_change_a, ...s22.pos_total_change_b);
  ctx.strokeStyle = "rgba(148, 163, 184, 0.2)";
  ctx.strokeRect(pad.l, pad.t, pw, ph);

  const drawCurve = (arr, color) => {
    ctx.beginPath();
    ctx.strokeStyle = color;
    ctx.lineWidth = 1.6;
    for (let i = 0; i < L; i++) {
      const x = xOf(i);
      const y = pad.t + ph - (arr[i] / maxTot) * (ph - 4) - 2;
      if (i === 0) ctx.moveTo(x, y);
      else ctx.lineTo(x, y);
    }
    ctx.stroke();
  };

  drawCurve(s22.pos_total_change_a, COLORS.shared);
  drawCurve(s22.pos_total_change_b, COLORS.added);

  // Highlight selectedPair positions
  for (const pos of state.selectedPair) {
    const sx = xOf(pos - 1);
    ctx.strokeStyle = COLORS.query;
    ctx.lineWidth = 1.4;
    ctx.beginPath();
    ctx.moveTo(sx, pad.t);
    ctx.lineTo(sx, pad.t + ph);
    ctx.stroke();
  }

  canvas.onmousemove = (evt) => {
    const r = canvas.getBoundingClientRect();
    const mx = evt.clientX - r.left;
    if (mx < pad.l || mx > W - pad.r) {
      hideTooltip();
      return;
    }
    const i = Math.max(0, Math.min(L - 1, Math.floor(((mx - pad.l) / pw) * L)));
    showTooltip(
      evt,
      `<div><strong>Pos ${i + 1} (${state.stages25Data.query_sequence[i]}${i + 1}) Evolutionary Branch Activity</strong></div>
       <div>Total Branch Change Σ_b C_{b,i}: <b>${s22.pos_total_change_a[i].toFixed(1)} (A) → ${s22.pos_total_change_b[i].toFixed(1)} (B)</b></div>
       <div>Substitution (AC) Branches: <b>${s22.pos_ac_branches_a[i]} → ${s22.pos_ac_branches_b[i]}</b></div>
       <div>Indel Gap (X-) Branches: <b>${s22.pos_gap_X_branches_a[i]} → ${s22.pos_gap_X_branches_b[i]}</b></div>
       <div>Singleton Branches: <b>${s22.pos_singletons_a[i]} → ${s22.pos_singletons_b[i]}</b></div>`
    );
  };
  canvas.onmouseleave = hideTooltip;
}

function drawWcccMatrix() {
  const s22 = state.stages25Data?.stage2_2_wccc;
  const canvas = document.getElementById("wcccMatrixCanvas");
  if (!s22 || (!s22.available_a && !s22.available_b) || !canvas) return;

  const L = state.stages25Data.query_length;
  const matA = s22.matrix_a;
  const matB = s22.matrix_b;

  const dpr = window.devicePixelRatio || 1;
  const rect = canvas.getBoundingClientRect();
  const size = Math.min(460, Math.max(320, rect.width || 420));
  canvas.width = size * dpr;
  canvas.height = size * dpr;
  canvas.style.height = `${size}px`;

  const ctx = canvas.getContext("2d");
  ctx.scale(dpr, dpr);
  ctx.clearRect(0, 0, size, size);

  const pad = 26;
  const pw = size - pad * 2;
  const cell = pw / L;

  for (let r = 0; r < L; r++) {
    for (let c = 0; c < L; c++) {
      if (r === c) {
        ctx.fillStyle = "rgba(148, 163, 184, 0.25)";
        ctx.fillRect(pad + c * cell, pad + r * cell, Math.ceil(cell), Math.ceil(cell));
        continue;
      }
      const va = matA[r][c];
      const vb = matB[r][c];
      if (state.wcccMatrixMode === "delta") {
        if (va <= -0.99 || vb <= -0.99) {
          ctx.fillStyle = "rgba(30, 41, 59, 0.4)";
        } else {
          const d = vb - va;
          if (d >= 0) {
            ctx.fillStyle = `rgba(34, 197, 94, ${Math.min(1, Math.abs(d) * 3.0)})`;
          } else {
            ctx.fillStyle = `rgba(244, 63, 94, ${Math.min(1, Math.abs(d) * 3.0)})`;
          }
        }
      } else {
        // Upper triangle (r < c) = Run A, Lower triangle (r > c) = Run B
        const v = r < c ? va : vb;
        if (v <= -0.99) {
          ctx.fillStyle = "rgba(15, 23, 42, 0.8)";
        } else if (v > 0) {
          const a = Math.min(1, v * 2.2);
          ctx.fillStyle = r < c ? `rgba(56, 189, 248, ${a})` : `rgba(34, 197, 94, ${a})`;
        } else {
          ctx.fillStyle = "rgba(30, 41, 59, 0.35)";
        }
      }
      ctx.fillRect(pad + c * cell, pad + r * cell, Math.ceil(cell), Math.ceil(cell));
    }
  }

  // Highlight selectedPair (p1, p2) in both triangles
  const [p1, p2] = state.selectedPair;
  ctx.strokeStyle = COLORS.query;
  ctx.lineWidth = 2;
  ctx.strokeRect(pad + (p2 - 1) * cell - 1, pad + (p1 - 1) * cell - 1, cell + 2, cell + 2);
  ctx.strokeRect(pad + (p1 - 1) * cell - 1, pad + (p2 - 1) * cell - 1, cell + 2, cell + 2);

  canvas.onmousemove = (evt) => {
    const r = canvas.getBoundingClientRect();
    const mx = evt.clientX - r.left;
    const my = evt.clientY - r.top;
    const col = Math.floor(((mx - pad) / pw) * L) + 1;
    const row = Math.floor(((my - pad) / pw) * L) + 1;
    if (col < 1 || col > L || row < 1 || row > L || col === row) {
      hideTooltip();
      return;
    }
    const i1 = Math.min(row, col);
    const i2 = Math.max(row, col);
    const va = matA[i1 - 1][i2 - 1];
    const vb = matB[i1 - 1][i2 - 1];
    showTooltip(
      evt,
      `<div><strong>Pair (${i1}, ${i2}) — ${state.stages25Data.query_sequence[i1 - 1]}${i1} ↔ ${state.stages25Data.query_sequence[i2 - 1]}${i2}</strong></div>
       <div>Sequence Separation |i − j|: <b>${i2 - i1}</b></div>
       <div>PHACE Score Run A: <b>${va.toFixed(4)}</b></div>
       <div>PHACE Score Run B: <b>${vb.toFixed(4)}</b> (Δ=${(vb - va).toFixed(4)})</div>
       <div style="color:var(--gold);margin-top:3px;">Click to decompose exact branch WCCC equation →</div>`
    );
  };
  canvas.onmouseleave = hideTooltip;
  canvas.onclick = (evt) => {
    const r = canvas.getBoundingClientRect();
    const col = Math.floor(((evt.clientX - r.left - pad) / pw) * L) + 1;
    const row = Math.floor(((evt.clientY - r.top - pad) / pw) * L) + 1;
    if (col >= 1 && col <= L && row >= 1 && row <= L && col !== row) {
      selectResiduePair(row, col);
    }
  };
}

async function loadPairWcccInspector(pos1, pos2) {
  const titleEl = document.getElementById("pairInspectorTitle");
  const statsEl = document.getElementById("pairWcccStats");
  if (!statsEl) return;

  const qseq = state.stages25Data?.query_sequence || "";
  if (titleEl) {
    titleEl.textContent = `Pair (${pos1}, ${pos2}): ${qseq[pos1 - 1] || ""}${pos1} ↔ ${qseq[pos2 - 1] || ""}${pos2} (|i−j|=${Math.abs(pos2 - pos1)})`;
  }
  statsEl.innerHTML = `<div style="color:var(--muted);font-size:11px;">Loading exact branch-by-branch WCCC &amp; phylogenetic node resolution...</div>`;

  const q = new URLSearchParams({
    accession: state.accession,
    pos1,
    pos2,
    run_a: state.runAId,
    run_b: state.runBId,
    seed_b: state.seedB || "",
  });
  const res = await fetch(`/api/sim/pair_wccc?${q.toString()}`);
  const data = await res.json();
  state.pairWcccData = data;

  const da = data.detail_a;
  const db = data.detail_b;
  if (!da?.available || !db?.available) {
    statsEl.innerHTML = `<div>Branch cache unavailable.</div>`;
    return;
  }

  // Build fast lookup maps for the Residue-Level Phylogenetic Tree Branch Resolution Studio only when Stage 2.2a is open
  const body22a = document.getElementById("sec2_2aBody");
  if (!body22a || body22a.style.display !== "none") {
    state.treeResMapA = buildTreeResolutionMap(da.tree_resolution);
    state.treeResMapB = buildTreeResolutionMap(db.tree_resolution);
  }

  // Auto-select the highest-covariance branch for this pair if none is selected
  if (!state.selectedTreeBranch) {
    const topBr = (db.active_branches && db.active_branches[0]) || (da.active_branches && da.active_branches[0]);
    if (topBr) {
      state.selectedTreeBranch = {
        run: db.active_branches && db.active_branches[0] ? "b" : "a",
        id: topBr.branch_id,
      };
    }
  }

  // Refresh Section 1.3 Tree Branch Resolution Studio & Section 3 3D Structure Viewer
  renderSection3();
  drawStructure3D();

  statsEl.innerHTML = `
    <table class="sim-table">
      <thead>
        <tr>
          <th>WCCC Equation Term</th>
          <th style="color:var(--blue);">Run A (${state.runAId})</th>
          <th style="color:var(--green);">Run B (${state.runBId})</th>
        </tr>
      </thead>
      <tbody>
        <tr>
          <td>Total Branch Change (Σ C_{b,i}, Σ C_{b,j})</td>
          <td>${da.sum_c1.toFixed(1)}, ${da.sum_c2.toFixed(1)}</td>
          <td>${db.sum_c1.toFixed(1)}, ${db.sum_c2.toFixed(1)}</td>
        </tr>
        <tr>
          <td>Co-Changing Branches (C_1 ≥ 0.2 &amp; C_2 ≥ 0.2)</td>
          <td><b>${da.cochange_branches}</b> / ${da.n_branches}</td>
          <td><b>${db.cochange_branches}</b> / ${db.n_branches}</td>
        </tr>
        <tr>
          <td>Zeroed Branches (Singletons / Incomp Gaps)</td>
          <td>${da.singleton_zeroed_1 + da.singleton_zeroed_2} sing / ${da.gap_zeroed_1 + da.gap_zeroed_2} gap</td>
          <td>${db.singleton_zeroed_1 + db.singleton_zeroed_2} sing / ${db.gap_zeroed_1 + db.gap_zeroed_2} gap</td>
        </tr>
        <tr>
          <td>Weighted Covariance 2·Cov_W(X, Y)</td>
          <td>${(2 * da.weighted_cov).toFixed(3)}</td>
          <td>${(2 * db.weighted_cov).toFixed(3)}</td>
        </tr>
        <tr>
          <td>Denominator Var_W(X) + Var_W(Y) + (X̄ − Ȳ)²</td>
          <td>${(da.weighted_var_1 + da.weighted_var_2 + (da.weighted_mean_1 - da.weighted_mean_2) ** 2).toFixed(3)}</td>
          <td>${(db.weighted_var_1 + db.weighted_var_2 + (db.weighted_mean_1 - db.weighted_mean_2) ** 2).toFixed(3)}</td>
        </tr>
        <tr>
          <td>Raw WCCC × Gap Weight (w_inc)</td>
          <td>${da.raw_wccc.toFixed(4)} × ${da.weight_inc_gap.toFixed(3)}</td>
          <td>${db.raw_wccc.toFixed(4)} × ${db.weight_inc_gap.toFixed(3)}</td>
        </tr>
        <tr>
          <td><strong>Final PHACE(i, j) Score</strong></td>
          <td style="color:var(--blue);font-weight:700;">${da.exact_phace_score.toFixed(4)}</td>
          <td style="color:var(--green);font-weight:700;">${db.exact_phace_score.toFixed(4)}</td>
        </tr>
      </tbody>
    </table>
  `;

  drawPairBranchScatter(da, db);
}

function drawPairBranchScatter(da, db) {
  const canvas = document.getElementById("pairBranchScatterCanvas");
  if (!canvas) return;
  const dpr = window.devicePixelRatio || 1;
  const rect = canvas.getBoundingClientRect();
  const W = Math.max(320, rect.width || 420);
  const H = 195;
  canvas.width = W * dpr;
  canvas.height = H * dpr;
  canvas.style.height = `${H}px`;

  const ctx = canvas.getContext("2d");
  ctx.scale(dpr, dpr);
  ctx.clearRect(0, 0, W, H);

  const halfW = (W - 24) / 2;
  const hitDots = [];
  const drawHalf = (det, x0, title, color, runKey) => {
    const pad = { l: 28, r: 10, t: 22, b: 24 };
    const pw = halfW - pad.l - pad.r;
    const ph = H - pad.t - pad.b;

    ctx.strokeStyle = "rgba(148, 163, 184, 0.25)";
    ctx.strokeRect(x0 + pad.l, pad.t, pw, ph);
    ctx.fillStyle = "#cbd5e1";
    ctx.font = "10px JetBrains Mono, monospace";
    ctx.fillText(title, x0 + pad.l, 14);
    ctx.fillStyle = "#64748b";
    ctx.fillText(`C_{b,${det.pos1}} → (click dot to inspect in Tree)`, x0 + pad.l + 4, H - 6);

    for (const br of det.active_branches || []) {
      const cx = x0 + pad.l + br.c1_eff * pw;
      const cy = pad.t + ph - br.c2_eff * ph;
      const isCo = br.c1_eff >= 0.2 && br.c2_eff >= 0.2;
      const isSel = state.selectedTreeBranch?.id === br.branch_id;
      ctx.beginPath();
      ctx.arc(cx, cy, isSel ? 5.5 : isCo ? 3.8 : 2.4, 0, Math.PI * 2);
      ctx.fillStyle = isSel ? "#ffffff" : isCo ? COLORS.query : color;
      ctx.fill();
      if (isSel) {
        ctx.strokeStyle = COLORS.query;
        ctx.lineWidth = 2;
        ctx.stroke();
      }
      hitDots.push({ cx, cy, br, runKey });
    }
  };

  drawHalf(da, 4, `Run A Branches (WCCC=${da.exact_phace_score.toFixed(3)})`, "rgba(56, 189, 248, 0.65)", "a");
  drawHalf(db, halfW + 16, `Run B Branches (WCCC=${db.exact_phace_score.toFixed(3)})`, "rgba(34, 197, 94, 0.65)", "b");

  canvas.onmousemove = (evt) => {
    const r = canvas.getBoundingClientRect();
    const mx = evt.clientX - r.left;
    const my = evt.clientY - r.top;
    for (const d of hitDots) {
      if ((d.cx - mx) ** 2 + (d.cy - my) ** 2 <= 49) {
        showTooltip(
          evt,
          `<div><strong>Branch ${escapeHtml(d.br.parent_id || "?")} → ${escapeHtml(d.br.branch_id)} (Run ${d.runKey.toUpperCase()})</strong></div>
           <div>C<sub>1</sub>=${d.br.c1_eff} (${escapeHtml(d.br.aa1 || "")}), C<sub>2</sub>=${d.br.c2_eff} (${escapeHtml(d.br.aa2 || "")})</div>
           <div>Joint Weight W<sub>b</sub>=${d.br.joint_w} | Cov Term: <b style="color:${d.br.cov_contrib >= 0 ? "#4ade80" : "#fb7185"};">${d.br.cov_contrib >= 0 ? "+" : ""}${d.br.cov_contrib}</b></div>
           <div style="color:var(--gold);margin-top:2px;">Click to zoom &amp; inspect this clade in Section 1.3 Tree</div>`
        );
        return;
      }
    }
    hideTooltip();
  };
  canvas.onmouseleave = hideTooltip;
  canvas.onclick = (evt) => {
    const r = canvas.getBoundingClientRect();
    const mx = evt.clientX - r.left;
    const my = evt.clientY - r.top;
    for (const d of hitDots) {
      if ((d.cx - mx) ** 2 + (d.cy - my) ** 2 <= 49) {
        focusTreeOnBranch(d.runKey, d.br.branch_id);
        drawPairBranchScatter(da, db);
        const sec3 = document.getElementById("treeBranchInspector");
        if (sec3) sec3.scrollIntoView({ behavior: "smooth", block: "nearest" });
        return;
      }
    }
  };
}

// ============================================================================
// SECTION 3: EXPERIMENTAL 3D STRUCTURE VIEWER & CONSECUTIVE C_BETA GEOMETRY
// ============================================================================
function setStruct3dColorMode(mode) {
  state.struct3dColorMode = mode;
  drawStructure3D();
}

function setStruct3dContactsMode(mode) {
  state.struct3dContactsMode = mode;
  syncStruct3dControlDOM();
  drawStructure3D();
}

function setStruct3dPredGradient(mode) {
  state.struct3dPredGradient = mode;
  syncStruct3dControlDOM();
  drawStructure3D();
}

function getPredictionScoreColor(t, gradientMode = "spectrum", alpha = 0.92) {
  // t is normalized coevolution score in [0.0, 1.0]
  // t = 1.0 -> strongest coevolution score
  // t = 0.0 -> weakest coevolution score among active predictions
  const clampedT = Math.max(0, Math.min(1, t));

  if (gradientMode === "green_red") {
    // Green (strongest, t=1.0) -> Yellow (mid, t=0.5) -> Red (weakest, t=0.0)
    // User suggestion: "according to phace wccc scores, these two pairs are coevolving much, give this green, if weak, give red"
    const hue = Math.round(clampedT * 135);
    const sat = 92;
    const light = Math.round(44 + (1 - Math.abs(clampedT - 0.5) * 2) * 8);
    return `hsla(${hue}, ${sat}%, ${light}%, ${alpha})`;
  }

  if (gradientMode === "thermal") {
    // Red/Hot (strongest, t=1.0) -> Yellow -> Cyan -> Blue/Cold (weakest, t=0.0)
    const hue = Math.round((1 - clampedT) * 240);
    const sat = 92;
    const light = Math.round(48 + (1 - Math.abs(clampedT - 0.5) * 2) * 8);
    return `hsla(${hue}, ${sat}%, ${light}%, ${alpha})`;
  }

  if (gradientMode === "distance") {
    return null; // fallback to legacy physical distance-based coloring
  }

  // Default: "spectrum" ("blue to red so e will have simlar gradient to the light")
  // Physical light spectrum: Blue (high frequency/energy, t=1.0) -> Cyan -> Green -> Yellow -> Red (low frequency/energy, t=0.0)
  // Hue: 240 deg (Blue) -> 180 (Cyan) -> 120 (Green) -> 60 (Yellow) -> 0 (Red)
  const hue = Math.round(clampedT * 240);
  const sat = 92;
  const light = Math.round(48 + (1 - Math.abs(clampedT - 0.5) * 2) * 8);
  return `hsla(${hue}, ${sat}%, ${light}%, ${alpha})`;
}

function get3dActivePredictionCutoff(ev) {
  if (state.struct3dTopK === "none") return 0;
  if (!ev || !ev.available) return 28;
  const kVals = ev.k_values || {
    L10: ev.k_L10 || 14,
    L5: ev.k_L5 || 28,
    L2: ev.k_L2 || 71,
    L: ev.k_L || 142,
    "2L": ev.k_2L || 284,
  };
  if (state.struct3dTopK === "L10") return kVals.L10 || 14;
  if (state.struct3dTopK === "L5") return kVals.L5 || 28;
  if (state.struct3dTopK === "L2") return kVals.L2 || 71;
  if (state.struct3dTopK === "L") return kVals.L || 142;
  if (state.struct3dTopK === "2L") return kVals["2L"] || 284;
  if (state.struct3dTopK === "all") return (ev.top_predictions_b || []).length || 300;
  return state.struct3dCustomK || 28;
}

function toggleStruct3dAgreementsOnly() {
  state.struct3dAgreementsOnly = !state.struct3dAgreementsOnly;
  if (state.struct3dAgreementsOnly) state.struct3dDisagreementsOnly = false;
  syncStruct3dControlDOM();
  drawStructure3D();
}

function toggleStruct3dDisagreementsOnly() {
  state.struct3dDisagreementsOnly = !state.struct3dDisagreementsOnly;
  if (state.struct3dDisagreementsOnly) state.struct3dAgreementsOnly = false;
  syncStruct3dControlDOM();
  drawStructure3D();
}

function switch3dToMethod(mode) {
  state.struct3dAgreementsOnly = false;
  state.struct3dDisagreementsOnly = false;
  const sel = document.getElementById("struct3dContactsSelect");
  if (sel) {
    sel.value = mode;
    setStruct3dContactsMode(mode);
  }
  const s3El = document.getElementById("sec3StructKpis");
  if (s3El) s3El.scrollIntoView({ behavior: "smooth", block: "start" });
}

function switch3dToAgree(mode, nonContactOnly = false) {
  state.struct3dAgreementsOnly = true;
  state.struct3dDisagreementsOnly = false;
  if (nonContactOnly) {
    state.struct3dFilterTP = false;
    state.struct3dFilterNear = true;
    state.struct3dFilterFP = true;
  }
  const sel = document.getElementById("struct3dContactsSelect");
  if (sel) {
    sel.value = mode;
    setStruct3dContactsMode(mode);
  }
  const s3El = document.getElementById("sec3StructKpis");
  if (s3El) s3El.scrollIntoView({ behavior: "smooth", block: "start" });
}

function getActive3dPredictions(runKey) {
  const ev = state.stages25Data?.stage4_5_eval;
  if (!ev || !ev.available) return [];
  let fullList = [];
  const k = runKey || state.struct3dContactsMode || "top_b";
  if (k === "a" || k === "top_a") {
    fullList = ev.top_predictions_a || ev.top_l5_a || [];
  } else if (k === "b" || k === "top_b") {
    fullList = ev.top_predictions_b || ev.top_l5_b || [];
  } else if (k === "paper_phace") {
    fullList = ev.benchmarks?.paper_phace?.top_predictions || [];
  } else if (k === "our_dca") {
    fullList = ev.benchmarks?.our_dca?.top_predictions || [];
  } else if (k === "paper_gauss_dca") {
    fullList = ev.benchmarks?.paper_gauss_dca?.top_predictions || [];
  } else if (k === "paper_dca") {
    fullList = ev.benchmarks?.paper_dca?.top_predictions || [];
  } else if (k === "seq_sep") {
    fullList = ev.benchmarks?.seq_sep?.top_predictions || [];
  } else {
    fullList = ev.top_predictions_b || [];
  }
  const cut = get3dActivePredictionCutoff(ev);
  const sliced = fullList.slice(0, cut);
  return sliced.filter((r) => {
    if (r.distance <= 8.0) return state.struct3dFilterTP;
    if (r.distance < 16.0) return state.struct3dFilterNear;
    return state.struct3dFilterFP;
  });
}

function setStruct3dTopKPreset(preset) {
  state.struct3dTopK = preset;
  const ev = state.stages25Data?.stage4_5_eval;
  const kVals = ev?.k_values || { L10: 14, L5: 28, L2: 71, L: 142, "2L": 284 };
  let count = 28;
  if (preset === "L10") count = kVals.L10 || 14;
  else if (preset === "L5") count = kVals.L5 || 28;
  else if (preset === "L2") count = kVals.L2 || 71;
  else if (preset === "L") count = kVals.L || 142;
  else if (preset === "2L") count = kVals["2L"] || 284;
  else if (preset === "all") count = (ev?.top_predictions_b || []).length || 300;
  else if (preset === "none") count = 0;

  state.struct3dCustomK = count;
  syncStruct3dControlDOM();
  drawStructure3D();
  if (typeof drawContactMap === "function") drawContactMap();
  if (typeof renderTopPairsTable === "function") renderTopPairsTable();
}

function onStruct3dCountSlider(val) {
  const num = parseInt(val, 10);
  state.struct3dCustomK = num;
  state.struct3dTopK = "custom";
  syncStruct3dControlDOM();
  drawStructure3D();
  if (typeof drawContactMap === "function") drawContactMap();
  if (typeof renderTopPairsTable === "function") renderTopPairsTable();
}

function toggleStruct3dFilter(type, checked) {
  if (type === "tp") state.struct3dFilterTP = checked;
  if (type === "near") state.struct3dFilterNear = checked;
  if (type === "fp") state.struct3dFilterFP = checked;
  drawStructure3D();
  if (typeof drawContactMap === "function") drawContactMap();
}

function syncStruct3dControlDOM() {
  const ev = state.stages25Data?.stage4_5_eval;
  const cut = get3dActivePredictionCutoff(ev);
  const slider = document.getElementById("struct3dCountSlider");
  const display = document.getElementById("struct3dCountDisplay");
  const mmSlider = document.getElementById("multimer3dCountSlider");
  const mmDisplay = document.getElementById("multimer3dCountDisplay");
  const maxVal = Math.max(300, (ev?.top_predictions_b || []).length || 300);
  if (slider) {
    slider.max = maxVal;
    slider.value = cut;
  }
  if (display) display.textContent = cut;
  if (mmSlider) {
    mmSlider.max = maxVal;
    mmSlider.value = cut;
  }
  if (mmDisplay) mmDisplay.textContent = cut;

  const presets = ["L10", "L5", "L2", "L", "2L", "all", "none"];
  presets.forEach((p) => {
    const btn = document.getElementById("btn3dPred" + p.replace("/", ""));
    if (btn) {
      btn.classList.toggle("active", state.struct3dTopK === p);
    }
  });

  const chkTP = document.getElementById("chk3dTP");
  const chkNear = document.getElementById("chk3dNear");
  const chkFP = document.getElementById("chk3dFP");
  if (chkTP) chkTP.checked = state.struct3dFilterTP;
  if (chkNear) chkNear.checked = state.struct3dFilterNear;
  if (chkFP) chkFP.checked = state.struct3dFilterFP;

  const selMode = document.getElementById("struct3dContactsSelect");
  if (selMode) selMode.value = state.struct3dContactsMode;

  const selGrad = document.getElementById("struct3dPredGradientSelect");
  if (selGrad) selGrad.value = state.struct3dPredGradient || "spectrum";

  const isDiff = (state.struct3dContactsMode || "").startsWith("diff_");
  const btnAgree = document.getElementById("btn3dAgreementsOnly");
  if (btnAgree) {
    btnAgree.style.display = isDiff ? "inline-block" : "none";
    btnAgree.classList.toggle("active", Boolean(state.struct3dAgreementsOnly));
    btnAgree.style.borderColor = state.struct3dAgreementsOnly ? "var(--green)" : "rgba(34,197,94,0.5)";
    btnAgree.style.color = state.struct3dAgreementsOnly ? "#fff" : "var(--green)";
    btnAgree.textContent = state.struct3dAgreementsOnly ? "🤝 Agreements Only (ACTIVE)" : "🤝 Agreements Only";
  }

  const btnDis = document.getElementById("btn3dDisagreementsOnly");
  if (btnDis) {
    btnDis.style.display = isDiff ? "inline-block" : "none";
    btnDis.classList.toggle("active", Boolean(state.struct3dDisagreementsOnly));
    btnDis.style.borderColor = state.struct3dDisagreementsOnly ? "var(--cyan)" : "var(--gold)";
    btnDis.style.color = state.struct3dDisagreementsOnly ? "var(--cyan)" : "var(--gold)";
    btnDis.textContent = state.struct3dDisagreementsOnly ? "⚡ Disagreements Only (ACTIVE)" : "⚡ Disagreements Only";
  }
}

function presetSharedFalsePositives() {
  state.struct3dContactsMode = "diff_our_paper_phace";
  state.struct3dAgreementsOnly = true;
  state.struct3dDisagreementsOnly = false;
  state.struct3dFilterTP = false;
  state.struct3dFilterNear = true;
  state.struct3dFilterFP = true;
  state.struct3dPredGradient = "green_red";
  const ev = state.stages25Data?.stage4_5_eval;
  const kL = ev?.k_values?.L || 142;
  if ((state.struct3dCustomK || 28) < kL) {
    state.struct3dTopK = "L";
    state.struct3dCustomK = kL;
  }
  syncStruct3dControlDOM();
  drawStructure3D();
  if (typeof drawContactMap === "function") drawContactMap();
  if (typeof renderTopPairsTable === "function") renderTopPairsTable();
}

function presetAllSharedOurPaper() {
  state.struct3dContactsMode = "diff_our_paper_phace";
  state.struct3dAgreementsOnly = true;
  state.struct3dDisagreementsOnly = false;
  state.struct3dFilterTP = true;
  state.struct3dFilterNear = true;
  state.struct3dFilterFP = true;
  state.struct3dPredGradient = "green_red";
  syncStruct3dControlDOM();
  drawStructure3D();
  if (typeof drawContactMap === "function") drawContactMap();
  if (typeof renderTopPairsTable === "function") renderTopPairsTable();
}

function reset3dCamera() {
  state.cam3d.rotX = -0.35;
  state.cam3d.rotY = 0.55;
  state.cam3d.zoom = 1.0;
  state.cam3d.panX = 0;
  state.cam3d.panY = 0;
  drawStructure3D();
}

function focus3dOnSelectedPair() {
  state.cam3d.zoom = 1.45;
  state.cam3d.panX = 0;
  state.cam3d.panY = 0;
  drawStructure3D();
}

function renderStage3Struct() {
  const s3 = state.stages25Data?.stage3_structure;
  const kpiEl = document.getElementById("sec3StructKpis");
  if (!s3 || !s3.available) return;

  const m = s3.active_meta || {};
  const isAf = Boolean(s3.is_alphafold || s3.chosen_pdb === "ALPHAFOLD");
  kpiEl.innerHTML = `
    <div class="kpi-card">
      <div class="kpi-label">${isAf ? "Selected AlphaFold Structure" : "Selected PDB Structure"}</div>
      <div class="kpi-value" style="color:${isAf ? "var(--cyan)" : "var(--gold)"};">${isAf ? `🧬 AF-${state.accession}` : s3.chosen_pdb} (Chain ${m.chain || "?"})</div>
      <div class="kpi-sub">${(s3.candidates || []).filter((c) => c.status === "passed" && !c.is_alphafold).length} valid SIFTS PDB candidates + AlphaFold DB</div>
    </div>
    <div class="kpi-card">
      <div class="kpi-label">Sequence Coverage &amp; Identity</div>
      <div class="kpi-value">${((m.coverage || 0) * 100).toFixed(1)}% / ${((m.identity || 0) * 100).toFixed(1)}%</div>
      <div class="kpi-sub">1:1 mapped onto query 1 .. ${state.stages25Data.query_length}</div>
    </div>
    <div class="kpi-card">
      <div class="kpi-label">${isAf ? "Mean pLDDT Confidence" : "Crystallographic Resolution"}</div>
      <div class="kpi-value">${isAf ? `${m.resolution ?? "—"} / 100` : `${m.resolution ?? "—"} Å`}</div>
      <div class="kpi-sub">${isAf ? "Predicted AlphaFold DB (cached locally)" : "Experimental X-ray / Cryo-EM"}</div>
    </div>
    <div class="kpi-card">
      <div class="kpi-label">Consecutive Cβ–Cβ Geometry Gate</div>
      <div class="kpi-value" style="color:${s3.geometry_pass ? "var(--green)" : "var(--rose)"};">${s3.geometry_pass ? "PASSED (0 violations)" : `${s3.geometry_violations_count} Violations`}</div>
      <div class="kpi-sub">Range: ${s3.min_consec_dist}–${s3.max_consec_dist} Å (Mean ${s3.mean_consec_dist} Å)</div>
    </div>
  `;

  syncStruct3dControlDOM();
  drawStructure3D();
  renderPdbCandidatesTable();
  drawGeometryTrack();
}

function drawStructure3D() {
  const s3 = state.stages25Data?.stage3_structure;
  const canvas = document.getElementById("structure3dCanvas");
  const titleEl = document.getElementById("struct3dHeaderTitle") || document.getElementById("struct3dTitle");
  if (!s3 || !s3.available || !canvas) return;

  const dpr = window.devicePixelRatio || 1;
  const rect = canvas.getBoundingClientRect();
  const W = Math.max(360, rect.width || 560);
  const H = 370;
  canvas.width = W * dpr;
  canvas.height = H * dpr;
  canvas.style.height = `${H}px`;

  const ctx = canvas.getContext("2d");
  ctx.scale(dpr, dpr);
  ctx.fillStyle = "#060a12";
  ctx.fillRect(0, 0, W, H);

  // Extract mapped 3D coordinates (prefer C_alpha for smooth backbone tube, C_beta for contact cylinders)
  const rawPts = [];
  const byPos = {};
  for (const m of s3.mapping || []) {
    const x = m.ca_x != null ? m.ca_x : m.cb_x;
    const y = m.ca_y != null ? m.ca_y : m.cb_y;
    const z = m.ca_z != null ? m.ca_z : m.cb_z;
    if (m.mapped && x != null && y != null && z != null && !Number.isNaN(Number(x))) {
      const pt = {
        pos: m.alignment_position,
        pdbResno: m.pdb_resno,
        pdbAa: m.pdb_aa,
        x: Number(x),
        y: Number(y),
        z: Number(z),
        cbx: m.cb_x != null ? Number(m.cb_x) : Number(x),
        cby: m.cb_y != null ? Number(m.cb_y) : Number(y),
        cbz: m.cb_z != null ? Number(m.cb_z) : Number(z),
        bfactor: m.bfactor != null ? Number(m.bfactor) : 25.0,
      };
      rawPts.push(pt);
      byPos[pt.pos] = pt;
    }
  }

  if (!rawPts.length) {
    ctx.fillStyle = "#94a3b8";
    ctx.font = "12px Inter, sans-serif";
    ctx.fillText("3D atomic coordinates unavailable in structure cache.", 24, H / 2);
    return;
  }

  // Center at origin and compute radius
  let cx0 = 0,
    cy0 = 0,
    cz0 = 0;
  for (const p of rawPts) {
    cx0 += p.x;
    cy0 += p.y;
    cz0 += p.z;
  }
  cx0 /= rawPts.length;
  cy0 /= rawPts.length;
  cz0 /= rawPts.length;

  let maxR = 1;
  for (const p of rawPts) {
    const r = Math.hypot(p.x - cx0, p.y - cy0, p.z - cz0);
    if (r > maxR) maxR = r;
  }

  const cam = state.cam3d;
  const panX = cam.panX || 0;
  const panY = cam.panY || 0;
  const cosX = Math.cos(cam.rotX),
    sinX = Math.sin(cam.rotX);
  const cosY = Math.cos(cam.rotY),
    sinY = Math.sin(cam.rotY);
  const scaleBase = (Math.min(W, H) * 0.41 * (cam.zoom || 1.0)) / maxR;
  const fov = 3.2 * maxR;

  const project = (wx, wy, wz) => {
    const dx = wx - cx0;
    const dy = wy - cy0;
    const dz = wz - cz0;
    // Rotate Y then X
    const x1 = dx * cosY + dz * sinY;
    const z1 = -dx * sinY + dz * cosY;
    const y2 = dy * cosX - z1 * sinX;
    const z2 = dy * sinX + z1 * cosX;
    const persp = fov / Math.max(0.2 * maxR, fov - z2);
    return {
      sx: W / 2 + panX + x1 * scaleBase * persp,
      sy: H / 2 + panY - y2 * scaleBase * persp,
      z: z2,
      persp,
    };
  };

  // Determine residue coloring from selected mode
  const L = state.stages25Data.query_length || rawPts.length;
  const s22 = state.stages25Data?.stage2_2_wccc;
  const s21 = state.stages25Data?.stage2_1_tolerance;
  const alnDiff = state.compareData?.alignment_diff;
  const [sel1, sel2] = state.selectedPair || [14, 86];
  const colorMode = state.struct3dColorMode || "branch_change";

  const maxChgB = Math.max(10, ...(s22?.pos_total_change_b || [20]));
  const colorOfPos = (pt) => {
    const i0 = pt.pos - 1;
    if (colorMode === "branch_change" && s22?.available_b) {
      const c = (s22.pos_total_change_b?.[i0] || 0) / maxChgB;
      const t = Math.max(0, Math.min(1, c * 1.4));
      return `rgb(${Math.round(35 + 215 * t)}, ${Math.round(120 + 100 * (1 - Math.abs(t - 0.5) * 2))}, ${Math.round(245 * (1 - t))})`;
    }
    if (colorMode === "delta_change" && s22?.available_a && s22?.available_b) {
      const d = (s22.pos_total_change_b?.[i0] || 0) - (s22.pos_total_change_a?.[i0] || 0);
      if (Math.abs(d) < 0.25) return "rgba(148, 163, 184, 0.55)";
      const t = Math.min(1, Math.abs(d) / 8.0);
      return d > 0
        ? `rgb(${Math.round(34 * t + 60 * (1 - t))}, ${Math.round(197 * t + 110 * (1 - t))}, 94)`
        : `rgb(${Math.round(244 * t + 100 * (1 - t))}, ${Math.round(63 * t + 100 * (1 - t))}, 94)`;
    }
    if (colorMode === "tolerance" && s21?.available_b) {
      const nTol = s21.run_b?.tolerated_counts?.[i0] || 1;
      const t = Math.max(0, Math.min(1, (nTol - 1) / 8));
      return `rgb(${Math.round(56 + 194 * t)}, ${Math.round(189 - 80 * t)}, ${Math.round(248 - 200 * t)})`;
    }
    if (colorMode === "depth" && alnDiff?.col_occ_b) {
      const occ = alnDiff.col_occ_b[i0] ?? 1.0;
      const t = Math.max(0, Math.min(1, occ));
      return `rgb(${Math.round(244 * (1 - t) + 34 * t)}, ${Math.round(63 * (1 - t) + 197 * t)}, ${Math.round(94 + 80 * t)})`;
    }
    if (colorMode === "plddt") {
      const p = pt.bfactor ?? 0;
      if (p >= 90) return "#0053d6"; // Very high (pLDDT >= 90)
      if (p >= 70) return "#65cbf3"; // Confident (70 <= pLDDT < 90)
      if (p >= 50) return "#ffdb13"; // Low (50 <= pLDDT < 70)
      return "#ff7d45";              // Very low (pLDDT < 50)
    }
    // N -> C rainbow spectrum
    const hue = Math.round(240 * (1 - pt.pos / Math.max(1, L)));
    return `hsl(${hue}, 82%, 58%)`;
  };

  // Project all C_alpha and C_beta points
  const projPts = rawPts.map((pt) => {
    const ca = project(pt.x, pt.y, pt.z);
    const cb = project(pt.cbx, pt.cby, pt.cbz);
    return { ...pt, ca, cb, col: colorOfPos(pt) };
  });
  const projByPos = {};
  for (const p of projPts) projByPos[p.pos] = p;

  // Build 3D primitives (backbone segments, contact cylinders, residue spheres) and depth-sort
  const primitives = [];
  for (let i = 0; i < projPts.length - 1; i++) {
    const a = projPts[i];
    const b = projPts[i + 1];
    const dist3d = Math.hypot(b.x - a.x, b.y - a.y, b.z - a.z);
    const isGap = b.pos - a.pos > 1 || dist3d > 5.0;
    primitives.push({
      type: "backbone",
      z: (a.ca.z + b.ca.z) / 2,
      a,
      b,
      isGap,
    });
  }

  // Contact cylinders based on #struct3dContactsSelect and active cutoff
  const ev = state.stages25Data?.stage4_5_eval;
  const contactsMode = state.struct3dContactsMode || "top_b";
  const cut = get3dActivePredictionCutoff(ev);

  const isDirectTrack = ["top_b", "top_a", "paper_phace", "our_dca", "paper_gauss_dca", "paper_dca"].includes(contactsMode);
  const isDiffMode = contactsMode.startsWith("diff_");

  let activeTrackMinScore = 0;
  let activeTrackMaxScore = 1;
  let activeScoreMethodName = "Score";
  let hasSharedGradient = false;

  if (isDirectTrack && ev?.available && cut > 0) {
    const topList = getActive3dPredictions(contactsMode);
    const count = topList.length;
    let tpCount = 0;
    let nearCount = 0;
    let fpCount = 0;
    let distSum = 0;

    const trackNames = {
      top_b: "Our PHACE (Run B)",
      top_a: "Our PHACE (Run A)",
      paper_phace: "Paper PHACE (Published)",
      our_dca: "Our DCA (GaussDCA)",
      paper_gauss_dca: "Paper GaussDCA",
      paper_dca: "Paper plmDCA",
    };
    activeScoreMethodName = trackNames[contactsMode] || contactsMode;

    const fullList = (contactsMode === "top_a"
      ? ev.top_predictions_a
      : contactsMode === "paper_phace"
      ? ev.benchmarks?.paper_phace?.top_predictions
      : contactsMode === "our_dca"
      ? ev.benchmarks?.our_dca?.top_predictions
      : contactsMode === "paper_gauss_dca"
      ? ev.benchmarks?.paper_gauss_dca?.top_predictions
      : contactsMode === "paper_dca"
      ? ev.benchmarks?.paper_dca?.top_predictions
      : ev.top_predictions_b) || [];

    // Anchor min & max score to the full ranked candidate distribution (all exported predictions)
    // so that an individual pair's color is fixed and stable as the count slider moves
    let minScore = Infinity;
    let maxScore = -Infinity;
    const refList = fullList.length > 0 ? fullList : topList;
    for (const r of refList) {
      const sc = r.score != null ? Number(r.score) : (r.score_b != null ? Number(r.score_b) : (r.score_a != null ? Number(r.score_a) : null));
      if (sc != null && !Number.isNaN(sc)) {
        if (sc < minScore) minScore = sc;
        if (sc > maxScore) maxScore = sc;
      }
    }
    if (!Number.isFinite(minScore)) { minScore = 0; maxScore = 1; }
    if (maxScore === minScore) { maxScore = minScore + 0.0001; }
    activeTrackMinScore = minScore;
    activeTrackMaxScore = maxScore;

    const gradMode = state.struct3dPredGradient || "green_red";

    for (const r of topList) {
      const u = projByPos[r.pos1];
      const v = projByPos[r.pos2];
      const isTP = r.distance <= 8.0;
      const isNear = r.distance > 8.0 && r.distance < 16.0;
      if (isTP) tpCount++;
      else if (isNear) nearCount++;
      else fpCount++;
      distSum += r.distance;

      if (u && v) {
        const sc = r.score != null ? Number(r.score) : (r.score_b != null ? Number(r.score_b) : (r.score_a != null ? Number(r.score_a) : minScore));
        const t = Math.max(0, Math.min(1, (sc - minScore) / (maxScore - minScore)));

        let col = getPredictionScoreColor(t, gradMode);
        let dashed = false;
        let w = 2.0;

        if (!col || gradMode === "distance") {
          col = isTP
            ? "rgba(34, 197, 94, 0.88)"
            : isNear
            ? "rgba(250, 204, 21, 0.75)"
            : "rgba(244, 63, 94, 0.65)";
          w = isTP ? (count > 90 ? 1.9 : 2.5) : (count > 90 ? 1.1 : 1.5);
          dashed = !isTP;
        } else {
          // Dynamic width & solid glowing cylinder based on coevolution strength
          const baseW = count > 90 ? 1.3 : 1.6;
          w = baseW + t * 1.5;
          dashed = false;
        }

        primitives.push({
          type: "contact",
          z: (u.cb.z + v.cb.z) / 2,
          u,
          v,
          color: col,
          width: w,
          dashed,
          r,
          dist: r.distance,
          score: sc,
          scoreT: t,
          diffTag: null,
        });
      }
    }

    const statsBadge = document.getElementById("struct3dStatsBadge");
    if (statsBadge && count > 0) {
      const prec8 = ((tpCount / count) * 100).toFixed(1);
      const avgDist = (distSum / count).toFixed(1);
      const gradDesc = gradMode === "spectrum"
        ? "🌈 Light Spectrum"
        : gradMode === "green_red"
        ? "🟢🟡🔴 Green ➔ Red"
        : gradMode === "thermal"
        ? "🔥 Thermal"
        : "Distance";

      statsBadge.textContent = `${activeScoreMethodName} (Top ${cut}): ${count} pairs | Coevol Score: ${minScore.toFixed(3)}–${maxScore.toFixed(3)} [${gradDesc}] | Prec (≤8Å): ${prec8}% | TP: ${tpCount}, Near: ${nearCount}, FP: ${fpCount} | Mean: ${avgDist}Å`;
    }
  } else if (isDiffMode && ev?.available && cut > 0) {
    let list1 = ev.top_predictions_b || [];
    let list2 = ev.top_predictions_a || [];
    let name1 = "Our PHACE";
    let name2 = "Baseline";

    if (contactsMode === "diff_our_paper_phace") {
      list1 = ev.top_predictions_b || [];
      list2 = ev.benchmarks?.paper_phace?.top_predictions || [];
      name1 = "Our PHACE";
      name2 = "Paper PHACE";
    } else if (contactsMode === "diff_our_phace_our_dca") {
      list1 = ev.top_predictions_b || [];
      list2 = ev.benchmarks?.our_dca?.top_predictions || [];
      name1 = "Our PHACE";
      name2 = "Our DCA";
    } else if (contactsMode === "diff_our_phace_paper_dca") {
      list1 = ev.top_predictions_b || [];
      list2 = ev.benchmarks?.paper_gauss_dca?.top_predictions || [];
      name1 = "Our PHACE";
      name2 = "Paper GaussDCA";
    } else if (contactsMode === "diff_our_phace_paper_plmdca") {
      list1 = ev.top_predictions_b || [];
      list2 = ev.benchmarks?.paper_dca?.top_predictions || [];
      name1 = "Our PHACE";
      name2 = "Paper plmDCA";
    } else if (contactsMode === "diff_our_dca_paper_dca") {
      list1 = ev.benchmarks?.our_dca?.top_predictions || [];
      list2 = ev.benchmarks?.paper_gauss_dca?.top_predictions || [];
      name1 = "Our DCA";
      name2 = "Paper GaussDCA";
    } else if (contactsMode === "diff_our_phace_seq_sep") {
      list1 = ev.top_predictions_b || [];
      list2 = ev.benchmarks?.seq_sep?.top_predictions || [];
      name1 = "Our PHACE";
      name2 = "Seq Sep";
    } else if (contactsMode === "diff_ab") {
      list1 = ev.top_predictions_b || [];
      list2 = ev.top_predictions_a || [];
      name1 = "Run B";
      name2 = "Run A";
    }

    const sub1 = list1.slice(0, cut);
    const sub2 = list2.slice(0, cut);
    const map1 = new Map(sub1.map((r) => [`${r.pos1}_${r.pos2}`, r]));
    const map2 = new Map(sub2.map((r) => [`${r.pos1}_${r.pos2}`, r]));
    const allKeys = new Set([...map1.keys(), ...map2.keys()]);

    // Precompute min/max average score across shared agreements for score gradient coloring
    let sharedMinAvg = Infinity;
    let sharedMaxAvg = -Infinity;
    allKeys.forEach((k) => {
      if (map1.has(k) && map2.has(k)) {
        const r1 = map1.get(k);
        const r2 = map2.get(k);
        const sc1 = Number(r1.score_b ?? r1.score ?? 0);
        const sc2 = Number(r2.score ?? r2.score_a ?? 0);
        const avgSc = (sc1 + sc2) * 0.5;
        if (avgSc < sharedMinAvg) sharedMinAvg = avgSc;
        if (avgSc > sharedMaxAvg) sharedMaxAvg = avgSc;
      }
    });
    if (!Number.isFinite(sharedMinAvg)) { sharedMinAvg = 0; sharedMaxAvg = 1; }
    if (sharedMaxAvg === sharedMinAvg) { sharedMaxAvg = sharedMinAvg + 0.0001; }
    hasSharedGradient = false;

    let sharedCount = 0;
    let only1Count = 0;
    let only2Count = 0;
    let tpShared = 0;
    let nearShared = 0;
    let fpShared = 0;
    let tpOnly1 = 0;
    let tpOnly2 = 0;

    allKeys.forEach((k) => {
      const in1 = map1.has(k);
      const in2 = map2.has(k);
      const r1 = map1.get(k);
      const r2 = map2.get(k);
      const r = r1 || r2;
      if (!r) return;
      const isTP = r.distance <= 8.0;
      const isNear = r.distance > 8.0 && r.distance < 16.0;
      if (in1 && in2) {
        sharedCount++;
        if (isTP) tpShared++;
        else if (isNear) nearShared++;
        else fpShared++;
      } else if (in1) {
        only1Count++;
        if (isTP) tpOnly1++;
      } else if (in2) {
        only2Count++;
        if (isTP) tpOnly2++;
      }

      if (r.distance <= 8.0 && !state.struct3dFilterTP) return;
      if (r.distance > 8.0 && r.distance < 16.0 && !state.struct3dFilterNear) return;
      if (r.distance >= 16.0 && !state.struct3dFilterFP) return;

      if (state.struct3dDisagreementsOnly && in1 && in2) return;
      if (state.struct3dAgreementsOnly && !(in1 && in2)) return;

      const u = projByPos[r.pos1];
      const v = projByPos[r.pos2];
      if (u && v) {
        let col = "rgba(250, 204, 21, 0.90)";
        let w = 2.4;
        let dashed = false;
        let diffTag = `Shared Agreement (Both in Top ${cut})`;

        const gradMode = state.struct3dPredGradient || "spectrum";

        let sharedAvgScore = null;
        let sharedScoreT = null;

        if (in1 && in2) {
          const rk1 = r1.rank_b ?? r1.rank ?? "?";
          const sc1 = Number(r1.score_b ?? r1.score ?? 0);
          const rk2 = r2.rank ?? r2.rank_a ?? "?";
          const sc2 = Number(r2.score ?? r2.score_a ?? 0);
          sharedAvgScore = (sc1 + sc2) * 0.5;
          sharedScoreT = Math.max(0, Math.min(1, (sharedAvgScore - sharedMinAvg) / (sharedMaxAvg - sharedMinAvg)));

          if (gradMode === "distance") {
            if (isTP) {
              col = "rgba(34, 197, 94, 0.95)";
              w = 2.6;
              dashed = false;
            } else if (isNear) {
              col = "rgba(250, 204, 21, 0.92)";
              w = 2.3;
              dashed = false;
            } else {
              col = "rgba(244, 63, 94, 0.95)";
              w = 2.8;
              dashed = false;
            }
          } else {
            const gradCol = getPredictionScoreColor(sharedScoreT, gradMode);
            col = gradCol || (isTP ? "rgba(250, 204, 21, 0.92)" : (isNear ? "rgba(251, 191, 36, 0.85)" : "rgba(244, 63, 94, 0.88)"));
            w = 1.7 + sharedScoreT * 1.6;
            dashed = false;
            hasSharedGradient = true;
            activeTrackMinScore = sharedMinAvg;
            activeTrackMaxScore = sharedMaxAvg;
            activeScoreMethodName = `Avg (${name1} & ${name2})`;
          }
          diffTag = `🤝 Shared Agreement (Top ${cut}): Avg ${sharedAvgScore.toFixed(3)} | ${name1} #${rk1} (${sc1.toFixed(3)}) & ${name2} #${rk2} (${sc2.toFixed(3)})`;
        } else if (in1) {
          if (gradMode === "distance") {
            if (r.distance <= 8.0) {
              col = "rgba(34, 197, 94, 0.95)";
              w = 2.7;
              dashed = false;
              diffTag = `⚡ ${name1} Exclusive True Contact (≤8Å, missed by ${name2}! Rank #${r.rank_b || r.rank || 1})`;
            } else if (r.distance < 16.0) {
              col = "rgba(234, 179, 8, 0.85)";
              w = 1.9;
              dashed = false;
              diffTag = `⚡ ${name1} Exclusive (Near Contact ${r.distance.toFixed(1)}Å, missed by ${name2})`;
            } else {
              col = "rgba(249, 115, 22, 0.75)";
              w = 1.4;
              dashed = true;
              diffTag = `⚡ ${name1} Exclusive (Non-contact ${r.distance.toFixed(1)}Å, missed by ${name2})`;
            }
          } else {
            const rank1 = r.rank_b || r.rank || 1;
            const sc1 = r.score_b ?? r.score ?? 0;
            const tRank = Math.max(0, Math.min(1, 1 - (rank1 - 1) / Math.max(1, cut - 1)));
            col = gradMode === "green_red"
              ? `hsla(140, 95%, ${Math.round(44 + (1 - tRank) * 12)}%, 0.95)`
              : `hsla(215, 95%, ${Math.round(48 + (1 - tRank) * 12)}%, 0.95)`;
            w = 1.6 + tRank * 1.4;
            dashed = false;
            diffTag = `⚡ ${name1} Exclusive (Rank #${rank1}, Score ${Number(sc1).toFixed(3)}, 3D Dist ${r.distance.toFixed(1)}Å — missed by ${name2})`;
          }
        } else {
          if (gradMode === "distance") {
            if (r.distance <= 8.0) {
              col = "rgba(6, 182, 212, 0.95)";
              w = 2.7;
              dashed = false;
              diffTag = `⚡ ${name2} Exclusive True Contact (≤8Å, missed by ${name1}! Rank #${r.rank || 1})`;
            } else if (r.distance < 16.0) {
              col = "rgba(56, 189, 248, 0.85)";
              w = 1.9;
              dashed = false;
              diffTag = `⚡ ${name2} Exclusive (Near Contact ${r.distance.toFixed(1)}Å, missed by ${name1})`;
            } else {
              col = "rgba(168, 85, 247, 0.75)";
              w = 1.4;
              dashed = true;
              diffTag = `⚡ ${name2} Exclusive (Non-contact ${r.distance.toFixed(1)}Å, missed by ${name1})`;
            }
          } else {
            const rank2 = r.rank || 1;
            const sc2 = r.score ?? 0;
            const tRank = Math.max(0, Math.min(1, 1 - (rank2 - 1) / Math.max(1, cut - 1)));
            col = `hsla(285, 90%, ${Math.round(52 + (1 - tRank) * 10)}%, 0.95)`;
            w = 1.6 + tRank * 1.4;
            dashed = false;
            diffTag = `⚡ ${name2} Exclusive (Rank #${rank2}, Score ${Number(sc2).toFixed(3)}, 3D Dist ${r.distance.toFixed(1)}Å — missed by ${name1})`;
          }
        }

        const scDiff = sharedAvgScore != null
          ? sharedAvgScore
          : (r.score != null ? Number(r.score) : (r.score_b != null ? Number(r.score_b) : (r.score_a != null ? Number(r.score_a) : null)));
        primitives.push({
          type: "contact",
          z: (u.cb.z + v.cb.z) / 2,
          u,
          v,
          color: col,
          width: w,
          dashed,
          r,
          dist: r.distance,
          score: scDiff,
          scoreT: sharedScoreT,
          diffTag,
        });
      }
    });

    const statsBadge = document.getElementById("struct3dStatsBadge");
    if (statsBadge) {
      const totalDisagreements = only1Count + only2Count;
      const tp1Total = tpOnly1 + tpShared;
      const tp2Total = tpOnly2 + tpShared;
      const p1 = sub1.length > 0 ? ((tp1Total / sub1.length) * 100).toFixed(1) : 0;
      const p2 = sub2.length > 0 ? ((tp2Total / sub2.length) * 100).toFixed(1) : 0;
      const filterSuffix = state.struct3dAgreementsOnly
        ? " | 🤝 Agreements Only (Disagreements Hidden)"
        : state.struct3dDisagreementsOnly
        ? " | ⚡ Disagreements Only (Shared Hidden)"
        : "";
      statsBadge.textContent = `${name1} vs ${name2} (Top ${cut}): 🤝 Shared ${sharedCount} (TP: ${tpShared}, Near: ${nearShared}, ≥16Å Non-Contact: ${fpShared}) | ⚡ Disagreements: ${totalDisagreements} (${name1}: ${only1Count}, ${name2}: ${only2Count}) | TP (≤8Å): ${name1} ${tp1Total} (${p1}%) vs ${name2} ${tp2Total} (${p2}%)${filterSuffix}`;
    }
  }

  // Always add selectedPair cylinder on top if mapped
  const uSel = projByPos[sel1];
  const vSel = projByPos[sel2];
  let selDist3D = null;
  if (uSel && vSel) {
    selDist3D = Math.hypot(vSel.cbx - uSel.cbx, vSel.cby - uSel.cby, vSel.cbz - uSel.cbz);
    primitives.push({
      type: "selected_pair",
      z: Math.max(uSel.cb.z, vSel.cb.z) + 5,
      u: uSel,
      v: vSel,
      dist: selDist3D,
    });
  }

  // Residue C_alpha spheres
  for (const p of projPts) {
    const isSel = p.pos === sel1 || p.pos === sel2;
    primitives.push({
      type: "atom",
      z: p.ca.z + (isSel ? 4 : 0),
      p,
      isSel,
    });
  }

  // Painter's algorithm: back-to-front by z
  primitives.sort((a, b) => a.z - b.z);

  const hitAtoms = [];
  const hitContacts = [];
  for (const pr of primitives) {
    if (pr.type === "backbone") {
      ctx.beginPath();
      ctx.moveTo(pr.a.ca.sx, pr.a.ca.sy);
      ctx.lineTo(pr.b.ca.sx, pr.b.ca.sy);
      if (pr.isGap) {
        ctx.setLineDash([3, 3]);
        ctx.strokeStyle = "rgba(148, 163, 184, 0.35)";
        ctx.lineWidth = 1.2;
      } else {
        ctx.setLineDash([]);
        ctx.strokeStyle = pr.a.col;
        ctx.lineWidth = Math.max(1.8, 3.6 * pr.a.ca.persp);
      }
      ctx.stroke();
      ctx.setLineDash([]);
    } else if (pr.type === "contact") {
      ctx.beginPath();
      if (pr.dashed) ctx.setLineDash([3, 3]);
      ctx.moveTo(pr.u.cb.sx, pr.u.cb.sy);
      ctx.lineTo(pr.v.cb.sx, pr.v.cb.sy);
      ctx.strokeStyle = pr.color;
      ctx.lineWidth = pr.width;
      ctx.stroke();
      ctx.setLineDash([]);
      hitContacts.push({
        mx: (pr.u.cb.sx + pr.v.cb.sx) / 2,
        my: (pr.u.cb.sy + pr.v.cb.sy) / 2,
        r: pr.r,
        dist: pr.dist,
        color: pr.color,
        score: pr.score,
        scoreT: pr.scoreT,
        diffTag: pr.diffTag,
      });
    } else if (pr.type === "selected_pair") {
      ctx.beginPath();
      ctx.setLineDash([5, 3]);
      ctx.moveTo(pr.u.cb.sx, pr.u.cb.sy);
      ctx.lineTo(pr.v.cb.sx, pr.v.cb.sy);
      ctx.strokeStyle = COLORS.query;
      ctx.lineWidth = 3.2;
      ctx.stroke();
      ctx.setLineDash([]);

      // Distance label at midpoint
      const mx = (pr.u.cb.sx + pr.v.cb.sx) / 2;
      const my = (pr.u.cb.sy + pr.v.cb.sy) / 2;
      const lbl = `${pr.dist.toFixed(2)} Å`;
      ctx.font = "700 11px JetBrains Mono, monospace";
      const tw = ctx.measureText(lbl).width + 10;
      ctx.fillStyle = "rgba(15, 23, 42, 0.88)";
      ctx.fillRect(mx - tw / 2, my - 9, tw, 18);
      ctx.strokeStyle = COLORS.query;
      ctx.lineWidth = 1;
      ctx.strokeRect(mx - tw / 2, my - 9, tw, 18);
      ctx.fillStyle = COLORS.query;
      ctx.fillText(lbl, mx - tw / 2 + 5, my + 4);
    } else if (pr.type === "atom") {
      const p = pr.p;
      const rad = pr.isSel ? Math.max(6.5, 7.5 * p.ca.persp) : Math.max(2.4, 3.5 * p.ca.persp);
      ctx.beginPath();
      ctx.arc(p.ca.sx, p.ca.sy, rad, 0, Math.PI * 2);
      ctx.fillStyle = pr.isSel ? COLORS.query : p.col;
      ctx.fill();
      if (pr.isSel) {
        ctx.strokeStyle = "#ffffff";
        ctx.lineWidth = 2;
        ctx.stroke();
        ctx.fillStyle = "#ffffff";
        ctx.font = "700 10px JetBrains Mono, monospace";
        ctx.fillText(`${p.pdbAa || ""}${p.pos}`, p.ca.sx + rad + 4, p.ca.sy + 3);
      }
      hitAtoms.push({ sx: p.ca.sx, sy: p.ca.sy, rad: Math.max(6, rad), p });
    }
  }

  if (titleEl) {
    const m = s3.active_meta || {};
    titleEl.textContent = `3D Cα/Cβ Structure: ${s3.chosen_pdb} Chain ${m.chain || "?"} (${rawPts.length}/${L} mapped) | Pair (${sel1}, ${sel2}): ${selDist3D != null ? selDist3D.toFixed(2) + " Å" : "unmapped"}`;
  }

  // Draw AlphaFold pLDDT Confidence Legend (top-left) when pLDDT color mode is active
  if (colorMode === "plddt") {
    const lx = 14;
    const ly = 12;
    const lw = 285;
    const lh = 26;
    ctx.save();
    ctx.fillStyle = "rgba(10, 15, 29, 0.85)";
    ctx.strokeStyle = "rgba(255, 255, 255, 0.12)";
    ctx.lineWidth = 1;
    ctx.beginPath();
    if (ctx.roundRect) ctx.roundRect(lx, ly, lw, lh, 5);
    else ctx.rect(lx, ly, lw, lh);
    ctx.fill();
    ctx.stroke();

    const bands = [
      { label: "≥90", color: "#0053d6" },
      { label: "70–90", color: "#65cbf3" },
      { label: "50–70", color: "#ffdb13" },
      { label: "<50", color: "#ff7d45" },
    ];
    ctx.font = "600 9.5px Inter, sans-serif";
    ctx.fillStyle = "#94a3b8";
    ctx.fillText("pLDDT:", lx + 8, ly + 16);
    let bx = lx + 50;
    for (const b of bands) {
      ctx.fillStyle = b.color;
      ctx.fillRect(bx, ly + 9, 8, 8);
      ctx.fillStyle = "#e2e8f0";
      ctx.fillText(b.label, bx + 11, ly + 16);
      bx += 58;
    }
    ctx.restore();
  }

  // Draw Coevolution Score Gradient Legend Bar on 3D Canvas
  if ((isDirectTrack || hasSharedGradient) && cut > 0 && (state.struct3dPredGradient || "spectrum") !== "distance") {
    const lx = 14;
    const ly = H - 46;
    const lw = 210;
    const lh = 36;

    ctx.save();
    // Semi-transparent rounded backdrop
    ctx.fillStyle = "rgba(10, 15, 29, 0.85)";
    ctx.strokeStyle = "rgba(255, 255, 255, 0.12)";
    ctx.lineWidth = 1;
    ctx.beginPath();
    if (ctx.roundRect) ctx.roundRect(lx, ly, lw, lh, 5);
    else ctx.rect(lx, ly, lw, lh);
    ctx.fill();
    ctx.stroke();

    // Title / Method
    ctx.fillStyle = "#94a3b8";
    ctx.font = "600 9.5px Inter, sans-serif";
    const cleanMethodName = (activeScoreMethodName || "Score").replace(/\s*\([^)]*\)/g, "");
    ctx.fillText(`${cleanMethodName} Score Gradient:`, lx + 8, ly + 11);

    // Gradient bar
    const barX = lx + 8;
    const barY = ly + 16;
    const barW = lw - 16;
    const barH = 6;
    const grad = ctx.createLinearGradient(barX, 0, barX + barW, 0);

    const gradMode = state.struct3dPredGradient || "spectrum";
    if (gradMode === "green_red") {
      grad.addColorStop(0, "hsl(135, 92%, 44%)"); // Green (Max)
      grad.addColorStop(0.5, "hsl(68, 92%, 52%)"); // Yellow
      grad.addColorStop(1, "hsl(0, 92%, 44%)");   // Red (Min)
    } else if (gradMode === "thermal") {
      grad.addColorStop(0, "hsl(0, 92%, 48%)");   // Red (Max)
      grad.addColorStop(0.5, "hsl(60, 92%, 52%)"); // Yellow
      grad.addColorStop(1, "hsl(240, 92%, 48%)"); // Blue (Min)
    } else {
      // spectrum: Light Spectrum (Blue -> Cyan -> Green -> Yellow -> Red)
      grad.addColorStop(0, "hsl(240, 92%, 48%)");   // Blue (Max)
      grad.addColorStop(0.25, "hsl(180, 92%, 52%)"); // Cyan
      grad.addColorStop(0.5, "hsl(120, 92%, 56%)");  // Green
      grad.addColorStop(0.75, "hsl(60, 92%, 52%)");  // Yellow
      grad.addColorStop(1, "hsl(0, 92%, 48%)");      // Red (Min)
    }

    ctx.fillStyle = grad;
    ctx.fillRect(barX, barY, barW, barH);
    ctx.strokeStyle = "rgba(255, 255, 255, 0.25)";
    ctx.lineWidth = 0.5;
    ctx.strokeRect(barX, barY, barW, barH);

    // Labels under bar
    ctx.font = "700 9px JetBrains Mono, monospace";
    ctx.fillStyle = gradMode === "spectrum" ? "#60a5fa" : (gradMode === "green_red" ? "#4ade80" : "#f87171");
    ctx.fillText(`▲ Max: ${activeTrackMaxScore.toFixed(3)}`, barX, ly + 31);

    ctx.fillStyle = gradMode === "thermal" ? "#60a5fa" : "#f87171";
    const minTxt = `▼ Min: ${activeTrackMinScore.toFixed(3)}`;
    const mtw = ctx.measureText(minTxt).width;
    ctx.fillText(minTxt, barX + barW - mtw, ly + 31);
    ctx.restore();
  }

  // Update live statistics badge in header (only for pair_only or hidden presets; otherwise direct/diff already updated it)
  const badgeEl = document.getElementById("struct3dStatsBadge");
  if (badgeEl && ev && ev.available) {
    if (state.struct3dContactsMode === "pair_only") {
      badgeEl.innerHTML = `<span>Pair (${sel1}, ${sel2}) Only</span>`;
    } else if (state.struct3dTopK === "none" || cut === 0) {
      badgeEl.innerHTML = `<span style="color:var(--rose);">Predictions Hidden</span>`;
    }
  }

  // Interactive 3D orbit / zoom / click handlers
  canvas.onmousedown = (evt) => {
    state.cam3d.dragging = true;
    state.cam3d.dragMoved = false;
    state.cam3d.lastX = evt.clientX;
    state.cam3d.lastY = evt.clientY;
  };
  window.onmouseup = () => {
    state.cam3d.dragging = false;
  };
  canvas.onmousemove = (evt) => {
    const r = canvas.getBoundingClientRect();
    const mx = evt.clientX - r.left;
    const my = evt.clientY - r.top;

    if (state.cam3d.dragging) {
      const dx = evt.clientX - state.cam3d.lastX;
      const dy = evt.clientY - state.cam3d.lastY;
      if (Math.abs(dx) + Math.abs(dy) > 2) state.cam3d.dragMoved = true;
      state.cam3d.lastX = evt.clientX;
      state.cam3d.lastY = evt.clientY;
      if (evt.shiftKey) {
        state.cam3d.panX = (state.cam3d.panX || 0) + dx;
        state.cam3d.panY = (state.cam3d.panY || 0) + dy;
      } else {
        state.cam3d.rotY += dx * 0.012;
        state.cam3d.rotX = Math.max(-1.45, Math.min(1.45, state.cam3d.rotX + dy * 0.012));
      }
      drawStructure3D();
      return;
    }

    for (let i = hitAtoms.length - 1; i >= 0; i--) {
      const a = hitAtoms[i];
      if ((a.sx - mx) ** 2 + (a.sy - my) ** 2 <= (a.rad + 3) ** 2) {
        const p = a.p;
        const i0 = p.pos - 1;
        const nTol = s21?.run_b?.tolerated_counts?.[i0] ?? "—";
        const brChg = s22?.pos_total_change_b?.[i0]?.toFixed(1) ?? "—";
        const bLabel = (s3.is_alphafold || s3.chosen_pdb === "ALPHAFOLD") ? "pLDDT" : "B-factor";
        showTooltip(
          evt,
          `<div><strong>Residue ${p.pdbAa || ""}${p.pos} (PDB #${p.pdbResno})</strong></div>
           <div>3D Cβ Coords: (${p.cbx.toFixed(1)}, ${p.cby.toFixed(1)}, ${p.cbz.toFixed(1)}) Å | ${bLabel}: ${p.bfactor.toFixed(1)}</div>
           <div>Run B Tolerated AAs: <b>${nTol}</b> | Branch Change ΣC<sub>b,${p.pos}</sub>: <b>${brChg}</b></div>
           <div style="color:var(--gold);margin-top:2px;">Click to inspect pair with pos ${state.selectedPair[0]} (Shift+Click sets pos 1)</div>`
        );
        return;
      }
    }

    // Hover on contact lines
    for (let i = hitContacts.length - 1; i >= 0; i--) {
      const c = hitContacts[i];
      if ((c.mx - mx) ** 2 + (c.my - my) ** 2 <= 64 && c.r) {
        const r = c.r;
        const qseq = state.stages25Data?.query_sequence || "";
        const aa1 = qseq[r.pos1 - 1] || "";
        const aa2 = qseq[r.pos2 - 1] || "";
        const statusStr =
          c.dist <= 8.0
            ? '<span style="color:#22c55e;font-weight:700;">True Contact (≤8 Å)</span>'
            : c.dist < 16.0
            ? '<span style="color:#facc15;font-weight:700;">Near Contact (8–16 Å)</span>'
            : '<span style="color:#f43f5e;font-weight:700;">Non-contact (≥16 Å)</span>';

        const fmtRank = (rk, sc) => {
          if (rk == null || rk >= 9999) return '<span style="color:var(--muted);">—</span>';
          return `<b>#${rk}</b> <span style="font-size:10px;color:var(--muted);">(${sc != null && sc > -0.999 ? Number(sc).toFixed(3) : "—"})</span>`;
        };

        const rkB = r.rank_b ?? r.rank;
        const scB = r.score_b ?? r.score;
        const rkA = r.rank_a;
        const scA = r.score_a;
        const rkPP = r.rank_paper_phace;
        const scPP = r.score_paper_phace;
        const rkOD = r.rank_our_dca;
        const scOD = r.score_our_dca;
        const rkPG = r.rank_paper_gauss_dca;
        const scPG = r.score_paper_gauss_dca;
        const rkPD = r.rank_paper_dca;
        const scPD = r.score_paper_dca;

        const scorePct = c.scoreT != null ? Math.round(c.scoreT * 100) : null;
        const scoreBadge = c.score != null
          ? `<div style="display:inline-flex;align-items:center;gap:6px;margin-top:3px;padding:2px 6px;background:rgba(255,255,255,0.06);border-radius:4px;border-left:3px solid ${c.color || '#38bdf8'};font-size:11px;">
               <span>Active Coevol Score: <b style="color:#fff;">${Number(c.score).toFixed(4)}</b></span>
               ${scorePct != null ? `<span style="color:${c.color};font-weight:700;">(${scorePct}% strength)</span>` : ""}
             </div>`
          : "";

        showTooltip(
          evt,
          `<div style="font-weight:700;font-size:12px;color:#fff;">Predicted Pair: ${aa1}${r.pos1} ↔ ${aa2}${r.pos2}</div>
           <div style="font-size:11px;margin-top:2px;">3D Cβ Distance: <b>${c.dist.toFixed(2)} Å</b> &bull; ${statusStr}</div>
           ${scoreBadge}
           ${c.diffTag ? `<div style="font-size:11px;color:var(--gold);font-weight:600;margin-top:3px;padding:2px 5px;background:rgba(250,204,21,0.12);border-radius:3px;border-left:2px solid var(--gold);">${c.diffTag}</div>` : ""}
           <div style="margin-top:6px;border-top:1px solid rgba(255,255,255,0.1);padding-top:4px;font-family:JetBrains Mono, monospace;font-size:10.5px;line-height:1.45;">
             <div><span style="color:var(--green);font-weight:700;">Our PHACE (Run B):</span> ${fmtRank(rkB, scB)}</div>
             <div><span style="color:var(--blue);">Our PHACE (Run A):</span> ${fmtRank(rkA, scA)}</div>
             <div><span style="color:var(--gold);font-weight:700;">Paper PHACE:</span> ${fmtRank(rkPP, scPP)}</div>
             <div><span style="color:var(--cyan);font-weight:700;">Our DCA (GaussDCA):</span> ${fmtRank(rkOD, scOD)}</div>
             <div><span style="color:#a855f7;">Paper GaussDCA:</span> ${fmtRank(rkPG, scPG)}</div>
             <div><span style="color:#ec4899;">Paper plmDCA:</span> ${fmtRank(rkPD, scPD)}</div>
           </div>
           <div style="color:var(--cyan);margin-top:4px;font-size:10px;">Click cylinder to select pair across simulator</div>`
        );
        return;
      }
    }

    hideTooltip();
  };
  canvas.onmouseleave = () => {
    state.cam3d.dragging = false;
    hideTooltip();
  };
  canvas.onwheel = (evt) => {
    evt.preventDefault();
    const factor = evt.deltaY < 0 ? 1.12 : 0.89;
    state.cam3d.zoom = Math.max(0.45, Math.min(3.5, (state.cam3d.zoom || 1.0) * factor));
    drawStructure3D();
  };
  canvas.onclick = (evt) => {
    if (state.cam3d.dragMoved) return;
    const r = canvas.getBoundingClientRect();
    const mx = evt.clientX - r.left;
    const my = evt.clientY - r.top;
    for (let i = hitAtoms.length - 1; i >= 0; i--) {
      const a = hitAtoms[i];
      if ((a.sx - mx) ** 2 + (a.sy - my) ** 2 <= (a.rad + 3) ** 2) {
        const pos = a.p.pos;
        if (evt.shiftKey) {
          selectResiduePair(pos, state.selectedPair[1]);
        } else if (pos !== state.selectedPair[0]) {
          selectResiduePair(state.selectedPair[0], pos);
        }
        return;
      }
    }
    for (let i = hitContacts.length - 1; i >= 0; i--) {
      const c = hitContacts[i];
      if ((c.mx - mx) ** 2 + (c.my - my) ** 2 <= 64 && c.r) {
        selectResiduePair(c.r.pos1, c.r.pos2);
        return;
      }
    }
  };

  // Keep the AlphaFold Multimer second 3D viewer synchronized with active predictions & pair selection
  if (typeof drawMultimer3D === "function") drawMultimer3D();
}

// ============================================================================
// SECOND 3D VIEWER: ALPHAFOLD MULTIMER & INTER-CHAIN PREDICTED CONTACTS
// ============================================================================
const MULTIMER_CHAIN_COLORS = {
  query: ["#38bdf8", "#34d399", "#22d3ee", "#60a5fa"],
  partner: ["#f472b6", "#fbbf24", "#a78bfa", "#fb7185", "#fb923c", "#c084fc"],
};

function setMultimerColorMode(mode) {
  state.multimerColorMode = mode || "chain";
  drawMultimer3D();
}

function setMultimerInterMode(mode) {
  state.multimerInterMode = mode || "contacts_8";
  drawMultimer3D();
}

function toggleMultimerIntra(checked) {
  state.multimerShowIntra = !!checked;
  drawMultimer3D();
}

function toggleMultimerInterface(checked) {
  state.multimerShowInterface = !!checked;
  drawMultimer3D();
}

function resetMultimer3dCamera() {
  state.camMultimer = { rotX: -0.35, rotY: 0.55, zoom: 1.0, panX: 0, panY: 0, dragging: false, dragMoved: false, lastX: 0, lastY: 0 };
  drawMultimer3D();
}

async function resetMultimerStateForProtein() {
  state.multimerList = [];
  state.multimerModelId = "";
  state.multimerData = null;
  state.camMultimer = { rotX: -0.35, rotY: 0.55, zoom: 1.0, panX: 0, panY: 0, dragging: false, dragMoved: false, lastX: 0, lastY: 0 };

  const sel = document.getElementById("afMultimerSelect");
  const badge = document.getElementById("multimer3dStatsBadge");
  const leg = document.getElementById("multimerChainLegend");
  if (sel) sel.innerHTML = `<option value="">Click Fetch Multimers...</option>`;
  if (badge) badge.textContent = "On-demand (Click Fetch Multimers)";
  if (leg) leg.innerHTML = `<span>Click <b>🔍 Fetch Multimers</b> to query AlphaFold DB &amp; LevyLab homomer/heteromer models (cached locally).</span>`;
  drawMultimer3D();

  // Check local disk cache only (zero network traffic) so previously fetched multimers populate automatically
  try {
    const acc = state.accession;
    const res = await fetch(`/api/sim/af_multimers?accession=${encodeURIComponent(acc)}&cache_only=1`);
    if (!res.ok) return;
    const data = await res.json();
    if (acc !== state.accession) return;
    if (data.cached && Array.isArray(data.multimers)) {
      populateMultimerDropdown(data.multimers, true);
      if (data.multimers.length > 0) {
        await loadAfMultimer(data.multimers[0].model_id);
      }
    }
  } catch (err) {
    console.warn("cache_only multimer check failed:", err);
  }
}

function populateMultimerDropdown(multimers, fromCache) {
  state.multimerList = multimers || [];
  const sel = document.getElementById("afMultimerSelect");
  const badge = document.getElementById("multimer3dStatsBadge");
  if (!sel) return;
  if (!state.multimerList.length) {
    sel.innerHTML = `<option value="">No AlphaFold multimers found for ${escapeHtml(state.accession)}</option>`;
    if (badge) badge.textContent = `0 multimers in 3D-Beacons${fromCache ? " (cached)" : ""}`;
    return;
  }
  sel.innerHTML = state.multimerList
    .map((m) => `<option value="${escapeHtml(m.model_id)}">${escapeHtml(m.label)}</option>`)
    .join("");
  if (state.multimerModelId && state.multimerList.some((m) => m.model_id === state.multimerModelId)) {
    sel.value = state.multimerModelId;
  }
}

async function fetchAfMultimers(refresh = false) {
  const btn = document.getElementById("btnFetchMultimers");
  const badge = document.getElementById("multimer3dStatsBadge");
  const acc = state.accession;
  if (btn) btn.disabled = true;
  if (badge) badge.textContent = `⏳ Querying 3D-Beacons for ${acc}...`;
  try {
    const res = await fetch(`/api/sim/af_multimers?accession=${encodeURIComponent(acc)}&refresh=${refresh ? 1 : 0}`);
    const data = await res.json();
    if (!res.ok || data.error) throw new Error(data.error || `HTTP ${res.status}`);
    if (acc !== state.accession) return;
    populateMultimerDropdown(data.multimers || [], !!data.cached);
    if (data.multimers && data.multimers.length > 0) {
      await loadAfMultimer(data.multimers[0].model_id);
    } else {
      state.multimerData = null;
      drawMultimer3D();
    }
  } catch (err) {
    if (badge) badge.textContent = `❌ ${err.message}`;
  } finally {
    if (btn) btn.disabled = false;
  }
}

async function loadAfMultimer(modelId) {
  const badge = document.getElementById("multimer3dStatsBadge");
  const acc = state.accession;
  if (!modelId) {
    state.multimerModelId = "";
    state.multimerData = null;
    drawMultimer3D();
    return;
  }
  state.multimerModelId = modelId;
  const sel = document.getElementById("afMultimerSelect");
  if (sel) sel.value = modelId;
  if (badge) badge.textContent = `⏳ Loading ${modelId}...`;
  try {
    const res = await fetch(
      `/api/sim/af_multimer_structure?accession=${encodeURIComponent(acc)}&model_id=${encodeURIComponent(modelId)}`
    );
    const data = await res.json();
    if (!res.ok || data.error) throw new Error(data.error || `HTTP ${res.status}`);
    if (acc !== state.accession) return;
    state.multimerData = data;
    state.camMultimer = { rotX: -0.35, rotY: 0.55, zoom: 1.0, panX: 0, panY: 0, dragging: false, dragMoved: false, lastX: 0, lastY: 0 };
    renderMultimerLegend();
    drawMultimer3D();
  } catch (err) {
    if (badge) badge.textContent = `❌ ${err.message}`;
  }
}

function getMultimerChainColor(chain, qIdx, pIdx) {
  if (chain.is_query) {
    return MULTIMER_CHAIN_COLORS.query[qIdx % MULTIMER_CHAIN_COLORS.query.length];
  }
  return MULTIMER_CHAIN_COLORS.partner[pIdx % MULTIMER_CHAIN_COLORS.partner.length];
}

function plddtToColor(v) {
  if (v >= 90) return "#0053d6";
  if (v >= 70) return "#65cbf3";
  if (v >= 50) return "#ffdb13";
  return "#ff7d45";
}

function renderMultimerLegend() {
  const leg = document.getElementById("multimerChainLegend");
  if (!leg) return;
  const md = state.multimerData;
  if (!md || !md.chains?.length) {
    leg.innerHTML = `<span>Click <b>🔍 Fetch Multimers</b> to query AlphaFold DB &amp; LevyLab homomer/heteromer models (cached locally).</span>`;
    return;
  }
  let qIdx = 0;
  let pIdx = 0;
  const pills = md.chains.map((ch) => {
    const col = getMultimerChainColor(ch, ch.is_query ? qIdx++ : 0, ch.is_query ? 0 : pIdx++);
    const role = ch.is_query ? "Query" : "Partner";
    const desc = ch.description ? ` · ${escapeHtml(ch.description.slice(0, 26))}` : "";
    return `<span style="display:inline-flex;align-items:center;gap:4px;">
      <span style="display:inline-block;width:9px;height:9px;border-radius:50%;background:${col};"></span>
      <b style="color:#e2e8f0;">Chain ${escapeHtml(ch.chain_id)}</b>
      <span>(${role}: ${escapeHtml(ch.identifier || "?")}${desc}, ${ch.residues.length} aa)</span>
    </span>`;
  });
  const interKey = `<span style="margin-left:auto;display:inline-flex;align-items:center;gap:8px;">
    <span><b style="color:#f472b6;">━━</b> Rescued Inter-chain ≤8Å</span>
    <span><b style="color:#22d3ee;">━━</b> Inter-chain ≤8Å</span>
    <span><b style="color:#facc15;">┅┅</b> Inter 8–16Å</span>
  </span>`;
  leg.innerHTML = pills.join("") + interKey;
}

function getActivePairsForMultimer() {
  const ev = state.stages25Data?.stage4_5_eval;
  if (!ev || !ev.available) return { items: [], minScore: 0, maxScore: 1, methodName: "Score" };
  const contactsMode = state.struct3dContactsMode || "top_b";
  if (contactsMode === "pair_only") return { items: [], minScore: 0, maxScore: 1, methodName: "Selected Pair" };
  const cut = get3dActivePredictionCutoff(ev);
  if (cut <= 0) return { items: [], minScore: 0, maxScore: 1, methodName: "Score" };
  const gradMode = state.struct3dPredGradient || "green_red";

  const directModes = ["top_b", "top_a", "seq_sep", "paper_phace", "our_dca", "paper_gauss_dca", "paper_dca"];
  if (directModes.includes(contactsMode)) {
    const trackNames = {
      top_b: "Our PHACE (Run B)",
      top_a: "Our PHACE (Run A)",
      seq_sep: "Seq Separation",
      paper_phace: "Paper PHACE",
      our_dca: "Our DCA (GaussDCA)",
      paper_gauss_dca: "Paper GaussDCA",
      paper_dca: "Paper plmDCA",
    };
    const topList = getActive3dPredictions(contactsMode);
    let minScore = Infinity, maxScore = -Infinity;
    for (const r of topList) {
      const sc = Number(r.score ?? r.score_b ?? r.score_a ?? 0);
      if (Number.isFinite(sc)) {
        if (sc < minScore) minScore = sc;
        if (sc > maxScore) maxScore = sc;
      }
    }
    if (!Number.isFinite(minScore)) { minScore = 0; maxScore = 1; }
    if (maxScore === minScore) maxScore = minScore + 0.0001;

    const items = topList.map((r) => {
      const sc = Number(r.score ?? r.score_b ?? r.score_a ?? minScore);
      const t = Math.max(0, Math.min(1, (sc - minScore) / (maxScore - minScore)));
      const isTP = r.distance <= 8.0;
      const isNear = r.distance > 8.0 && r.distance < 16.0;
      let col = getPredictionScoreColor(t, gradMode);
      if (!col || gradMode === "distance") {
        col = isTP ? "rgba(34, 197, 94, 0.88)" : isNear ? "rgba(250, 204, 21, 0.78)" : "rgba(244, 63, 94, 0.72)";
      }
      const w = (topList.length > 90 ? 1.3 : 1.6) + t * 1.6;
      return { r, score: sc, scoreT: t, color: col, width: w, isShared: false, diffTag: trackNames[contactsMode] || contactsMode };
    });
    return { items, minScore, maxScore, methodName: trackNames[contactsMode] || contactsMode };
  }

  // Diff modes: union of the two compared tracks up to cut, with shared average score gradient
  const diffSpecs = {
    diff_our_paper_phace: ["top_b", "paper_phace", "Our PHACE", "Paper PHACE"],
    diff_ab: ["top_b", "top_a", "Run B", "Run A"],
    diff_our_phace_seq_sep: ["top_b", "seq_sep", "Our PHACE", "Seq Sep"],
    diff_our_phace_our_dca: ["top_b", "our_dca", "Our PHACE", "Our DCA"],
    diff_our_phace_paper_dca: ["top_b", "paper_gauss_dca", "Our PHACE", "Paper GaussDCA"],
    diff_our_phace_paper_plmdca: ["top_b", "paper_dca", "Our PHACE", "Paper plmDCA"],
    diff_our_dca_paper_dca: ["our_dca", "paper_gauss_dca", "Our DCA", "Paper GaussDCA"],
  };
  const spec = diffSpecs[contactsMode] || ["top_b", "paper_phace", "Our PHACE", "Paper PHACE"];
  const [tk1, tk2, name1, name2] = spec;
  const list1 = getActive3dPredictions(tk1);
  const list2 = getActive3dPredictions(tk2);
  const map1 = new Map(list1.map((r) => [`${r.pos1}_${r.pos2}`, r]));
  const map2 = new Map(list2.map((r) => [`${r.pos1}_${r.pos2}`, r]));
  const allKeys = new Set([...map1.keys(), ...map2.keys()]);

  let sharedMinAvg = Infinity, sharedMaxAvg = -Infinity;
  allKeys.forEach((k) => {
    if (map1.has(k) && map2.has(k)) {
      const r1 = map1.get(k);
      const r2 = map2.get(k);
      const sc1 = Number(r1.score_b ?? r1.score ?? 0);
      const sc2 = Number(r2.score ?? r2.score_a ?? 0);
      const avg = (sc1 + sc2) * 0.5;
      if (avg < sharedMinAvg) sharedMinAvg = avg;
      if (avg > sharedMaxAvg) sharedMaxAvg = avg;
    }
  });
  if (!Number.isFinite(sharedMinAvg)) { sharedMinAvg = 0; sharedMaxAvg = 1; }
  if (sharedMaxAvg === sharedMinAvg) sharedMaxAvg = sharedMinAvg + 0.0001;

  const items = [];
  allKeys.forEach((k) => {
    const in1 = map1.has(k);
    const in2 = map2.has(k);
    if (state.struct3dAgreementsOnly && !(in1 && in2)) return;
    if (state.struct3dDisagreementsOnly && (in1 && in2)) return;
    const r1 = map1.get(k);
    const r2 = map2.get(k);
    const r = r1 || r2;
    if (!r) return;
    const isTP = r.distance <= 8.0;
    const isNear = r.distance > 8.0 && r.distance < 16.0;

    if (in1 && in2) {
      const rk1 = r1.rank_b ?? r1.rank ?? "?";
      const sc1 = Number(r1.score_b ?? r1.score ?? 0);
      const rk2 = r2.rank ?? r2.rank_a ?? "?";
      const sc2 = Number(r2.score ?? r2.score_a ?? 0);
      const avgSc = (sc1 + sc2) * 0.5;
      const t = Math.max(0, Math.min(1, (avgSc - sharedMinAvg) / (sharedMaxAvg - sharedMinAvg)));
      let col = getPredictionScoreColor(t, gradMode);
      if (!col || gradMode === "distance") {
        col = isTP ? "rgba(34, 197, 94, 0.95)" : isNear ? "rgba(250, 204, 21, 0.92)" : "rgba(244, 63, 94, 0.95)";
      }
      const w = 1.8 + t * 1.7;
      const diffTag = `🤝 Shared Agreement (${name1} #${rk1} [${sc1.toFixed(3)}] & ${name2} #${rk2} [${sc2.toFixed(3)}] · Avg ${avgSc.toFixed(3)})`;
      items.push({ r, score: avgSc, scoreT: t, color: col, width: w, isShared: true, diffTag });
    } else if (in1) {
      const rk1 = r1.rank_b ?? r1.rank ?? 1;
      const sc1 = Number(r1.score_b ?? r1.score ?? 0);
      const t = Math.max(0, Math.min(1, 1 - (rk1 - 1) / Math.max(1, cut - 1)));
      const col = gradMode === "green_red" ? `hsla(140, 95%, ${Math.round(44 + (1 - t) * 12)}%, 0.92)` : `hsla(215, 95%, ${Math.round(48 + (1 - t) * 12)}%, 0.92)`;
      items.push({ r, score: sc1, scoreT: t, color: col, width: 1.5 + t * 1.3, isShared: false, diffTag: `⚡ ${name1} Exclusive (#${rk1}, Score ${sc1.toFixed(3)})` });
    } else {
      const rk2 = r2.rank ?? 1;
      const sc2 = Number(r2.score ?? 0);
      const t = Math.max(0, Math.min(1, 1 - (rk2 - 1) / Math.max(1, cut - 1)));
      const col = `hsla(285, 90%, ${Math.round(52 + (1 - t) * 10)}%, 0.92)`;
      items.push({ r, score: sc2, scoreT: t, color: col, width: 1.5 + t * 1.3, isShared: false, diffTag: `⚡ ${name2} Exclusive (#${rk2}, Score ${sc2.toFixed(3)})` });
    }
  });
  return { items, minScore: sharedMinAvg, maxScore: sharedMaxAvg, methodName: `Avg (${name1} & ${name2})` };
}

function drawMultimer3D() {
  const canvas = document.getElementById("multimer3dCanvas");
  if (!canvas) return;
  const dpr = window.devicePixelRatio || 1;
  const rect = canvas.getBoundingClientRect();
  const W = Math.max(360, rect.width || 560);
  const H = 370;
  canvas.width = W * dpr;
  canvas.height = H * dpr;
  canvas.style.height = `${H}px`;

  const ctx = canvas.getContext("2d");
  ctx.scale(dpr, dpr);
  ctx.fillStyle = "#060a12";
  ctx.fillRect(0, 0, W, H);

  const md = state.multimerData;
  if (!md || !md.chains || !md.chains.length) {
    ctx.fillStyle = "#64748b";
    ctx.font = "12px Inter, sans-serif";
    ctx.textAlign = "center";
    ctx.fillText("No AlphaFold Multimer loaded for this protein.", W / 2, H / 2 - 10);
    ctx.font = "11px Inter, sans-serif";
    ctx.fillStyle = "#475569";
    ctx.fillText("Click '🔍 Fetch Multimers' above to fetch homomer/heteromer models on demand.", W / 2, H / 2 + 12);
    ctx.textAlign = "left";
    return;
  }

  // Assign colors & gather all 3D points across all chains
  const allPts = [];
  const chainMaps = []; // { chain_id, is_query, identifier, description, color, pts, byResno }
  let qIdx = 0;
  let pIdx = 0;
  for (const ch of md.chains) {
    const chCol = getMultimerChainColor(ch, ch.is_query ? qIdx++ : 0, ch.is_query ? 0 : pIdx++);
    const byResno = {};
    const pts = [];
    for (const r of ch.residues || []) {
      const pt = {
        chain_id: ch.chain_id,
        is_query: !!ch.is_query,
        identifier: ch.identifier || "",
        description: ch.description || "",
        chainColor: chCol,
        resno: r.resno,
        aa: r.aa || "",
        x: Number(r.x),
        y: Number(r.y),
        z: Number(r.z),
        cbx: r.cbx != null ? Number(r.cbx) : Number(r.x),
        cby: r.cby != null ? Number(r.cby) : Number(r.y),
        cbz: r.cbz != null ? Number(r.cbz) : Number(r.z),
        plddt: r.plddt != null ? Number(r.plddt) : 0,
      };
      pts.push(pt);
      allPts.push(pt);
      byResno[pt.resno] = pt;
    }
    chainMaps.push({
      chain_id: ch.chain_id,
      is_query: !!ch.is_query,
      identifier: ch.identifier || "",
      description: ch.description || "",
      color: chCol,
      pts,
      byResno,
    });
  }

  if (!allPts.length) return;

  // Center at origin and compute bounding radius
  let cx0 = 0, cy0 = 0, cz0 = 0;
  for (const p of allPts) { cx0 += p.x; cy0 += p.y; cz0 += p.z; }
  cx0 /= allPts.length;
  cy0 /= allPts.length;
  cz0 /= allPts.length;

  let maxR = 1;
  for (const p of allPts) {
    const rad = Math.hypot(p.x - cx0, p.y - cy0, p.z - cz0);
    if (rad > maxR) maxR = rad;
  }

  const cam = state.camMultimer;
  const panX = cam.panX || 0;
  const panY = cam.panY || 0;
  const cosX = Math.cos(cam.rotX), sinX = Math.sin(cam.rotX);
  const cosY = Math.cos(cam.rotY), sinY = Math.sin(cam.rotY);
  const scaleBase = (Math.min(W, H) * 0.41 * (cam.zoom || 1.0)) / maxR;
  const fov = 3.2 * maxR;

  const project = (wx, wy, wz) => {
    const dx = wx - cx0, dy = wy - cy0, dz = wz - cz0;
    const x1 = dx * cosY + dz * sinY;
    const z1 = -dx * sinY + dz * cosY;
    const y2 = dy * cosX - z1 * sinX;
    const z2 = dy * sinX + z1 * cosX;
    const persp = fov / Math.max(0.2 * maxR, fov - z2);
    return {
      sx: W / 2 + panX + x1 * scaleBase * persp,
      sy: H / 2 + panY - y2 * scaleBase * persp,
      z: z2,
      persp,
    };
  };

  // Pre-project all points
  const colorMode = state.multimerColorMode || "chain";
  for (const p of allPts) {
    p.ca = project(p.x, p.y, p.z);
    p.cb = project(p.cbx, p.cby, p.cbz);
    p.col = colorMode === "plddt" ? plddtToColor(p.plddt) : p.chainColor;
  }

  const queryChains = chainMaps.filter((c) => c.is_query);
  const partnerChains = chainMaps.filter((c) => !c.is_query);
  const isHomomer = queryChains.length >= 2;
  const [sel1, sel2] = state.selectedPair || [14, 86];

  // Cache per-model query-partner interface map (dist <= 8.0 A) so drag rotation stays 60fps
  if (!md._interfaceCache) {
    const ifaceMap = {}; // `${chain_id}:${resno}` -> { dist, partnerPt }
    const otherChainsFor = (qCh) => (partnerChains.length ? partnerChains : queryChains.filter((c) => c.chain_id !== qCh.chain_id));
    for (const qCh of queryChains) {
      const others = otherChainsFor(qCh);
      for (const qp of qCh.pts) {
        let bestD = Infinity;
        let bestP = null;
        for (const oCh of others) {
          for (const op of oCh.pts) {
            const dx = qp.cbx - op.cbx;
            if (Math.abs(dx) > 8.0) continue;
            const dy = qp.cby - op.cby;
            if (Math.abs(dy) > 8.0) continue;
            const dz = qp.cbz - op.cbz;
            if (Math.abs(dz) > 8.0) continue;
            const d = Math.hypot(dx, dy, dz);
            if (d <= 8.0 && d < bestD) {
              bestD = d;
              bestP = { chain_id: oCh.chain_id, resno: op.resno, aa: op.aa, identifier: oCh.identifier };
            }
          }
        }
        if (bestP) {
          ifaceMap[`${qCh.chain_id}:${qp.resno}`] = { dist: bestD, partner: bestP };
        }
      }
    }
    md._interfaceCache = ifaceMap;
  }
  const ifaceCache = md._interfaceCache;
  const byChainRes = {};
  for (const ch of chainMaps) {
    byChainRes[ch.chain_id] = ch.byResno;
  }

  const primitives = [];

  // Backbone segments for all chains
  for (const ch of chainMaps) {
    for (let i = 0; i < ch.pts.length - 1; i++) {
      const a = ch.pts[i];
      const b = ch.pts[i + 1];
      const isGap = b.resno - a.resno > 1;
      primitives.push({
        type: "backbone",
        z: (a.ca.z + b.ca.z) / 2,
        a,
        b,
        isGap,
        isPartner: !ch.is_query,
      });
    }
  }

  // Evaluate active predicted coevolution pairs for inter-chain & intra-chain contacts
  const activeBundle = getActivePairsForMultimer();
  const activeItems = activeBundle.items || [];
  const interMode = state.multimerInterMode || "all_inter";
  const showIntra = !!state.multimerShowIntra;
  const showInterface = !!state.multimerShowInterface;

  let interTPCount = 0;
  let interRescuedCount = 0;
  let interCloserCount = 0;
  let pairsAtInterfaceCount = 0;
  let minInterDistSeen = Infinity;
  const drawnHeteroLinks = new Set();

  for (const item of activeItems) {
    const r = item.r;
    // Check if either residue of pair (pos1, pos2) sits at the multimer binding interface (<= 8.0 A to another chain)
    let pairTouchesInterface = false;
    for (const qCh of queryChains) {
      if (ifaceCache[`${qCh.chain_id}:${r.pos1}`] || ifaceCache[`${qCh.chain_id}:${r.pos2}`]) {
        pairTouchesInterface = true;
        break;
      }
    }
    if (pairTouchesInterface) pairsAtInterfaceCount++;

    // 1. Best intra-chain distance across query chains
    let bestIntraD = Infinity;
    let bestIntraU = null;
    let bestIntraV = null;
    for (const qCh of queryChains) {
      const u = qCh.byResno[r.pos1];
      const v = qCh.byResno[r.pos2];
      if (u && v) {
        const d = Math.hypot(v.cbx - u.cbx, v.cby - u.cby, v.cbz - u.cbz);
        if (d < bestIntraD) {
          bestIntraD = d;
          bestIntraU = u;
          bestIntraV = v;
        }
      }
    }

    // 2. Best inter-chain distance across distinct query chains (Homomers)
    let bestInterD = Infinity;
    let bestInterU = null;
    let bestInterV = null;
    if (isHomomer) {
      for (let ci = 0; ci < queryChains.length; ci++) {
        for (let cj = 0; cj < queryChains.length; cj++) {
          if (ci === cj) continue;
          const u = queryChains[ci].byResno[r.pos1];
          const v = queryChains[cj].byResno[r.pos2];
          if (u && v) {
            const d = Math.hypot(v.cbx - u.cbx, v.cby - u.cby, v.cbz - u.cbz);
            if (d < bestInterD) {
              bestInterD = d;
              bestInterU = u;
              bestInterV = v;
            }
          }
        }
      }
      if (bestInterU && bestInterV) {
        if (bestInterD < minInterDistSeen) minInterDistSeen = bestInterD;
        const isInterTP = bestInterD <= 8.0;
        const isRescued = isInterTP && bestIntraD > 8.0;
        const isInterNear = bestInterD > 8.0 && bestInterD < 16.0;
        const isCloser = bestInterD < bestIntraD;
        if (isInterTP) interTPCount++;
        if (isRescued) interRescuedCount++;
        if (isCloser) interCloserCount++;

        let shouldDraw = false;
        if (interMode === "all_inter") shouldDraw = true;
        else if (interMode === "closer_intra") shouldDraw = isCloser;
        else if (interMode === "contacts_8") shouldDraw = isInterTP;
        else if (interMode === "closer_16") shouldDraw = isInterTP || (isInterNear && isCloser);

        if (shouldDraw) {
          let tag = `🔗 Inter-chain (${bestInterU.chain_id}:${r.pos1} ↔ ${bestInterV.chain_id}:${r.pos2}): ${bestInterD.toFixed(1)}Å vs Intra ${bestIntraD.toFixed(1)}Å`;
          if (isRescued) {
            tag = `✨ Rescued Homomer Inter-chain Contact! (Inter ${bestInterD.toFixed(1)}Å ≤8Å vs Intra ${bestIntraD.toFixed(1)}Å)`;
          } else if (isCloser) {
            tag = `✨ Closer Across Homomer Chains! (Inter ${bestInterD.toFixed(1)}Å < Intra ${bestIntraD.toFixed(1)}Å)`;
          }
          primitives.push({
            type: "inter_contact",
            z: (bestInterU.cb.z + bestInterV.cb.z) / 2 + 1.5,
            u: bestInterU,
            v: bestInterV,
            color: item.color,
            width: isRescued ? item.width + 1.0 : isCloser ? item.width + 0.3 : item.width,
            dashed: !isInterTP,
            r,
            score: item.score,
            scoreT: item.scoreT,
            diffTag: item.diffTag,
            dInter: bestInterD,
            dIntra: bestIntraD,
            isRescued,
            isCloser,
             touchesInterface: pairTouchesInterface,
            tag,
          });
        }
      }
    }

    // 3. Heteromer interface check: predicted pair touches partner chain (<= 8.0 A)
    if (!isHomomer && partnerChains.length > 0 && queryChains.length > 0) {
      const qCh = queryChains[0];
      const if1 = ifaceCache[`${qCh.chain_id}:${r.pos1}`];
      const if2 = ifaceCache[`${qCh.chain_id}:${r.pos2}`];
      if ((if1 || if2) && interMode !== "none" && showInterface) {
        for (const [qRes, ifObj] of [[r.pos1, if1], [r.pos2, if2]]) {
          if (!ifObj) continue;
          const key = `${qCh.chain_id}:${qRes}->${ifObj.partner.chain_id}:${ifObj.partner.resno}`;
          if (drawnHeteroLinks.has(key)) continue;
          drawnHeteroLinks.add(key);
          const u = qCh.byResno[qRes];
          const v = byChainRes[ifObj.partner.chain_id]?.[ifObj.partner.resno];
          if (u && v) {
            primitives.push({
              type: "partner_link",
              z: (u.cb.z + v.cb.z) / 2 + 1.0,
              u,
              v,
              color: "#f472b6",
              width: 2.0,
              dashed: true,
              r,
              score: item.score,
              scoreT: item.scoreT,
              diffTag: item.diffTag,
              dInter: ifObj.dist,
              dIntra: bestIntraD,
              touchesInterface: true,
              tag: `🤝 Predicted Residue at Partner Interface (${ifObj.dist.toFixed(1)}Å to ${ifObj.partner.chain_id}:${ifObj.partner.aa}${ifObj.partner.resno})`,
            });
          }
        }
      }
    }

    // 4. Intra-chain overlay on query chain(s) colored by the active Score Gradient!
    if (showIntra && bestIntraU && bestIntraV) {
      primitives.push({
        type: "intra_contact",
        z: (bestIntraU.cb.z + bestIntraV.cb.z) / 2 + 0.5,
        u: bestIntraU,
        v: bestIntraV,
        color: item.color,
        width: item.width,
        dashed: false,
        r,
        score: item.score,
        scoreT: item.scoreT,
        diffTag: item.diffTag,
        dInter: Number.isFinite(bestInterD) ? bestInterD : null,
        dIntra: bestIntraD,
        touchesInterface: pairTouchesInterface,
        tag: `🧬 Intra-chain on Query (${bestIntraU.chain_id}:${r.pos1} ↔ ${bestIntraV.chain_id}:${r.pos2}, ${bestIntraD.toFixed(1)}Å)${pairTouchesInterface ? " · At Multimer Interface (≤8Å)" : ""}`,
      });
    }
  }

  // Highlight selected pair (sel1, sel2) intra-chain + shortest inter-chain on query chains
  let selIntraD = null;
  let selInterD = null;
  if (queryChains.length > 0) {
    const u0 = queryChains[0].byResno[sel1];
    const v0 = queryChains[0].byResno[sel2];
    if (u0 && v0) {
      selIntraD = Math.hypot(v0.cbx - u0.cbx, v0.cby - u0.cby, v0.cbz - u0.cbz);
      primitives.push({
        type: "selected_pair",
        z: Math.max(u0.cb.z, v0.cb.z) + 5,
        u: u0,
        v: v0,
        dist: selIntraD,
        isInter: false,
      });
    }
    if (isHomomer) {
      let bestD = Infinity, bU = null, bV = null;
      for (let ci = 0; ci < queryChains.length; ci++) {
        for (let cj = 0; cj < queryChains.length; cj++) {
          if (ci === cj) continue;
          const u = queryChains[ci].byResno[sel1];
          const v = queryChains[cj].byResno[sel2];
          if (u && v) {
            const d = Math.hypot(v.cbx - u.cbx, v.cby - u.cby, v.cbz - u.cbz);
            if (d < bestD) { bestD = d; bU = u; bV = v; }
          }
        }
      }
      if (bU && bV) {
        selInterD = bestD;
        primitives.push({
          type: "selected_pair",
          z: Math.max(bU.cb.z, bV.cb.z) + 5.5,
          u: bU,
          v: bV,
          dist: selInterD,
          isInter: true,
        });
      }
    }
  }

  // Atom spheres
  for (const p of allPts) {
    const isSel = p.is_query && (p.resno === sel1 || p.resno === sel2);
    const isIface = showInterface && p.is_query && !!ifaceCache[`${p.chain_id}:${p.resno}`];
    primitives.push({
      type: "atom",
      z: p.ca.z + (isSel ? 4 : 0),
      p,
      isSel,
      isIface,
    });
  }

  primitives.sort((a, b) => a.z - b.z);

  const hitAtoms = [];
  const hitContacts = [];

  for (const pr of primitives) {
    if (pr.type === "backbone") {
      ctx.beginPath();
      ctx.moveTo(pr.a.ca.sx, pr.a.ca.sy);
      ctx.lineTo(pr.b.ca.sx, pr.b.ca.sy);
      ctx.strokeStyle = pr.a.col;
      ctx.globalAlpha = pr.isGap ? 0.25 : pr.isPartner ? 0.62 : 0.85;
      ctx.lineWidth = Math.max(1.2, (pr.isPartner ? 2.4 : 3.2) * pr.a.ca.persp);
      ctx.lineCap = "round";
      ctx.setLineDash(pr.isGap ? [3, 3] : []);
      ctx.stroke();
      ctx.setLineDash([]);
      ctx.globalAlpha = 1.0;
    } else if (pr.type === "inter_contact" || pr.type === "partner_link" || pr.type === "intra_contact") {
      ctx.beginPath();
      ctx.moveTo(pr.u.cb.sx, pr.u.cb.sy);
      ctx.lineTo(pr.v.cb.sx, pr.v.cb.sy);
      ctx.strokeStyle = pr.color;
      ctx.lineWidth = pr.width;
      ctx.setLineDash(pr.dashed ? [4, 3] : []);
      ctx.stroke();
      ctx.setLineDash([]);
      const mx = (pr.u.cb.sx + pr.v.cb.sx) / 2;
      const my = (pr.u.cb.sy + pr.v.cb.sy) / 2;
      if (pr.isRescued) {
        ctx.beginPath();
        ctx.arc(mx, my, 3.6, 0, Math.PI * 2);
        ctx.fillStyle = "#fdf2f8";
        ctx.fill();
        ctx.strokeStyle = "#f472b6";
        ctx.lineWidth = 1.5;
        ctx.stroke();
      } else if (pr.isCloser) {
        ctx.beginPath();
        ctx.arc(mx, my, 2.6, 0, Math.PI * 2);
        ctx.fillStyle = "#22d3ee";
        ctx.fill();
      }
      hitContacts.push({ mx, my, pr });
    } else if (pr.type === "selected_pair") {
      ctx.beginPath();
      ctx.moveTo(pr.u.cb.sx, pr.u.cb.sy);
      ctx.lineTo(pr.v.cb.sx, pr.v.cb.sy);
      ctx.strokeStyle = pr.isInter ? "#f472b6" : "#facc15";
      ctx.lineWidth = pr.isInter ? 3.2 : 2.8;
      ctx.setLineDash(pr.isInter ? [6, 3] : []);
      ctx.stroke();
      ctx.setLineDash([]);
      const mx = (pr.u.cb.sx + pr.v.cb.sx) / 2;
      const my = (pr.u.cb.sy + pr.v.cb.sy) / 2;
      ctx.fillStyle = "rgba(8, 12, 20, 0.88)";
      const lbl = `${pr.isInter ? "Inter" : "Intra"} ${pr.dist.toFixed(1)}Å`;
      ctx.font = "bold 10px JetBrains Mono, monospace";
      const tw = ctx.measureText(lbl).width;
      ctx.fillRect(mx - tw / 2 - 4, my - 8, tw + 8, 15);
      ctx.strokeStyle = pr.isInter ? "#f472b6" : "#facc15";
      ctx.lineWidth = 1;
      ctx.strokeRect(mx - tw / 2 - 4, my - 8, tw + 8, 15);
      ctx.fillStyle = pr.isInter ? "#fbcfe8" : "#fef08a";
      ctx.fillText(lbl, mx - tw / 2, my + 3);
    } else if (pr.type === "atom") {
      const p = pr.p;
      const rad = pr.isSel ? 5.6 * p.ca.persp : pr.isIface ? 3.1 * p.ca.persp : (p.is_query ? 2.1 : 1.7) * p.ca.persp;
      ctx.beginPath();
      ctx.arc(p.ca.sx, p.ca.sy, Math.max(1.2, rad), 0, Math.PI * 2);
      ctx.fillStyle = pr.isSel ? "#facc15" : p.col;
      ctx.globalAlpha = pr.isSel ? 1.0 : p.is_query ? 0.92 : 0.65;
      ctx.fill();
      ctx.globalAlpha = 1.0;
      if (pr.isSel) {
        ctx.strokeStyle = "#ffffff";
        ctx.lineWidth = 1.6;
        ctx.stroke();
        ctx.fillStyle = "#fef08a";
        ctx.font = "bold 10px JetBrains Mono, monospace";
        ctx.fillText(`${p.chain_id}:${p.aa}${p.resno}`, p.ca.sx + 7, p.ca.sy - 4);
      } else if (pr.isIface) {
        ctx.strokeStyle = "rgba(244, 114, 182, 0.85)";
        ctx.lineWidth = 1.0;
        ctx.stroke();
      }
      hitAtoms.push({ sx: p.ca.sx, sy: p.ca.sy, rad: Math.max(3.5, rad), p });
    }
  }

  // Update header badge & bottom HUD + Score Gradient Legend Bar
  const badge = document.getElementById("multimer3dStatsBadge");
  const nDisp = activeItems.length;
  if (badge) {
    if (isHomomer) {
      const minInterTxt = Number.isFinite(minInterDistSeen) ? ` (Min Inter: ${minInterDistSeen.toFixed(1)}Å)` : "";
      badge.textContent = `${md.oligomeric_state || "HOMOMER"} | Displayed: ${nDisp} | At Interface ≤8Å: ${pairsAtInterfaceCount}/${nDisp} | Closer Inter-chain: ${interCloserCount}/${nDisp}${minInterTxt} | ✨ Rescued ≤8Å: ${interRescuedCount}`;
    } else {
      badge.textContent = `${md.oligomeric_state || "HETEROMER"} (${md.chains.length} chains) | Displayed: ${nDisp} | Touching Partner Interface (≤8Å): ${pairsAtInterfaceCount}/${nDisp}`;
    }
  }

  ctx.fillStyle = "rgba(8, 12, 20, 0.78)";
  ctx.fillRect(8, 8, Math.min(W - 16, 375), 22);
  ctx.fillStyle = "#e2e8f0";
  ctx.font = "10.5px JetBrains Mono, monospace";
  const selSummary = selInterD != null
    ? `Pair (${sel1},${sel2}): Intra ${selIntraD != null ? selIntraD.toFixed(1) : "—"}Å | Inter ${selInterD.toFixed(1)}Å`
    : `Pair (${sel1},${sel2}): Intra ${selIntraD != null ? selIntraD.toFixed(1) : "—"}Å`;
  ctx.fillText(`${md.model_id} · ${selSummary}`, 14, 22);

  // Bottom-left Score Gradient Bar on Multimer Canvas (mirrors Monomer 3D Viewer)
  if (nDisp > 0 && (state.struct3dPredGradient || "green_red") !== "distance") {
    const gradMode = state.struct3dPredGradient || "green_red";
    const barX = 12;
    const barY = H - 26;
    const barW = 135;
    const barH = 8;
    ctx.fillStyle = "rgba(8, 12, 20, 0.86)";
    ctx.fillRect(barX - 6, barY - 16, barW + 135, 32);
    ctx.fillStyle = "#cbd5e1";
    ctx.font = "9.5px JetBrains Mono, monospace";
    ctx.fillText(`${activeBundle.methodName} [${nDisp} pairs]`, barX, barY - 5);
    const steps = 28;
    for (let s = 0; s < steps; s++) {
      const t = 1 - s / Math.max(1, steps - 1);
      ctx.fillStyle = getPredictionScoreColor(t, gradMode) || "#22c55e";
      ctx.fillRect(barX + (s / steps) * barW, barY, Math.ceil(barW / steps) + 1, barH);
    }
    ctx.fillStyle = "#94a3b8";
    ctx.fillText(`Max ${activeBundle.maxScore.toFixed(2)} ➔ Min ${activeBundle.minScore.toFixed(2)}`, barX + barW + 6, barY + 7);
  }

  // Interactive camera rotation, pan, zoom, hover, and pair click
  canvas.onmousedown = (evt) => {
    state.camMultimer.dragging = true;
    state.camMultimer.dragMoved = false;
    state.camMultimer.lastX = evt.clientX;
    state.camMultimer.lastY = evt.clientY;
  };
  canvas.onmouseup = () => { state.camMultimer.dragging = false; };
  canvas.onmouseleave = () => { state.camMultimer.dragging = false; hideTooltip(); };
  canvas.onmousemove = (evt) => {
    const r = canvas.getBoundingClientRect();
    const mx = evt.clientX - r.left;
    const my = evt.clientY - r.top;
    if (state.camMultimer.dragging) {
      const dx = evt.clientX - state.camMultimer.lastX;
      const dy = evt.clientY - state.camMultimer.lastY;
      if (Math.abs(dx) + Math.abs(dy) > 2) state.camMultimer.dragMoved = true;
      state.camMultimer.lastX = evt.clientX;
      state.camMultimer.lastY = evt.clientY;
      if (evt.shiftKey) {
        state.camMultimer.panX = (state.camMultimer.panX || 0) + dx;
        state.camMultimer.panY = (state.camMultimer.panY || 0) + dy;
      } else {
        state.camMultimer.rotY += dx * 0.012;
        state.camMultimer.rotX = Math.max(-1.45, Math.min(1.45, state.camMultimer.rotX + dy * 0.012));
      }
      drawMultimer3D();
      return;
    }

    // Hover on inter-chain / partner / intra contacts
    for (let i = hitContacts.length - 1; i >= 0; i--) {
      const c = hitContacts[i];
      if ((c.mx - mx) ** 2 + (c.my - my) ** 2 <= 64) {
        const pr = c.pr;
        const pair = pr.r;
        const distLine = pr.dInter != null
          ? `Inter-chain Cβ Dist: <b style="color:${pr.dInter <= 8 ? "#22d3ee" : "#facc15"};">${pr.dInter.toFixed(2)} Å</b> &bull; Intra-chain: <b>${Number.isFinite(pr.dIntra) ? pr.dIntra.toFixed(2) + " Å" : "—"}</b>`
          : `Intra-chain Cβ Dist: <b>${pr.dIntra.toFixed(2)} Å</b>`;
        const pct = pr.scoreT != null ? Math.round(pr.scoreT * 100) : null;
        const scoreBadge = pr.score != null
          ? `<div style="display:inline-flex;align-items:center;gap:6px;margin-top:3px;padding:2px 6px;background:rgba(255,255,255,0.06);border-radius:4px;border-left:3px solid ${pr.color || "#22c55e"};font-size:11px;">
               <span>Coevol Confidence Score: <b style="color:#fff;">${Number(pr.score).toFixed(4)}</b></span>
               ${pct != null ? `<span style="color:${pr.color};font-weight:700;">(${pct}% strength)</span>` : ""}
             </div>`
          : "";
        showTooltip(
          evt,
          `<div style="font-weight:700;color:#fff;">${pr.u.chain_id}:${pr.u.aa}${pr.u.resno} ↔ ${pr.v.chain_id}:${pr.v.aa}${pr.v.resno}</div>
           <div style="margin-top:2px;">${distLine}</div>
           ${scoreBadge}
           ${pr.diffTag ? `<div style="margin-top:3px;font-size:11px;color:var(--gold);font-weight:600;">${pr.diffTag}</div>` : ""}
           <div style="margin-top:3px;color:${pr.isRescued ? "#f472b6" : "#38bdf8"};font-weight:600;">${pr.tag}</div>
           <div style="color:var(--cyan);margin-top:3px;font-size:10px;">Click to select pair (${pair?.pos1}, ${pair?.pos2}) across simulator</div>`
        );
        return;
      }
    }

    // Hover on atoms
    for (let i = hitAtoms.length - 1; i >= 0; i--) {
      const a = hitAtoms[i];
      if ((a.sx - mx) ** 2 + (a.sy - my) ** 2 <= (a.rad + 3) ** 2) {
        const p = a.p;
        const ifInfo = ifaceCache[`${p.chain_id}:${p.resno}`];
        showTooltip(
          evt,
          `<div><strong>Chain ${escapeHtml(p.chain_id)} · ${p.aa}${p.resno}</strong> (${p.is_query ? "Query" : "Partner"}: ${escapeHtml(p.identifier || "?")})</div>
           ${p.description ? `<div style="font-size:10.5px;color:var(--muted);">${escapeHtml(p.description)}</div>` : ""}
           <div>pLDDT: <b>${p.plddt.toFixed(1)}</b> | Cβ: (${p.cbx.toFixed(1)}, ${p.cby.toFixed(1)}, ${p.cbz.toFixed(1)}) Å</div>
           ${ifInfo ? `<div style="color:#f472b6;margin-top:2px;">🤝 Interface Residue: <b>${ifInfo.dist.toFixed(1)} Å</b> to Chain ${escapeHtml(ifInfo.partner.chain_id)}:${ifInfo.partner.aa}${ifInfo.partner.resno}</div>` : ""}`
        );
        return;
      }
    }

    hideTooltip();
  };
  canvas.onwheel = (evt) => {
    evt.preventDefault();
    const factor = evt.deltaY < 0 ? 1.12 : 0.89;
    state.camMultimer.zoom = Math.max(0.45, Math.min(3.5, (state.camMultimer.zoom || 1.0) * factor));
    drawMultimer3D();
  };
  canvas.onclick = (evt) => {
    if (state.camMultimer.dragMoved) return;
    const r = canvas.getBoundingClientRect();
    const mx = evt.clientX - r.left;
    const my = evt.clientY - r.top;
    for (let i = hitContacts.length - 1; i >= 0; i--) {
      const c = hitContacts[i];
      if ((c.mx - mx) ** 2 + (c.my - my) ** 2 <= 64 && c.pr?.r) {
        selectResiduePair(c.pr.r.pos1, c.pr.r.pos2);
        return;
      }
    }
    for (let i = hitAtoms.length - 1; i >= 0; i--) {
      const a = hitAtoms[i];
      if (a.p.is_query && (a.sx - mx) ** 2 + (a.sy - my) ** 2 <= (a.rad + 3) ** 2) {
        const pos = a.p.resno;
        if (evt.shiftKey) selectResiduePair(pos, state.selectedPair[1]);
        else if (pos !== state.selectedPair[0]) selectResiduePair(state.selectedPair[0], pos);
        return;
      }
    }
  };
}

function renderPdbCandidatesTable() {
  const s3 = state.stages25Data?.stage3_structure;
  const wrap = document.getElementById("pdbCandidatesTableWrap");
  if (!s3 || !s3.available || !wrap) return;

  const cands = s3.candidates || [];
  wrap.innerHTML = `
    <table class="sim-table">
      <thead>
        <tr>
          <th>PDB</th>
          <th>Chain</th>
          <th>Coverage</th>
          <th>Identity</th>
          <th>Res (Å)</th>
          <th>Status</th>
        </tr>
      </thead>
      <tbody>
        ${cands
          .map((c) => {
            const canClick = (c.status === "passed" && c.has_rdata) || c.is_alphafold;
            const isChosen = c.pdb_id === s3.chosen_pdb;
            const label = c.is_alphafold ? "🧬 ALPHAFOLD" : (c.pdb_id || "");
            const resText = c.is_alphafold
              ? (c.cached ? `${c.resolution} pLDDT` : "on-demand")
              : (c.resolution ?? "—");
            const statusText = c.is_alphafold
              ? (c.cached ? "cached" : "fetch on click")
              : (c.status || "");
            return `
          <tr style="${isChosen ? "background:rgba(250, 204, 21, 0.12);" : ""}${canClick ? "cursor:pointer;" : ""}"
              ${canClick ? `onclick="onPdbChanged('${escapeHtml(c.pdb_id)}')"` : ""}>
            <td><strong style="color:${isChosen ? "var(--gold)" : c.is_alphafold ? "var(--cyan)" : canClick ? "var(--blue)" : "var(--text)"};">${escapeHtml(label)}${isChosen ? " ★" : ""}</strong></td>
            <td>${escapeHtml(c.chain || "—")}</td>
            <td>${c.coverage != null ? (c.coverage * 100).toFixed(1) + "%" : "—"}</td>
            <td>${c.identity != null ? (c.identity * 100).toFixed(1) + "%" : "—"}</td>
            <td>${escapeHtml(String(resText))}</td>
            <td><span class="status-pill ${c.status === "passed" ? "status-added" : "status-dropped"}">${escapeHtml(statusText)}</span></td>
          </tr>
        `;
          })
          .join("")}
      </tbody>
    </table>
  `;
}

function drawGeometryTrack() {
  const s3 = state.stages25Data?.stage3_structure;
  const canvas = document.getElementById("geometryTrackCanvas");
  if (!s3 || !s3.available || !canvas) return;

  const L = state.stages25Data.query_length;
  const dpr = window.devicePixelRatio || 1;
  const rect = canvas.getBoundingClientRect();
  const W = Math.max(600, rect.width || 900);
  const H = 105;
  canvas.width = W * dpr;
  canvas.height = H * dpr;
  canvas.style.height = `${H}px`;

  const ctx = canvas.getContext("2d");
  ctx.scale(dpr, dpr);
  ctx.clearRect(0, 0, W, H);

  const pad = { l: 42, r: 16, t: 10, b: 20 };
  const pw = W - pad.l - pad.r;
  const ph = H - pad.t - pad.b;
  const maxD = 10.0;
  const xOf = (pos) => pad.l + ((pos - 0.5) / L) * pw;
  const yOf = (d) => pad.t + ph - (Math.min(maxD, d) / maxD) * ph;

  // Green physical bond band 3.0 - 7.0 A
  const y7 = yOf(7.0);
  const y3 = yOf(3.0);
  ctx.fillStyle = "rgba(34, 197, 94, 0.12)";
  ctx.fillRect(pad.l, y7, pw, y3 - y7);
  ctx.strokeStyle = "rgba(34, 197, 94, 0.45)";
  ctx.setLineDash([4, 4]);
  ctx.beginPath();
  ctx.moveTo(pad.l, y7);
  ctx.lineTo(pad.l + pw, y7);
  ctx.moveTo(pad.l, y3);
  ctx.lineTo(pad.l + pw, y3);
  ctx.stroke();
  ctx.setLineDash([]);

  // Mark unmapped residues
  for (const m of s3.mapping || []) {
    if (!m.mapped) {
      const x = xOf(m.alignment_position);
      ctx.fillStyle = "rgba(148, 163, 184, 0.22)";
      ctx.fillRect(x - pw / L / 2, pad.t, Math.max(2, pw / L), ph);
    }
  }

  // Selected pair markers
  for (const selPos of state.selectedPair || []) {
    const sx = xOf(selPos);
    ctx.strokeStyle = COLORS.query;
    ctx.lineWidth = 1.4;
    ctx.beginPath();
    ctx.moveTo(sx, pad.t);
    ctx.lineTo(sx, pad.t + ph);
    ctx.stroke();
  }

  // Consecutive distances d(i, i+1)
  ctx.beginPath();
  ctx.strokeStyle = COLORS.shared;
  ctx.lineWidth = 1.6;
  let started = false;
  for (const c of s3.consecutive || []) {
    if (c.distance == null) {
      started = false;
      continue;
    }
    const x = xOf(c.pos1);
    const y = yOf(c.distance);
    if (!started) {
      ctx.moveTo(x, y);
      started = true;
    } else {
      ctx.lineTo(x, y);
    }
  }
  ctx.stroke();

  canvas.onclick = (evt) => {
    const r = canvas.getBoundingClientRect();
    const col = Math.round(((evt.clientX - r.left - pad.l) / pw) * L + 0.5);
    if (col >= 1 && col <= L) {
      if (evt.shiftKey) selectResiduePair(col, state.selectedPair[1]);
      else if (col !== state.selectedPair[0]) selectResiduePair(state.selectedPair[0], col);
    }
  };
}

// ============================================================================
// SECTION 4 & 5: FINAL CONTACT & DISTANCE BENCHMARK EVALUATION
// ============================================================================
function setEvalCurveMode(mode) {
  state.evalCurveMode = mode;
  drawEvalCurves();
}

function setEvalScatterMode(mode) {
  state.evalScatterMode = mode;
  const sel = document.getElementById("evalScatterModeSelect");
  if (sel && sel.value !== mode) sel.value = mode;
  drawEvalScatter();
}

function setContactMapMode(mode) {
  state.contactMapMode = mode;
  const sel = document.getElementById("contactMapModeSelect");
  if (sel && sel.value !== mode) sel.value = mode;
  drawContactMap();
}

function setTopPairsDistFilter(val) {
  state.topPairsDistFilter = val;
  const sel = document.getElementById("topPairsDistFilter");
  if (sel && sel.value !== val) sel.value = val;
  renderTopPairsTable();
}

function setTopPairsMinScoreFilter(val) {
  state.topPairsMinScore = Number(val) || 0;
  const sel = document.getElementById("topPairsMinScoreFilter");
  if (sel && Number(sel.value) !== state.topPairsMinScore) sel.value = String(val);
  renderTopPairsTable();
}

function focusAgreementAudit(sortMode, distFilter = "noncontact_gt8", minScore = 0) {
  state.topPairsSortMode = sortMode;
  state.topPairsDistFilter = distFilter;
  state.topPairsMinScore = Number(minScore) || 0;
  const selSort = document.getElementById("topPairsTableRunSelect");
  const selDist = document.getElementById("topPairsDistFilter");
  const selScore = document.getElementById("topPairsMinScoreFilter");
  if (selSort) selSort.value = sortMode;
  if (selDist) selDist.value = distFilter;
  if (selScore) selScore.value = String(minScore);
  renderTopPairsTable();
  const wrap = document.getElementById("topPairsTableWrap");
  if (wrap) wrap.scrollIntoView({ behavior: "smooth", block: "nearest" });
}

function renderAgreementBar() {
  const ev = state.stages25Data?.stage4_5_eval;
  const bar = document.getElementById("sec4AgreementBar");
  if (!bar) return;
  if (!ev || !ev.available || !ev.agreement) {
    bar.innerHTML = "";
    return;
  }

  const agPaper = ev.agreement.our_vs_paper;
  const agAB = ev.agreement.run_a_vs_run_b;
  const cards = [];

  if (agPaper?.available) {
    const l5 = agPaper.top_L5 || {};
    const l1 = agPaper.top_L || {};
    const spRaw = agPaper.spearman_noncontact ?? 0;
    const spReg = agPaper.spearman_noncontact_reg ?? 0;
    const twRaw = agPaper.top_weighted_nc_raw ?? 0;
    const twReg = agPaper.top_weighted_nc_reg ?? 0;
    const fpL1Raw = agPaper.nc_top_L_raw_shared ?? l1.shared_noncontact ?? 0;
    const fpL1Reg = agPaper.nc_top_L_reg_shared ?? 0;
    const feRaw = agPaper.nc_top_L_fold_raw ?? 0;
    const feReg = agPaper.nc_top_L_fold_reg ?? 0;
    cards.push(`
      <div class="kpi-card" style="grid-column: span 3; border-color:rgba(250, 204, 21, 0.45); background:rgba(250, 204, 21, 0.04);">
        <div style="display:flex;justify-content:space-between;align-items:center;gap:8px;flex-wrap:wrap;">
          <div class="kpi-label" style="color:var(--gold);font-weight:700;">🤝 Agreement: Our PHACE (Run B) ↔ Paper PHACE</div>
          <div style="display:flex;gap:4px;flex-wrap:wrap;">
            <button class="btn" style="padding:2px 7px;font-size:10px;color:#38bdf8;border-color:rgba(56,189,248,0.55);" onclick="focusAgreementAudit('agree_our_paper_reg', 'noncontact_16', 0);" title="Audit non-contact pairs shared after APC (hubness) + 3D distance + |i-j| continuous reshaping">🧪 Audit Regulated FPs</button>
            <button class="btn" style="padding:2px 7px;font-size:10px;color:var(--rose);border-color:rgba(244,63,94,0.45);" onclick="setEvalScatterMode('score_b_vs_paper_noncontact');setContactMapMode('agree_our_paper');" title="Plot Our PHACE vs Paper PHACE focusing on non-contacts (>8Å)">📊 Non-Contact Scatter</button>
            <button class="btn" style="padding:2px 7px;font-size:10px;color:var(--gold);border-color:rgba(250,204,21,0.45);" onclick="focusAgreementAudit('agree_our_paper_high', 'noncontact_gt8', 0.15);" title="Filter Audit Table to raw high-score agreed non-contacts">📋 Raw Non-Contacts</button>
            <button class="btn" style="padding:2px 7px;font-size:10px;color:var(--green);border-color:rgba(34,197,94,0.45);" onclick="switch3dToAgree('diff_our_paper_phace', true);" title="Inspect shared non-contacts in 3D">🧬 3D Shared</button>
          </div>
        </div>
        <div class="kpi-value" style="font-size:13px;margin-top:4px;">
          ≥16Å Spearman ρ: <b>${spRaw.toFixed(3)}</b> (raw) → <b style="color:#38bdf8;">${spReg.toFixed(3)}</b> (regulated) &nbsp;|&nbsp;
          Top-Weighted ρ<sub>top</sub>: <b>${twRaw.toFixed(3)}</b> → <b style="color:#38bdf8;">${twReg.toFixed(3)}</b> (regulated)
        </div>
        <div class="kpi-sub" style="margin-top:3px;">
          ≥16Å Shared Top-L FPs (k=${l1.k}): Raw <b>${fpL1Raw}</b> (${feRaw}×) → Regulated (APC+d+|i-j|): <b style="color:#38bdf8;">${fpL1Reg} (${feReg}× enrichment)</b>
          &bull; All-pair Top-L/5 shared: <b>${l5.shared_total}/${l5.k}</b> (≤8Å TP: <b style="color:var(--green);">${l1.shared_tp}</b>)
        </div>
      </div>
    `);
  }

  if (agAB?.available) {
    const l5 = agAB.top_L5 || {};
    const l1 = agAB.top_L || {};
    const sameRun = state.runAId === state.runBId;
    const spRaw = agAB.spearman_noncontact ?? 0;
    const spReg = agAB.spearman_noncontact_reg ?? 0;
    const twRaw = agAB.top_weighted_nc_raw ?? 0;
    const twReg = agAB.top_weighted_nc_reg ?? 0;
    const fpL1Raw = agAB.nc_top_L_raw_shared ?? l1.shared_noncontact ?? 0;
    const fpL1Reg = agAB.nc_top_L_reg_shared ?? 0;
    const feRaw = agAB.nc_top_L_fold_raw ?? 0;
    const feReg = agAB.nc_top_L_fold_reg ?? 0;
    cards.push(`
      <div class="kpi-card" style="grid-column: span 3; border-color:rgba(56, 189, 248, 0.45); background:rgba(56, 189, 248, 0.04);">
        <div style="display:flex;justify-content:space-between;align-items:center;gap:8px;flex-wrap:wrap;">
          <div class="kpi-label" style="color:var(--cyan);font-weight:700;">🤝 Agreement: Run A (${state.runAId}) ↔ Run B (${state.runBId})${sameRun ? " [Identical Run]" : ""}</div>
          <div style="display:flex;gap:4px;flex-wrap:wrap;">
            <button class="btn" style="padding:2px 7px;font-size:10px;color:#38bdf8;border-color:rgba(56,189,248,0.55);" onclick="focusAgreementAudit('agree_ab_reg', 'noncontact_16', 0);" title="Audit non-contact pairs shared between Run A and Run B after APC + d + |i-j| continuous reshaping">🧪 Audit Regulated FPs</button>
            <button class="btn" style="padding:2px 7px;font-size:10px;color:var(--rose);border-color:rgba(244,63,94,0.45);" onclick="setEvalScatterMode('score_a_vs_b_noncontact');setContactMapMode('agree_ab');" title="Plot Run A vs Run B focusing on non-contacts (>8Å)">📊 Non-Contact Scatter</button>
            <button class="btn" style="padding:2px 7px;font-size:10px;color:var(--cyan);border-color:rgba(56,189,248,0.45);" onclick="focusAgreementAudit('agree_ab_high', 'noncontact_gt8', 0.15);" title="Filter Audit Table to raw high-score Run A & B non-contacts">📋 Raw Non-Contacts</button>
            <button class="btn" style="padding:2px 7px;font-size:10px;color:var(--green);border-color:rgba(34,197,94,0.45);" onclick="switch3dToAgree('diff_ab', true);" title="Inspect shared Run A & B non-contacts in 3D">🧬 3D Shared</button>
          </div>
        </div>
        <div class="kpi-value" style="font-size:13px;margin-top:4px;">
          ≥16Å Spearman ρ: <b>${spRaw.toFixed(3)}</b> (raw) → <b style="color:#38bdf8;">${spReg.toFixed(3)}</b> (regulated) &nbsp;|&nbsp;
          Top-Weighted ρ<sub>top</sub>: <b>${twRaw.toFixed(3)}</b> → <b style="color:#38bdf8;">${twReg.toFixed(3)}</b> (regulated)
        </div>
        <div class="kpi-sub" style="margin-top:3px;">
          ≥16Å Shared Top-L FPs (k=${l1.k}): Raw <b>${fpL1Raw}</b> (${feRaw}×) → Regulated (APC+d+|i-j|): <b style="color:#38bdf8;">${fpL1Reg} (${feReg}× enrichment)</b>
          &bull; All-pair Top-L/5 shared: <b>${l5.shared_total}/${l5.k}</b> (≤8Å TP: <b style="color:var(--green);">${l1.shared_tp}</b>)
        </div>
      </div>
    `);
  }

  bar.innerHTML = cards.join("");
}

function renderStage4_5Eval() {
  const ev = state.stages25Data?.stage4_5_eval;
  const kpiEl = document.getElementById("sec4EvalKpis");
  if (!ev || !ev.available) {
    kpiEl.innerHTML = `<div class="kpi-card"><div class="kpi-label">Stage 4 &amp; 5 Evaluation</div><div class="kpi-value">Compute Stage 2 PHACE above to unlock 3D Contact Benchmark Evaluation</div></div>`;
    const bar = document.getElementById("sec4AgreementBar");
    if (bar) bar.innerHTML = "";
    return;
  }

  const ea = ev.eval_a;
  const eb = ev.eval_b;
  const es = ev.eval_seq_sep || ev.benchmarks?.seq_sep?.summary || {};
  const dAuc = eb.roc_auc_excl - ea.roc_auc_excl;
  const dP8 = eb.top_L5.p8 - ea.top_L5.p8;
  const seqAuc = es.roc_auc_excl !== undefined ? es.roc_auc_excl.toFixed(3) : "—";
  const spB = eb.spearman_seq_sep !== undefined ? eb.spearman_seq_sep.toFixed(3) : "—";
  const isPendingB = Boolean(ev.is_candidate_pending || !ev.available_b);
  const pendingBanner = isPendingB ? `
    <div class="kpi-card" style="grid-column: 1 / -1; display:flex; align-items:center; justify-content:space-between; background:rgba(56,189,248,0.08); border-color:var(--blue);">
      <div>
        <div class="kpi-label" style="color:var(--blue); font-weight:700;">✨ Candidate B Contact Benchmark Pending Execution</div>
        <div class="kpi-sub">Showing Run A baseline contact evaluation below. Compute Stage 2 PHACE to benchmark Candidate B.</div>
      </div>
    </div>
  ` : "";

  kpiEl.innerHTML = `
    ${pendingBanner}
    <div class="kpi-card">
      <div class="kpi-label">ROC-AUC (≤8Å vs ≥16Å)</div>
      <div class="kpi-value">${ea.roc_auc_excl.toFixed(3)} → <span style="color:${dAuc >= 0 ? "var(--green)" : "var(--rose)"};">${eb.roc_auc_excl.toFixed(3)}</span></div>
      <div class="kpi-sub">Δ AUC = ${dAuc >= 0 ? "+" : ""}${dAuc.toFixed(4)} (${ea.evaluated_pairs_excl} pairs)</div>
    </div>
    <div class="kpi-card">
      <div class="kpi-label">Average Precision (AUPR)</div>
      <div class="kpi-value">${ea.aupr_excl.toFixed(3)} → ${eb.aupr_excl.toFixed(3)}</div>
      <div class="kpi-sub">Class Prior Baseline: ${(ea.prior_excl_pct / 100).toFixed(3)} (${ea.prior_excl_pct}%)</div>
    </div>
    <div class="kpi-card">
      <div class="kpi-label">Top-L/5 Precision (≤8.0 Å)</div>
      <div class="kpi-value">${ea.top_L5.p8.toFixed(1)}% → <span style="color:${dP8 >= 0 ? "var(--green)" : "var(--rose)"};">${eb.top_L5.p8.toFixed(1)}%</span></div>
      <div class="kpi-sub">k = ${ev.k_L5} pairs | &lt;12Å: ${ea.top_L5.p12.toFixed(1)}% → ${eb.top_L5.p12.toFixed(1)}%</div>
    </div>
    <div class="kpi-card">
      <div class="kpi-label">Top-L/5 Median 3D Distance</div>
      <div class="kpi-value">${ea.top_L5.med_dist.toFixed(2)} Å → ${eb.top_L5.med_dist.toFixed(2)} Å</div>
      <div class="kpi-sub">Dummy Background Median: ${ea.background_median_dist.toFixed(2)} Å</div>
    </div>
    <div class="kpi-card" style="border-color:rgba(245, 158, 11, 0.4);">
      <div class="kpi-label" style="color:#fbbf24;">Seq-Sep Baseline (-|i-j|)</div>
      <div class="kpi-value" style="color:#fbbf24;">AUC: ${seqAuc}</div>
      <div class="kpi-sub">Spearman ρ (Run B vs |i-j|): <b>${spB}</b></div>
    </div>
    <div class="kpi-card">
      <div class="kpi-label">Score vs Distance Corr (r)</div>
      <div class="kpi-value">${ea.score_distance_corr.toFixed(3)} → ${eb.score_distance_corr.toFixed(3)}</div>
      <div class="kpi-sub">More negative = stronger contact enrichment</div>
    </div>
  `;

  renderAgreementBar();
  drawEvalCurves();
  drawContactMap();
  drawEvalScatter();
  renderEvalComparisonTable();
  renderTopPairsTable();
}

function drawEvalCurves() {
  const ev = state.stages25Data?.stage4_5_eval;
  const canvas = document.getElementById("evalCurveCanvas");
  if (!ev || !ev.available || !canvas) return;

  const ea = ev.eval_a;
  const eb = ev.eval_b;
  const es = ev.eval_seq_sep || ev.benchmarks?.seq_sep?.summary || {};
  const dpr = window.devicePixelRatio || 1;
  const rect = canvas.getBoundingClientRect();
  const W = Math.max(320, rect.width || 420);
  const H = 310;
  canvas.width = W * dpr;
  canvas.height = H * dpr;
  canvas.style.height = `${H}px`;

  const titleEl = document.getElementById("evalCurveTitle");
  if (titleEl) {
    if (state.evalCurveMode === "prec") {
      titleEl.innerHTML = `Precision @ Top-K (≤8.0 Å) — <span style="color:${COLORS.added}">Run B</span> vs <span style="color:${COLORS.shared}">Run A</span> vs <span style="color:#f59e0b">Seq-Sep (Amber)</span> vs Prior`;
    } else if (state.evalCurveMode === "roc_excl") {
      titleEl.innerHTML = `Strict ROC Curve (≤8Å vs ≥16Å) — <span style="color:${COLORS.added}">Run B</span> vs <span style="color:${COLORS.shared}">Run A</span> vs <span style="color:#f59e0b">Seq-Sep (Amber)</span>`;
    } else {
      titleEl.innerHTML = `All-Pairs ROC Curve (≤8Å vs &gt;8Å) — <span style="color:${COLORS.added}">Run B</span> vs <span style="color:${COLORS.shared}">Run A</span> vs <span style="color:#f59e0b">Seq-Sep (Amber)</span>`;
    }
  }

  const ctx = canvas.getContext("2d");
  ctx.scale(dpr, dpr);
  ctx.clearRect(0, 0, W, H);

  const pad = { l: 44, r: 16, t: 18, b: 32 };
  const pw = W - pad.l - pad.r;
  const ph = H - pad.t - pad.b;

  ctx.strokeStyle = "rgba(148, 163, 184, 0.2)";
  ctx.strokeRect(pad.l, pad.t, pw, ph);

  if (state.evalCurveMode === "prec") {
    const ca = ea.prec_curve_8A || [];
    const cb = eb.prec_curve_8A || [];
    const cs = es.prec_curve_8A || [];
    const K = Math.max(1, ca.length, cs.length);
    const maxP = Math.max(25, ...ca, ...cb, ...cs);

    const xOf = (k) => pad.l + (k / K) * pw;
    const yOf = (p) => pad.t + ph - (p / maxP) * ph;

    // Class-prior baseline
    const yPrior = yOf(ea.prior_all_pct);
    ctx.strokeStyle = "rgba(148, 163, 184, 0.45)";
    ctx.setLineDash([4, 4]);
    ctx.beginPath();
    ctx.moveTo(pad.l, yPrior);
    ctx.lineTo(pad.l + pw, yPrior);
    ctx.stroke();

    // L/5 vertical marker
    const xL5 = xOf(ev.k_L5);
    ctx.strokeStyle = "rgba(250, 204, 21, 0.4)";
    ctx.beginPath();
    ctx.moveTo(xL5, pad.t);
    ctx.lineTo(xL5, pad.t + ph);
    ctx.stroke();
    ctx.setLineDash([]);

    const drawP = (arr, color, dash = []) => {
      if (!arr || arr.length === 0) return;
      ctx.beginPath();
      ctx.strokeStyle = color;
      ctx.lineWidth = 2;
      ctx.setLineDash(dash);
      for (let i = 0; i < arr.length; i++) {
        const x = xOf(i + 1);
        const y = yOf(arr[i]);
        if (i === 0) ctx.moveTo(x, y);
        else ctx.lineTo(x, y);
      }
      ctx.stroke();
      ctx.setLineDash([]);
    };

    // Draw Sequence Separation baseline precision curve in amber dashed
    drawP(cs, "#f59e0b", [5, 3]);
    drawP(ca, COLORS.shared);
    drawP(cb, COLORS.added);

    // Legend HUD (top-right)
    const legW = 152, legH = 68;
    const legX = pad.l + pw - legW - 6;
    const legY = pad.t + 8;
    ctx.fillStyle = "rgba(15, 23, 42, 0.88)";
    ctx.fillRect(legX, legY, legW, legH);
    ctx.strokeStyle = "rgba(148, 163, 184, 0.25)";
    ctx.strokeRect(legX, legY, legW, legH);

    ctx.font = "10px JetBrains Mono, monospace";
    ctx.fillStyle = COLORS.added;
    ctx.fillText(`● Run B (L/5): ${eb.top_L5?.p8?.toFixed(1) || 0}%`, legX + 8, legY + 14);
    ctx.fillStyle = COLORS.shared;
    ctx.fillText(`● Run A (L/5): ${ea.top_L5?.p8?.toFixed(1) || 0}%`, legX + 8, legY + 28);
    ctx.fillStyle = "#f59e0b";
    ctx.fillText(`╌╌ Seq-Sep:   ${es.top_L5?.p8 !== undefined ? es.top_L5.p8.toFixed(1) + '%' : '—'}`, legX + 8, legY + 42);
    ctx.fillStyle = "#94a3b8";
    ctx.fillText(`╌╌ Prior:     ${ea.prior_all_pct?.toFixed(1) || 0}%`, legX + 8, legY + 56);

    ctx.fillStyle = "#94a3b8";
    ctx.fillText(`Top-K Rank (1 .. ${K}, gold line = L/5 = ${ev.k_L5}) →`, pad.l + 20, H - 8);
  } else {
    const isExcl = state.evalCurveMode === "roc_excl";
    const ptsA = isExcl ? ea.roc_curve_excl : ea.roc_curve_all;
    const ptsB = isExcl ? eb.roc_curve_excl : eb.roc_curve_all;
    const ptsS = isExcl ? (es.roc_curve_excl || []) : (es.roc_curve_all || []);
    const aucA = isExcl ? ea.roc_auc_excl : ea.roc_auc_all;
    const aucB = isExcl ? eb.roc_auc_excl : eb.roc_auc_all;
    const aucS = isExcl ? (es.roc_auc_excl || 0) : (es.roc_auc_all || 0);

    // Random guess diagonal
    ctx.strokeStyle = "rgba(148, 163, 184, 0.35)";
    ctx.setLineDash([4, 4]);
    ctx.beginPath();
    ctx.moveTo(pad.l, pad.t + ph);
    ctx.lineTo(pad.l + pw, pad.t);
    ctx.stroke();
    ctx.setLineDash([]);

    const drawRoc = (pts, color, dash = []) => {
      if (!pts || pts.length === 0) return;
      ctx.beginPath();
      ctx.strokeStyle = color;
      ctx.lineWidth = 2;
      ctx.setLineDash(dash);
      for (let i = 0; i < pts.length; i++) {
        const x = pad.l + pts[i][0] * pw;
        const y = pad.t + ph - pts[i][1] * ph;
        if (i === 0) ctx.moveTo(x, y);
        else ctx.lineTo(x, y);
      }
      ctx.stroke();
      ctx.setLineDash([]);
    };

    // Draw Sequence Separation baseline ROC in amber dashed
    drawRoc(ptsS, "#f59e0b", [5, 3]);
    drawRoc(ptsA, COLORS.shared);
    drawRoc(ptsB, COLORS.added);

    // ROC Legend HUD (bottom-right)
    const legW = 152, legH = 68;
    const legX = pad.l + pw - legW - 6;
    const legY = pad.t + ph - legH - 8;
    ctx.fillStyle = "rgba(15, 23, 42, 0.88)";
    ctx.fillRect(legX, legY, legW, legH);
    ctx.strokeStyle = "rgba(148, 163, 184, 0.25)";
    ctx.strokeRect(legX, legY, legW, legH);

    ctx.font = "10px JetBrains Mono, monospace";
    ctx.fillStyle = COLORS.added;
    ctx.fillText(`● Run B AUC: ${aucB.toFixed(4)}`, legX + 8, legY + 14);
    ctx.fillStyle = COLORS.shared;
    ctx.fillText(`● Run A AUC: ${aucA.toFixed(4)}`, legX + 8, legY + 28);
    ctx.fillStyle = "#f59e0b";
    ctx.fillText(`╌╌ Seq-Sep:  ${aucS.toFixed(4)}`, legX + 8, legY + 42);
    ctx.fillStyle = "#94a3b8";
    ctx.fillText(`╌╌ Random:   0.5000`, legX + 8, legY + 56);

    ctx.fillStyle = "#94a3b8";
    ctx.font = "10px JetBrains Mono, monospace";
    ctx.fillText("False Positive Rate (FPR) →", pad.l + pw / 2 - 65, H - 8);
  }
}

function drawContactMap() {
  const ev = state.stages25Data?.stage4_5_eval;
  const canvas = document.getElementById("contactMapCanvas");
  if (!ev || !ev.available || !canvas) return;

  const L = state.stages25Data.query_length;
  const dpr = window.devicePixelRatio || 1;
  const rect = canvas.getBoundingClientRect();
  const W = Math.max(300, rect.width || 380);
  const H = 310;
  canvas.width = W * dpr;
  canvas.height = H * dpr;
  canvas.style.height = `${H}px`;

  const ctx = canvas.getContext("2d");
  ctx.scale(dpr, dpr);
  ctx.clearRect(0, 0, W, H);

  const size = Math.min(W, H) - 32;
  const x0 = (W - size) / 2;
  const y0 = 12;
  const xyOf = (p) => ((p - 0.5) / L) * size;

  ctx.strokeStyle = "rgba(148, 163, 184, 0.25)";
  ctx.strokeRect(x0, y0, size, size);

  // Diagonal
  ctx.beginPath();
  ctx.moveTo(x0, y0);
  ctx.lineTo(x0 + size, y0 + size);
  ctx.stroke();

  // True 3D contacts (<=8A, |i-j|>=6) in both triangles
  ctx.fillStyle = "rgba(148, 163, 184, 0.26)";
  for (const [p1, p2] of ev.true_contacts_8A || []) {
    const u = xyOf(p1);
    const v = xyOf(p2);
    ctx.fillRect(x0 + v - 1.5, y0 + u - 1.5, 3, 3);
    ctx.fillRect(x0 + u - 1.5, y0 + v - 1.5, 3, 3);
  }

  const clickPoints = [];
  const mode = state.contactMapMode || "run_ab";
  const cut = get3dActivePredictionCutoff(ev);
  const titleEl = document.getElementById("contactMapTitle");

  if (mode === "agree_our_paper" || mode === "agree_ab") {
    const preds1 = getActive3dPredictions("b");
    const preds2 = getActive3dPredictions(mode === "agree_our_paper" ? "paper_phace" : "a");
    const map1 = new Map(preds1.map((r) => [`${r.pos1}_${r.pos2}`, r]));
    const shared = preds2.filter((r) => map1.has(`${r.pos1}_${r.pos2}`));

    let shTP = 0, shNear = 0, shFP = 0;
    for (const r of shared) {
      const col = r.distance <= 8.0 ? "#22c55e" : (r.distance < 16.0 ? "#facc15" : "#f43f5e");
      if (r.distance <= 8.0) shTP++;
      else if (r.distance < 16.0) shNear++;
      else shFP++;
      const rad = shared.length > 80 ? 2.8 : 4.0;
      const cxU = x0 + xyOf(r.pos2);
      const cyU = y0 + xyOf(r.pos1);
      ctx.beginPath();
      ctx.arc(cxU, cyU, rad, 0, Math.PI * 2);
      ctx.fillStyle = col;
      ctx.fill();
      clickPoints.push({ cx: cxU, cy: cyU, r });

      const cxL = x0 + xyOf(r.pos1);
      const cyL = y0 + xyOf(r.pos2);
      ctx.beginPath();
      ctx.arc(cxL, cyL, rad, 0, Math.PI * 2);
      ctx.fillStyle = col;
      ctx.fill();
      clickPoints.push({ cx: cxL, cy: cyL, r });
    }
    if (titleEl) {
      const label = mode === "agree_our_paper" ? "Our PHACE ∩ Paper PHACE" : "Run A ∩ Run B";
      titleEl.innerHTML = `🤝 Shared (${label}, Top ${cut}): <b>${shared.length}</b> (<span style="color:#22c55e;">${shTP} TP</span>, <span style="color:#facc15;">${shNear} Near</span>, <span style="color:#f43f5e;">${shFP} ≥16Å FP</span>)`;
    }
  } else {
    const isOurPaper = mode === "our_paper";
    const predsUpper = getActive3dPredictions(isOurPaper ? "b" : "a");
    const predsLower = getActive3dPredictions(isOurPaper ? "paper_phace" : "b");

    // Upper-right (x = p2, y = p1)
    for (const r of predsUpper) {
      const cx = x0 + xyOf(r.pos2);
      const cy = y0 + xyOf(r.pos1);
      ctx.beginPath();
      ctx.arc(cx, cy, predsUpper.length > 80 ? 2.5 : 3.6, 0, Math.PI * 2);
      ctx.fillStyle = r.is_contact ? "#38bdf8" : "#f43f5e";
      ctx.fill();
      clickPoints.push({ cx, cy, r });
    }

    // Lower-left (x = p1, y = p2)
    for (const r of predsLower) {
      const cx = x0 + xyOf(r.pos1);
      const cy = y0 + xyOf(r.pos2);
      ctx.beginPath();
      ctx.arc(cx, cy, predsLower.length > 80 ? 2.5 : 3.6, 0, Math.PI * 2);
      ctx.fillStyle = r.is_contact ? "#22c55e" : "#f97316";
      ctx.fill();
      clickPoints.push({ cx, cy, r });
    }
    if (titleEl) {
      titleEl.textContent = isOurPaper
        ? `2D Split Contact Map (Upper=Our PHACE, Lower=Paper PHACE, Top ${cut})`
        : `2D Split Contact Map (Upper=Run A, Lower=Run B, Top ${cut})`;
    }
  }

  // Highlight selectedPair
  const [sp1, sp2] = state.selectedPair;
  ctx.strokeStyle = COLORS.query;
  ctx.lineWidth = 2;
  ctx.strokeRect(x0 + xyOf(sp2) - 5, y0 + xyOf(sp1) - 5, 10, 10);
  ctx.strokeRect(x0 + xyOf(sp1) - 5, y0 + xyOf(sp2) - 5, 10, 10);

  canvas.onmousemove = (evt) => {
    const rect2 = canvas.getBoundingClientRect();
    const mx = evt.clientX - rect2.left;
    const my = evt.clientY - rect2.top;
    for (const pt of clickPoints) {
      if ((pt.cx - mx) ** 2 + (pt.cy - my) ** 2 < 49) {
        const p = pt.r;
        const ppStr = p.score_paper_phace != null && p.score_paper_phace > -0.999
          ? `<div>Paper PHACE: Score <b>${p.score_paper_phace}</b> (Rank #${p.rank_paper_phace ?? "—"})</div>`
          : "";
        showTooltip(
          evt,
          `<div><strong>Pair (${p.pos1}, ${p.pos2}) — 3D Dist: ${p.distance} Å</strong></div>
           <div>Status: <b style="color:${p.is_contact ? "#22c55e" : "#f43f5e"};">${p.is_contact ? "TRUE CONTACT (≤8Å)" : "Non-Contact (>8Å)"}</b></div>
           <div>Run A: Score <b>${p.score_a ?? "—"}</b> (Rank #${p.rank_a ?? "—"})</div>
           <div>Run B (Our PHACE): Score <b>${p.score_b ?? p.score ?? "—"}</b> (Rank #${p.rank_b ?? p.rank ?? "—"})</div>
           ${ppStr}`
        );
        return;
      }
    }
    hideTooltip();
  };
  canvas.onmouseleave = hideTooltip;
  canvas.onclick = (evt) => {
    const rect2 = canvas.getBoundingClientRect();
    const mx = evt.clientX - rect2.left;
    const my = evt.clientY - rect2.top;
    for (const pt of clickPoints) {
      if ((pt.cx - mx) ** 2 + (pt.cy - my) ** 2 < 49) {
        selectResiduePair(pt.r.pos1, pt.r.pos2);
        return;
      }
    }
  };
}

function drawEvalScatter() {
  const ev = state.stages25Data?.stage4_5_eval;
  const canvas = document.getElementById("evalScatterCanvas");
  if (!ev || !ev.available || !canvas) return;

  const pts = ev.scatter_pairs || [];
  const dpr = window.devicePixelRatio || 1;
  const rect = canvas.getBoundingClientRect();
  const W = Math.max(300, rect.width || 360);
  const H = 310;
  canvas.width = W * dpr;
  canvas.height = H * dpr;
  canvas.style.height = `${H}px`;

  const ctx = canvas.getContext("2d");
  ctx.scale(dpr, dpr);
  ctx.clearRect(0, 0, W, H);

  const pad = { l: 42, r: 14, t: 16, b: 30 };
  const pw = W - pad.l - pad.r;
  const ph = H - pad.t - pad.b;

  ctx.strokeStyle = "rgba(148, 163, 184, 0.2)";
  ctx.strokeRect(pad.l, pad.t, pw, ph);

  const titleEl = document.getElementById("evalScatterTitle");
  const mode = state.evalScatterMode || "score_vs_dist";
  const spots = [];

  if (mode === "score_vs_dist") {
    if (titleEl) titleEl.textContent = "PHACE Score vs True 3D Cβ–Cβ Distance (Å)";
    const maxD = Math.max(25, ...pts.map((p) => p.distance));
    const xOf = (sc) => pad.l + ((Math.max(-0.2, Math.min(1.0, sc)) + 0.2) / 1.2) * pw;
    const yOf = (d) => pad.t + ph - (Math.min(maxD, d) / maxD) * ph;

    // 8A and 16A horizontal cutoffs
    ctx.setLineDash([4, 4]);
    ctx.strokeStyle = "rgba(34, 197, 94, 0.5)";
    ctx.beginPath();
    ctx.moveTo(pad.l, yOf(8.0));
    ctx.lineTo(pad.l + pw, yOf(8.0));
    ctx.stroke();
    ctx.strokeStyle = "rgba(148, 163, 184, 0.35)";
    ctx.beginPath();
    ctx.moveTo(pad.l, yOf(16.0));
    ctx.lineTo(pad.l + pw, yOf(16.0));
    ctx.stroke();
    ctx.setLineDash([]);

    for (const p of pts) {
      if (p.score_b <= -0.99) continue;
      const cx = xOf(p.score_b);
      const cy = yOf(p.distance);
      const isSel = p.pos1 === state.selectedPair[0] && p.pos2 === state.selectedPair[1];
      ctx.beginPath();
      ctx.arc(cx, cy, isSel ? 5.5 : p.label === "contact" ? 3.2 : 2.0, 0, Math.PI * 2);
      ctx.fillStyle = isSel
        ? COLORS.query
        : p.label === "contact"
        ? "#22c55e"
        : p.label === "ambiguous"
        ? "rgba(56, 189, 248, 0.45)"
        : "rgba(100, 116, 139, 0.35)";
      ctx.fill();
      spots.push({ cx, cy, p });
    }
  } else {
    const isPaper = mode === "score_b_vs_paper" || mode === "score_b_vs_paper_noncontact";
    const nonContactFocus = mode === "score_b_vs_paper_noncontact" || mode === "score_a_vs_b_noncontact";
    const xLabel = isPaper ? "Our PHACE (Run B)" : `Run A (${state.runAId})`;
    const yLabel = isPaper ? "Paper PHACE (Published)" : `Run B (${state.runBId})`;

    if (titleEl) {
      titleEl.innerHTML = nonContactFocus
        ? `${xLabel} vs ${yLabel} — <span style="color:#f43f5e;">Non-Contacts (&gt;8Å) &amp; High-Score Agreement Focus</span>`
        : `${xLabel} vs ${yLabel} (All Pairs Colored by 3D Contact)`;
    }

    const xOf = (sc) => pad.l + ((Math.max(-0.2, Math.min(1.0, sc)) + 0.2) / 1.2) * pw;
    const yOf = (sc) => pad.t + ph - ((Math.max(-0.2, Math.min(1.0, sc)) + 0.2) / 1.2) * ph;

    // Highlight upper-right high-score agreement quadrant (>= 0.15 in both)
    const qx = xOf(0.15);
    const qy = yOf(0.15);
    ctx.fillStyle = "rgba(244, 63, 94, 0.06)";
    ctx.fillRect(qx, pad.t, pad.l + pw - qx, qy - pad.t);
    ctx.setLineDash([3, 3]);
    ctx.strokeStyle = "rgba(250, 204, 21, 0.35)";
    ctx.beginPath();
    ctx.moveTo(qx, pad.t);
    ctx.lineTo(qx, pad.t + ph);
    ctx.moveTo(pad.l, qy);
    ctx.lineTo(pad.l + pw, qy);
    ctx.stroke();

    // Diagonal y = x
    ctx.setLineDash([4, 4]);
    ctx.strokeStyle = "rgba(148, 163, 184, 0.35)";
    ctx.beginPath();
    ctx.moveTo(pad.l, pad.t + ph);
    ctx.lineTo(pad.l + pw, pad.t);
    ctx.stroke();
    ctx.setLineDash([]);

    // Draw contacts first when nonContactFocus so non-contacts sit cleanly on top
    const orderedPts = nonContactFocus
      ? [...pts].sort((a, b) => (a.label === "contact" ? -1 : 1) - (b.label === "contact" ? -1 : 1))
      : pts;

    let highAgreeNC = 0;
    let highAgreeGt8 = 0;
    let plotted = 0;

    for (const p of orderedPts) {
      const sx = isPaper ? p.score_b : p.score_a;
      const sy = isPaper ? p.score_paper_phace : p.score_b;
      if (sx == null || sy == null || sx <= -0.99 || sy <= -0.99) continue;
      plotted++;

      const isHighAgree = sx >= 0.15 && sy >= 0.15;
      if (isHighAgree && p.distance >= 16.0) highAgreeNC++;
      if (isHighAgree && p.distance > 8.0) highAgreeGt8++;

      const cx = xOf(sx);
      const cy = yOf(sy);
      const isSel = p.pos1 === state.selectedPair[0] && p.pos2 === state.selectedPair[1];

      let rad = 2.1;
      let fill = "rgba(100, 116, 139, 0.35)";
      if (isSel) {
        rad = 6.0;
        fill = COLORS.query;
      } else if (nonContactFocus) {
        if (p.label === "contact") {
          rad = 1.6;
          fill = "rgba(34, 197, 94, 0.14)";
        } else if (p.label === "ambiguous") {
          rad = isHighAgree ? 3.5 : 2.3;
          fill = isHighAgree ? "rgba(250, 204, 21, 0.92)" : "rgba(250, 204, 21, 0.55)";
        } else {
          rad = isHighAgree ? 4.0 : 2.2;
          fill = isHighAgree ? "rgba(244, 63, 94, 0.95)" : "rgba(244, 63, 94, 0.42)";
        }
      } else {
        if (p.label === "contact") {
          rad = 3.2;
          fill = "#22c55e";
        } else if (p.label === "ambiguous") {
          rad = isHighAgree ? 3.2 : 2.2;
          fill = isHighAgree ? "rgba(250, 204, 21, 0.90)" : "rgba(250, 204, 21, 0.40)";
        } else {
          rad = isHighAgree ? 3.6 : 2.0;
          fill = isHighAgree ? "rgba(244, 63, 94, 0.92)" : "rgba(148, 163, 184, 0.35)";
        }
      }

      ctx.beginPath();
      ctx.arc(cx, cy, rad, 0, Math.PI * 2);
      ctx.fillStyle = fill;
      ctx.fill();
      if (isSel || (isHighAgree && p.distance > 8.0)) {
        ctx.strokeStyle = isSel ? "#ffffff" : "rgba(255, 255, 255, 0.45)";
        ctx.lineWidth = isSel ? 1.5 : 0.7;
        ctx.stroke();
      }
      spots.push({ cx, cy, p });
    }

    // HUD summary on scatter
    const ag = isPaper ? ev.agreement?.our_vs_paper : ev.agreement?.run_a_vs_run_b;
    ctx.fillStyle = "rgba(15, 23, 42, 0.88)";
    ctx.fillRect(pad.l + 6, pad.t + 6, 198, 52);
    ctx.strokeStyle = "rgba(148, 163, 184, 0.25)";
    ctx.strokeRect(pad.l + 6, pad.t + 6, 198, 52);
    ctx.font = "10px JetBrains Mono, monospace";
    if (ag?.available) {
      ctx.fillStyle = "#e2e8f0";
      ctx.fillText(`r(all)=${ag.pearson_all.toFixed(3)} | r(≥16Å)=${ag.pearson_noncontact.toFixed(3)}`, pad.l + 12, pad.t + 20);
      ctx.fillStyle = "#f43f5e";
      ctx.fillText(`High≥0.15 ≥16Å: ${ag.high_score_shared_noncontact} (>8Å: ${ag.high_score_shared_gt8})`, pad.l + 12, pad.t + 34);
    } else if (plotted === 0) {
      ctx.fillStyle = "#facc15";
      ctx.fillText(`Paper PHACE not found for protein`, pad.l + 12, pad.t + 24);
    } else {
      ctx.fillStyle = "#f43f5e";
      ctx.fillText(`High≥0.15 ≥16Å: ${highAgreeNC} (>8Å: ${highAgreeGt8})`, pad.l + 12, pad.t + 24);
    }
    ctx.fillStyle = "#94a3b8";
    ctx.fillText(`● ≥16Å  ● 8-16Å  ● ≤8Å  (box ≥0.15)`, pad.l + 12, pad.t + 48);

    ctx.fillStyle = "#94a3b8";
    ctx.font = "10px JetBrains Mono, monospace";
    ctx.fillText(`${xLabel} →`, pad.l + pw / 2 - 48, H - 8);
  }

  canvas.onmousemove = (evt) => {
    const r = canvas.getBoundingClientRect();
    const mx = evt.clientX - r.left;
    const my = evt.clientY - r.top;
    for (let i = spots.length - 1; i >= 0; i--) {
      const sp = spots[i];
      if ((sp.cx - mx) ** 2 + (sp.cy - my) ** 2 < 49) {
        const p = sp.p;
        const ppStr = p.score_paper_phace != null && p.score_paper_phace > -0.999
          ? `<div>Paper PHACE: <b>${p.score_paper_phace}</b> (Rank #${p.rank_paper_phace ?? "—"})</div>`
          : "";
        showTooltip(
          evt,
          `<div><strong>Pair (${p.pos1}, ${p.pos2}) — 3D Dist: ${p.distance} Å (${p.label})</strong></div>
           <div>Run A Score: <b>${p.score_a}</b> (Rank #${p.rank_a})</div>
           <div>Our PHACE (Run B): <b>${p.score_b}</b> (Rank #${p.rank_b})</div>
           ${ppStr}`
        );
        return;
      }
    }
    hideTooltip();
  };
  canvas.onmouseleave = hideTooltip;
  canvas.onclick = (evt) => {
    const r = canvas.getBoundingClientRect();
    const mx = evt.clientX - r.left;
    const my = evt.clientY - r.top;
    for (let i = spots.length - 1; i >= 0; i--) {
      const sp = spots[i];
      if ((sp.cx - mx) ** 2 + (sp.cy - my) ** 2 < 49) {
        selectResiduePair(sp.p.pos1, sp.p.pos2);
        return;
      }
    }
  };
}

function renderEvalComparisonTable() {
  const ev = state.stages25Data?.stage4_5_eval;
  const wrap = document.getElementById("evalComparisonTableWrap");
  if (!ev || !ev.available || !wrap) return;
  const ea = ev.eval_a;
  const eb = ev.eval_b;
  const bm = ev.benchmarks || {};

  const methods = [
    {
      key: "baseline_prior",
      name: "Class-Prior Baseline (Dummy)",
      tag: "Random Expected Prior",
      color: "var(--muted)",
      top_L10: `${ea.prior_all_pct}%`,
      top_L5: `${ea.prior_all_pct}%`,
      top_L5_12: `—`,
      top_L: `${ea.prior_all_pct}%`,
      med_dist: `${ea.background_median_dist.toFixed(1)} Å`,
      auc: "0.5000",
      spearman_seq: "—",
      diff_mode: null,
    },
    {
      key: "top_b",
      name: `Our PHACE (Run B / ${state.runBId})`,
      tag: "Current Pipeline (Tree + ASR)",
      color: "var(--green)",
      top_L10: `${eb.top_L10.p8.toFixed(1)}%`,
      top_L5: `${eb.top_L5.p8.toFixed(1)}%`,
      top_L5_12: `${eb.top_L5.p12.toFixed(1)}%`,
      top_L: `${eb.top_L.p8.toFixed(1)}%`,
      med_dist: `${eb.top_L5.med_dist.toFixed(1)} Å`,
      auc: eb.roc_auc_excl.toFixed(4),
      spearman_seq: eb.spearman_seq_sep !== undefined ? eb.spearman_seq_sep.toFixed(4) : "—",
      diff_mode: null,
    },
    {
      key: "top_a",
      name: `Our PHACE (Run A / ${state.runAId})`,
      tag: "Baseline Pipeline",
      color: "var(--blue)",
      top_L10: `${ea.top_L10.p8.toFixed(1)}%`,
      top_L5: `${ea.top_L5.p8.toFixed(1)}%`,
      top_L5_12: `${ea.top_L5.p12.toFixed(1)}%`,
      top_L: `${ea.top_L.p8.toFixed(1)}%`,
      med_dist: `${ea.top_L5.med_dist.toFixed(1)} Å`,
      auc: ea.roc_auc_excl.toFixed(4),
      spearman_seq: ea.spearman_seq_sep !== undefined ? ea.spearman_seq_sep.toFixed(4) : "—",
      diff_mode: "diff_ab",
    },
  ];

  if (bm.seq_sep?.available || ev.eval_seq_sep) {
    const s = bm.seq_sep?.summary || ev.eval_seq_sep;
    methods.push({
      key: "seq_sep",
      name: "Sequence Separation Baseline (-|i-j|)",
      tag: "Proximity Baseline (1D distance without phylogeny)",
      color: "#f59e0b",
      top_L10: `${s.top_L10?.p8 !== undefined ? s.top_L10.p8.toFixed(1) : 0}%`,
      top_L5: `${s.top_L5?.p8 !== undefined ? s.top_L5.p8.toFixed(1) : 0}%`,
      top_L5_12: `${s.top_L5?.p12 !== undefined ? s.top_L5.p12.toFixed(1) : 0}%`,
      top_L: `${s.top_L?.p8 !== undefined ? s.top_L.p8.toFixed(1) : 0}%`,
      med_dist: `${s.top_L5?.med_dist !== undefined ? s.top_L5.med_dist.toFixed(1) : 0} Å`,
      auc: s.roc_auc_excl !== undefined ? s.roc_auc_excl.toFixed(4) : "—",
      spearman_seq: "-1.0000",
      diff_mode: "diff_our_phace_seq_sep",
    });
  }

  if (bm.paper_phace?.available) {
    const s = bm.paper_phace.summary;
    methods.push({
      key: "paper_phace",
      name: "Paper PHACE (Published)",
      tag: "Paper Published Benchmark",
      color: "var(--gold)",
      top_L10: `${s.top_L10.p8.toFixed(1)}%`,
      top_L5: `${s.top_L5.p8.toFixed(1)}%`,
      top_L5_12: `${s.top_L5.p12.toFixed(1)}%`,
      top_L: `${s.top_L.p8.toFixed(1)}%`,
      med_dist: `${s.top_L5.med_dist.toFixed(1)} Å`,
      auc: s.roc_auc_excl.toFixed(4),
      spearman_seq: s.spearman_seq_sep !== undefined ? s.spearman_seq_sep.toFixed(4) : "—",
      diff_mode: "diff_our_paper_phace",
    });
  }

  if (bm.our_dca?.available) {
    const s = bm.our_dca.summary;
    methods.push({
      key: "our_dca",
      name: bm.our_dca.name || "Our DCA (GaussDCA)",
      tag: "Direct Coupling (Woodbury on our MSA)",
      color: "var(--cyan)",
      top_L10: `${s.top_L10.p8.toFixed(1)}%`,
      top_L5: `${s.top_L5.p8.toFixed(1)}%`,
      top_L5_12: `${s.top_L5.p12.toFixed(1)}%`,
      top_L: `${s.top_L.p8.toFixed(1)}%`,
      med_dist: `${s.top_L5.med_dist.toFixed(1)} Å`,
      auc: s.roc_auc_excl.toFixed(4),
      spearman_seq: s.spearman_seq_sep !== undefined ? s.spearman_seq_sep.toFixed(4) : "—",
      diff_mode: "diff_our_phace_our_dca",
    });
  }

  if (bm.paper_gauss_dca?.available) {
    const s = bm.paper_gauss_dca.summary;
    methods.push({
      key: "paper_gauss_dca",
      name: "Paper GaussDCA (Published)",
      tag: "Paper Published GaussDCA",
      color: "#a855f7",
      top_L10: `${s.top_L10.p8.toFixed(1)}%`,
      top_L5: `${s.top_L5.p8.toFixed(1)}%`,
      top_L5_12: `${s.top_L5.p12.toFixed(1)}%`,
      top_L: `${s.top_L.p8.toFixed(1)}%`,
      med_dist: `${s.top_L5.med_dist.toFixed(1)} Å`,
      auc: s.roc_auc_excl.toFixed(4),
      spearman_seq: s.spearman_seq_sep !== undefined ? s.spearman_seq_sep.toFixed(4) : "—",
      diff_mode: "diff_our_phace_paper_dca",
    });
  }

  if (bm.paper_dca?.available) {
    const s = bm.paper_dca.summary;
    methods.push({
      key: "paper_dca",
      name: "Paper plmDCA (Published)",
      tag: "Paper Published Pseudo-Likelihood DCA",
      color: "#ec4899",
      top_L10: `${s.top_L10.p8.toFixed(1)}%`,
      top_L5: `${s.top_L5.p8.toFixed(1)}%`,
      top_L5_12: `${s.top_L5.p12.toFixed(1)}%`,
      top_L: `${s.top_L.p8.toFixed(1)}%`,
      med_dist: `${s.top_L5.med_dist.toFixed(1)} Å`,
      auc: s.roc_auc_excl.toFixed(4),
      spearman_seq: s.spearman_seq_sep !== undefined ? s.spearman_seq_sep.toFixed(4) : "—",
      diff_mode: "diff_our_phace_paper_plmdca",
    });
  }

  wrap.innerHTML = `
    <table class="sim-table">
      <thead>
        <tr>
          <th>Method</th>
          <th>Top-L/10 (≤8Å)</th>
          <th>Top-L/5 (≤8Å)</th>
          <th>Top-L/5 (&lt;12Å)</th>
          <th>Top-L (≤8Å)</th>
          <th>Med Dist</th>
          <th>Strict AUC</th>
          <th title="Spearman rank correlation of method score vs sequence separation |pos1 - pos2|. Negative values indicate preference for sequence-local pairs; values closer to 0 indicate independence from linear sequence separation.">Spearman ρ vs |i-j|</th>
          <th>3D Actions</th>
        </tr>
      </thead>
      <tbody>
        ${methods
          .map(
            (m) => `
          <tr style="${m.key === 'seq_sep' ? 'background:rgba(245, 158, 11, 0.05);' : ''}">
            <td>
              <strong style="color:${m.color};">${m.name}</strong>
              <div style="font-size:10px;color:var(--muted);">${m.tag}</div>
            </td>
            <td>${m.top_L10}</td>
            <td><b>${m.top_L5}</b></td>
            <td>${m.top_L5_12}</td>
            <td>${m.top_L}</td>
            <td>${m.med_dist}</td>
            <td><b>${m.auc}</b></td>
            <td style="font-family:monospace;font-weight:700;color:${m.key === 'seq_sep' ? '#f59e0b' : (m.spearman_seq === '—' ? 'var(--muted)' : (Number(m.spearman_seq) < -0.6 ? 'var(--rose)' : (Number(m.spearman_seq) < -0.35 ? 'var(--gold)' : 'var(--cyan)')))};">
              ${m.spearman_seq}
            </td>
            <td>
              ${
                m.key !== "baseline_prior"
                  ? `<div style="display:flex;gap:4px;flex-wrap:wrap;">
                       <button class="btn" style="padding:1px 6px;font-size:10px;" onclick="switch3dToMethod('${m.key}')" title="Inspect this method's predictions in 3D viewer">3D View</button>
                       ${
                         m.diff_mode
                           ? `<button class="btn" style="padding:1px 6px;font-size:10px;color:var(--gold);" onclick="switch3dToMethod('${m.diff_mode}')" title="Overlay disagreement with Our PHACE in 3D">⚡ Diff</button>`
                           : ""
                       }
                       ${
                         m.key === "paper_phace" || m.key === "top_a"
                           ? `<button class="btn" style="padding:1px 6px;font-size:10px;color:var(--green);" onclick="switch3dToAgree('${m.diff_mode}', false)" title="Show ONLY agreed predictions in 3D">🤝 Agree</button>`
                           : ""
                       }
                     </div>`
                  : `<span style="color:var(--muted);font-size:10px;">Baseline</span>`
              }
            </td>
          </tr>
        `
          )
          .join("")}
      </tbody>
    </table>
  `;
}

function setTopPairsTableRun(mode) {
  state.topPairsSortMode = mode;
  renderTopPairsTable();
}

function renderTopPairsTable() {
  const ev = state.stages25Data?.stage4_5_eval;
  const wrap = document.getElementById("topPairsTableWrap");
  if (!ev || !ev.available || !wrap) return;

  const cut = get3dActivePredictionCutoff(ev);
  const qseq = state.stages25Data.query_sequence || "";
  const sortMode = state.topPairsSortMode || "b";
  const distFilter = state.topPairsDistFilter || "all";
  const minScore = Number(state.topPairsMinScore) || 0;

  let list = [];
  if (sortMode === "a") {
    list = ev.top_predictions_a || [];
  } else if (sortMode === "seq_sep") {
    list = ev.benchmarks?.seq_sep?.top_predictions || [];
  } else if (sortMode === "paper_phace") {
    list = ev.benchmarks?.paper_phace?.top_predictions || [];
  } else if (sortMode === "our_dca") {
    list = ev.benchmarks?.our_dca?.top_predictions || [];
  } else if (sortMode === "paper_gauss_dca") {
    list = ev.benchmarks?.paper_gauss_dca?.top_predictions || [];
  } else if (sortMode === "paper_dca") {
    list = ev.benchmarks?.paper_dca?.top_predictions || [];
  } else if (sortMode === "agree_our_paper") {
    const subB = (ev.top_predictions_b || []).slice(0, cut);
    const subP = (ev.benchmarks?.paper_phace?.top_predictions || []).slice(0, cut);
    const setP = new Set(subP.map((r) => `${r.pos1}_${r.pos2}`));
    list = subB.filter((r) => setP.has(`${r.pos1}_${r.pos2}`));
  } else if (sortMode === "agree_our_paper_high") {
    const shared = ev.agreement?.our_vs_paper?.shared_pairs || [];
    if (shared.length > 0) {
      list = shared;
    } else {
      const subB = ev.top_predictions_b || [];
      list = subB.filter((r) => r.score_paper_phace != null && r.score_paper_phace > -0.999);
    }
  } else if (sortMode === "agree_our_paper_reg") {
    list = ev.agreement?.our_vs_paper?.reg_shared_pairs || [];
  } else if (sortMode === "agree_ab") {
    const subB = (ev.top_predictions_b || []).slice(0, cut);
    const subA = (ev.top_predictions_a || []).slice(0, cut);
    const setA = new Set(subA.map((r) => `${r.pos1}_${r.pos2}`));
    list = subB.filter((r) => setA.has(`${r.pos1}_${r.pos2}`));
  } else if (sortMode === "agree_ab_high") {
    const shared = ev.agreement?.run_a_vs_run_b?.shared_pairs || [];
    list = shared.length > 0 ? shared : (ev.top_predictions_b || []);
  } else if (sortMode === "agree_ab_reg") {
    list = ev.agreement?.run_a_vs_run_b?.reg_shared_pairs || [];
  } else if (sortMode === "diff_our_phace_seq_sep") {
    const subB = (ev.top_predictions_b || []).slice(0, cut);
    const subS = (ev.benchmarks?.seq_sep?.top_predictions || []).slice(0, cut);
    const mapB = new Set(subB.map((r) => `${r.pos1}_${r.pos2}`));
    const mapS = new Set(subS.map((r) => `${r.pos1}_${r.pos2}`));
    list = [
      ...subB.filter((r) => !mapS.has(`${r.pos1}_${r.pos2}`)),
      ...subS.filter((r) => !mapB.has(`${r.pos1}_${r.pos2}`)),
    ];
  } else if (sortMode === "diff_paper_phace") {
    const subB = (ev.top_predictions_b || []).slice(0, cut);
    const subP = (ev.benchmarks?.paper_phace?.top_predictions || []).slice(0, cut);
    const mapB = new Set(subB.map((r) => `${r.pos1}_${r.pos2}`));
    const mapP = new Set(subP.map((r) => `${r.pos1}_${r.pos2}`));
    list = [
      ...subB.filter((r) => !mapP.has(`${r.pos1}_${r.pos2}`)),
      ...subP.filter((r) => !mapB.has(`${r.pos1}_${r.pos2}`)),
    ];
  } else if (sortMode === "diff_our_dca") {
    const subB = (ev.top_predictions_b || []).slice(0, cut);
    const subD = (ev.benchmarks?.our_dca?.top_predictions || []).slice(0, cut);
    const mapB = new Set(subB.map((r) => `${r.pos1}_${r.pos2}`));
    const mapD = new Set(subD.map((r) => `${r.pos1}_${r.pos2}`));
    list = [
      ...subB.filter((r) => !mapD.has(`${r.pos1}_${r.pos2}`)),
      ...subD.filter((r) => !mapB.has(`${r.pos1}_${r.pos2}`)),
    ];
  } else if (sortMode === "our_exclusive_tp") {
    const subB = ev.top_predictions_b || [];
    list = subB.filter((r) => r.is_contact && (r.rank_paper_phace == null || r.rank_paper_phace > cut));
  } else {
    list = ev.top_predictions_b || [];
  }

  // Apply 3D distance class filter
  if (distFilter === "noncontact_gt8") {
    list = list.filter((r) => r.distance > 8.0);
  } else if (distFilter === "noncontact_16") {
    list = list.filter((r) => r.distance >= 16.0);
  } else if (distFilter === "near") {
    list = list.filter((r) => r.distance > 8.0 && r.distance < 16.0);
  } else if (distFilter === "contact") {
    list = list.filter((r) => r.distance <= 8.0);
  }

  // Apply minimum score threshold (for agreement modes, both compared scores must meet threshold)
  if (minScore > 0) {
    list = list.filter((r) => {
      const scB = r.score_b ?? r.score ?? -1;
      const scA = r.score_a ?? -1;
      const scP = r.score_paper_phace ?? -1;
      if (sortMode === "agree_our_paper" || sortMode === "agree_our_paper_high") {
        return scB >= minScore && scP >= minScore;
      }
      if (sortMode === "agree_ab" || sortMode === "agree_ab_high") {
        return scA >= minScore && scB >= minScore;
      }
      if (sortMode === "a") return scA >= minScore;
      if (sortMode === "paper_phace") return scP >= minScore;
      if (sortMode === "our_dca") return (r.score_our_dca ?? r.score ?? -1) >= minScore;
      if (sortMode === "paper_gauss_dca") return (r.score_paper_gauss_dca ?? r.score ?? -1) >= minScore;
      if (sortMode === "paper_dca") return (r.score_paper_dca ?? r.score ?? -1) >= minScore;
      return (r.score ?? scB) >= minScore;
    });
  }

  const sliced = list.slice(0, Math.min(Math.max(cut, 40), 160));
  if (sliced.length === 0) {
    wrap.innerHTML = `<div style="padding:18px;text-align:center;color:var(--muted);font-size:12px;">No residue pairs match the selected comparison, distance, and score filters (Top Cut = ${cut}). Try increasing Top-K / lowering Min Score, or switching to "High-Score Agreements".</div>`;
    return;
  }

  const isABCompare = sortMode === "agree_ab" || sortMode === "agree_ab_high" || sortMode === "agree_ab_reg";

  wrap.innerHTML = `
    <table class="sim-table">
      <thead>
        <tr>
          <th>Residue Pair</th>
          <th>3D Dist</th>
          <th>Our PHACE (B)</th>
          <th>Run A</th>
          <th>Paper PHACE</th>
          <th>Our DCA</th>
          <th>Paper DCA</th>
          <th>Status / Verdict</th>
        </tr>
      </thead>
      <tbody>
        ${sliced
          .map((r) => {
            const aa1 = qseq[r.pos1 - 1] || "";
            const aa2 = qseq[r.pos2 - 1] || "";
            const rkB = r.rank_b ?? r.rank;
            const rkA = r.rank_a;
            const rkPP = r.rank_paper_phace;
            const rkOD = r.rank_our_dca;
            const rkPG = r.rank_paper_gauss_dca;

            const bothPaper = rkB != null && rkPP != null && rkB <= cut && rkPP <= cut;
            const bothAB = rkB != null && rkA != null && rkB <= cut && rkA <= cut;
            const bothAgree = isABCompare ? bothAB : bothPaper;

            let verdictPill = "";
            if (r.is_contact) {
              if (bothAgree) {
                verdictPill = `<span class="status-pill status-same" style="font-size:10px;">🤝 Shared TP (≤8Å)</span>`;
              } else if (!isABCompare && rkB <= cut && (rkPP == null || rkPP > cut)) {
                verdictPill = `<span class="status-pill status-added" style="font-size:10px;">🌟 Our TP Discovery</span>`;
              } else if (!isABCompare && rkPP <= cut && (rkB == null || rkB > cut)) {
                verdictPill = `<span class="status-pill" style="background:rgba(6,182,212,0.18);color:var(--cyan);border:1px solid var(--cyan);font-size:10px;">⚡ Paper TP Discovery</span>`;
              } else {
                verdictPill = `<span class="status-pill status-same" style="font-size:10px;">True Contact (≤8Å)</span>`;
              }
            } else if (r.distance < 16.0) {
              verdictPill = bothAgree || sortMode.startsWith("agree_")
                ? `<span class="status-pill" style="background:rgba(250,204,21,0.22);color:var(--gold);border:1px solid var(--gold);font-size:10px;">🤝 Shared Near (${r.distance.toFixed(1)}Å)</span>`
                : `<span class="status-pill" style="background:rgba(250,204,21,0.15);color:var(--gold);border:1px solid var(--gold);font-size:10px;">Near (${r.distance.toFixed(1)}Å)</span>`;
            } else if (r.z_reg_1 != null && r.z_reg_2 != null) {
              verdictPill = `<span class="status-pill" style="background:rgba(16,185,129,0.18);color:var(--emerald);border:1px solid var(--emerald);font-size:10px;" title="Confounder-regulated non-contact Z-scores (APC + d + |i-j|) and regulated NC ranks (#${r.rank_reg_1} / #${r.rank_reg_2})">🧪 Reg FP (Z=${r.z_reg_1.toFixed(1)}/${r.z_reg_2.toFixed(1)})</span>`;
            } else {
              verdictPill = bothAgree || sortMode.startsWith("agree_")
                ? `<span class="status-pill" style="background:rgba(244,63,94,0.22);color:#fb7185;border:1px solid var(--rose);font-size:10px;">🤝 Shared FP (≥16Å)</span>`
                : `<span class="status-pill status-dropped" style="font-size:10px;">FP (≥16Å)</span>`;
            }

            const fmtCell = (rk, sc) => {
              if (rk == null || rk >= 9999) return '<span style="color:var(--muted);">—</span>';
              return `<b>#${rk}</b> <span style="font-size:10px;color:var(--muted);">(${sc != null && sc > -0.999 ? Number(sc).toFixed(3) : "—"})</span>`;
            };

            return `
              <tr style="cursor:pointer;" onclick="selectResiduePair(${r.pos1}, ${r.pos2})" title="Click to inspect this pair in 3D & simulator">
                <td><strong>${aa1}${r.pos1}–${aa2}${r.pos2}</strong></td>
                <td><b>${r.distance.toFixed(2)} Å</b></td>
                <td>${fmtCell(rkB, r.score_b ?? r.score)}</td>
                <td>${fmtCell(rkA, r.score_a)}</td>
                <td>${fmtCell(rkPP, r.score_paper_phace)}</td>
                <td>${fmtCell(rkOD, r.score_our_dca)}</td>
                <td>${fmtCell(rkPG, r.score_paper_gauss_dca)}</td>
                <td>${verdictPill}</td>
              </tr>
            `;
          })
          .join("")}
      </tbody>
    </table>
  `;
}

window.addEventListener("DOMContentLoaded", initSimulator);
window.addEventListener("resize", () => {
  drawHitScatter();
  drawAlignmentTracks();
  drawMsaMinimap();
  drawMsaVirtualCanvas();
  drawTreesAndScatter();
  drawToleranceHeatmap();
  drawMsa1Track();
  drawBranchChangeTrack();
  drawWcccMatrix();
  drawStructure3D();
  drawMultimer3D();
  drawGeometryTrack();
  drawEvalCurves();
  drawContactMap();
  drawEvalScatter();
});
