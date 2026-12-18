// ============================================================================
// BioGlass Pipeline Studio — End-to-End Interactive PHACE Visualization Engine
// ============================================================================

let availableProteins = [];
let currentManifest = null;
let currentStepIndex = 0;

// Synchronized Entity Bus State
let selectedResidue = 1;      // 1..L alignment position
let selectedPair = null;      // { pos1, pos2, score, distance, type }
let selectedAtomName = null;  // e.g. "CA", "CB"

// 3Dmol Viewer State
let molViewer = null;
let pdbAtomsByResno = {};     // pdb_resno_str -> [ {serial, atom, resn, chain, resi, x, y, z, occ, b, elem} ]
let posToPdbResno = {};       // alignment_pos (int) -> pdb_resno (int/str)
let pdbResnoToPos = {};       // pdb_resno_str -> alignment_pos (int)
let viewer3DState = {
  style: 'cartoon',
  colorMode: 'spectrum',
  topKMode: 'L5',
  compareOverlay: false,       // Overlay Our DCA (Cyan) + Paper PHACE (Purple) + Shared (Gold)
  showTP: true,
  showNear: true,
  showFP: true,
  autoZoomOnSelect: false,
  // 3D Calculated Distance Layer State
  distanceMode: 'all',          // 'all' | 'active' | 'off'
  distanceThreshold: 10.0,      // Default calculated distance threshold (Å)
  distanceMinSep: 6,            // Min sequence separation: 6 (long-range) or 1 (all)
  showDistLabels: true,         // Show floating 3D distance labels (Å)
  drawerTab: 'distances',       // 'atoms' | 'distances'
  distFilterText: ''            // Search query in drawer distances table
};

// Interactive Canvas state caches
let searchScatterMode = 'status'; // 'status' | 'cap' | 'evalue' | 'bit_score' | 'source'
let searchTableTab = 'selected';  // 'selected' | 'intersection'
let searchTableSort = { col: 'bit_score', dir: 'desc' };
let searchFunnelTab = 'flow';
let searchIntersection = {
  preset: 'all',                  // 'all' | 'custom'
  showCustomBuilder: false,
  custom: {
    source: 'all',
    status: 'all',
    identity: 'all',
    coverage: 'all',
    bit_score: 'all',
    evalue: 'all'
  }
};
let selectedScatterTarget = null;
let treeColorMode = 'identity';   // 'identity' or 'source'
let treeZoom = 1.0;
let contactMapTopK = 'L5';
let coevFilterMode = 'topk';      // 'topk' | 'threshold'

// Step 2 MSA Viewer State
let msaViewerColorMode = 'chemistry'; // 'chemistry' | 'identity' | 'masked_only'
let msaViewerFilterMode = 'all';      // 'all' | 'masked_only'
let msaViewerStartCol = 0;            // 0-based column offset
let msaViewerStartRow = 0;            // 0-based sequence offset
let msaMinimapDrag = false;
let msaCachedMinimapData = null;
let msaActiveData = null;
let selectedMsaSeqId = null;          // Highlighted sequence in MSA canvas
let activeGhostHit = null;            // Currently hovered/selected rejected hit for footprint projection
let isCockpitMode = false;            // Synchronized Steps 1 & 2 Cockpit view

// Step 1 What-If Sensitivity & Simulation State
let searchWhatIfState = {
  isOpen: false,
  active: false,
  minCoverage: 0.80,
  minIdentity: 0.30,
  maxHomologs: 999,
  maxEvalue: 1e-5,
  simResult: null,
  isExecutingVariant: false,
};

let whatIfSimTimer = null;

function toggleWhatIfEngine() {
  searchWhatIfState.isOpen = !searchWhatIfState.isOpen;
  const panel = document.getElementById('whatifEnginePanel');
  if (panel) panel.style.display = searchWhatIfState.isOpen ? 'block' : 'none';
  const btn = document.getElementById('btnWhatIfToggle');
  if (btn) {
    if (searchWhatIfState.isOpen) btn.classList.add('active');
    else btn.classList.remove('active');
  }
}

function onWhatIfSliderChange(param, val) {
  searchWhatIfState[param] = val;
  searchWhatIfState.active = (
    Math.abs(searchWhatIfState.minCoverage - 0.80) > 0.001 ||
    Math.abs(searchWhatIfState.minIdentity - 0.30) > 0.001 ||
    searchWhatIfState.maxHomologs !== 999
  );

  if (param === 'minCoverage') {
    const el = document.getElementById('whatif_cov_val');
    if (el) el.textContent = Math.round(val * 100) + '%';
  } else if (param === 'minIdentity') {
    const el = document.getElementById('whatif_id_val');
    if (el) el.textContent = Math.round(val * 100) + '%';
  } else if (param === 'maxHomologs') {
    const el = document.getElementById('whatif_cap_val');
    if (el) el.textContent = val;
  }

  const btn = document.getElementById('btnWhatIfToggle');
  if (btn) {
    if (searchWhatIfState.active) btn.classList.add('active');
    else btn.classList.remove('active');
  }

  const sCard = getCard('homolog_search_analysis');
  if (sCard) drawSearchScatterCanvas(sCard.data);

  updateWhatIfMetricsUI();

  clearTimeout(whatIfSimTimer);
  whatIfSimTimer = setTimeout(() => {
    fetchWhatIfSimulateBackend();
  }, 120);
}

function resetWhatIfSliders() {
  searchWhatIfState.minCoverage = 0.80;
  searchWhatIfState.minIdentity = 0.30;
  searchWhatIfState.maxHomologs = 999;
  searchWhatIfState.active = false;
  searchWhatIfState.simResult = null;

  const scov = document.getElementById('whatif_slider_cov');
  if (scov) scov.value = 0.80;
  const sid = document.getElementById('whatif_slider_id');
  if (sid) sid.value = 0.30;
  const scap = document.getElementById('whatif_slider_cap');
  if (scap) scap.value = 999;

  const vcov = document.getElementById('whatif_cov_val');
  if (vcov) vcov.textContent = '80%';
  const vid = document.getElementById('whatif_id_val');
  if (vid) vid.textContent = '30%';
  const vcap = document.getElementById('whatif_cap_val');
  if (vcap) vcap.textContent = '999';

  const btn = document.getElementById('btnWhatIfToggle');
  if (btn) btn.classList.remove('active');

  const sCard = getCard('homolog_search_analysis');
  if (sCard) drawSearchScatterCanvas(sCard.data);
  updateWhatIfMetricsUI();
}

function getWhatIfMetricsHTML() {
  const card = getCard('homolog_search_analysis');
  const d = card ? card.data : null;
  const allPts = d ? [...(d.excluded_sample || []), ...(d.selected_sample || [])] : [];

  let baseQualifying = 0;
  let whatifQualifying = 0;
  let newlyCount = 0;
  let dropCount = 0;

  const minCov = searchWhatIfState.minCoverage;
  const minId = searchWhatIfState.minIdentity;

  allPts.forEach(p => {
    const ev = Number(p.evalue) || 1.0;
    const bPass = (ev <= 1e-5 && p.coverage >= 0.80 && p.identity >= 0.30 && p.identity <= 0.95);
    const wPass = (ev <= 1e-5 && p.coverage >= minCov && p.identity >= minId && p.identity <= 0.95);
    if (bPass) baseQualifying++;
    if (wPass) whatifQualifying++;
    if (wPass && !bPass) newlyCount++;
    if (!wPass && bPass) dropCount++;
  });

  const delta = whatifQualifying - baseQualifying;
  const deltaStr = delta >= 0 ? `+${delta}` : `${delta}`;

  const s = searchWhatIfState.simResult;
  const dispQualifying = s ? s.whatif.qualifying : whatifQualifying;
  const dispBase = s ? s.baseline.qualifying : baseQualifying;
  const dispDelta = s ? (s.diff.delta_qualifying >= 0 ? `+${s.diff.delta_qualifying}` : `${s.diff.delta_qualifying}`) : deltaStr;
  const dispNewly = s ? s.diff.newly_qualified : newlyCount;
  const dispDrop = s ? s.diff.dropped : dropCount;
  const dispNeff = s ? s.whatif.est_neff : (whatifQualifying * 0.85).toFixed(0);

  return `
    <span style="font-weight:700; color:#cbd5e1; margin-right:4px;">LIVE IMPACT:</span>
    <span class="whatif-metric-chip retained" title="Qualifying candidates comparing baseline to what-if">
      📊 Qualifying: <b>${dispBase}</b> → <b>${dispQualifying}</b> (<span style="color:${delta >= 0 ? '#34d399' : '#f87171'}">${dispDelta}</span>)
    </span>
    <span class="whatif-metric-chip newly-qualified" title="New hits qualified by looser criteria">
      ✨ Newly Qualified: <b>+${dispNewly}</b>
    </span>
    <span class="whatif-metric-chip dropped" title="Hits dropped by tighter criteria">
      ⚠️ Dropped: <b>-${dispDrop}</b>
    </span>
    <span class="whatif-metric-chip diversity" title="Simulated Neff sequence diversity">
      🧬 Sim Neff: <b>~${dispNeff}</b>
    </span>
    <span style="margin-left:auto; font-size:10px; color:#64748b;">
      ${s ? '✓ Exact full-audit sync' : '⚡ 0ms instantaneous preview'}
    </span>
  `;
}

function updateWhatIfMetricsUI() {
  const el = document.getElementById('whatifMetricsStrip');
  if (el) el.innerHTML = getWhatIfMetricsHTML();
}

async function fetchWhatIfSimulateBackend() {
  if (!state.currentProtein) return;
  const baseId = state.currentProtein.replace('_boring', '');
  const params = new URLSearchParams({
    accession: baseId,
    min_coverage: searchWhatIfState.minCoverage,
    min_identity: searchWhatIfState.minIdentity,
    max_homologs: searchWhatIfState.maxHomologs,
  });
  try {
    const res = await fetch(`/api/whatif/simulate?${params.toString()}`);
    if (res.ok) {
      const data = await res.json();
      if (!data.error) {
        searchWhatIfState.simResult = data;
        updateWhatIfMetricsUI();
      }
    }
  } catch (e) {
    // Silently ignore if offline
  }
}

async function triggerWhatIfVariantRun() {
  if (!state.currentProtein) return;
  const baseId = state.currentProtein.replace('_boring', '');
  const btn = document.getElementById('btnRunVariantMsa');
  if (btn) {
    btn.disabled = true;
    btn.innerHTML = '⏳ Executing sub-pipeline...';
  }

  const covPct = Math.round(searchWhatIfState.minCoverage * 100);
  const idPct = Math.round(searchWhatIfState.minIdentity * 100);
  const variantName = `cov${covPct}_id${idPct}_cap${searchWhatIfState.maxHomologs}`;

  try {
    const res = await fetch('/api/whatif/run', {
      method: 'POST',
      headers: { 'Content-Type': 'application/json' },
      body: JSON.stringify({
        accession: baseId,
        variant_name: variantName,
        min_coverage: searchWhatIfState.minCoverage,
        min_identity: searchWhatIfState.minIdentity,
        max_homologs: searchWhatIfState.maxHomologs,
        skip_tree: true,
      })
    });
    if (!res.ok) throw new Error(await res.text());
    const data = await res.json();
    alert(`🎉 Sub-pipeline variant '${variantName}' created successfully!\n\nSequences: ${data.results.seq_count}\nLength: ${data.results.alignment_length}\nSaved in Data/checkpoints/${baseId}/variants/${variantName}/`);
  } catch (err) {
    alert(`Variant execution notification: ${err.message || err}`);
  } finally {
    if (btn) {
      btn.disabled = false;
      btn.innerHTML = '⚡ Run Variant MSA';
    }
  }
}

function parseGhostSpan(spanStr, queryL) {
  if (!spanStr) return { start: 1, end: queryL || 100 };
  const m = spanStr.match(/(\d+)\s*[-..]+\s*(\d+)/);
  if (!m) return { start: 1, end: queryL || 100 };
  let s = parseInt(m[1], 10);
  let e = parseInt(m[2], 10);
  if (s === 0) s = 1;
  else s = s + 1;
  e = e + 1;
  if (queryL && e > queryL) e = queryL;
  if (e < s) e = s;
  return { start: s, end: e };
}

function setGhostHit(hit, isLocked = false) {
  if (activeGhostHit && activeGhostHit.isLocked && !isLocked) {
    return; // Don't override user-locked click with casual hover
  }
  if (!hit) {
    clearGhostHit();
    return;
  }
  activeGhostHit = { ...hit, isLocked: isLocked };
  updateGhostFootprintUI();
  if (msaActiveData) {
    drawMsaViewerCanvas(msaActiveData);
  }
  const step2 = currentManifest ? currentManifest.steps[1] : null;
  const pCard = step2 ? step2.visualizations.find(c => c.card_type === 'msa_profile') : null;
  if (pCard) {
    drawMsaProfileCanvas(pCard.data);
  }
}

function clearGhostHit() {
  activeGhostHit = null;
  updateGhostFootprintUI();
  if (msaActiveData) {
    drawMsaViewerCanvas(msaActiveData);
  }
  const step2 = currentManifest ? currentManifest.steps[1] : null;
  const pCard = step2 ? step2.visualizations.find(c => c.card_type === 'msa_profile') : null;
  if (pCard) {
    drawMsaProfileCanvas(pCard.data);
  }
}

function updateGhostFootprintUI() {
  const el = document.getElementById('ghostFootprintCallout');
  const seq = (currentManifest && currentManifest.sequence) || '';
  const L = seq.length || 1;
  if (!activeGhostHit) {
    if (el) el.innerHTML = '';
    for (let p = 1; p <= L; p++) {
      const cell = document.getElementById(`seq_cell_${p}`);
      if (cell) {
        cell.classList.remove('ghost-aligned', 'ghost-missing');
      }
    }
    return;
  }
  const span = parseGhostSpan(activeGhostHit.q_span, L);
  if (el) {
    const covPct = Math.round((activeGhostHit.coverage || (span.end - span.start + 1) / L) * 100);
    el.innerHTML = `
      <div class="ghost-footprint-banner">
        <div>
          <span>👻 <b>Ghost Hit Footprint:</b> <span style="color:#ffffff; font-weight:700;">${escapeHtml(activeGhostHit.target)}</span> (${escapeHtml(activeGhostHit.source)})</span>
          <div style="font-size:11px; margin-top:2px;">
            Aligned region: <b>Residues ${span.start}–${span.end}</b> (${covPct}% query coverage) • 
            <span style="color:#f87171;">Missing N-term: 1–${Math.max(0, span.start - 1)}</span>, 
            <span style="color:#f87171;">Missing C-term: ${span.end + 1}–${L}</span>
          </div>
        </div>
        <div style="display:flex; align-items:center; gap:8px;">
          <span class="status-badge status-${activeGhostHit.status || 'excl_cov'}">${escapeHtml(activeGhostHit.reason)}</span>
          <button class="mini-btn" style="padding:2px 8px; font-size:10px; cursor:pointer;" onclick="clearGhostHit()" title="Clear ghost projection">✕ Clear</button>
        </div>
      </div>
    `;
  }
  for (let p = 1; p <= L; p++) {
    const cell = document.getElementById(`seq_cell_${p}`);
    if (!cell) continue;
    cell.classList.remove('ghost-aligned', 'ghost-missing');
    if (p >= span.start && p <= span.end) {
      cell.classList.add('ghost-aligned');
    } else {
      cell.classList.add('ghost-missing');
    }
  }
}

function jumpMsaToSequence(seqId) {
  if (!seqId || !msaActiveData) return;
  const filtered = getFilteredMsaSequences(msaActiveData);
  const idx = filtered.findIndex(s => s.id === seqId);
  if (idx >= 0) {
    msaViewerStartRow = Math.max(0, Math.min(Math.max(0, filtered.length - 18), idx - 2));
    selectedMsaSeqId = seqId;
    drawMsaViewerCanvas(msaActiveData);
  }
}

function highlightMsaRowHover(seqId) {
  if (!seqId || !msaActiveData) return;
  if (selectedMsaSeqId === seqId) return;
  selectedMsaSeqId = seqId;
  const filtered = getFilteredMsaSequences(msaActiveData);
  const idx = filtered.findIndex(s => s.id === seqId);
  if (idx >= 0) {
    if (idx < msaViewerStartRow || idx >= msaViewerStartRow + 18) {
      msaViewerStartRow = Math.max(0, Math.min(Math.max(0, filtered.length - 18), idx - 2));
    }
    drawMsaViewerCanvas(msaActiveData);
  }
}

// Collapsible cards & sections state
const collapsedCards = new Set();
let stepMetaCollapsed = false;

// Search Scatter Zoom & Pan State
let scatterZoom = {
  xMin: 0.0,
  xMax: 1.0,
  yMin: 0.0,
  yMax: 1.0,
  isPanning: false,
  panStartX: 0,
  panStartY: 0,
  initXMin: 0.0,
  initXMax: 1.0,
  initYMin: 0.0,
  initYMax: 1.0
};

// Amino acid chemistry helper
const AA_CHEM_MAP = {
  A: 'hydrophobic', V: 'hydrophobic', I: 'hydrophobic', L: 'hydrophobic',
  M: 'hydrophobic', F: 'hydrophobic', W: 'hydrophobic', Y: 'hydrophobic',
  S: 'polar', T: 'polar', N: 'polar', Q: 'polar',
  K: 'positive', R: 'positive', H: 'positive',
  D: 'negative', E: 'negative',
  C: 'special', G: 'special', P: 'special'
};

// ============================================================================
// Performance primitives (data layer, frame scheduling, GPU resource release)
// ============================================================================

// Raw L×L PHACE matrix of the active protein, row-major Float32Array (0-based).
// Replaces the former nested-JSON `phace_matrix` and the ~L²/2-key `scores_map`.
let phaceMatrix = { L: 0, data: null };

function phaceScoreAt(pos1, pos2) {
  const L = phaceMatrix.L;
  if (!phaceMatrix.data || pos1 < 1 || pos2 < 1 || pos1 > L || pos2 > L) return null;
  return phaceMatrix.data[(pos1 - 1) * L + (pos2 - 1)];
}

// Coalesce bursts of events (pointermove, slider input) into one call per frame.
function rafThrottle(fn) {
  let pending = false, lastArgs = null;
  return function (...args) {
    lastArgs = args;
    if (pending) return;
    pending = true;
    requestAnimationFrame(() => {
      pending = false;
      fn.apply(this, lastArgs);
    });
  };
}

const _frameJobs = new Map();
function scheduleFrame(key, fn) {
  const had = _frameJobs.has(key);
  _frameJobs.set(key, fn);
  if (had) return;
  requestAnimationFrame(() => {
    const job = _frameJobs.get(key);
    _frameJobs.delete(key);
    if (job) job();
  });
}

function base64ToArrayBuffer(b64) {
  const bin = atob(b64.trim());
  const out = new Uint8Array(bin.length);
  for (let i = 0; i < bin.length; i++) out[i] = bin.charCodeAt(i);
  return out.buffer;
}

function readDataIsland(id) {
  const el = document.getElementById(id);
  return el ? el.textContent : null;
}

// Load a slim manifest + its binary blobs (server API or standalone data islands).
async function fetchManifestBundle(pid) {
  let manifest = null;
  const blobs = {};
  if (window.location.protocol.startsWith('http')) {
    const resp = await fetch('/api/manifest/' + encodeURIComponent(pid));
    if (!resp.ok) throw new Error(await resp.text());
    manifest = await resp.json();
    const names = Object.keys(manifest.blobs || {});
    await Promise.all(names.map(async name => {
      const r = await fetch(`/api/blob/${encodeURIComponent(pid)}/${name}`);
      if (!r.ok) throw new Error(`blob ${name}: ${await r.text()}`);
      blobs[name] = await r.arrayBuffer();
    }));
  } else {
    const text = readDataIsland(`bg-manifest-${pid}`);
    if (text) {
      manifest = JSON.parse(text);
      for (const name of Object.keys(manifest.blobs || {})) {
        const b64 = readDataIsland(`bg-blob-${pid}-${name}`);
        if (b64) blobs[name] = base64ToArrayBuffer(b64);
      }
    } else if (window.PRELOADED_MANIFESTS && window.PRELOADED_MANIFESTS[pid]) {
      manifest = window.PRELOADED_MANIFESTS[pid];  // legacy fat export
    }
  }
  if (!manifest) throw new Error(`No manifest available for ${pid}`);
  return hydrateManifest(manifest, blobs);
}

function hydrateManifest(m, blobs) {
  phaceMatrix = { L: 0, data: null };
  mathTotalChangeF64 = null;
  mathBundle = null;
  _heatmapRasterCache = new WeakMap();
  _distanceCache = { key: null, value: null };
  const shared = m.shared || {};
  (m.steps || []).forEach(step => (step.visualizations || []).forEach(card => {
    const d = card.data;
    if (!d) return;
    if (d.$shared) {
      for (const [key, skey] of Object.entries(d.$shared)) d[key] = shared[skey];
      delete d.$shared;
    }
    if (d.phace_matrix_ref && blobs[d.phace_matrix_ref.blob]) {
      phaceMatrix = { L: d.phace_matrix_ref.L, data: new Float32Array(blobs[d.phace_matrix_ref.blob]) };
    } else if (Array.isArray(d.phace_matrix) && d.phace_matrix.length) {
      // Legacy manifest: flatten once.
      const L = d.phace_matrix.length, flat = new Float32Array(L * L);
      for (let i = 0; i < L; i++) flat.set(d.phace_matrix[i], i * L);
      phaceMatrix = { L, data: flat };
      delete d.phace_matrix;
    }
    if (card.card_type === 'math_studio' || (d && d.total_change_ref)) {
      const bname = (d && d.total_change_ref && d.total_change_ref.blob) || 'total_change';
      if (blobs[bname]) {
        mathTotalChangeF64 = new Float64Array(blobs[bname]);
      }
      if (d && d.math_bundle) {
        initMathEngine(d.math_bundle, mathTotalChangeF64);
      }
    }
  }));
  return m;
}

// Release the WebGL context of the 3Dmol viewer (innerHTML replacement alone leaks it).
function dispose3DViewer() {
  if (!molViewer) return;
  try {
    const container = document.getElementById('viewport3D');
    const canvas = container && container.querySelector('canvas');
    try { molViewer.clear(); } catch (_) {}
    if (canvas) {
      const gl = canvas.getContext('webgl2') || canvas.getContext('webgl');
      const ext = gl && gl.getExtension('WEBGL_lose_context');
      if (ext) ext.loseContext();
    }
  } catch (_) {}
  molViewer = null;
  pdbAtomsByResno = {};
}

let _heatmapRasterCache = new WeakMap();
let _distanceCache = { key: null, value: null };

// ============================================================================
// Initialization & Protein Loading
// ============================================================================
async function initWorkbench() {
  try {
    if (window.location.protocol.startsWith('http')) {
      try {
        const resp = await fetch('/api/proteins');
        if (resp.ok) {
          availableProteins = await resp.json();
        }
      } catch (_) {}
    }
    if (!availableProteins || availableProteins.length === 0) {
      if (window.PRELOADED_PROTEINS) {
        availableProteins = window.PRELOADED_PROTEINS;
      } else {
        const resp = await fetch('/api/proteins');
        availableProteins = await resp.json();
      }
    }
    const sel = document.getElementById('proteinSelect');
    if (availableProteins.length > 0) {
      sel.innerHTML = availableProteins.map(p =>
        `<option value="${p.id}">${p.id} (${p.length} aa, ${p.homologs} homologs, PDB ${p.pdb}:${p.chain}, Top-L/5 Prec: ${p.prec_L5_8A}%)</option>`
      ).join('');
      const defaultId = availableProteins.find(p => p.id === 'O15392') ? 'O15392' : availableProteins[0].id;
      sel.value = defaultId;
      await loadProtein(defaultId);
    }

    // Set up auto-poll if running under HTTP server
    if (window.location.protocol.startsWith('http')) {
      setInterval(pollForNewProteins, 15000);
    }
  } catch (err) {
    console.error('Failed to initialize proteins:', err);
    await loadProtein('O15392');
  }
}

async function refreshProteins() {
  if (window.location.protocol === 'file:') {
    window.location.reload();
    return;
  }
  await pollForNewProteins(true);
}

async function pollForNewProteins(forceSwitchIfNew = false) {
  if (!window.location.protocol.startsWith('http')) return;
  try {
    const resp = await fetch('/api/proteins');
    if (!resp.ok) return;
    const latest = await resp.json();
    if (!Array.isArray(latest) || latest.length === 0) return;

    const oldIds = availableProteins.map(p => p.id).join(',');
    const newIds = latest.map(p => p.id).join(',');
    if (oldIds !== newIds || forceSwitchIfNew) {
      const sel = document.getElementById('proteinSelect');
      const currentVal = sel ? sel.value : null;
      availableProteins = latest;
      if (sel) {
        sel.innerHTML = availableProteins.map(p =>
          `<option value="${p.id}">${p.id} (${p.length} aa, ${p.homologs} homologs, PDB ${p.pdb}:${p.chain}, Top-L/5 Prec: ${p.prec_L5_8A}%)</option>`
        ).join('');
        if (currentVal && availableProteins.some(p => p.id === currentVal)) {
          sel.value = currentVal;
        } else {
          sel.value = availableProteins[0].id;
          if (forceSwitchIfNew) await loadProtein(availableProteins[0].id);
        }
      }
    }
  } catch (_) {}
}

async function loadProtein(pid) {
  const area = document.getElementById('contentArea');
  area.innerHTML = `<div style="padding: 32px; color: var(--text-muted); font-size: 14px;">⏳ Loading end-to-end pipeline audit & data artifacts for <b>${pid}</b>...</div>`;
  
  // Clean up any existing 3D viewer state (releases its WebGL context)
  dispose3DViewer();
  selectedScatterTarget = null;
  searchIntersection.preset = 'all';
  searchTableTab = 'selected';
  scatterZoom.xMin = 0.0;
  scatterZoom.xMax = 1.0;
  scatterZoom.yMin = 0.0;
  scatterZoom.yMax = 1.0;
  msaCachedMinimapData = null;
  msaActiveData = null;
  msaViewerStartCol = 0;
  msaViewerStartRow = 0;

  try {
    currentManifest = null;   // drop previous protein so it can be garbage-collected
    phaceMatrix = { L: 0, data: null };
    currentManifest = await fetchManifestBundle(pid);
  } catch (manifestErr) {
    area.innerHTML = `<div style="padding: 24px; color: var(--danger);">Failed to load manifest for ${pid}: ${escapeHtml(manifestErr.message || String(manifestErr))}</div>`;
    return;
  }

  try {
    // Build global residue & PDB coordinate lookups
    posToPdbResno = {};
    pdbResnoToPos = {};
    const residues = (currentManifest.global_entities && currentManifest.global_entities.residues) || [];
    residues.forEach(r => {
      if (r.mapped && r.pdb_resno !== null && r.pdb_resno !== undefined) {
        posToPdbResno[r.pos] = r.pdb_resno;
        pdbResnoToPos[String(r.pdb_resno)] = r.pos;
      }
    });

    // Default selected residue to first mapped residue
    const firstMapped = residues.find(r => r.mapped);
    selectedResidue = firstMapped ? firstMapped.pos : 1;
    selectedPair = null;
    selectedAtomName = null;
    currentPhaceThreshold = null;
    coevFilterMode = 'topk';
    viewer3DState.topKMode = 'L5';
    contactMapTopK = 'L5';

    updateEntityBanner();
    renderStepper();
    showStep(currentStepIndex < currentManifest.steps.length ? currentStepIndex : 0);
  } catch (renderErr) {
    console.error('Error during step rendering for ' + pid + ':', renderErr);
    // Fallback to step 0 if currentStepIndex failed
    try {
      showStep(0);
    } catch (e2) {
      area.innerHTML = `<div style="padding: 24px; color: var(--danger);">Error displaying pipeline step for ${pid}: ${escapeHtml(renderErr.message || String(renderErr))}</div>`;
    }
  }
}

function getResidueEntity(pos) {
  const residues = (currentManifest && currentManifest.global_entities && currentManifest.global_entities.residues) || [];
  return residues.find(r => r.pos === pos) || { pos, aa: '?', mapped: false };
}

function updateEntityBanner() {
  const banner = document.getElementById('entityBusBanner');
  if (!banner || !currentManifest) return;
  const r = getResidueEntity(selectedResidue);
  const pdbTag = r.mapped ? `${r.pdb_chain}:${r.pdb_resno}` : 'Unmapped';
  let pairHtml = '';
  if (selectedPair) {
    const r1 = getResidueEntity(selectedPair.pos1);
    const r2 = getResidueEntity(selectedPair.pos2);
    pairHtml = ` • 🔗 <b>Pair:</b> ${selectedPair.pos1}${r1.aa}–${selectedPair.pos2}${r2.aa} (${selectedPair.distance !== undefined ? selectedPair.distance + 'Å' : 'N/A'}, Sc: ${selectedPair.score}) <button class="mini-btn highlight" style="padding:1px 6px; font-size:10px; margin-left:4px; border-color:#10b981; color:#34d399;" onclick="openMathStudio(${selectedPair.pos1}, ${selectedPair.pos2})">⚡ Math</button>`;
  }
  const stamp = (currentManifest.global_entities && currentManifest.global_entities.run_stamp) || {};
  const stampHtml = stamp.iqtree_seed ? `
    <span style="border-left:1px solid #334155; padding-left:8px; margin-left:6px; color:#94a3b8; font-size:11px; white-space:nowrap;">
      📦 <b>IQ-TREE ${stamp.iqtree_version || '3.1.4'}</b> (${stamp.iqtree_binary || 'iqtree3'}, Seed: <b style="color:#38bdf8;">${stamp.iqtree_seed}</b>) • 🧬 <b style="color:#34d399;">${stamp.asr_model || 'LG+R4'}</b> • 🕒 ${stamp.retrieved_date || '-'}
    </span>
  ` : '';

  banner.innerHTML = `
    <span>🎯 <b>Pos ${r.pos} ${r.aa}</b> (${r.chem || 'aa'})</span>
    <span>• <b>PDB:</b> ${pdbTag}</span>
    <span>• <b>Gap:</b> ${r.gap_pct ?? 0}%</span>
    <span>• <b>H:</b> ${r.entropy ?? 0}b</span>
    ${pairHtml}
    ${stampHtml}
  `;
}

// ============================================================================
// Collapsible Cards & Stepper Navigation
// ============================================================================
function toggleCardCollapse(cardId) {
  const cardEl = document.getElementById(`card_${cardId}`);
  const iconEl = document.getElementById(`collapse_icon_${cardId}`);
  if (!cardEl) return;
  const isCollapsed = cardEl.classList.toggle('collapsed');
  if (isCollapsed) {
    collapsedCards.add(cardId);
    if (iconEl) iconEl.innerText = '▶';
  } else {
    collapsedCards.delete(cardId);
    if (iconEl) iconEl.innerText = '▼';
    const step = currentManifest ? currentManifest.steps[currentStepIndex] : null;
    if (step) {
      const card = step.visualizations.find(c => c.card_id === cardId);
      if (card) {
        setTimeout(() => mountInteractiveCard(card), 20);
      }
    }
  }
}

function toggleStepMeta() {
  const metaEl = document.getElementById('stepMetaCard');
  const iconEl = document.getElementById('collapse_icon_stepMeta');
  if (!metaEl) return;
  stepMetaCollapsed = metaEl.classList.toggle('collapsed');
  if (iconEl) iconEl.innerText = stepMetaCollapsed ? '▶' : '▼';
}

function toggleAllCardsOnPage(expand) {
  const step = currentManifest ? currentManifest.steps[currentStepIndex] : null;
  if (!step) return;
  step.visualizations.forEach(card => {
    const cardEl = document.getElementById(`card_${card.card_id}`);
    const iconEl = document.getElementById(`collapse_icon_${card.card_id}`);
    if (!cardEl) return;
    if (expand) {
      cardEl.classList.remove('collapsed');
      collapsedCards.delete(card.card_id);
      if (iconEl) iconEl.innerText = '▼';
      setTimeout(() => mountInteractiveCard(card), 20);
    } else {
      cardEl.classList.add('collapsed');
      collapsedCards.add(card.card_id);
      if (iconEl) iconEl.innerText = '▶';
    }
  });
}

function renderStepper() {
  const bar = document.getElementById('stepperBar');
  bar.innerHTML = '';
  currentManifest.steps.forEach((step, idx) => {
    const btn = document.createElement('button');
    btn.className = 'step-btn' + (!isCockpitMode && idx === currentStepIndex ? ' active' : '');
    btn.innerHTML = `<span class="step-num">${idx + 1}</span> ${step.title.replace(/^\d+\.\s*/, '')}`;
    btn.onclick = () => {
      if (isCockpitMode) toggleCockpitMode();
      showStep(idx);
    };
    bar.appendChild(btn);

    if (idx === 1) {
      const cBtn = document.createElement('button');
      cBtn.className = 'step-btn' + (isCockpitMode ? ' active' : '');
      cBtn.style.borderColor = '#a855f7';
      cBtn.style.color = isCockpitMode ? '#ffffff' : '#c084fc';
      cBtn.style.background = isCockpitMode ? '#a855f7' : 'rgba(168, 85, 247, 0.12)';
      cBtn.innerHTML = `🔬 <b>Steps 1+2 Cockpit</b>`;
      cBtn.onclick = () => toggleCockpitMode();
      bar.appendChild(cBtn);
    }
  });
}

function showStep(idx) {
  // Leaving a step destroys its DOM; release the GPU context before that happens.
  dispose3DViewer();
  currentStepIndex = idx;
  document.querySelectorAll('.step-btn').forEach((b, i) => {
    b.className = 'step-btn' + (i === idx ? ' active' : '');
  });

  const step = currentManifest.steps[idx];

  let metricsHtml = '';
  for (const [k, v] of Object.entries(step.metrics || {})) {
    metricsHtml += `<div class="metric-badge">${k.replace(/_/g, ' ')}: <b>${v}</b></div>`;
  }

  const inArts = (step.input_artifacts || []).map(a => `<span class="artifact-pill">📥 ${a}</span>`).join(' ');
  const outArts = (step.output_artifacts || []).map(a => `<span class="artifact-pill">📤 ${a}</span>`).join(' ');

  let cardsHtml = '';
  step.visualizations.forEach(card => {
    const spanClass = getCardSpanClass(card);
    const isCollapsed = collapsedCards.has(card.card_id);
    cardsHtml += `
      <div class="visual-card ${spanClass} ${isCollapsed ? 'collapsed' : ''}" id="card_${card.card_id}">
        <div class="visual-header" onclick="toggleCardCollapse('${card.card_id}')" title="Click to collapse / expand this section">
          <div class="visual-title-wrap">
            <span class="collapse-icon" id="collapse_icon_${card.card_id}">${isCollapsed ? '▶' : '▼'}</span>
            <span class="visual-title">${card.title}</span>
          </div>
          <span class="visual-subtitle">${card.description}</span>
        </div>
        <div id="body_${card.card_id}" class="visual-body">
          ${renderCardHTML(card)}
        </div>
      </div>
    `;
  });

  document.getElementById('contentArea').innerHTML = `
    <div class="step-meta-card ${stepMetaCollapsed ? 'collapsed' : ''}" id="stepMetaCard">
      <div class="step-meta-top" onclick="toggleStepMeta()" title="Click to collapse / expand step details">
        <div style="display:flex; align-items:center; gap:8px;">
          <span class="collapse-icon" id="collapse_icon_stepMeta">${stepMetaCollapsed ? '▶' : '▼'}</span>
          <div class="step-title">${step.title}</div>
        </div>
        <div class="btn-group" onclick="event.stopPropagation();">
          <button class="mini-btn" onclick="toggleAllCardsOnPage(false)" title="Collapse all cards on this page">⊟ Collapse All</button>
          <button class="mini-btn" onclick="toggleAllCardsOnPage(true)" title="Expand all cards on this page">⊞ Expand All</button>
        </div>
      </div>
      <div id="stepMetaBody">
        <div class="step-desc">${step.description}</div>
        <div class="code-box">
          <span>💻 <b>Pipeline Command:</b> ${step.script_command}</span>
        </div>
        <div class="artifacts-row">${inArts} ${outArts}</div>
        <div class="metrics-row">${metricsHtml}</div>
      </div>
    </div>
    <div class="visual-grid">
      ${cardsHtml}
    </div>
  `;

  // Post-render interactive canvases & 3D viewers (mount if not collapsed)
  step.visualizations.forEach(card => {
    if (!collapsedCards.has(card.card_id)) {
      try {
        mountInteractiveCard(card);
      } catch (cardErr) {
        console.error(`Error mounting card ${card.card_id} (${card.card_type}):`, cardErr);
      }
    }
  });
}

function getCardSpanClass(card) {
  switch (card.card_type) {
    case 'sequence_viewer':
    case 'msa_profile':
    case 'msa_viewer':
    case 'structure_3d':
    case 'tolerance_heatmap':
    case 'math_studio':
    case 'scatter_2d':
    case 'search_funnel':
      return 'span-12';
    case 'tree_view':
    case 'phace_heatmap':
      return 'span-7';
    case 'contact_matrix':
      return 'span-6';
    case 'model_stats':
      return 'span-5';
    case 'validation_charts':
      return 'span-6';
    case 'table':
      return card.data.table_mode === 'search_hits_tabs' || card.data.table_mode === 'top_contacts' ? 'span-12' : 'span-6';
    default:
      return 'span-6';
  }
}

// ============================================================================
// Card HTML Builders
// ============================================================================
function renderCardHTML(card) {
  const d = card.data || {};
  switch (card.card_type) {
    case 'sequence_viewer':
      return renderSequenceViewerHTML(card, d);
    case 'search_funnel':
      return renderSearchFunnelHTML(card, d);
    case 'scatter_2d':
      return renderSearchScatterHTML(card, d);
    case 'table':
      return renderTableCardHTML(card, d);
    case 'msa_profile':
      return renderMsaProfileHTML(card, d);
    case 'msa_viewer':
      return renderMsaViewerHTML(card, d);
    case 'tree_view':
      return renderTreeViewHTML(card, d);
    case 'model_stats':
      return renderModelStatsHTML(card, d);
    case 'phace_heatmap':
      return renderPhaceHeatmapHTML(card, d);
    case 'tolerance_heatmap':
      return renderToleranceHeatmapHTML(card, d);
    case 'candidate_table':
      return renderCandidateTableHTML(card, d);
    case 'mapping_profile':
      return renderMappingProfileHTML(card, d);
    case 'structure_3d':
      return renderStructure3DHTML(card, d);
    case 'contact_matrix':
      return renderContactMatrixHTML(card, d);
    case 'validation_charts':
      return renderValidationChartsHTML(card, d);
    case 'math_studio':
      return renderMathStudioHTML(card, d);
    default:
      return `<div>Card type: ${card.card_type}</div>`;
  }
}

// ----------------------------------------------------------------------------
// STEP 1 Cards: Query Sequence, Search Funnel, Scatter Plot & Excluded Table
// ----------------------------------------------------------------------------
function renderSequenceViewerHTML(card, d) {
  const seq = d.sequence || '';
  let cells = '';
  for (let i = 0; i < seq.length; i++) {
    const pos = i + 1;
    const aa = seq[i];
    const chem = AA_CHEM_MAP[aa] || 'gap';
    const isSel = pos === selectedResidue ? 'brush-active' : '';
    cells += `
      <div class="seq-cell chem-${chem} ${isSel}" id="seq_cell_${pos}" onclick="broadcastEntitySelect('residue', ${pos})" title="Pos ${pos}: ${aa} (${chem})">
        <span>${aa}</span>
        <span class="seq-idx">${pos}</span>
      </div>
    `;
  }

  const chemCounts = d.chem_counts || {};
  const total = d.length || 1;
  const snippet = d.script_snippet;

  return `
    <div style="display:flex; justify-content:space-between; align-items:center; flex-wrap:wrap; gap:8px; margin-bottom:6px; font-size:12px;">
      <div style="display:flex; gap:10px; flex-wrap:wrap;">
        <span class="chem-hydrophobic" style="padding:2px 8px; border-radius:4px;">Hydrophobic: <b>${chemCounts.hydrophobic || 0}</b> (${((chemCounts.hydrophobic||0)/total*100).toFixed(1)}%)</span>
        <span class="chem-polar" style="padding:2px 8px; border-radius:4px;">Polar: <b>${chemCounts.polar || 0}</b> (${((chemCounts.polar||0)/total*100).toFixed(1)}%)</span>
        <span class="chem-positive" style="padding:2px 8px; border-radius:4px;">Positive (+): <b>${chemCounts.positive || 0}</b> (${((chemCounts.positive||0)/total*100).toFixed(1)}%)</span>
        <span class="chem-negative" style="padding:2px 8px; border-radius:4px;">Negative (-): <b>${chemCounts.negative || 0}</b> (${((chemCounts.negative||0)/total*100).toFixed(1)}%)</span>
        <span class="chem-special" style="padding:2px 8px; border-radius:4px;">Special (C/G/P): <b>${chemCounts.special || 0}</b> (${((chemCounts.special||0)/total*100).toFixed(1)}%)</span>
      </div>
      <span style="color:var(--text-muted);">Click any residue (1..${total}) to inspect</span>
    </div>
    <div id="ghostFootprintCallout"></div>
    <div class="seq-ribbon">${cells}</div>
    ${snippet ? `
      <details class="script-drawer">
        <summary>📜 Inspect Actual Search Filter Script (${snippet.file}:${snippet.start_line}-${snippet.end_line})</summary>
        <pre>${escapeHtml(snippet.code)}</pre>
      </details>
    ` : ''}
  `;
}

function switchSearchFunnelTab(tab) {
  searchFunnelTab = tab;
  const step = currentManifest ? currentManifest.steps[currentStepIndex] : null;
  const card = step ? step.visualizations.find(c => c.card_type === 'search_funnel') : null;
  if (card) {
    const body = document.getElementById(`body_${card.card_id}`);
    if (body) body.innerHTML = renderSearchFunnelHTML(card, card.data);
  }
}

function filterFromFunnel(presetKey, targetCardId = 'search_scatter_card') {
  const targetEl = document.getElementById(targetCardId);
  if (targetEl) {
    targetEl.scrollIntoView({ behavior: 'smooth', block: 'start' });
  }
}

function getRejectionIntersections(d) {
  return { sources: { uniref: {}, env: {} }, overlaps: {} };
}

function renderSearchFunnelHTML(card, d) {
  const f = d.funnel || {};
  const raw = Math.max(1, f.total_raw || 1);

  const rows = [
    { label: '1. Total Raw MMseqs2 Alignments', val: f.total_raw || 0, color: '#3b82f6', sub: `${(f.uniref_raw||0).toLocaleString()} UniRef + ${(f.env_raw||0).toLocaleString()} Env` },
    { label: '❌ Excluded: E-value > 1e-5', val: f.excluded_evalue || 0, color: '#ef4444', sub: `${((f.excluded_evalue||0)/raw*100).toFixed(1)}% (failed significance)` },
    { label: '❌ Excluded: Query Coverage < 80%', val: f.excluded_low_cov || 0, color: '#f59e0b', sub: `${((f.excluded_low_cov||0)/raw*100).toFixed(1)}% (partial/domain hits)` },
    { label: '❌ Excluded: Identity < 30%', val: f.excluded_low_id || 0, color: '#a855f7', sub: `${((f.excluded_low_id||0)/raw*100).toFixed(1)}% (twilight zone)` },
    { label: '❌ Excluded: Identity > 95%', val: f.excluded_high_id || 0, color: '#ec4899', sub: `${((f.excluded_high_id||0)/raw*100).toFixed(1)}% (near-identical)` },
    { label: '2. Qualifying Hits Before Dedup', val: f.qualifying_before_dedup || 0, color: '#06b6d4', sub: `${((f.qualifying_before_dedup||0)/raw*100).toFixed(1)}% passed all 4 gates` },
    { label: '❌ Excluded: Exact Sequence Duplicates', val: f.excluded_duplicates || 0, color: '#64748b', sub: 'identical ungapped sequence' },
    { label: '❌ Excluded: Rank Cap (> 999 homologs)', val: f.excluded_cap || 0, color: '#475569', sub: 'sorted by E-value & bit-score' },
    { label: '✅ 3. Final Selected Homologs', val: f.final_selected || 0, color: '#10b981', sub: '+ 1 query sequence anchor' }
  ];

  const funnelHtml = rows.map(r => {
    const pct = Math.max(1.5, (r.val / raw) * 100);
    return `
      <div class="funnel-row">
        <div class="funnel-label">${r.label}</div>
        <div class="funnel-bar-wrap">
          <div class="funnel-bar-fill" style="width:${pct}%; background:${r.color};"></div>
        </div>
        <div class="funnel-val">
          <span>${r.val.toLocaleString()}</span>
          <span style="font-size:10px; color:var(--text-muted);">(${r.sub.split(' ')[0]})</span>
        </div>
      </div>
    `;
  }).join('');

  const covBins = d.cov_histogram || [];
  const maxCovBin = Math.max(1, ...covBins);
  const covBars = covBins.map((cnt, i) => {
    const h = Math.round((cnt / maxCovBin) * 48);
    const isPass = i >= 8;
    return `
      <div style="flex:1; display:flex; flex-direction:column; align-items:center; gap:2px;" title="Coverage ${i*10}-${(i+1)*10}%: ${cnt} raw hits">
        <span style="font-size:9.5px; color:var(--text-muted);">${cnt}</span>
        <div style="width:100%; height:50px; background:#050811; display:flex; align-items:flex-end; border-radius:3px; padding:1px;">
          <div style="width:100%; height:${h}px; background:${isPass ? '#10b981' : '#f59e0b'}; border-radius:2px;"></div>
        </div>
        <span style="font-size:9.5px; color:${isPass ? '#34d399' : '#94a3b8'};">${i*10}-${(i+1)*10}%</span>
      </div>
    `;
  }).join('');

  return `
    <div class="funnel-list">${funnelHtml}</div>
    <div style="margin-top:12px; border-top:1px solid #334155; padding-top:10px;">
      <div style="font-size:11.5px; font-weight:600; color:#cbd5e1; margin-bottom:6px;">
        📊 Raw Database Hits by Query Coverage Decile (Amber &lt;80% excluded vs. Green &ge;80% kept)
      </div>
      <div style="display:flex; gap:4px; align-items:flex-end;">${covBars}</div>
    </div>
  `;
}

function getScatterLegendHTML(mode) {
  switch (mode) {
    case 'cap':
      return `
        <span style="color:#10b981; font-weight:600;">● Passed Cap (Selected, Rank ≤ 999)</span>
        <span style="color:#f59e0b; font-weight:600;">● Exceeded Cap (Rank > 999)</span>
        <span style="color:#06b6d4; font-weight:600;">● Duplicate</span>
        <span style="color:#64748b; font-weight:600;">● Excluded by Filter (Cov/ID/E-val)</span>
      `;
    case 'evalue':
      return `
        <span style="color:#ef4444; font-weight:600;">● &gt;1e-5 (Failed Gate)</span>
        <span style="color:#eab308; font-weight:600;">● 1e-5..1e-15</span>
        <span style="color:#10b981; font-weight:600;">● 1e-15..1e-30</span>
        <span style="color:#06b6d4; font-weight:600;">● 1e-30..1e-60</span>
        <span style="color:#6366f1; font-weight:600;">● &lt;1e-60 (Ultra-strong)</span>
      `;
    case 'bit_score':
      return `
        <span style="color:#64748b; font-weight:600;">● &lt;100</span>
        <span style="color:#38bdf8; font-weight:600;">● 100–180</span>
        <span style="color:#10b981; font-weight:600;">● 180–260</span>
        <span style="color:#f59e0b; font-weight:600;">● 260–360</span>
        <span style="color:#ef4444; font-weight:600;">● &gt;360 (Top Alignment Score)</span>
      `;
    case 'source':
      return `
        <span style="color:#38bdf8; font-weight:600;">● UniRef100 (Curated Isolates)</span>
        <span style="color:#a855f7; font-weight:600;">● Environmental (BFD / MGnify / MetaEuk)</span>
      `;
    case 'status':
    default:
      return `
        <span style="color:#10b981; font-weight:600;">● Selected</span>
        <span style="color:#f59e0b; font-weight:600;">● Cov &lt;80%</span>
        <span style="color:#a855f7; font-weight:600;">● ID &lt;30%</span>
        <span style="color:#ec4899; font-weight:600;">● ID &gt;95%</span>
        <span style="color:#06b6d4; font-weight:600;">● Dup/Cap</span>
        <span style="color:#ef4444; font-weight:600;">● E-val &gt;1e-5</span>
      `;
  }
}

// ============================================================================
// Homolog Search Intersections & Meaningful Combinations Logic
// ============================================================================
const SEARCH_INTERSECTION_PRESETS = [];

const SEARCH_INTERSECTION_INTUITIONS = {
  all: {
    title: 'All Homolog Candidates (No Filter Active)',
    desc: 'Displaying all candidate hits from UniRef100 and environmental databases (BFD / MGnify / MetaEuk). Click Custom Filter Builder to isolate specific biological subpopulations and trace their pipeline fate.'
  },
  custom: {
    title: '🔬 Custom Multi-Parameter Intersection',
    desc: 'Custom user-defined intersection across Source DB, Decision/Cap status, Sequence Identity, Query Coverage, Bit Score, and E-value.'
  }
};

function matchesHitIntersection(p) {
  if (!p) return false;
  if (searchIntersection.preset !== 'custom') return true;

  const isEnv = (p.source && (p.source.includes('Env') || p.source.includes('BFD') || p.source.includes('MGnify') || p.source.includes('MetaEuk'))) || p.source_index === 1;
  const isUniRef = (p.source && p.source.includes('UniRef')) || p.source_index === 0;
  const evalue = Number(p.evalue) || 0;
  const bitScore = Number(p.bit_score) || 0;

  const c = searchIntersection.custom;
  if (c.source === 'env' && !isEnv) return false;
  if (c.source === 'uniref' && !isUniRef) return false;

  if (c.status !== 'all') {
    if (c.status === 'selected' && p.status !== 'selected') return false;
    if (c.status !== 'selected' && p.status !== c.status) return false;
  }

  if (c.identity === 'twilight' && p.identity >= 0.30) return false;
  if (c.identity === 'acceptance' && (p.identity < 0.30 || p.identity > 0.95)) return false;
  if (c.identity === 'redundant' && p.identity <= 0.95) return false;

  if (c.coverage === 'full' && p.coverage < 0.80) return false;
  if (c.coverage === 'partial' && p.coverage >= 0.80) return false;

  if (c.bit_score === 'high' && bitScore < 150) return false;
  if (c.bit_score === 'med' && (bitScore < 100 || bitScore >= 150)) return false;
  if (c.bit_score === 'low' && bitScore >= 100) return false;

  if (c.evalue === 'ultra' && evalue > 1e-30) return false;
  if (c.evalue === 'sig' && (evalue <= 1e-30 || evalue > 1e-5)) return false;
  if (c.evalue === 'fail' && evalue <= 1e-5) return false;

  return true;
}

function getAllSearchHitRecords() {
  const step = currentManifest ? currentManifest.steps[currentStepIndex] : null;
  if (!step) return [];
  const scatterCard = step.visualizations.find(c => c.card_type === 'scatter_2d');
  const tableCard = step.visualizations.find(c => c.card_id === 'search_hits_table_card');
  const pool = [];
  const seen = new Set();

  const addHits = (list) => {
    (list || []).forEach(r => {
      if (r && r.target && !seen.has(r.target)) {
        seen.add(r.target);
        pool.push(r);
      }
    });
  };

  if (tableCard && tableCard.data) {
    addHits(tableCard.data.excluded_table);
    addHits(tableCard.data.selected_table);
  }
  if (scatterCard && scatterCard.data) {
    addHits(scatterCard.data.selected_sample);
    addHits(scatterCard.data.excluded_sample);
  }
  return pool;
}

function setSearchIntersectionPreset(preset) {
  searchIntersection.preset = (preset === 'custom') ? 'custom' : 'all';
  selectedScatterTarget = null;
  if (searchIntersection.preset === 'custom') {
    searchIntersection.showCustomBuilder = true;
  }
  updateIntersectionDOM();

  const step = currentManifest ? currentManifest.steps[currentStepIndex] : null;
  const scatterCard = step ? step.visualizations.find(c => c.card_type === 'scatter_2d') : null;
  if (scatterCard) drawSearchScatterCanvas(scatterCard.data);

  const tableCard = step ? step.visualizations.find(c => c.card_id === 'search_hits_table_card') : null;
  if (tableCard) {
    const body = document.getElementById(`body_${tableCard.card_id}`);
    if (body) body.innerHTML = renderTableCardHTML(tableCard, tableCard.data);
  }
}

function clearCustomIntersection() {
  searchIntersection.preset = 'all';
  searchIntersection.showCustomBuilder = false;
  resetSearchCustomFilters();
}

function toggleSearchCustomBuilder() {
  searchIntersection.showCustomBuilder = !searchIntersection.showCustomBuilder;
  if (searchIntersection.showCustomBuilder && searchIntersection.preset !== 'custom') {
    searchIntersection.preset = 'custom';
  }
  updateIntersectionDOM();

  const step = currentManifest ? currentManifest.steps[currentStepIndex] : null;
  const scatterCard = step ? step.visualizations.find(c => c.card_type === 'scatter_2d') : null;
  if (scatterCard) drawSearchScatterCanvas(scatterCard.data);
}

function onIntersectionCustomChange(param, value) {
  searchIntersection.preset = 'custom';
  searchIntersection.custom[param] = value;
  selectedScatterTarget = null;
  updateIntersectionDOM();

  const step = currentManifest ? currentManifest.steps[currentStepIndex] : null;
  const scatterCard = step ? step.visualizations.find(c => c.card_type === 'scatter_2d') : null;
  if (scatterCard) drawSearchScatterCanvas(scatterCard.data);

  const tableCard = step ? step.visualizations.find(c => c.card_id === 'search_hits_table_card') : null;
  if (tableCard && searchTableTab === 'intersection') {
    const body = document.getElementById(`body_${tableCard.card_id}`);
    if (body) body.innerHTML = renderTableCardHTML(tableCard, tableCard.data);
  }
}

function resetSearchCustomFilters() {
  searchIntersection.custom = {
    source: 'all',
    status: 'all',
    identity: 'all',
    coverage: 'all',
    bit_score: 'all',
    evalue: 'all'
  };
  ['source', 'status', 'identity', 'coverage', 'bit_score', 'evalue'].forEach(k => {
    const el = document.getElementById(`customFilter_${k}`);
    if (el) el.value = 'all';
  });
  onIntersectionCustomChange('source', 'all');
}

function updateIntersectionDOM() {
  const step = currentManifest ? currentManifest.steps[currentStepIndex] : null;
  const scatterCard = step ? step.visualizations.find(c => c.card_type === 'scatter_2d') : null;
  const allPts = scatterCard && scatterCard.data ? [...(scatterCard.data.excluded_sample || []), ...(scatterCard.data.selected_sample || [])] : [];

  const matchSampleCount = allPts.filter(matchesHitIntersection).length;
  const totalSampleCount = allPts.length;
  const isCustom = searchIntersection.preset === 'custom';
  const intuition = isCustom ? SEARCH_INTERSECTION_INTUITIONS.custom : SEARCH_INTERSECTION_INTUITIONS.all;

  const customChip = document.getElementById('chipInter_custom');
  if (customChip) {
    customChip.classList.toggle('active', isCustom);
    customChip.innerHTML = `⚙️ Custom Filter Builder ${isCustom ? '★ Active' : ''}`;
  }

  const customPanel = document.getElementById('intersectionCustomPanel');
  if (customPanel) customPanel.style.display = searchIntersection.showCustomBuilder ? 'flex' : 'none';

  const titleEl = document.getElementById('interCardTitle');
  if (titleEl) titleEl.innerHTML = intuition.title;

  const badgeEl = document.getElementById('interCardBadge');
  if (badgeEl) {
    const pct = totalSampleCount > 0 ? ((matchSampleCount / totalSampleCount) * 100).toFixed(1) : '0';
    badgeEl.innerHTML = isCustom
      ? `<b>${matchSampleCount} / ${totalSampleCount} sampled points (${pct}%)</b> match custom criteria`
      : `${totalSampleCount} total sample points (all visible)`;
  }

  const descEl = document.getElementById('interCardDesc');
  if (descEl) descEl.innerHTML = intuition.desc;

  const allHits = getAllSearchHitRecords();
  const interMatches = allHits.filter(matchesHitIntersection);
  const tabInter = document.getElementById('tabBtnInter');
  if (tabInter) {
    tabInter.innerHTML = `🔬 Custom Intersection (${interMatches.length})`;
    if (isCustom) {
      tabInter.style.border = '1px solid #38bdf8';
      tabInter.style.color = '#38bdf8';
    } else {
      tabInter.style.border = '';
      tabInter.style.color = '';
    }
  }
}

function viewIntersectionInTable() {
  switchSearchTab('intersection');
  const tableCardEl = document.getElementById('search_hits_table_card');
  if (tableCardEl) {
    tableCardEl.scrollIntoView({ behavior: 'smooth', block: 'start' });
  }
}

function focusScatterHit(target, identity, coverage) {
  selectedScatterTarget = target;
  scatterZoom.xMin = Math.max(-0.05, identity - 0.15);
  scatterZoom.xMax = Math.min(1.05, identity + 0.15);
  scatterZoom.yMin = Math.max(-0.05, coverage - 0.15);
  scatterZoom.yMax = Math.min(1.05, coverage + 0.15);

  const step = currentManifest ? currentManifest.steps[currentStepIndex] : null;
  const scatterCard = step ? step.visualizations.find(c => c.card_type === 'scatter_2d') : null;
  if (scatterCard) drawSearchScatterCanvas(scatterCard.data);

  const tableCard = step ? step.visualizations.find(c => c.card_id === 'search_hits_table_card') : null;
  if (tableCard) {
    const body = document.getElementById(`body_${tableCard.card_id}`);
    if (body) body.innerHTML = renderTableCardHTML(tableCard, tableCard.data);
  }

  const funnelCard = step ? step.visualizations.find(c => c.card_type === 'search_funnel') : null;
  if (funnelCard) {
    const body = document.getElementById(`body_${funnelCard.card_id}`);
    if (body) body.innerHTML = renderSearchFunnelHTML(funnelCard, funnelCard.data);
  }

  const canvas = document.getElementById('canvasSearchScatter');
  if (canvas) {
    canvas.scrollIntoView({ behavior: 'smooth', block: 'center' });
  }
}

function renderSearchScatterHTML(card, d) {
  const allHits = [...(d.excluded_sample || []), ...(d.selected_sample || [])];
  const matchCount = allHits.filter(matchesHitIntersection).length;
  const totalCount = allHits.length;
  const pct = totalCount > 0 ? ((matchCount / totalCount) * 100).toFixed(1) : '0';
  const intuition = SEARCH_INTERSECTION_INTUITIONS[searchIntersection.preset] || SEARCH_INTERSECTION_INTUITIONS.all;

  return `
    <div class="canvas-wrap" style="position:relative;">
      <!-- Row 1: Color modes and zoom buttons -->
      <div class="canvas-toolbar" style="gap:6px;">
        <div class="btn-group">
          <button class="mini-btn ${searchScatterMode==='status'?'active':''}" id="btnScatter_status" onclick="setSearchScatterMode('status')">Decision</button>
          <button class="mini-btn ${searchScatterMode==='cap'?'active':''}" id="btnScatter_cap" onclick="setSearchScatterMode('cap')">Cap Pass</button>
          <button class="mini-btn ${searchScatterMode==='evalue'?'active':''}" id="btnScatter_evalue" onclick="setSearchScatterMode('evalue')">E-value</button>
          <button class="mini-btn ${searchScatterMode==='bit_score'?'active':''}" id="btnScatter_bit_score" onclick="setSearchScatterMode('bit_score')">Bit Score</button>
          <button class="mini-btn ${searchScatterMode==='source'?'active':''}" id="btnScatter_source" onclick="setSearchScatterMode('source')">DB Source</button>
        </div>
        <div class="btn-group">
          <button class="mini-btn ${searchWhatIfState.isOpen ? 'active' : ''}" id="btnWhatIfToggle" onclick="toggleWhatIfEngine()" style="border:1px solid rgba(56,189,248,0.4); color:#38bdf8; font-weight:700;">
            🎛️ What-If Sliders
          </button>
        </div>
        <div class="btn-group" style="margin-left:auto;">
          <button class="mini-btn" onclick="zoomScatter(1.25)" title="Zoom In (or scroll wheel up)">🔍 +</button>
          <button class="mini-btn" onclick="zoomScatter(0.8)" title="Zoom Out (or scroll wheel down)">🔍 −</button>
          <button class="mini-btn" onclick="zoomScatterToAcceptance()" title="Zoom to Acceptance Box (30–95% ID, ≥80% Cov)">🎯 Acceptance Box</button>
          <button class="mini-btn" onclick="resetScatterZoom()" title="Reset to Full View (0–100%)">↺ Reset</button>
        </div>
      </div>

      <!-- What-If Sensitivity & Simulation Engine Panel -->
      <div id="whatifEnginePanel" class="whatif-panel" style="${searchWhatIfState.isOpen ? 'display:block;' : 'display:none;'}">
        <div class="whatif-header">
          <div class="whatif-title">
            <span>🎛️ WHAT-IF SENSITIVITY &amp; VARIANT SIMULATOR</span>
            <span style="font-size:10px; font-weight:400; color:#94a3b8;">Adjust criteria to preview funnel shifts live or execute parametric sub-stage runs</span>
          </div>
          <div style="display:flex; align-items:center; gap:8px;">
            <button class="mini-btn" onclick="resetWhatIfSliders()" style="border:1px solid #334155; font-size:10px;">↺ Reset Baseline</button>
            <button class="mini-btn" id="btnRunVariantMsa" onclick="triggerWhatIfVariantRun()" style="background:rgba(6,182,212,0.15); border:1px solid #06b6d4; color:#22d3ee; font-weight:700; font-size:10.5px;">⚡ Run Variant MSA</button>
          </div>
        </div>

        <div class="whatif-controls-grid">
          <div class="whatif-slider-box">
            <div class="whatif-slider-label">
              <span>Min Query Coverage</span>
              <span class="whatif-value-badge" id="whatif_cov_val">${Math.round(searchWhatIfState.minCoverage * 100)}%</span>
            </div>
            <input type="range" class="whatif-slider" id="whatif_slider_cov" min="0.50" max="0.95" step="0.01" value="${searchWhatIfState.minCoverage}" oninput="onWhatIfSliderChange('minCoverage', parseFloat(this.value))">
            <div style="display:flex; justify-content:space-between; font-size:9.5px; color:#64748b;">
              <span>50% (domain hits)</span>
              <span>Baseline: 80%</span>
              <span>95% (strict)</span>
            </div>
          </div>

          <div class="whatif-slider-box">
            <div class="whatif-slider-label">
              <span>Twilight Identity Floor</span>
              <span class="whatif-value-badge" id="whatif_id_val">${Math.round(searchWhatIfState.minIdentity * 100)}%</span>
            </div>
            <input type="range" class="whatif-slider" id="whatif_slider_id" min="0.15" max="0.40" step="0.01" value="${searchWhatIfState.minIdentity}" oninput="onWhatIfSliderChange('minIdentity', parseFloat(this.value))">
            <div style="display:flex; justify-content:space-between; font-size:9.5px; color:#64748b;">
              <span>15% (distant)</span>
              <span>Baseline: 30%</span>
              <span>40% (close)</span>
            </div>
          </div>

          <div class="whatif-slider-box">
            <div class="whatif-slider-label">
              <span>Max Homologs Cap</span>
              <span class="whatif-value-badge" id="whatif_cap_val">${searchWhatIfState.maxHomologs}</span>
            </div>
            <input type="range" class="whatif-slider" id="whatif_slider_cap" min="100" max="2000" step="50" value="${searchWhatIfState.maxHomologs}" oninput="onWhatIfSliderChange('maxHomologs', parseInt(this.value, 10))">
            <div style="display:flex; justify-content:space-between; font-size:9.5px; color:#64748b;">
              <span>100</span>
              <span>Baseline: 999</span>
              <span>2000</span>
            </div>
          </div>
        </div>

        <div class="whatif-metrics-strip" id="whatifMetricsStrip">
          ${getWhatIfMetricsHTML()}
        </div>
      </div>

      <!-- Row 2: Custom Multi-Parameter Intersection Bar -->
      <div class="intersection-bar" style="display:flex; align-items:center; justify-content:space-between; gap:8px;">
        <div style="display:flex; align-items:center; gap:8px; flex-wrap:wrap;">
          <span class="intersection-label">🔬 Intersection Filter:</span>
          <button class="intersection-chip ${searchIntersection.preset === 'custom' ? 'active' : ''}" id="chipInter_custom" onclick="toggleSearchCustomBuilder()">
            ⚙️ Custom Filter Builder ${searchIntersection.preset === 'custom' ? '★ Active' : ''}
          </button>
          ${searchIntersection.preset === 'custom' ? `
            <button class="mini-btn" onclick="clearCustomIntersection()" style="padding:2px 8px; font-size:10.5px; border:1px solid #38bdf8; color:#38bdf8; background:rgba(56,189,248,0.08);">
              ✕ Clear Filter (Show All)
            </button>
          ` : ''}
        </div>
        <div style="font-size:11px; color:#94a3b8;">
          ${searchIntersection.preset === 'custom' ? `Filtering by custom criteria` : `No active filter (all candidate hits visible)`}
        </div>
      </div>

      <!-- Row 3: Custom Multi-Parameter Intersection Builder (Collapsible) -->
      <div id="intersectionCustomPanel" class="intersection-custom-panel" style="${searchIntersection.showCustomBuilder ? 'display:flex;' : 'display:none;'}">
        <span style="font-weight:700; color:#38bdf8; font-size:10.5px;">CUSTOM CRITERIA:</span>
        <label style="color:#94a3b8; font-size:10.5px;">Source:
          <select class="filter-select" id="customFilter_source" onchange="onIntersectionCustomChange('source', this.value)">
            <option value="all" ${searchIntersection.custom.source==='all'?'selected':''}>All Sources</option>
            <option value="env" ${searchIntersection.custom.source==='env'?'selected':''}>Environmental (BFD/MGnify)</option>
            <option value="uniref" ${searchIntersection.custom.source==='uniref'?'selected':''}>UniRef100</option>
          </select>
        </label>
        <label style="color:#94a3b8; font-size:10.5px;">Status/Cap:
          <select class="filter-select" id="customFilter_status" onchange="onIntersectionCustomChange('status', this.value)">
            <option value="all" ${searchIntersection.custom.status==='all'?'selected':''}>All Decisions</option>
            <option value="selected" ${searchIntersection.custom.status==='selected'?'selected':''}>Selected</option>
            <option value="excl_cap" ${searchIntersection.custom.status==='excl_cap'?'selected':''}>Exceeded Cap</option>
            <option value="excl_cov" ${searchIntersection.custom.status==='excl_cov'?'selected':''}>Coverage &lt;80%</option>
            <option value="excl_low_id" ${searchIntersection.custom.status==='excl_low_id'?'selected':''}>ID &lt;30%</option>
            <option value="excl_high_id" ${searchIntersection.custom.status==='excl_high_id'?'selected':''}>ID &gt;95%</option>
            <option value="excl_dup" ${searchIntersection.custom.status==='excl_dup'?'selected':''}>Duplicates</option>
            <option value="excl_evalue" ${searchIntersection.custom.status==='excl_evalue'?'selected':''}>E-value &gt;1e-5</option>
          </select>
        </label>
        <label style="color:#94a3b8; font-size:10.5px;">Identity:
          <select class="filter-select" id="customFilter_identity" onchange="onIntersectionCustomChange('identity', this.value)">
            <option value="all" ${searchIntersection.custom.identity==='all'?'selected':''}>All ID Ranges</option>
            <option value="twilight" ${searchIntersection.custom.identity==='twilight'?'selected':''}>Twilight (&lt;30%)</option>
            <option value="acceptance" ${searchIntersection.custom.identity==='acceptance'?'selected':''}>Acceptance (30–95%)</option>
            <option value="redundant" ${searchIntersection.custom.identity==='redundant'?'selected':''}>Redundant (&gt;95%)</option>
          </select>
        </label>
        <label style="color:#94a3b8; font-size:10.5px;">Coverage:
          <select class="filter-select" id="customFilter_coverage" onchange="onIntersectionCustomChange('coverage', this.value)">
            <option value="all" ${searchIntersection.custom.coverage==='all'?'selected':''}>All Coverage</option>
            <option value="full" ${searchIntersection.custom.coverage==='full'?'selected':''}>Full-length (≥80%)</option>
            <option value="partial" ${searchIntersection.custom.coverage==='partial'?'selected':''}>Partial (&lt;80%)</option>
          </select>
        </label>
        <label style="color:#94a3b8; font-size:10.5px;">Bit Score:
          <select class="filter-select" id="customFilter_bit_score" onchange="onIntersectionCustomChange('bit_score', this.value)">
            <option value="all" ${searchIntersection.custom.bit_score==='all'?'selected':''}>All Bit Scores</option>
            <option value="high" ${searchIntersection.custom.bit_score==='high'?'selected':''}>High (≥150)</option>
            <option value="med" ${searchIntersection.custom.bit_score==='med'?'selected':''}>Medium (100–150)</option>
            <option value="low" ${searchIntersection.custom.bit_score==='low'?'selected':''}>Low (&lt;100)</option>
          </select>
        </label>
        <label style="color:#94a3b8; font-size:10.5px;">E-value:
          <select class="filter-select" id="customFilter_evalue" onchange="onIntersectionCustomChange('evalue', this.value)">
            <option value="all" ${searchIntersection.custom.evalue==='all'?'selected':''}>All E-values</option>
            <option value="ultra" ${searchIntersection.custom.evalue==='ultra'?'selected':''}>Ultra (≤1e-30)</option>
            <option value="sig" ${searchIntersection.custom.evalue==='sig'?'selected':''}>Significant (1e-30..1e-5)</option>
            <option value="fail" ${searchIntersection.custom.evalue==='fail'?'selected':''}>Failed (&gt;1e-5)</option>
          </select>
        </label>
        <button class="mini-btn" onclick="resetSearchCustomFilters()" style="margin-left:auto; font-size:10.5px; border:1px solid #334155;">↺ Reset Filters</button>
      </div>

      <!-- Row 4: Legend Bar -->
      <div id="scatterLegend" style="width:100%; display:flex; gap:12px; font-size:10.5px; padding:4px 8px; margin-bottom:6px; background:#050811; border-radius:4px; border:1px solid #1e293b; overflow-x:auto; white-space:nowrap;">
        ${getScatterLegendHTML(searchScatterMode)}
      </div>

      <!-- Row 5: Canvas Area -->
      <div style="position:relative; width:100%; display:block;">
        <canvas id="canvasSearchScatter" class="interactive-canvas" style="width:100%; height:380px; display:block;"></canvas>
        <div id="scatterTooltip" class="scatter-floating-tooltip"></div>
      </div>

      <!-- Row 6: Intersection Biological Intuition & Impact Card -->
      <div id="scatterIntersectionCard" class="intersection-intuition-card">
        <div class="intersection-intuition-header">
          <div class="intersection-intuition-title" id="interCardTitle">
            ${intuition.title}
          </div>
          <div style="display:flex; align-items:center; gap:8px;">
            <span class="intersection-count-badge" id="interCardBadge">
              ${matchCount} / ${totalCount} hits (${pct}%)
            </span>
            <button class="mini-btn" onclick="viewIntersectionInTable()" style="font-size:10.5px; border:1px solid rgba(56,189,248,0.3); color:#38bdf8; background:rgba(56,189,248,0.08);">
              📋 View in Table Below
            </button>
          </div>
        </div>
        <div id="interCardDesc" style="color:#cbd5e1; font-size:11px;">
          ${intuition.desc}
        </div>
      </div>

      <!-- Row 7: Hover Status Bar -->
      <div id="scatterHoverInfo" class="scatter-status-bar">Hover any hit point to inspect • Scroll wheel to zoom • Drag to pan • Double-click to reset</div>
    </div>
  `;
}

function renderTableCardHTML(card, d) {
  if (d.table_mode === 'search_hits_tabs') {
    const sel = d.selected_table || [];
    const allHits = getAllSearchHitRecords();
    const interMatches = allHits.filter(matchesHitIntersection);
    const hasIntersection = searchIntersection.preset === 'custom';

    return `
      <div class="canvas-toolbar" style="margin-bottom:8px; gap:6px;">
        <div class="btn-group">
          <button class="mini-btn ${searchTableTab==='selected'?'active':''}" id="tabBtnSel" onclick="switchSearchTab('selected')">
            ✅ Selected Homologs (${sel.length})
          </button>
          <button class="mini-btn ${searchTableTab==='intersection'?'active':''}" id="tabBtnInter" onclick="switchSearchTab('intersection')" style="${hasIntersection ? 'border:1px solid #38bdf8; color:#38bdf8;' : ''}">
            🔬 Custom Intersection (${interMatches.length})
          </button>
        </div>
      </div>
      <div class="table-container" id="searchHitsTableBody">
        ${buildSearchHitsTableRows(d)}
      </div>
    `;
  } else if (d.table_mode === 'top_contacts') {
    const contacts = d.contacts || [];
    const rows = contacts.map(c => {
      const pillClass = c.type === 'tp' ? 'pill-tp' : (c.type === 'near' ? 'pill-near' : 'pill-fp');
      const statusText = c.type === 'tp' ? 'TRUE CONTACT (<8Å)' : (c.type === 'near' ? 'NEAR (8-12Å)' : 'FALSE POS (>=12Å)');
      return `
        <tr data-score="${c.score}" onclick="broadcastPairSelect(${c.pos1}, ${c.pos2}, ${c.score}, ${c.distance}, '${c.type}')">
          <td><b>#${c.rank}</b></td>
          <td><b>Pos ${c.pos1} (${c.aa1})</b> <span style="color:var(--text-muted);">[PDB:${c.pdb_res1 ?? '-'}]</span></td>
          <td><b>Pos ${c.pos2} (${c.aa2})</b> <span style="color:var(--text-muted);">[PDB:${c.pdb_res2 ?? '-'}]</span></td>
          <td style="font-family:monospace; font-weight:700; color:#38bdf8;">${c.score.toFixed(4)}</td>
          <td style="font-family:monospace; font-weight:700;">${c.distance.toFixed(2)} Å</td>
          <td><span class="status-pill ${pillClass}">${statusText}</span></td>
          <td>|i - j| = ${c.separation}</td>
        </tr>
      `;
    }).join('');
    return `
      <div class="table-container">
        <table id="topContactsTable">
          <thead>
            <tr>
              <th>Rank</th>
              <th>Residue 1 (MSA / PDB)</th>
              <th>Residue 2 (MSA / PDB)</th>
              <th>PHACE Score (WCCC)</th>
              <th>Physical Cβ–Cβ Dist</th>
              <th>Validation Status</th>
              <th>Seq Separation</th>
            </tr>
          </thead>
          <tbody>${rows}</tbody>
        </table>
      </div>
    `;
  }
  return '';
}

function sortSearchTable(col) {
  if (searchTableSort.col === col) {
    searchTableSort.dir = searchTableSort.dir === 'desc' ? 'asc' : 'desc';
  } else {
    searchTableSort.col = col;
    searchTableSort.dir = (col === 'evalue') ? 'asc' : 'desc';
  }
  const step = currentManifest ? currentManifest.steps[currentStepIndex] : null;
  const card = step ? step.visualizations.find(c => c.card_id === 'search_hits_table_card') : null;
  if (card) {
    document.getElementById(`body_${card.card_id}`).innerHTML = renderTableCardHTML(card, card.data);
  }
}

function buildSearchHitsTableRows(d) {
  let list = [];
  const isInter = searchTableTab === 'intersection';

  if (isInter) {
    const allHits = getAllSearchHitRecords();
    list = allHits.filter(matchesHitIntersection);
  } else {
    list = d.selected_table || [];
  }

  // Sort list by active column
  if (searchTableSort.col) {
    const mult = searchTableSort.dir === 'asc' ? 1 : -1;
    list = [...list].sort((a, b) => {
      let valA = Number(a[searchTableSort.col]) || 0;
      let valB = Number(b[searchTableSort.col]) || 0;
      return (valA - valB) * mult;
    });
  }

  const rows = list.map((r, i) => {
    let pill = 'pill-fp';
    if (r.status === 'selected') pill = 'pill-tp';
    else if (r.status === 'excl_cov') pill = 'pill-near';
    else if (r.status === 'excl_cap') pill = 'pill-near';

    const isTargetSel = selectedScatterTarget && r.target === selectedScatterTarget;
    const rowBg = isTargetSel ? 'background: rgba(253, 224, 71, 0.15);' : '';

    return `
      <tr style="${rowBg} cursor:pointer;" onclick="focusScatterHit('${r.target}', ${r.identity}, ${r.coverage})" title="Click to zoom & highlight in scatter plot">
        <td>${r.sequence_id || ('#' + (i + 1))}</td>
        <td style="font-family:monospace; font-weight:600; color:#e2e8f0;">
          ${isTargetSel ? '👉 <span style="color:#fde047;">' + r.target + '</span>' : r.target}
        </td>
        <td>
          <span style="display:inline-block; padding:1px 6px; border-radius:3px; font-size:10px; font-weight:600; background:${(r.source && r.source.includes('UniRef')) ? 'rgba(56,189,248,0.15)' : 'rgba(168,85,247,0.15)'}; color:${(r.source && r.source.includes('UniRef')) ? '#38bdf8' : '#c084fc'};">
            ${r.source}
          </span>
        </td>
        <td style="font-family:monospace;"><b>${(r.identity * 100).toFixed(1)}%</b></td>
        <td style="font-family:monospace;"><b>${(r.coverage * 100).toFixed(1)}%</b> <span style="color:var(--text-muted); font-size:10px;">(${r.q_span || '-'})</span></td>
        <td style="font-family:monospace; color:#38bdf8;">${r.evalue !== undefined ? Number(r.evalue).toExponential(2) : '-'}</td>
        <td style="font-family:monospace; font-weight:700; color:#34d399;">${r.bit_score ?? '-'}</td>
        <td>
          <span class="status-pill ${pill}">${(r.status || 'EXCLUDED').replace('excl_', '').toUpperCase()}</span>
          <span style="color:#cbd5e1; margin-left:6px; font-size:11px;">${r.reason || ''}</span>
        </td>
      </tr>
    `;
  }).join('');

  const sortArrow = col => {
    if (searchTableSort.col !== col) return '<span style="opacity:0.35; font-size:10px;"> ↕</span>';
    return searchTableSort.dir === 'asc' ? ' <span style="color:#38bdf8; font-size:10px;">▲</span>' : ' <span style="color:#38bdf8; font-size:10px;">▼</span>';
  };

  const intuition = SEARCH_INTERSECTION_INTUITIONS[searchIntersection.preset] || SEARCH_INTERSECTION_INTUITIONS.all;
  const interHeader = isInter ? `
    <div style="padding:6px 12px; background:rgba(56,189,248,0.08); border-bottom:1px solid rgba(56,189,248,0.2); font-size:11px; color:#94a3b8; display:flex; justify-content:space-between; align-items:center;">
      <span>Showing <b>${list.length}</b> hits matching <b>${intuition.title}</b>. Click any row to center and highlight in the scatter plot.</span>
    </div>
  ` : '';

  return `
    ${interHeader}
    <table>
      <thead>
        <tr>
          <th># / ID</th>
          <th>Database Target Accession</th>
          <th>Source DB</th>
          <th onclick="sortSearchTable('identity')" style="cursor:pointer;" title="Click to sort by identity">Seq Identity${sortArrow('identity')}</th>
          <th onclick="sortSearchTable('coverage')" style="cursor:pointer;" title="Click to sort by coverage">Query Coverage${sortArrow('coverage')}</th>
          <th onclick="sortSearchTable('evalue')" style="cursor:pointer;" title="Click to sort by E-value">E-value${sortArrow('evalue')}</th>
          <th onclick="sortSearchTable('bit_score')" style="cursor:pointer;" title="Click to sort by bit score">Bit Score${sortArrow('bit_score')}</th>
          <th>Decision & Exact Reason</th>
        </tr>
      </thead>
      <tbody>${rows || '<tr><td colspan="8" style="text-align:center; color:var(--text-muted); padding:24px;">No records match this filter / intersection criteria.</td></tr>'}</tbody>
    </table>
  `;
}

// ----------------------------------------------------------------------------
// STEP 2 Cards: MSA Depth/Entropy Profile & Interactive Masking Viewer
// ----------------------------------------------------------------------------
function renderMsaProfileHTML(card, d) {
  const snippets = d.script_snippets || [];
  const drawers = snippets.map(s => `
    <details class="script-drawer">
      <summary>📜 Inspect Transformation Code (${s.file}:${s.start_line}-${s.end_line})</summary>
      <pre>${escapeHtml(s.code)}</pre>
    </details>
  `).join('');

  const neff = d.neff_analysis || {};
  let neffHtml = '';
  if (neff.neff) {
    const ratingColors = {
      high: { border: '#10b981', bg: 'rgba(16,185,129,0.12)', text: '#34d399', badge: '🟢 High Diversity (Optimal for Coevolution)' },
      moderate: { border: '#f59e0b', bg: 'rgba(245,158,11,0.12)', text: '#fbbf24', badge: '🟡 Moderate Diversity' },
      low: { border: '#f87171', bg: 'rgba(239,68,68,0.12)', text: '#f87171', badge: '🔴 Low Diversity (Redundancy Dampens Signal)' },
      critical: { border: '#ef4444', bg: 'rgba(239,68,68,0.22)', text: '#fca5a5', badge: '⛔ Critical Starvation (Insufficient Samples)' }
    };
    const rat = ratingColors[neff.diversity_rating] || ratingColors.moderate;

    const hist = neff.sim_histogram || [];
    const maxH = Math.max(1, ...hist);
    const histBars = hist.map((cnt, binIdx) => {
      const pct = (cnt / (hist.reduce((a, b) => a + b, 0) || 1) * 100).toFixed(1);
      const label = `${binIdx * 10}-${(binIdx + 1) * 10}%`;
      return `
        <div style="flex:1; display:flex; flex-direction:column; align-items:center; gap:2px;" title="Homolog Pairwise Sim ${label}: ${cnt.toLocaleString()} pairs (${pct}%)">
          <div style="height:36px; width:100%; display:flex; align-items:flex-end; background:#060a14; border-radius:2px;">
            <div style="width:100%; height:${Math.max(2, (cnt / maxH) * 36)}px; background:${binIdx >= 8 ? '#f59e0b' : (binIdx <= 3 ? '#38bdf8' : '#10b981')}; border-radius:2px;"></div>
          </div>
          <span style="font-size:8px; color:#64748b; font-family:monospace;">${binIdx * 10}%</span>
        </div>
      `;
    }).join('');

    neffHtml = `
      <div style="background:#090e1a; border:1px solid #1e293b; border-radius:8px; padding:12px; margin-bottom:12px;">
        <div style="display:flex; justify-content:space-between; align-items:center; margin-bottom:8px; border-bottom:1px solid #1e293b; padding-bottom:6px; flex-wrap:wrap; gap:8px;">
          <div style="display:flex; align-items:center; gap:8px;">
            <span style="font-weight:700; color:#f8fafc; font-size:12.5px;">🧬 Informational Depth &amp; Sequence Redundancy Analysis (Neff &amp; Neff/L)</span>
            <span style="color:${rat.text}; background:${rat.bg}; border:1px solid ${rat.border}; font-size:11px; font-weight:700; padding:2px 8px; border-radius:4px;">${rat.badge}</span>
          </div>
          <span style="font-size:11px; color:#94a3b8;">Clustering Threshold: <b>&theta; = ${neff.theta || 0.80} (80% Identity)</b></span>
        </div>
        <div style="display:grid; grid-template-columns: repeat(auto-fit, minmax(170px, 1fr)); gap:10px; font-size:11.5px; margin-bottom:10px;">
          <div style="background:#060a14; padding:8px; border-radius:5px; border:1px solid #1e293b;">
            <div style="color:#94a3b8; font-size:10px; text-transform:uppercase;">Raw Sequences (M)</div>
            <div style="font-size:16px; font-weight:700; color:#f8fafc; font-family:monospace;">${(d.n_sequences || 0).toLocaleString()}</div>
            <div style="font-size:10px; color:#64748b;">Aligned family size</div>
          </div>
          <div style="background:#060a14; padding:8px; border-radius:5px; border:1px solid #1e293b;">
            <div style="color:#94a3b8; font-size:10px; text-transform:uppercase;">Effective Count (Neff)</div>
            <div style="font-size:16px; font-weight:700; color:${rat.text}; font-family:monospace;">${neff.neff.toLocaleString()}</div>
            <div style="font-size:10px; color:#64748b;">Independent phylogenetic weight</div>
          </div>
          <div style="background:#060a14; padding:8px; border-radius:5px; border:1px solid #1e293b;">
            <div style="color:#94a3b8; font-size:10px; text-transform:uppercase;">Informational Depth (Neff/L)</div>
            <div style="font-size:16px; font-weight:700; color:${rat.text}; font-family:monospace;">${neff.neff_l.toFixed(3)} <span style="font-size:11px; color:#94a3b8;">(Neff/&radic;L: ${neff.neff_sqrt_l})</span></div>
            <div style="font-size:10px; color:#64748b;">Diversity per query residue</div>
          </div>
          <div style="background:#060a14; padding:8px; border-radius:5px; border:1px solid #1e293b;">
            <div style="color:#94a3b8; font-size:10px; text-transform:uppercase;">Mean Homolog Pairwise ID</div>
            <div style="font-size:16px; font-weight:700; color:#38bdf8; font-family:monospace;">${(neff.mean_pairwise_sim * 100).toFixed(1)}%</div>
            <div style="font-size:10px; color:#64748b;">Median: ${(neff.median_pairwise_sim * 100).toFixed(1)}%</div>
          </div>
        </div>
        <div style="background:#060a14; border:1px solid #1e293b; border-radius:5px; padding:8px 10px;">
          <div style="display:flex; justify-content:space-between; align-items:center; margin-bottom:4px;">
            <span style="font-size:10.5px; font-weight:600; color:#cbd5e1;">📊 Homolog Pairwise Identity Distribution (Clustering Profile):</span>
            <span style="font-size:10px; color:#94a3b8;">High density above 80% indicates repetitive species sampling</span>
          </div>
          <div style="display:flex; gap:4px; align-items:flex-end;">${histBars}</div>
        </div>
      </div>
    `;
  }

  const tl = d.trimming_ledger || {};
  const hasA3m = tl.a3m_direct_comparison && tl.a3m_direct_comparison.cell_agreement_pct !== undefined;
  const a3mAgreed = hasA3m ? tl.a3m_direct_comparison.cell_agreement_pct : null;
  const isDistorted = hasA3m && a3mAgreed < 92.0;

  const ledgerHtml = tl.total_homolog_residues ? `
    <div style="background:#090e1a; border:1px solid #1e293b; border-radius:8px; padding:12px; margin-bottom:12px;">
      <div style="display:flex; justify-content:space-between; align-items:center; margin-bottom:8px; border-bottom:1px solid #1e293b; padding-bottom:6px; flex-wrap:wrap; gap:8px;">
        <span style="font-weight:700; color:#f8fafc; font-size:12.5px;">📑 Query-Anchored Trimming &amp; Realignment Ledger</span>
        ${hasA3m ? (isDistorted ?
          `<span style="color:#f87171; background:rgba(239,68,68,0.15); border:1px solid rgba(239,68,68,0.3); font-size:11px; font-weight:700; padding:2px 8px; border-radius:4px;">⚠️ Realignment Distortion: MAFFT introduced ${tl.a3m_direct_comparison.mean_mismatches_per_sequence} mismatches/seq vs ColabFold match states!</span>` :
          `<span style="color:#34d399; background:rgba(16,185,129,0.12); border:1px solid rgba(16,185,129,0.3); font-size:11px; font-weight:700; padding:2px 8px; border-radius:4px;">🟢 Faithful Alignment (${a3mAgreed}% ColabFold Match Agreement)</span>`
        ) : ''}
      </div>
      <div style="display:grid; grid-template-columns: repeat(auto-fit, minmax(180px, 1fr)); gap:10px; font-size:11.5px;">
        <div style="background:#060a14; padding:8px; border-radius:5px; border:1px solid #1e293b;">
          <div style="color:#94a3b8; font-size:10px; text-transform:uppercase;">Residues In (Homologs)</div>
          <div style="font-size:15px; font-weight:700; color:#f8fafc; font-family:monospace;">${tl.total_homolog_residues.toLocaleString()}</div>
        </div>
        <div style="background:#060a14; padding:8px; border-radius:5px; border:1px solid #1e293b;">
          <div style="color:#94a3b8; font-size:10px; text-transform:uppercase;">Residues Kept (Trimmed)</div>
          <div style="font-size:15px; font-weight:700; color:#34d399; font-family:monospace;">${tl.total_trimmed_residues.toLocaleString()}</div>
        </div>
        <div style="background:#060a14; padding:8px; border-radius:5px; border:1px solid #1e293b;">
          <div style="color:#94a3b8; font-size:10px; text-transform:uppercase;">Residues Discarded</div>
          <div style="font-size:15px; font-weight:700; color:${tl.overall_fraction_lost > 0.05 ? '#f87171' : '#fbbf24'}; font-family:monospace;">
            ${(tl.total_residues_lost || 0).toLocaleString()} <span style="font-size:11px; font-weight:500;">(${(tl.overall_fraction_lost * 100).toFixed(2)}%)</span>
          </div>
        </div>
        ${hasA3m ? `
          <div style="background:#060a14; padding:8px; border-radius:5px; border:1px solid #1e293b;">
            <div style="color:#94a3b8; font-size:10px; text-transform:uppercase;">A3M vs MAFFT Agreement</div>
            <div style="font-size:15px; font-weight:700; color:${isDistorted ? '#f87171' : '#38bdf8'}; font-family:monospace;">
              ${a3mAgreed}% <span style="font-size:11px; font-weight:500;">(${tl.a3m_direct_comparison.mean_mismatches_per_sequence} mis/seq)</span>
            </div>
          </div>
        ` : ''}
      </div>
    </div>
  ` : '';

  return `
    ${neffHtml}
    ${ledgerHtml}
    <div class="canvas-wrap">
      <div class="canvas-toolbar">
        <div style="font-size:12px; color:#cbd5e1;">
          <b>Top Track:</b> Alignment Occupancy % (Green) vs Gap % &nbsp;|&nbsp;
          <b>Middle Track:</b> Shannon Entropy (Bits, Cyan) &nbsp;|&nbsp;
          <b>Bottom Track:</b> Removed Insertions (Purple) &amp; PHACE Masked Cells (Red)
        </div>
        <div id="msaProfileHover" style="font-size:12px; color:#38bdf8; font-family:monospace;">Click any column (1..${d.trimmed_cols}) to inspect</div>
      </div>
      <canvas id="canvasMsaProfile" class="interactive-canvas" width="1120" height="260"></canvas>
    </div>
    ${drawers}
  `;
}

function renderMsaViewerHTML(card, d) {
  const events = d.masking_events || [];
  const fullAli = d.full_alignment || {};
  const nSeqs = (fullAli.seq_ids ? fullAli.seq_ids.length : (d.alignment_rows ? d.alignment_rows.length : (d.n_sequences || 0)));
  const L = d.trimmed_cols || (d.position_profiles ? d.position_profiles.length : 0);

  const eventRows = events.map(ev => `
    <tr onclick="broadcastEntitySelect('residue', ${ev.pos})">
      <td><b>Pos ${ev.pos} (${ev.query_aa})</b></td>
      <td><span class="status-pill pill-fp">${ev.masked_count} cells masked (${ev.masked_pct}%)</span></td>
      <td style="font-family:monospace;">${ev.masked_aas}</td>
      <td style="font-family:monospace; color:#94a3b8;">${ev.sample_sequences}</td>
      <td style="white-space:normal; max-width:450px; color:#cbd5e1;">${ev.rule}</td>
    </tr>
  `).join('');

  return `
    <div class="canvas-wrap" style="margin-bottom:12px;">
      <div class="canvas-toolbar" style="flex-wrap:wrap; gap:8px;">
        <div class="btn-group">
          <button id="btnMsaColor_chemistry" class="mini-btn ${msaViewerColorMode==='chemistry'?'active':''}" onclick="setMsaColorMode('chemistry')">🎨 Chemistry</button>
          <button id="btnMsaColor_identity" class="mini-btn ${msaViewerColorMode==='identity'?'active':''}" onclick="setMsaColorMode('identity')">🎯 ID to Query</button>
          <button id="btnMsaColor_masked_only" class="mini-btn ${msaViewerColorMode==='masked_only'?'active':''}" onclick="setMsaColorMode('masked_only')">🛡️ Masked Only</button>
        </div>
        <div class="btn-group">
          <button id="btnMsaFilter_all" class="mini-btn ${msaViewerFilterMode==='all'?'active':''}" onclick="setMsaFilterMode('all')">All Homologs (${nSeqs})</button>
          <button id="btnMsaFilter_masked_only" class="mini-btn ${msaViewerFilterMode==='masked_only'?'active':''}" onclick="setMsaFilterMode('masked_only')">Only Masked Homologs (${d.sequences_with_masking || 0})</button>
        </div>
        <div style="display:flex; align-items:center; gap:6px;">
          <span style="font-size:11px; color:#94a3b8;">Col:</span>
          <input type="range" id="msaColSlider" min="0" max="${Math.max(0, L - 55)}" value="${msaViewerStartCol}" oninput="setMsaColOffset(this.value)" style="width:90px;">
          <span style="font-size:11px; color:#94a3b8;">Seq:</span>
          <input type="range" id="msaSeqSlider" min="0" max="${Math.max(0, nSeqs - 18)}" value="${msaViewerStartRow}" oninput="setMsaRowOffset(this.value)" style="width:90px;">
        </div>
        <div id="msaCellHoverHUD" style="font-size:11.5px; color:#38bdf8; font-family:monospace; margin-left:auto;">
          Hover over cells to inspect residue &amp; PHACE masking status
        </div>
      </div>

      <!-- Overview Minimap Canvas (1px per residue, all sequences) -->
      <div style="margin-bottom:6px; background:#040711; border:1px solid #1e293b; border-radius:4px; padding:4px;">
        <div style="display:flex; justify-content:space-between; align-items:center; margin-bottom:2px; font-size:10px; color:#94a3b8;">
          <span>🗺️ <b>Full Alignment Minimap (${nSeqs} sequences &times; ${L} positions)</b> — Drag or click box to navigate</span>
          <span id="msaMinimapCoord">Showing Pos ${msaViewerStartCol + 1}..${Math.min(L, msaViewerStartCol + 55)} | Seqs ${msaViewerStartRow + 1}..${Math.min(nSeqs, msaViewerStartRow + 18)} of ${nSeqs}</span>
        </div>
        <canvas id="canvasMsaMinimap" class="interactive-canvas" width="1120" height="75" style="display:block; width:100%; height:75px; cursor:crosshair;"></canvas>
      </div>

      <!-- Detailed Alignment Matrix Canvas -->
      <div style="background:#090e1a; border:1px solid #1e293b; border-radius:4px;">
        <canvas id="canvasMsaGrid" class="interactive-canvas" width="1120" height="420" style="display:block; width:100%; height:420px;"></canvas>
      </div>
    </div>

    <!-- PHACE Masking Audit Table -->
    <details class="script-drawer" ${events.length > 0 ? 'open' : ''}>
      <summary>🛡️ PHACE_Codes/MSA_Masking.R Column Audit (${events.length} columns affected)</summary>
      <div class="table-container" style="max-height:190px; margin-top:8px;">
        <table>
          <thead>
            <tr>
              <th>MSA Column</th>
              <th>Cells Masked</th>
              <th>Original Amino Acids Masked</th>
              <th>Affected Homolog IDs</th>
              <th>Masking Rule Triggered in MSA_Masking.R</th>
            </tr>
          </thead>
          <tbody>${eventRows || '<tr><td colspan="5">No cells masked.</td></tr>'}</tbody>
        </table>
      </div>
    </details>
  `;
}

// ----------------------------------------------------------------------------
// STEP 3 Cards: Interactive Phylogram & Evolutionary Model (LG+R4)
// ----------------------------------------------------------------------------
function renderTreeViewHTML(card, d) {
  return `
    <div class="canvas-wrap">
      <div class="canvas-toolbar">
        <div class="btn-group">
          <button class="mini-btn ${treeColorMode==='identity'?'active':''}" onclick="setTreeColorMode('identity')">Color Leaves by Identity %</button>
          <button class="mini-btn ${treeColorMode==='source'?'active':''}" onclick="setTreeColorMode('source')">Color by DB (UniRef vs Env)</button>
        </div>
        <div class="btn-group">
          <button class="mini-btn" onclick="adjustTreeZoom(1.25)">➕ Zoom Height</button>
          <button class="mini-btn" onclick="adjustTreeZoom(0.8)">➖ Compact</button>
          <button class="mini-btn" onclick="adjustTreeZoom(0)">Reset</button>
        </div>
        <div id="treeHoverInfo" style="font-size:11.5px; color:#38bdf8; font-family:monospace;">⭐ Query highlighted in Gold</div>
      </div>
      <div style="width:100%; max-height:460px; overflow:auto; border:1px solid #1e293b; border-radius:4px;">
        <canvas id="canvasTreePhylogram" class="interactive-canvas" width="680" height="720"></canvas>
      </div>
    </div>
  `;
}

function renderModelStatsHTML(card, d) {
  const iq = d.iqtree || {};
  const ts = d.tree_summary || {};
  const cats = iq.rate_categories || [];
  const maxRate = Math.max(1, ...cats.map(c => c.relative_rate));

  const catBars = cats.map(c => `
    <div style="margin-bottom:8px; font-size:12px;">
      <div style="display:flex; justify-content:space-between; margin-bottom:2px;">
        <span><b>Site Category ${c.category}</b> (${(c.proportion * 100).toFixed(1)}% of sites)</span>
        <span style="font-family:monospace; color:#38bdf8;">Relative Rate = <b>${c.relative_rate.toFixed(4)}</b></span>
      </div>
      <div style="background:#090d16; height:14px; border-radius:4px; overflow:hidden; border:1px solid #1e293b;">
        <div style="width:${(c.relative_rate / maxRate) * 100}%; height:100%; background:linear-gradient(90deg, #3b82f6, #38bdf8);"></div>
      </div>
    </div>
  `).join('');

  const relRows = (ts.closest_relatives || []).slice(0, 8).map(r => `
    <tr>
      <td style="font-weight:600; color:#38bdf8;">${r.name}</td>
      <td style="font-family:monospace;">${r.target}</td>
      <td>${r.source}</td>
      <td style="font-family:monospace;">${(r.identity * 100).toFixed(1)}%</td>
      <td style="font-family:monospace;">${r.patristic_to_query.toFixed(3)}</td>
    </tr>
  `).join('');

  return `
    <div style="display:flex; flex-direction:column; gap:10px;">
      <div style="background:#090d16; border:1px solid #1e293b; border-radius:6px; padding:12px;">
        <div style="font-size:13px; font-weight:700; color:#f8fafc; margin-bottom:8px;">
          🧬 Substitution Model: <span style="color:#38bdf8;">${iq.model || 'LG+R4'}</span> (FreeRate 4 Categories)
        </div>
        ${catBars}
        <div style="display:grid; grid-template-columns:1fr 1fr; gap:6px; margin-top:10px; font-size:11.5px; color:#cbd5e1;">
          <div>• Log-Likelihood: <b>${iq.log_likelihood ? iq.log_likelihood.toLocaleString() : 'N/A'}</b></div>
          <div>• AIC / BIC: <b>${iq.aic ? Math.round(iq.aic).toLocaleString() : '-'} / ${iq.bic ? Math.round(iq.bic).toLocaleString() : '-'}</b></div>
          <div>• Parsimony Informative: <b>${iq.parsimony_informative_sites ?? '-'} sites</b></div>
          <div>• Internal Branch Share: <b>${iq.internal_branch_pct ?? '-'}%</b></div>
        </div>
      </div>

      <div style="font-size:12px; font-weight:700; color:#cbd5e1;">🌿 Closest Evolutionary Relatives to Query (by Patristic Tree Distance)</div>
      <div class="table-container" style="max-height:175px;">
        <table>
          <thead><tr><th>Leaf ID</th><th>Target Accession</th><th>Source</th><th>Identity</th><th>Patristic Dist</th></tr></thead>
          <tbody>${relRows}</tbody>
        </table>
      </div>

      <details class="script-drawer">
        <summary>🎓 Educational Guide: How IQ-TREE, LG+R4 &amp; Midpoint Rooting Work (Click to Expand/Hide)</summary>
        <div style="font-size:12px; color:#cbd5e1; line-height:1.55; margin-top:8px; display:flex; flex-direction:column; gap:6px;">
          <p><b>1. Why LG+R4?</b> The <b>LG (Le-Gascuel)</b> matrix models empirical amino-acid exchangeability across globular proteins. The <b>+R4 (FreeRate)</b> model relaxes the standard Gamma assumption by learning 4 unconstrained site rate categories directly from the MSA: Category 1 captures ultra-conserved core/catalytic sites (rate ~0.08), while Category 4 captures rapidly mutating surface loops (rate ~1.9).</p>
          <p><b>2. Why Midpoint Rooting?</b> Maximum-likelihood trees under reversible Markov models are intrinsically unrooted. <code>midpoint_root_tree()</code> in <code>expanded_homolog_search.py</code> places the root halfway between the two most divergent leaves in the family so parent-to-child branch transitions in PHACE are oriented consistently from ancient ancestors to modern tips.</p>
          <p><b>3. Why Do We Need a Tree for Coevolution?</b> Without a tree, two positions that differ between Clade A and Clade B look "correlated" even if they only mutated once on the branch separating the two clades (phylogenetic confounding). PHACE maps substitutions onto specific tree branches so only <i>independent, co-occurring branch changes</i> produce high scores.</p>
        </div>
      </details>
    </div>
  `;
}

// ----------------------------------------------------------------------------
// STEP 4 Cards: PHACE Raw Heatmap & Tolerance / MSA1 / TotalChange Inspector
// ----------------------------------------------------------------------------
function renderPhaceHeatmapHTML(card, d) {
  const topPairs = (d.raw_top_pairs || []).slice(0, 12).map(p => `
    <tr onclick="broadcastPairSelect(${p.pos1}, ${p.pos2}, ${p.score})">
      <td>#${p.rank}</td>
      <td><b>${p.pos1}${p.aa1} – ${p.pos2}${p.aa2}</b></td>
      <td style="font-family:monospace; color:#38bdf8; font-weight:700;">${p.score.toFixed(4)}</td>
      <td>sep ${p.separation}</td>
    </tr>
  `).join('');

  return `
    <div style="display:grid; grid-template-columns: 1fr 240px; gap:12px; align-items:start;">
      <div class="canvas-wrap">
        <div class="canvas-toolbar">
          <span style="font-size:11.5px; color:#cbd5e1;">L×L Matrix (${d.active_pairs_count.toLocaleString()} active pairs, ${d.inactive_pairs_count.toLocaleString()} invariant = -1)</span>
          <span id="phaceHeatmapHover" style="font-size:11.5px; color:#38bdf8; font-family:monospace;">Click (i, j) to inspect</span>
        </div>
        <canvas id="canvasPhaceHeatmap" class="interactive-canvas" width="420" height="420"></canvas>
      </div>
      <div style="display:flex; flex-direction:column; gap:8px;">
        <div style="font-size:12px; font-weight:700; color:#f8fafc;">Top Raw PHACE Pairs (sep &ge; 6)</div>
        <div class="table-container" style="max-height:390px;">
          <table>
            <thead><tr><th>#</th><th>Pair</th><th>WCCC</th><th>Sep</th></tr></thead>
            <tbody>${topPairs}</tbody>
          </table>
        </div>
      </div>
    </div>
  `;
}

function renderToleranceHeatmapHTML(card, d) {
  const snippets = d.script_snippets || [];
  const drawers = snippets.map(s => `
    <details class="script-drawer">
      <summary>📜 Inspect PHACE R Code (${s.file}:${s.start_line}-${s.end_line})</summary>
      <pre>${escapeHtml(s.code)}</pre>
    </details>
  `).join('');

  return `
    <div style="display:grid; grid-template-columns: 1fr 340px; gap:14px;">
      <div class="canvas-wrap">
        <div class="canvas-toolbar">
          <span style="font-size:12px; color:#cbd5e1;">
            <b>Top:</b> 20-AA Evolutionary Tolerance Matrix (<code>ToleranceScores/${currentManifest.target_id}.csv</code>) &nbsp;|&nbsp;
            <b>Bottom:</b> Branch Change Activity (<code>TotalChange.RData</code>)
          </span>
          <span id="tolHoverInfo" style="font-size:11.5px; color:#38bdf8; font-family:monospace;">Click column to inspect residue tolerance</span>
        </div>
        <canvas id="canvasToleranceHeatmap" class="interactive-canvas" width="760" height="340"></canvas>
      </div>
      <div id="residueToleranceDetailBox" style="background:#090d16; border:1px solid #1e293b; border-radius:6px; padding:12px; display:flex; flex-direction:column; gap:8px;">
        <!-- Populated dynamically for selectedResidue -->
      </div>
    </div>
    ${drawers}
  `;
}

// ----------------------------------------------------------------------------
// STEP 5 Cards: Candidate PDB Screening Table & 1:1 Coordinate Map
// ----------------------------------------------------------------------------
function renderCandidateTableHTML(card, d) {
  const cands = d.candidates || [];
  const rows = cands.map(c => {
    const pill = c.status === 'selected' ? 'pill-selected' : (c.status === 'passed' ? 'pill-passed' : 'pill-rejected');
    return `
      <tr>
        <td style="font-family:monospace; font-weight:700; font-size:13px; color:#38bdf8;">${c.pdb}</td>
        <td><span class="status-pill ${pill}">${c.status}</span></td>
        <td style="font-family:monospace;"><b>${c.chain}</b></td>
        <td style="font-family:monospace;">${c.identity !== null ? c.identity + '%' : '-'}</td>
        <td style="font-family:monospace;">${c.coverage !== null ? c.coverage + '%' : '-'}</td>
        <td style="font-family:monospace;">${c.resolution !== null ? (c.resolution >= 900 ? 'NMR/NA' : c.resolution + ' Å') : '-'}</td>
        <td style="white-space:normal; color:#cbd5e1;">${c.note}</td>
      </tr>
    `;
  }).join('');

  return `
    <div class="table-container" style="max-height:320px;">
      <table>
        <thead>
          <tr>
            <th>PDB ID</th>
            <th>Status</th>
            <th>Chain</th>
            <th>Identity</th>
            <th>Coverage</th>
            <th>Resolution</th>
            <th>Screening Audit Note / Rejection Reason</th>
          </tr>
        </thead>
        <tbody>${rows}</tbody>
      </table>
    </div>
    ${d.script_snippet ? `
      <details class="script-drawer">
        <summary>📜 Inspect Structure Screening Code (${d.script_snippet.file}:${d.script_snippet.start_line}-${d.script_snippet.end_line})</summary>
        <pre>${escapeHtml(d.script_snippet.code)}</pre>
      </details>
    ` : ''}
  `;
}

function renderMappingProfileHTML(card, d) {
  const hc = d.helix_check || {};
  const isShifted = hc.is_shifted;
  const offSummary = hc.offset_summary || '1:1 Direct Coordinate Match';
  const sep1 = hc.sep1 || {};
  const sep3 = hc.sep3 || {};
  const sep4 = hc.sep4 || {};

  const mappingAuditStrip = `
    <div style="background:#090e1a; border:1px solid #1e293b; border-radius:8px; padding:12px; margin-bottom:12px;">
      <div style="display:flex; justify-content:space-between; align-items:center; margin-bottom:8px; border-bottom:1px solid #1e293b; padding-bottom:6px; flex-wrap:wrap; gap:8px;">
        <span style="font-weight:700; color:#f8fafc; font-size:12.5px;">🔬 Structural Coordinate Mapping &amp; Helix Pitch Integrity Gate</span>
        ${isShifted ?
          `<span style="color:#fbbf24; background:rgba(251,191,36,0.15); border:1px solid rgba(251,191,36,0.3); font-size:11px; font-weight:700; padding:2px 8px; border-radius:4px;">⚠️ ${escapeHtml(offSummary)}</span>` :
          `<span style="color:#34d399; background:rgba(16,185,129,0.12); border:1px solid rgba(16,185,129,0.3); font-size:11px; font-weight:700; padding:2px 8px; border-radius:4px;">🟢 1:1 Clean Index Mapping</span>`
        }
      </div>
      <div style="display:grid; grid-template-columns: repeat(auto-fit, minmax(180px, 1fr)); gap:10px; font-size:11.5px;">
        <div style="background:#060a14; padding:8px; border-radius:5px; border:1px solid #1e293b;">
          <div style="color:#94a3b8; font-size:10px; text-transform:uppercase;">Mapped Query Coverage</div>
          <div style="font-size:15px; font-weight:700; color:#38bdf8; font-family:monospace;">
            ${d.mapped_count ?? '-'} / ${d.total_positions ?? '-'} <span style="font-size:11px; font-weight:500;">(${d.fraction_mapped ?? d.alignment_coverage}%)</span>
          </div>
          <div style="color:#64748b; font-size:10px; margin-top:2px;">Target Chain: <b>${d.selected_chain || 'A'}</b> (${d.selected_pdb})</div>
        </div>
        <div style="background:#060a14; padding:8px; border-radius:5px; border:1px solid #1e293b;">
          <div style="color:#94a3b8; font-size:10px; text-transform:uppercase;">Sequence Identity</div>
          <div style="font-size:15px; font-weight:700; color:#34d399; font-family:monospace;">
            ${d.alignment_identity}%
          </div>
          <div style="color:#64748b; font-size:10px; margin-top:2px;">Method: ${d.mapping_source}</div>
        </div>
        <div style="background:#060a14; padding:8px; border-radius:5px; border:1px solid #1e293b;">
          <div style="color:#94a3b8; font-size:10px; text-transform:uppercase;">Consecutive Cβ(i)–Cβ(i+1) Gate</div>
          <div style="font-size:15px; font-weight:700; color:#34d399; font-family:monospace;">
            ${sep1.pct_in_range ?? 100}% in 3–7 Å
          </div>
          <div style="color:#64748b; font-size:10px; margin-top:2px;">Median: ${sep1.median ?? '-'} Å (${sep1.min ?? '-'}-${sep1.max ?? '-'} Å)</div>
        </div>
        <div style="background:#060a14; padding:8px; border-radius:5px; border:1px solid #1e293b;">
          <div style="color:#94a3b8; font-size:10px; text-transform:uppercase;">α-Helix Pitch (|i-j|=3, 4)</div>
          <div style="font-size:14px; font-weight:700; color:#fbbf24; font-family:monospace;">
            |i-j|=3: ${sep3.median ?? '-'} Å | |i-j|=4: ${sep4.median ?? '-'} Å
          </div>
          <div style="color:#64748b; font-size:10px; margin-top:2px;">${sep3.pct_in_range ?? '-'}% helical (|i-j|=3 in 4.5–8.5 Å)</div>
        </div>
      </div>
    </div>
  `;

  const rows = (d.mapping_rows || []).map(r => {
    const distOk = r.next_cb_dist === null || r.next_cb_dist === undefined || (r.next_cb_dist >= 3.0 && r.next_cb_dist <= 7.0);
    return `
      <tr onclick="broadcastEntitySelect('residue', ${r.pos})">
        <td><b>Pos ${r.pos}</b></td>
        <td style="font-family:monospace; font-weight:700;">${r.query_aa}</td>
        <td><span class="status-pill ${r.mapped ? 'pill-tp' : 'pill-fp'}">${r.mapped ? 'MAPPED' : 'UNMAPPED'}</span></td>
        <td style="font-family:monospace;">${r.mapped ? `${r.pdb_chain}:${r.pdb_resno}` : '-'}</td>
        <td style="font-family:monospace;">${r.structure_aa} (${r.atom_name})</td>
        <td style="font-family:monospace; color:${distOk ? '#34d399' : '#f87171'};">
          ${r.next_cb_dist !== null && r.next_cb_dist !== undefined ? r.next_cb_dist + ' Å' : '-'}
        </td>
      </tr>
    `;
  }).join('');

  return `
    ${mappingAuditStrip}
    <div class="canvas-wrap" style="margin-bottom:10px;">
      <div class="canvas-toolbar">
        <span style="font-size:11.5px; color:#cbd5e1;">Consecutive Cβ(i)–Cβ(i+1) Physical Distance (Å) — Green band marks valid 3.0–7.0 Å geometry gate</span>
        <span id="mappingHoverInfo" style="font-size:11.5px; color:#38bdf8; font-family:monospace;">Click residue to inspect</span>
      </div>
      <canvas id="canvasMappingProfile" class="interactive-canvas" width="540" height="150"></canvas>
    </div>
    <div class="table-container" style="max-height:190px;">
      <table>
        <thead>
          <tr>
            <th>MSA Pos</th>
            <th>Query AA</th>
            <th>Status</th>
            <th>PDB Chain:ResNo</th>
            <th>PDB AA (Atom)</th>
            <th>Cβ(i)–Cβ(i+1) Dist</th>
          </tr>
        </thead>
        <tbody>${rows}</tbody>
      </table>
    </div>
  `;
}

// ----------------------------------------------------------------------------
// STEP 6 Cards: 3D Structure & Atom/Bond Inspector, 2D Contact Map, Validation
// ----------------------------------------------------------------------------
function renderStructure3DHTML(card, d) {
  const isDistActive = viewer3DState.distanceMode !== 'off';
  const mc = d.methods_comparison || (currentManifest && currentManifest.steps && currentManifest.steps[currentStepIndex] && currentManifest.steps[currentStepIndex].visualizations.find(c => c.card_type === 'validation_charts')?.data?.methods_comparison);
  const activeMethod = d.active_method || 'our_phace';

  let methodRowHTML = '';
  if (mc && mc.method_order && mc.method_order.length > 0) {
    const btns = mc.method_order.map(mk => {
      const m = mc.methods[mk];
      if (!m) return '';
      const isAct = mk === activeMethod;
      let tag = '';
      if (mk === 'our_dca') tag = '⚡';
      else if (mk === 'paper_phace') tag = '📄';
      else if (mk === 'our_phace') tag = '🧬';
      else if (mk === 'paper_gaussdca') tag = '📊';
      return `
        <button class="mini-btn ${isAct ? 'active' : ''}" data-method3d="${mk}" onclick="setActiveCoevMethod('${mk}')" style="font-weight:700;">
          ${tag} ${m.label} <span style="font-family:monospace; color:${isAct ? '#fff' : '#34d399'}; font-size:10px;">(${m.prec_L5_8A}% L/5)</span>
        </button>
      `;
    }).join('');

    methodRowHTML = `
      <div style="display:flex; align-items:center; gap:8px; flex-wrap:wrap; padding-bottom:6px; margin-bottom:6px; border-bottom:1px solid #1e293b;">
        <span style="font-weight:700; color:#38bdf8; font-size:12px; display:flex; align-items:center; gap:4px;">
          🧬 3D Coevolution Method:
        </span>
        <div class="btn-group" id="group3DMethodSelector">${btns}</div>
        <button class="mini-btn ${viewer3DState.compareOverlay ? 'active' : ''}" id="btn3DCompareOverlay" onclick="toggle3DCompareOverlay()" style="border-color:#f59e0b; color:${viewer3DState.compareOverlay ? '#fff' : '#fde047'}; font-weight:700; margin-left:auto;">
          ⚡ Compare Overlay (Our DCA + Paper PHACE)
        </button>
      </div>
    `;
  }

  return `
    <div class="canvas-toolbar" id="viewport3DToolbar" style="background:#090d16; padding:8px 12px; border-radius:6px; border:1px solid #1e293b;">
      ${methodRowHTML}
      <div style="display:flex; gap:10px; align-items:center; flex-wrap:wrap;">
        <span style="font-weight:700; color:#cbd5e1;">3D Style:</span>
        <div class="btn-group" id="group3DStyle">
          <button class="mini-btn ${viewer3DState.style==='cartoon'?'active':''}" data-style="cartoon" onclick="update3DStyle('cartoon')">Cartoon Ribbon</button>
          <button class="mini-btn ${viewer3DState.style==='sticks'?'active':''}" data-style="sticks" onclick="update3DStyle('sticks')">Cartoon + Sidechains</button>
          <button class="mini-btn ${viewer3DState.style==='ballstick'?'active':''}" data-style="ballstick" onclick="update3DStyle('ballstick')">Ball &amp; Stick</button>
        </div>

        <span style="font-weight:700; color:#cbd5e1; margin-left:6px;">Color:</span>
        <div class="btn-group" id="group3DColor">
          <button class="mini-btn ${viewer3DState.colorMode==='spectrum'?'active':''}" data-color="spectrum" onclick="update3DColorMode('spectrum')">Rainbow (N→C)</button>
          <button class="mini-btn ${viewer3DState.colorMode==='cyan'?'active':''}" data-color="cyan" onclick="update3DColorMode('cyan')">Cyan</button>
          <button class="mini-btn ${viewer3DState.colorMode==='secondary'?'active':''}" data-color="secondary" onclick="update3DColorMode('secondary')">2° Structure</button>
        </div>

        <!-- Calculated Distances Toggle Button -->
        <button class="mini-btn ${isDistActive ? 'active' : ''}" id="btnToggleDistances" onclick="toggleCalculatedDistancesMode()" style="margin-left:6px; font-weight:700; border-color:#38bdf8;">
          📏 Calculated Distances
          <span id="distBadgeSmall" style="font-size:10px; background:${isDistActive ? '#0284c7' : '#334155'}; color:#fff; padding:1px 5px; border-radius:3px; margin-left:4px;">
            ${isDistActive ? '≤' + viewer3DState.distanceThreshold.toFixed(1) + 'Å' : 'OFF'}
          </span>
        </button>

        <span style="font-weight:700; color:#cbd5e1; margin-left:6px;">Coevolution:</span>
        <div class="btn-group" id="group3DTopK">
          <button class="mini-btn ${viewer3DState.topKMode==='L10'?'active':''}" data-topk="L10" onclick="setUnifiedPredictionCutoff('L10')">Top L/10 (${d.k_L10})</button>
          <button class="mini-btn ${viewer3DState.topKMode==='L5'?'active':''}" data-topk="L5" onclick="setUnifiedPredictionCutoff('L5')">Top L/5 (${d.k_L5})</button>
          <button class="mini-btn ${viewer3DState.topKMode==='L2'?'active':''}" data-topk="L2" onclick="setUnifiedPredictionCutoff('L2')">Top L/2 (${d.k_L2})</button>
          <button class="mini-btn ${viewer3DState.topKMode==='L'?'active':''}" data-topk="L" onclick="setUnifiedPredictionCutoff('L')">Top L (${d.k_L || d.length})</button>
          <button class="mini-btn ${viewer3DState.topKMode==='2L'?'active':''}" data-topk="2L" onclick="setUnifiedPredictionCutoff('2L')">Top 2L (${d.k_2L || ((d.length||100)*2)})</button>
          <button class="mini-btn ${viewer3DState.topKMode==='all'?'active':''}" data-topk="all" onclick="setUnifiedPredictionCutoff('all')">All (${(d.top_contacts||[]).length})</button>
          <button class="mini-btn ${viewer3DState.topKMode==='none'?'active':''}" data-topk="none" onclick="setUnifiedPredictionCutoff('none')">Hide Coev</button>
        </div>

        <label style="display:inline-flex; align-items:center; gap:4px; cursor:pointer; color:#34d399; font-weight:600;">
          <input type="checkbox" ${viewer3DState.showTP?'checked':''} onchange="toggle3DContactType('TP', this.checked)"> 🟢 TP (&lt;8Å)
        </label>
        <label style="display:inline-flex; align-items:center; gap:4px; cursor:pointer; color:#fbbf24; font-weight:600;">
          <input type="checkbox" ${viewer3DState.showNear?'checked':''} onchange="toggle3DContactType('Near', this.checked)"> 🟠 Near (8–12Å)
        </label>
        <label style="display:inline-flex; align-items:center; gap:4px; cursor:pointer; color:#f87171; font-weight:600;">
          <input type="checkbox" ${viewer3DState.showFP?'checked':''} onchange="toggle3DContactType('FP', this.checked)"> 🔴 FP (&ge;12Å)
        </label>
      </div>
      <div style="display:flex; gap:6px;">
        <button class="mini-btn active" onclick="zoomToSelected3D()">🔍 Zoom to Active Residue</button>
        <button class="mini-btn" onclick="reset3DCamera()">🔄 Reset View</button>
      </div>
    </div>

    <!-- Calculated Distances Dedicated Interactive Controls Strip -->
    <div class="distance-toolbar-strip" id="distanceToolbarStrip" style="${isDistActive ? '' : 'display:none;'}">
      <div class="dist-toolbar-row">
        <span style="font-weight:700; color:#38bdf8; font-size:11.5px;">📏 Distances Scope:</span>
        <div class="btn-group" id="groupDistScope">
          <button class="mini-btn ${viewer3DState.distanceMode === 'all' ? 'active' : ''}" data-distscope="all" onclick="setDistanceScope('all')">🌐 All Pairs (Whole Protein)</button>
          <button class="mini-btn ${viewer3DState.distanceMode === 'active' ? 'active' : ''}" data-distscope="active" onclick="setDistanceScope('active')">🎯 From Active Residue (Pos <span id="distActiveResLabel">${selectedResidue}</span>)</button>
          <button class="mini-btn ${viewer3DState.distanceMode === 'off' ? 'active' : ''}" data-distscope="off" onclick="setDistanceScope('off')">❌ Hide Distances</button>
        </div>

        <span style="font-weight:700; color:#cbd5e1; font-size:11.5px; margin-left:6px;">Min Separation:</span>
        <div class="btn-group" id="groupDistSep">
          <button class="mini-btn ${viewer3DState.distanceMinSep === 6 ? 'active' : ''}" data-sep="6" onclick="setDistanceMinSep(6)">|i-j| ≥ 6 (Long-range)</button>
          <button class="mini-btn ${viewer3DState.distanceMinSep === 1 ? 'active' : ''}" data-sep="1" onclick="setDistanceMinSep(1)">All (|i-j| ≥ 1)</button>
        </div>

        <label style="display:inline-flex; align-items:center; gap:5px; cursor:pointer; color:#38bdf8; font-size:11.5px; font-weight:600; margin-left:6px;">
          <input type="checkbox" id="chkShowDistLabels" ${viewer3DState.showDistLabels ? 'checked' : ''} onchange="toggleDistLabels(this.checked)"> 🏷️ Show 3D Labels
        </label>
      </div>

      <div class="dist-toolbar-row">
        <div class="dist-slider-wrap">
          <span style="font-weight:700; color:#cbd5e1; font-size:11.5px;">Distance Threshold:</span>
          <input type="range" id="distThresholdSlider" min="3.0" max="20.0" step="0.5" value="${viewer3DState.distanceThreshold}" oninput="onDistanceThresholdSliderChange(this.value)">
          <span id="distThresholdVal" style="color:#38bdf8; font-family:monospace; font-weight:700; font-size:12px; min-width:60px;">≤ ${viewer3DState.distanceThreshold.toFixed(1)} Å</span>
        </div>

        <span style="font-weight:700; color:#94a3b8; font-size:11px; margin-left:4px;">Presets:</span>
        <div class="btn-group" id="groupDistPresets">
          <button class="dist-chip ${viewer3DState.distanceThreshold === 6.0 ? 'active' : ''}" data-distchip="6" onclick="setDistanceThresholdPreset(6.0)">&lt; 6 Å</button>
          <button class="dist-chip ${viewer3DState.distanceThreshold === 8.0 ? 'active' : ''}" data-distchip="8" onclick="setDistanceThresholdPreset(8.0)">&lt; 8 Å (Strict Contact)</button>
          <button class="dist-chip ${viewer3DState.distanceThreshold === 10.0 ? 'active' : ''}" data-distchip="10" onclick="setDistanceThresholdPreset(10.0)">&lt; 10 Å (User Choice)</button>
          <button class="dist-chip ${viewer3DState.distanceThreshold === 12.0 ? 'active' : ''}" data-distchip="12" onclick="setDistanceThresholdPreset(12.0)">&lt; 12 Å (Near Contact)</button>
          <button class="dist-chip ${viewer3DState.distanceThreshold === 15.0 ? 'active' : ''}" data-distchip="15" onclick="setDistanceThresholdPreset(15.0)">&lt; 15 Å</button>
          <button class="dist-chip ${viewer3DState.distanceThreshold === 20.0 ? 'active' : ''}" data-distchip="20" onclick="setDistanceThresholdPreset(20.0)">&lt; 20 Å</button>
        </div>

        <span class="badge" id="distHUDStats" style="background:#0f172a; border:1px solid #1e293b; color:#38bdf8; font-size:11px; margin-left:auto;">
          Calculating...
        </span>
      </div>
    </div>

    <div class="struct-split-layout">
      <div>
        <div class="viewport-3d" id="viewport3D"></div>
        <div style="font-size:11.5px; color:var(--text-muted); margin-top:6px; display:flex; justify-content:space-between;">
          <span>💡 <b>Click any atom or residue in 3D</b> to display coordinates, bond lengths, and pairwise calculated distances on the right.</span>
          <span>Right-click / Scroll to zoom • Drag to rotate</span>
        </div>
      </div>
      <div class="atom-inspector-drawer" id="atomInspectorDrawer">
        <!-- Populated dynamically with Tabs: Residue & Atoms / Calculated Distances -->
      </div>
    </div>
        <!-- Populated dynamically when residue/atom is clicked -->
      </div>
    </div>
  `;
}

function renderContactMatrixHTML(card, d) {
  const kL = d.k_L || d.length;
  const kL10 = d.k_L10 || Math.max(3, Math.floor((d.length || 100) / 10));
  const kL5 = d.k_L5 || Math.max(5, Math.floor((d.length || 100) / 5));
  const kL2 = d.k_L2 || Math.max(10, Math.floor((d.length || 100) / 2));
  return `
    <div class="canvas-wrap">
      <div class="canvas-toolbar">
        <div class="btn-group" id="groupContactMapTopK">
          <button class="mini-btn ${contactMapTopK==='L10'?'active':''}" data-cmtopk="L10" onclick="setUnifiedPredictionCutoff('L10')">Top L/10 (${kL10})</button>
          <button class="mini-btn ${contactMapTopK==='L5'?'active':''}" data-cmtopk="L5" onclick="setUnifiedPredictionCutoff('L5')">Top L/5 (${kL5})</button>
          <button class="mini-btn ${contactMapTopK==='L2'?'active':''}" data-cmtopk="L2" onclick="setUnifiedPredictionCutoff('L2')">Top L/2 (${kL2})</button>
          <button class="mini-btn ${contactMapTopK==='L'?'active':''}" data-cmtopk="L" onclick="setUnifiedPredictionCutoff('L')">Top L (${kL})</button>
          <button class="mini-btn ${contactMapTopK==='2L'?'active':''}" data-cmtopk="2L" onclick="setUnifiedPredictionCutoff('2L')">Top 2L (${d.k_2L || (kL*2)})</button>
          <button class="mini-btn ${contactMapTopK==='all'?'active':''}" data-cmtopk="all" onclick="setUnifiedPredictionCutoff('all')">All (${(d.top_contacts||[]).length})</button>
          <button class="mini-btn ${contactMapTopK==='none'?'active':''}" data-cmtopk="none" onclick="setUnifiedPredictionCutoff('none')">Hide Predictions</button>
        </div>
        <span id="contactMapHover" style="font-size:11.5px; color:#38bdf8; font-family:monospace; margin-left:auto;">Click any dot to highlight pair in 3D</span>
      </div>
      <canvas id="canvasContactMatrix" class="interactive-canvas" width="460" height="440"></canvas>
    </div>
  `;
}

// ============================================================================
// Canvas HiDPI Renderer Helper
// ============================================================================
function getHiDPIContext(canvas, logicalWidth, logicalHeight) {
  if (!canvas) return null;
  const rect = canvas.getBoundingClientRect();
  const lw = logicalWidth || (rect.width > 0 ? rect.width : (canvas.getAttribute('width') ? parseInt(canvas.getAttribute('width'), 10) : 500));
  const lh = logicalHeight || (rect.height > 0 ? rect.height : (canvas.getAttribute('height') ? parseInt(canvas.getAttribute('height'), 10) : 300));
  const dpr = Math.max(window.devicePixelRatio || 1, 2);

  canvas.width = Math.round(lw * dpr);
  canvas.height = Math.round(lh * dpr);
  canvas.style.width = lw + 'px';
  canvas.style.height = lh + 'px';

  const ctx = canvas.getContext('2d');
  ctx.setTransform(1, 0, 0, 1, 0, 0);
  ctx.scale(dpr, dpr);
  ctx.imageSmoothingEnabled = true;
  ctx.imageSmoothingQuality = 'high';

  return { ctx, dpr, width: lw, height: lh };
}

// ============================================================================
// PHACE Performance State & Threshold Tuning Studio
// ============================================================================
let phacePerfProtocol = 'benchmark'; // 'benchmark' or 'all_pairs'
let phacePerfTab = 'curves';         // 'curves' or 'roc_pr' or 'summary'
let currentPhaceThreshold = null;

function getActivePerfData(d) {
  const analytics = d.threshold_analytics || {};
  return analytics[phacePerfProtocol] || analytics.benchmark || {};
}

function initPhacePerformanceState(d) {
  const protoData = getActivePerfData(d);
  if (currentPhaceThreshold === null && protoData.best_mcc) {
    currentPhaceThreshold = protoData.best_mcc.threshold;
  }
}

function findClosestThresholdPoint(sweep, targetThr) {
  if (!sweep || sweep.length === 0) {
    return { threshold: 0, mcc: 0, f1: 0, precision: 0, recall: 0, specificity: 0, accuracy: 0, tp: 0, fp: 0, tn: 0, fn: 0, n_pred: 0 };
  }
  let best = sweep[0];
  let minDiff = Math.abs(best.threshold - targetThr);
  for (let i = 1; i < sweep.length; i++) {
    const diff = Math.abs(sweep[i].threshold - targetThr);
    if (diff < minDiff) {
      minDiff = diff;
      best = sweep[i];
    }
  }
  return best;
}

function setPhacePerfProtocol(proto) {
  phacePerfProtocol = proto;
  const step = currentManifest.steps[currentStepIndex];
  const card = step.visualizations.find(c => c.card_type === 'validation_charts');
  if (card) {
    const protoData = getActivePerfData(card.data);
    if (protoData.best_mcc) {
      currentPhaceThreshold = protoData.best_mcc.threshold;
    }
    document.getElementById(`body_${card.card_id}`).innerHTML = renderValidationChartsHTML(card, card.data);
    mountPhacePerformanceStudio(card.data);
  }
}

function setPhacePerfTab(tab) {
  phacePerfTab = tab;
  const step = currentManifest.steps[currentStepIndex];
  const card = step.visualizations.find(c => c.card_type === 'validation_charts');
  if (card) {
    document.getElementById(`body_${card.card_id}`).innerHTML = renderValidationChartsHTML(card, card.data);
    mountPhacePerformanceStudio(card.data);
  }
}

function onPhaceThresholdSliderInput(val) {
  currentPhaceThreshold = parseFloat(val);
  const lbl = document.getElementById('phaceThresholdVal');
  if (lbl) lbl.innerText = (currentPhaceThreshold >= 0 ? '+' : '') + currentPhaceThreshold.toFixed(4);

  scheduleFrame('phaceThrSlider', () => {
    const step = currentManifest.steps[currentStepIndex];
    const card = step.visualizations.find(c => c.card_type === 'validation_charts');
    if (!card) return;
    const d = card.data || {};
    const protoData = getActivePerfData(d);
    const curPt = findClosestThresholdPoint(protoData.sweep, currentPhaceThreshold);

    updatePhaceHUDDOM(curPt, protoData);

    // Redraw curves canvas to move cursor line
    drawPhaceThresholdCurvesCanvas(d);

    // Cross-link: update 2D Contact Matrix
    const matCard = step.visualizations.find(c => c.card_type === 'contact_matrix');
    if (matCard) drawSplitContactMatrixCanvas(matCard.data);

    // Cross-link: update 3D molecular viewer
    const structCard = step.visualizations.find(c => c.card_type === 'structure_3d');
    if (structCard) refresh3DScene(structCard.data);

    // Highlight rows in table
    updateTopContactsTableHighlight(currentPhaceThreshold);
  });
}

function applyPhacePerfPreset(presetKey) {
  const pkl = (presetKey || '').toLowerCase();
  if (pkl.includes('l/10')) {
    setUnifiedPredictionCutoff('L10');
    return;
  }
  if (pkl.includes('l/5')) {
    setUnifiedPredictionCutoff('L5');
    return;
  }
  if (pkl.includes('l/2')) {
    setUnifiedPredictionCutoff('L2');
    return;
  }
  if (pkl === 'top l' || pkl.startsWith('top l ') || pkl.startsWith('top l(')) {
    setUnifiedPredictionCutoff('L');
    return;
  }
  if (pkl.includes('2l')) {
    setUnifiedPredictionCutoff('2L');
    return;
  }

  const step = currentManifest.steps[currentStepIndex];
  const card = step.visualizations.find(c => c.card_type === 'validation_charts');
  if (!card) return;
  const d = card.data || {};
  const protoData = getActivePerfData(d);
  const analytics = d.threshold_analytics || {};

  let targetThr = 0.25;
  if (presetKey === 'max_mcc' && protoData.best_mcc) {
    targetThr = protoData.best_mcc.threshold;
  } else if (presetKey === 'max_f1' && protoData.best_f1) {
    targetThr = protoData.best_f1.threshold;
  } else if (presetKey === 'paper_25') {
    targetThr = 0.25;
  } else {
    const rc = (analytics.rank_cutoffs || []).find(r => r.label.toLowerCase().includes(presetKey.toLowerCase()));
    if (rc) targetThr = rc.threshold;
  }

  const slider = document.getElementById('phaceThresholdSlider');
  if (slider) slider.value = targetThr;
  onPhaceThresholdSliderInput(targetThr);
}

function updatePhaceHUDDOM(pt, protoData) {
  const elMcc = document.getElementById('hudMCC');
  const elF1 = document.getElementById('hudF1');
  const elPrec = document.getElementById('hudPrec');
  const elRec = document.getElementById('hudRec');
  const elPred = document.getElementById('hudPred');

  if (elMcc) elMcc.innerText = (pt.mcc >= 0 ? '+' : '') + pt.mcc.toFixed(4);
  if (elF1) elF1.innerText = pt.f1.toFixed(4);
  if (elPrec) elPrec.innerText = pt.precision.toFixed(1) + '%';
  if (elRec) elRec.innerText = pt.recall.toFixed(1) + '%';
  if (elPred) elPred.innerText = `${pt.n_pred} predicted contacts`;

  // Update Confusion Matrix Cells
  const cmTP = document.getElementById('cmTP');
  const cmFP = document.getElementById('cmFP');
  const cmFN = document.getElementById('cmFN');
  const cmTN = document.getElementById('cmTN');
  const tot = (pt.tp + pt.fp + pt.fn + pt.tn) || 1;
  if (cmTP) cmTP.innerHTML = `<b>${pt.tp}</b> <span style="font-size:10px; color:#94a3b8;">(${((pt.tp/tot)*100).toFixed(1)}%)</span>`;
  if (cmFP) cmFP.innerHTML = `<b>${pt.fp}</b> <span style="font-size:10px; color:#94a3b8;">(${((pt.fp/tot)*100).toFixed(1)}%)</span>`;
  if (cmFN) cmFN.innerHTML = `<b>${pt.fn}</b> <span style="font-size:10px; color:#94a3b8;">(${((pt.fn/tot)*100).toFixed(1)}%)</span>`;
  if (cmTN) cmTN.innerHTML = `<b>${pt.tn}</b> <span style="font-size:10px; color:#94a3b8;">(${((pt.tn/tot)*100).toFixed(1)}%)</span>`;
}

function updateTopContactsTableHighlight(thr) {
  const rows = document.querySelectorAll('#topContactsTable tbody tr');
  rows.forEach(tr => {
    const sc = parseFloat(tr.getAttribute('data-score'));
    if (!isNaN(sc)) {
      if (sc >= thr) {
        tr.style.background = 'rgba(56, 189, 248, 0.12)';
      } else {
        tr.style.background = 'transparent';
      }
    }
  });
}

function toggle3DCompareOverlay() {
  viewer3DState.compareOverlay = !viewer3DState.compareOverlay;
  const btn = document.getElementById('btn3DCompareOverlay');
  if (btn) {
    btn.classList.toggle('active', viewer3DState.compareOverlay);
    btn.style.color = viewer3DState.compareOverlay ? '#fff' : '#fde047';
  }
  const badge = document.getElementById('active3DMethodBadge');
  if (badge) {
    badge.innerText = viewer3DState.compareOverlay ? '⚡ Overlay: Cyan = Our DCA | Purple = Paper PHACE | Gold = Both' : '';
  }
  const d = getStructCardData();
  if (d) refresh3DScene(d);
}

function setActiveCoevMethod(methodKey) {
  const step = currentManifest && currentManifest.steps && currentManifest.steps[currentStepIndex];
  if (!step) return;
  const perfCard = step.visualizations.find(c => c.card_type === 'validation_charts');
  if (!perfCard || !perfCard.data || !perfCard.data.methods_comparison) return;

  const mc = perfCard.data.methods_comparison;
  const m = (mc.methods || {})[methodKey];
  if (!m) return;

  // Turn off compare overlay if it was active
  viewer3DState.compareOverlay = false;
  const btnOvl = document.getElementById('btn3DCompareOverlay');
  if (btnOvl) {
    btnOvl.classList.remove('active');
    btnOvl.style.color = '#fde047';
  }

  perfCard.data.active_method = methodKey;
  perfCard.data.precision_curve = m.precision_curve;
  perfCard.data.threshold_analytics = m.threshold_analytics;
  perfCard.data.scatter_pairs = m.scatter_pairs;
  perfCard.data.hubs = m.hubs;
  perfCard.data.top_l5_median_dist = m.top_l5_median_dist;
  perfCard.data.overall_median_dist = m.overall_median_dist;

  const protoData = getActivePerfData(perfCard.data);
  if (protoData.best_mcc) {
    currentPhaceThreshold = protoData.best_mcc.threshold;
  }

  // Enrich top_contacts with 3D coordinates from structCard.pos_3d_lookup
  const structCard = step.visualizations.find(c => c.card_type === 'structure_3d');
  const matCard = step.visualizations.find(c => c.card_type === 'contact_matrix');
  const tableCard = step.visualizations.find(c => c.card_type === 'table');
  const lookup = (structCard && structCard.data && structCard.data.pos_3d_lookup) || {};

  const enrichedContacts = (m.top_contacts || []).map(c => {
    const c1 = lookup[c.pos1];
    const c2 = lookup[c.pos2];
    return {
      ...c,
      coord1: c.coord1 || (c1 ? [c1.x, c1.y, c1.z] : null),
      coord2: c.coord2 || (c2 ? [c2.x, c2.y, c2.z] : null),
    };
  });

  if (structCard && structCard.data) {
    structCard.data.active_method = methodKey;
    structCard.data.top_contacts = enrichedContacts;
    refresh3DScene(structCard.data);
  }
  if (matCard && matCard.data) {
    matCard.data.active_method = methodKey;
    matCard.data.top_contacts = enrichedContacts;
    drawSplitContactMatrixCanvas(matCard.data);
  }
  if (tableCard && tableCard.data) {
    tableCard.data.contacts = enrichedContacts;
    const tblBody = document.getElementById(`body_${tableCard.card_id}`);
    if (tblBody) tblBody.innerHTML = renderTableCardHTML(tableCard, tableCard.data);
  }

  // Sync active button styles across toolbars
  document.querySelectorAll('[data-method3d]').forEach(b => {
    b.classList.toggle('active', b.getAttribute('data-method3d') === methodKey);
  });
  const badge = document.getElementById('active3DMethodBadge');
  if (badge) {
    badge.innerText = `Active: ${m.label} (Top-L/5 ${m.prec_L5_8A}%)`;
  }

  const perfBody = document.getElementById(`body_${perfCard.card_id}`);
  if (perfBody) {
    perfBody.innerHTML = renderValidationChartsHTML(perfCard, perfCard.data);
    mountPhacePerformanceStudio(perfCard.data);
  }
}

function renderValidationChartsHTML(card, d) {
  initPhacePerformanceState(d);
  const protoData = getActivePerfData(d);
  const curPt = findClosestThresholdPoint(protoData.sweep, currentPhaceThreshold);
  const analytics = d.threshold_analytics || {};
  const mc = d.methods_comparison || null;
  const activeMethodKey = d.active_method || 'our_phace';
  const activeMethodObj = (mc && mc.methods && mc.methods[activeMethodKey]) || { label: 'Our PHACE' };

  const minS = protoData.min_score !== undefined ? protoData.min_score : -0.1;
  const maxS = protoData.max_score !== undefined ? protoData.max_score : 0.6;
  const curThr = currentPhaceThreshold !== null ? currentPhaceThreshold : (protoData.best_mcc ? protoData.best_mcc.threshold : 0.0);
  const totPairs = (curPt.tp + curPt.fp + curPt.fn + curPt.tn) || 1;

  let methodComparisonHTML = '';
  if (mc && mc.method_order && mc.method_order.length > 0) {
    const methodBtns = mc.method_order.map(mk => {
      const m = mc.methods[mk];
      if (!m) return '';
      const isAct = mk === activeMethodKey;
      return `
        <button class="mini-btn ${isAct ? 'active' : ''}" onclick="setActiveCoevMethod('${mk}')" style="padding:5px 10px; font-weight:700;">
          ${m.label} <span style="font-family:monospace; color:${isAct ? '#fff' : '#34d399'}; margin-left:4px;">(${m.prec_L5_8A}% L/5)</span>
        </button>
      `;
    }).join('');

    const compRows = mc.method_order.map(mk => {
      const m = mc.methods[mk];
      if (!m) return '';
      const isAct = mk === activeMethodKey;
      return `
        <tr onclick="setActiveCoevMethod('${mk}')" style="cursor:pointer; ${isAct ? 'background:rgba(56,189,248,0.16); border-left:3px solid #38bdf8;' : ''}">
          <td><b>${m.label}</b><div style="font-size:10px; color:#94a3b8;">${m.subtitle || ''}</div></td>
          <td style="font-family:monospace; color:#34d399; font-weight:700;">${m.prec_L5_8A}%</td>
          <td style="font-family:monospace; color:#fbbf24; font-weight:700;">${m.prec_L5_12A}%</td>
          <td style="font-family:monospace;">${m.prec_L_8A}%</td>
          <td style="font-family:monospace; color:#38bdf8; font-weight:700;">${Number(m.auc_strict).toFixed(3)}</td>
          <td style="font-family:monospace; color:#a78bfa; font-weight:700;">${Number(m.auc_paper_1to1).toFixed(3)}</td>
          <td style="font-family:monospace;">${Number(m.rho_dist).toFixed(3)}</td>
          <td style="font-family:monospace;">${m.top_l5_median_dist} Å</td>
        </tr>
      `;
    }).join('');

    const spearmanChips = (mc.spearman_pairs || []).map(sp => `
      <div style="background:#050811; border:1px solid #1e293b; border-radius:6px; padding:5px 8px; font-size:11px; display:flex; align-items:center; gap:6px;">
        <span style="color:#cbd5e1;">${sp.pair}:</span>
        <b style="font-family:monospace; color:${sp.rho >= 0.3 ? '#34d399' : '#38bdf8'}; font-size:12px;">ρ = ${sp.rho >= 0 ? '+' : ''}${sp.rho.toFixed(4)}</b>
      </div>
    `).join('');

    const distChip = mc.dist_match_rho !== null && mc.dist_match_rho !== undefined ? `
      <div style="background:rgba(16,185,129,0.1); border:1px solid rgba(16,185,129,0.35); border-radius:6px; padding:5px 8px; font-size:11px; display:flex; align-items:center; gap:6px;">
        <span style="color:#a7f3d0;">3D PDB Distance Match (Ours ↔ Paper):</span>
        <b style="font-family:monospace; color:#34d399; font-size:12px;">ρ = +${mc.dist_match_rho.toFixed(4)} (Δmed = ${mc.dist_med_diff} Å)</b>
      </div>
    ` : '';

    methodComparisonHTML = `
      <div style="background:#080d1a; border:1px solid #1e293b; border-radius:8px; padding:10px; margin-bottom:10px;">
        <div style="display:flex; justify-content:space-between; align-items:center; flex-wrap:wrap; gap:8px; margin-bottom:8px;">
          <span style="font-size:12.5px; font-weight:700; color:#f8fafc;">⚔️ Active Coevolution Method (Click to Switch 3D Structure &amp; Contact Map):</span>
          <div class="btn-group" style="flex-wrap:wrap;">${methodBtns}</div>
        </div>
        <div class="table-container" style="max-height:210px; margin-bottom:8px;">
          <table>
            <thead>
              <tr>
                <th>Method</th>
                <th>Top-L/5 (&le;8Å)</th>
                <th>Top-L/5 (&lt;12Å)</th>
                <th>Top-L (&le;8Å)</th>
                <th title="Strict CASP Protocol: Contacts <=8A vs Non-contacts >=16A">Strict AUC</th>
                <th title="Original Paper AnalysisCodes/ROC_Comparisons.R 1:1 Farthest Negatives">Paper 1:1 AUC</th>
                <th title="Spearman correlation with 3D Cβ-Cβ distance">ρ(Score, Dist)</th>
                <th>Top-L/5 Med Dist</th>
              </tr>
            </thead>
            <tbody>${compRows}</tbody>
          </table>
        </div>
        <div style="display:flex; flex-wrap:wrap; gap:6px; align-items:center;">
          ${distChip}
          ${spearmanChips}
        </div>
      </div>
    `;
  }

  const rankChips = (analytics.rank_cutoffs || []).map(r => `
    <button class="perf-preset-chip" onclick="applyPhacePerfPreset('${r.label}')" title="Threshold: ${r.threshold}, MCC: ${r.mcc}, F1: ${r.f1}">
      ${r.label}
    </button>
  `).join('');

  const pRows = (d.precision_curve || []).map(p => `
    <tr>
      <td><b>${p.label}</b></td>
      <td style="font-family:monospace; color:#34d399; font-weight:700;">${p.prec_8A}%</td>
      <td style="font-family:monospace; color:#fbbf24; font-weight:700;">${p.prec_12A}%</td>
      <td style="font-family:monospace;">${p.median_dist} Å</td>
    </tr>
  `).join('');

  const hubBars = (d.hubs || []).slice(0, 6).map(h => `
    <div style="display:flex; align-items:center; gap:8px; font-size:11.5px; cursor:pointer;" onclick="broadcastEntitySelect('residue', ${h.pos})">
      <span style="width:95px; font-family:monospace;"><b>Pos ${h.pos}${h.aa}</b> [PDB:${h.pdb_resno ?? '-'}]</span>
      <div style="flex:1; background:#050811; height:14px; border-radius:3px; overflow:hidden; border:1px solid #1e293b;">
        <div style="width:${Math.min(100, h.count * 12)}%; height:100%; background:#3b82f6;"></div>
      </div>
      <span style="width:32px; text-align:right; font-weight:700; color:#38bdf8;">${h.count}x</span>
    </div>
  `).join('');

  const snippets = d.script_snippets || [];
  const drawers = snippets.map(s => `
    <details class="script-drawer">
      <summary>📜 Inspect ML &amp; Labeling Code (${s.file}:${s.start_line}-${s.end_line})</summary>
      <pre>${escapeHtml(s.code)}</pre>
    </details>
  `).join('');

  return `
    <div class="perf-studio">
      ${methodComparisonHTML}
      <!-- 1. Interactive Threshold Control Panel -->
      <div class="perf-ctrl-panel">
        <div class="perf-ctrl-row" style="flex-direction:column; align-items:flex-start; gap:8px;">
          <div style="display:flex; align-items:center; gap:8px; flex-wrap:wrap;">
            <span style="font-size:12px; font-weight:700; color:#f8fafc;">🎛️ Negative-Set Selector (${activeMethodObj.label}):</span>
            <div class="btn-group">
              <button class="mini-btn ${phacePerfProtocol === 'benchmark' ? 'active' : ''}" onclick="setPhacePerfProtocol('benchmark')" title="Strict CASP Protocol: Contacts <=8Å vs Non-contacts >=16Å (ambiguous 8-16Å excluded)">Strict (8–16Å excluded)</button>
              <button class="mini-btn ${phacePerfProtocol === 'all_pairs' ? 'active' : ''}" onclick="setPhacePerfProtocol('all_pairs')" title="Whole Protein: All pairs with |i-j| >= 6, contacts <=8Å vs all >8Å">All Pairs (Whole Protein)</button>
              <button class="mini-btn ${phacePerfProtocol === 'farthest_first' ? 'active' : ''}" onclick="setPhacePerfProtocol('farthest_first')" title="Original Paper Protocol: 1:1 balanced negatives chosen with maximum spatial distance">1:1 Farthest Negatives (Paper Benchmark)</button>
            </div>
          </div>
          <div style="font-size:11px; color:#94a3b8; display:flex; flex-wrap:wrap; align-items:center; gap:8px;">
            <span>Evaluated Pairs: <b style="color:#f8fafc;">${(protoData.n_total || analytics.n_total_pairs || '-').toLocaleString()}</b></span>
            <span style="color:#475569;">•</span>
            <span>Contacts (≤8Å): <b style="color:#34d399;">${protoData.n_pos || '-'}</b> (<b style="color:#38bdf8;">${protoData.prior || '-'}%</b>)</span>
            <span style="color:#475569;">•</span>
            <span>Negatives: <b style="color:#f8fafc;">${protoData.n_neg || '-'}</b></span>
            ${phacePerfProtocol === 'benchmark' ? `<span style="color:#fbbf24; font-size:10.5px; background:rgba(251,191,36,0.12); padding:1px 6px; border-radius:3px;">${(analytics.n_ambiguous_8_16A || 0).toLocaleString()} ambiguous 8–16Å excluded</span>` : ''}
            ${phacePerfProtocol === 'farthest_first' ? `<span style="color:#f87171; font-size:10.5px; background:rgba(239,68,68,0.12); padding:1px 6px; border-radius:3px;">⚠️ 1:1 Subsampling: artificially inflates ROC/PR via sequence separation!</span>` : ''}
          </div>
        </div>

        <div style="display:flex; flex-direction:column; gap:4px;">
          <div style="display:flex; justify-content:space-between; align-items:center; font-size:11.5px;">
            <span style="color:#cbd5e1;"><b>${activeMethodObj.label} Score Cutoff (τ)</b>:</span>
            <span class="perf-slider-val" id="phaceThresholdVal">${(curThr >= 0 ? '+' : '') + Number(curThr).toFixed(4)}</span>
          </div>
          <div class="perf-slider-wrap">
            <span style="font-size:10px; color:#64748b; font-family:monospace;">${minS.toFixed(2)}</span>
            <input type="range" id="phaceThresholdSlider" min="${minS}" max="${maxS}" step="0.005" value="${curThr}" oninput="onPhaceThresholdSliderInput(this.value)">
            <span style="font-size:10px; color:#64748b; font-family:monospace;">${maxS.toFixed(2)}</span>
          </div>
        </div>

        <div class="perf-presets-bar">
          <span style="font-size:11px; color:#94a3b8; font-weight:600;">Presets:</span>
          <button class="perf-preset-chip active" onclick="applyPhacePerfPreset('max_mcc')">⚡ Max MCC (${protoData.best_mcc ? protoData.best_mcc.mcc : '-'})</button>
          <button class="perf-preset-chip" onclick="applyPhacePerfPreset('max_f1')">🎯 Max F1 (${protoData.best_f1 ? protoData.best_f1.f1 : '-'})</button>
          ${rankChips}
          <button class="perf-preset-chip" onclick="applyPhacePerfPreset('paper_25')">📄 Score 0.25</button>
        </div>
      </div>

      <!-- 2. Performance HUD Metrics -->
      <div class="perf-hud-grid">
        <div class="perf-hud-tile highlight">
          <div class="perf-hud-label">MCC Score</div>
          <div class="perf-hud-value" id="hudMCC" style="color:#38bdf8;">${(curPt.mcc >= 0 ? '+' : '') + curPt.mcc.toFixed(4)}</div>
          <div class="perf-hud-sub">ROC AUC: <b style="color:#38bdf8;">${protoData.auc ?? '-'}</b> (Seq: <b style="color:#fb923c;">${protoData.seq_auc ?? '-'}</b>)</div>
        </div>
        <div class="perf-hud-tile">
          <div class="perf-hud-label">F1 Score</div>
          <div class="perf-hud-value" id="hudF1" style="color:#f59e0b;">${curPt.f1.toFixed(4)}</div>
          <div class="perf-hud-sub">PR AUC: <b style="color:#34d399;">${protoData.aupr ?? '-'}</b> (Seq: <b style="color:#fb923c;">${protoData.seq_aupr ?? '-'}</b>)</div>
        </div>
        <div class="perf-hud-tile">
          <div class="perf-hud-label">Precision (PPV)</div>
          <div class="perf-hud-value" id="hudPrec" style="color:#34d399;">${curPt.precision.toFixed(1)}%</div>
          <div class="perf-hud-sub">Random Prior: <b style="color:#ef4444;">${protoData.prior ?? '-'}%</b> (${protoData.n_pos || '-'} contacts)</div>
        </div>
        <div class="perf-hud-tile">
          <div class="perf-hud-label">Recall (TPR)</div>
          <div class="perf-hud-value" id="hudRec" style="color:#a78bfa;">${curPt.recall.toFixed(1)}%</div>
          <div class="perf-hud-sub">Found: <b>${curPt.tp}/${protoData.n_pos || '-'}</b> contacts</div>
        </div>
      </div>

      <!-- 3. Confusion Matrix Contingency Visual -->
      <div class="perf-cm-card">
        <div style="font-size:11.5px; font-weight:700; color:#f8fafc; margin-bottom:6px; display:flex; justify-content:space-between;">
          <span>📋 2×2 Contact Confusion Matrix (Threshold τ = ${(curThr >= 0 ? '+' : '') + Number(curThr).toFixed(4)})</span>
          <span id="hudPred" style="color:#38bdf8; font-family:monospace;">${curPt.n_pred} predicted contacts</span>
        </div>
        <table class="perf-cm-table">
          <thead>
            <tr>
              <th style="background:#0f172a; width:28%;"></th>
              <th style="background:#0f172a; color:#34d399;">True Contact (≤8 Å)</th>
              <th style="background:#0f172a; color:#f87171;">True Non-Contact (≥16 Å)</th>
            </tr>
          </thead>
          <tbody>
            <tr>
              <td style="font-weight:700; text-align:left; background:#0f172a;">Predicted Contact (≥τ)</td>
              <td class="perf-cm-cell-tp" id="cmTP"><b>${curPt.tp}</b> <span style="font-size:10px; color:#94a3b8;">(${((curPt.tp/totPairs)*100).toFixed(1)}%)</span></td>
              <td class="perf-cm-cell-fp" id="cmFP"><b>${curPt.fp}</b> <span style="font-size:10px; color:#94a3b8;">(${((curPt.fp/totPairs)*100).toFixed(1)}%)</span></td>
            </tr>
            <tr>
              <td style="font-weight:700; text-align:left; background:#0f172a;">Predicted Non-Contact (&lt;τ)</td>
              <td class="perf-cm-cell-fn" id="cmFN"><b>${curPt.fn}</b> <span style="font-size:10px; color:#94a3b8;">(${((curPt.fn/totPairs)*100).toFixed(1)}%)</span></td>
              <td class="perf-cm-cell-tn" id="cmTN"><b>${curPt.tn}</b> <span style="font-size:10px; color:#94a3b8;">(${((curPt.tn/totPairs)*100).toFixed(1)}%)</span></td>
            </tr>
          </tbody>
        </table>
      </div>

      <!-- 4. Interactive Performance Visualizations (Tabs) -->
      <div style="background:#080d1a; border:1px solid #1e293b; border-radius:8px; padding:10px;">
        <div style="display:flex; justify-content:space-between; align-items:center; margin-bottom:8px; border-bottom:1px solid #1e293b; padding-bottom:6px;">
          <div class="btn-group">
            <button class="mini-btn ${phacePerfTab === 'curves' ? 'active' : ''}" onclick="setPhacePerfTab('curves')">📈 MCC &amp; F1 Sweep</button>
            <button class="mini-btn ${phacePerfTab === 'roc_pr' ? 'active' : ''}" onclick="setPhacePerfTab('roc_pr')">🔄 ROC &amp; PR Curves</button>
            <button class="mini-btn ${phacePerfTab === 'summary' ? 'active' : ''}" onclick="setPhacePerfTab('summary')">📊 Top-K &amp; Hubs</button>
          </div>
          <span style="font-size:10.5px; color:#94a3b8;">Vector-crisp HiDPI rendering</span>
        </div>

        ${phacePerfTab === 'curves' ? `
          <div class="canvas-wrap high-dpi">
            <canvas id="canvasPhacePerfCurve" class="interactive-canvas" width="480" height="210"></canvas>
          </div>
        ` : (phacePerfTab === 'roc_pr' ? `
          <div class="canvas-wrap high-dpi">
            <canvas id="canvasPhaceRocPr" class="interactive-canvas" width="540" height="230"></canvas>
          </div>
        ` : `
          <div style="display:flex; flex-direction:column; gap:10px;">
            <div class="table-container" style="max-height:140px;">
              <table>
                <thead><tr><th>Rank Cutoff</th><th>Strict (&lt;8 Å)</th><th>Near (&lt;12 Å)</th><th>Median Cβ Dist</th></tr></thead>
                <tbody>${pRows}</tbody>
              </table>
            </div>
            <div class="canvas-wrap high-dpi">
              <div style="font-size:11px; color:#cbd5e1; margin-bottom:3px;">📉 <b>Score vs Physical 3D Distance</b></div>
              <canvas id="canvasScoreVsDist" class="interactive-canvas" width="480" height="170"></canvas>
            </div>
            <div style="background:#050811; border:1px solid #1e293b; border-radius:6px; padding:8px;">
              <div style="font-size:11.5px; font-weight:700; color:#f8fafc; margin-bottom:5px;">🕸️ Top Hub Residues in Top-L/2</div>
              <div style="display:flex; flex-direction:column; gap:4px;">${hubBars}</div>
            </div>
          </div>
        `)}
      </div>

      ${drawers}
    </div>
  `;
}

// ============================================================================
// Post-Mount Interactive Canvas & WebGL Renderers
// ============================================================================
function mountInteractiveCard(card) {
  const d = card.data || {};
  if (card.card_type === 'scatter_2d') {
    drawSearchScatterCanvas(d);
  } else if (card.card_type === 'msa_profile') {
    drawMsaProfileCanvas(d);
  } else if (card.card_type === 'msa_viewer') {
    mountMsaViewerCanvas(d);
  } else if (card.card_type === 'tree_view') {
    drawTreePhylogramCanvas(d);
  } else if (card.card_type === 'phace_heatmap') {
    drawPhaceHeatmapCanvas(d);
  } else if (card.card_type === 'tolerance_heatmap') {
    drawToleranceHeatmapCanvas(d);
    renderResidueToleranceDetail(d, selectedResidue);
  } else if (card.card_type === 'mapping_profile') {
    drawMappingProfileCanvas(d);
  } else if (card.card_type === 'structure_3d') {
    mount3DStructureInspector(d);
  } else if (card.card_type === 'contact_matrix') {
    drawSplitContactMatrixCanvas(d);
  } else if (card.card_type === 'validation_charts') {
    mountPhacePerformanceStudio(d);
  } else if (card.card_type === 'math_studio') {
    mountMathStudioCard(d);
  }
}

// ----------------------------------------------------------------------------
// Canvas 1: Search Efficiency Scatter Plot (Identity vs Coverage)
// ----------------------------------------------------------------------------
function setSearchScatterMode(mode) {
  searchScatterMode = mode;
  const step = currentManifest ? currentManifest.steps[currentStepIndex] : null;
  const card = step ? step.visualizations.find(c => c.card_type === 'scatter_2d') : null;
  if (card) {
    ['status', 'cap', 'evalue', 'bit_score', 'source'].forEach(m => {
      const btn = document.getElementById(`btnScatter_${m}`);
      if (btn) btn.classList.toggle('active', mode === m);
    });
    const legendEl = document.getElementById('scatterLegend');
    if (legendEl) legendEl.innerHTML = getScatterLegendHTML(mode);
    drawSearchScatterCanvas(card.data);
  }
}

function switchSearchTab(tab) {
  searchTableTab = tab;
  const step = currentManifest ? currentManifest.steps[currentStepIndex] : null;
  const card = step ? step.visualizations.find(c => c.card_id === 'search_hits_table_card') : null;
  if (card) {
    document.getElementById(`body_${card.card_id}`).innerHTML = renderTableCardHTML(card, card.data);
  }
}

function setSearchExclFilter(f) {
  searchExclFilter = f;
  const step = currentManifest ? currentManifest.steps[currentStepIndex] : null;
  const card = step ? step.visualizations.find(c => c.card_id === 'search_hits_table_card') : null;
  if (card) {
    document.getElementById(`body_${card.card_id}`).innerHTML = renderTableCardHTML(card, card.data);
  }
}

function pickScatterTickStep(span) {
  if (span >= 0.55) return 0.20;
  if (span >= 0.28) return 0.10;
  if (span >= 0.12) return 0.05;
  if (span >= 0.05) return 0.02;
  return 0.01;
}

function zoomScatter(factor) {
  const step = currentManifest ? currentManifest.steps[currentStepIndex] : null;
  const card = step ? step.visualizations.find(c => c.card_type === 'scatter_2d') : null;
  if (!card) return;

  const mDataX = (scatterZoom.xMin + scatterZoom.xMax) / 2;
  const mDataY = (scatterZoom.yMin + scatterZoom.yMax) / 2;
  const zoomFactor = 1 / factor;

  let newXMin = mDataX - (mDataX - scatterZoom.xMin) * zoomFactor;
  let newXMax = mDataX + (scatterZoom.xMax - mDataX) * zoomFactor;
  let newYMin = mDataY - (mDataY - scatterZoom.yMin) * zoomFactor;
  let newYMax = mDataY + (scatterZoom.yMax - mDataY) * zoomFactor;

  if (newXMax - newXMin < 0.02 || newYMax - newYMin < 0.02) return;
  scatterZoom.xMin = Math.max(-0.05, Math.min(1.05, newXMin));
  scatterZoom.xMax = Math.max(-0.05, Math.min(1.05, newXMax));
  scatterZoom.yMin = Math.max(-0.05, Math.min(1.05, newYMin));
  scatterZoom.yMax = Math.max(-0.05, Math.min(1.05, newYMax));

  drawSearchScatterCanvas(card.data);
}

function zoomScatterToAcceptance() {
  const step = currentManifest ? currentManifest.steps[currentStepIndex] : null;
  const card = step ? step.visualizations.find(c => c.card_type === 'scatter_2d') : null;
  if (!card) return;
  scatterZoom.xMin = 0.22;
  scatterZoom.xMax = 1.02;
  scatterZoom.yMin = 0.72;
  scatterZoom.yMax = 1.03;
  drawSearchScatterCanvas(card.data);
}

function resetScatterZoom() {
  selectedScatterTarget = null;
  const step = currentManifest ? currentManifest.steps[currentStepIndex] : null;
  const card = step ? step.visualizations.find(c => c.card_type === 'scatter_2d') : null;
  if (!card) return;
  scatterZoom.xMin = 0.0;
  scatterZoom.xMax = 1.0;
  scatterZoom.yMin = 0.0;
  scatterZoom.yMax = 1.0;
  drawSearchScatterCanvas(card.data);
}

window.addEventListener('mouseup', () => {
  if (scatterZoom.isPanning) {
    scatterZoom.isPanning = false;
    const canvas = document.getElementById('canvasSearchScatter');
    if (canvas) canvas.style.cursor = 'crosshair';
  }
});

function drawSearchScatterCanvas(d) {
  const canvas = document.getElementById('canvasSearchScatter');
  if (!canvas) return;

  // Dynamically size to fill parent container width
  const containerW = canvas.parentElement ? canvas.parentElement.clientWidth : 0;
  const targetW = Math.max(580, Math.floor(containerW || 900));
  const targetH = 380;
  const hd = getHiDPIContext(canvas, targetW, targetH);
  const ctx = hd.ctx;
  const W = hd.width, H = hd.height;
  ctx.clearRect(0, 0, W, H);

  const padL = 48, padR = 18, padT = 18, padB = 34;
  const plotW = W - padL - padR;
  const plotH = H - padT - padB;

  const zxMin = scatterZoom.xMin;
  const zxMax = scatterZoom.xMax;
  const zyMin = scatterZoom.yMin;
  const zyMax = scatterZoom.yMax;
  const xSpan = Math.max(0.005, zxMax - zxMin);
  const ySpan = Math.max(0.005, zyMax - zyMin);

  const toX = id => padL + ((id - zxMin) / xSpan) * plotW;
  const toY = cov => padT + ((zyMax - cov) / ySpan) * plotH;
  const fromX = px => zxMin + ((px - padL) / plotW) * xSpan;
  const fromY = py => zyMax - ((py - padT) / plotH) * ySpan;

  // Grid lines & dynamic axis ticks
  const xStep = pickScatterTickStep(xSpan);
  const startX = Math.ceil((zxMin - 0.0001) / xStep) * xStep;
  for (let vx = startX; vx <= zxMax + 0.0001; vx += xStep) {
    const x = toX(vx);
    if (x < padL - 1 || x > padL + plotW + 1) continue;
    ctx.strokeStyle = '#1e293b';
    ctx.lineWidth = 1;
    ctx.beginPath(); ctx.moveTo(x, padT); ctx.lineTo(x, padT + plotH); ctx.stroke();

    ctx.fillStyle = '#94a3b8';
    ctx.font = '10px sans-serif';
    ctx.textAlign = 'center';
    const pctVal = Math.round(vx * 1000) / 10;
    ctx.fillText((xStep < 0.05 ? pctVal.toFixed(1) : Math.round(vx * 100)) + '%', x, H - 18);
  }

  const yStep = pickScatterTickStep(ySpan);
  const startY = Math.ceil((zyMin - 0.0001) / yStep) * yStep;
  for (let vy = startY; vy <= zyMax + 0.0001; vy += yStep) {
    const y = toY(vy);
    if (y < padT - 1 || y > padT + plotH + 1) continue;
    ctx.strokeStyle = '#1e293b';
    ctx.lineWidth = 1;
    ctx.beginPath(); ctx.moveTo(padL, y); ctx.lineTo(padL + plotW, y); ctx.stroke();

    ctx.fillStyle = '#94a3b8';
    ctx.font = '10px sans-serif';
    ctx.textAlign = 'right';
    const pctVal = Math.round(vy * 1000) / 10;
    ctx.fillText((yStep < 0.05 ? pctVal.toFixed(1) : Math.round(vy * 100)) + '%', padL - 6, y + 3);
  }

  // Clip content inside the plot area
  ctx.save();
  ctx.beginPath();
  ctx.rect(padL, padT, plotW, plotH);
  ctx.clip();

  // Acceptance region box: dynamic under What-If simulation
  const curMinCov = searchWhatIfState.active ? searchWhatIfState.minCoverage : 0.80;
  const curMinId = searchWhatIfState.active ? searchWhatIfState.minIdentity : 0.30;
  const bx1 = toX(curMinId), bx2 = toX(0.95);
  const by1 = toY(1.00), by2 = toY(curMinCov);
  ctx.fillStyle = searchWhatIfState.active ? 'rgba(6, 182, 212, 0.14)' : 'rgba(16, 185, 129, 0.12)';
  ctx.fillRect(bx1, by1, bx2 - bx1, by2 - by1);
  ctx.strokeStyle = searchWhatIfState.active ? '#06b6d4' : '#10b981';
  ctx.lineWidth = 1.5;
  ctx.setLineDash([4, 3]);
  ctx.strokeRect(bx1, by1, bx2 - bx1, by2 - by1);
  ctx.setLineDash([]);

  // Label inside acceptance box (only if visible within plot area)
  if (bx1 < padL + plotW && bx2 > padL && by1 < padT + plotH && by2 > padT) {
    ctx.fillStyle = searchWhatIfState.active ? '#22d3ee' : '#34d399';
    ctx.font = 'bold 10px sans-serif';
    ctx.textAlign = 'left';
    const labelX = Math.max(padL + 6, bx1 + 6);
    const labelY = Math.min(padT + plotH - 6, Math.max(padT + 12, by2 - 6));
    ctx.fillText(
      searchWhatIfState.active
        ? `WHAT-IF ZONE (ID ${Math.round(curMinId * 100)}–95%, Cov ≥${Math.round(curMinCov * 100)}%)`
        : 'ACCEPTANCE ZONE (ID 30–95%, Cov ≥80%)',
      labelX,
      labelY
    );
  }

  // Plot excluded points first, then selected points
  const allPts = [...(d.excluded_sample || []), ...(d.selected_sample || [])];
  const screenPts = [];
  const hasIntersection = searchIntersection.preset !== 'all';
  let matchCount = 0;

  allPts.forEach(p => {
    const isMatch = matchesHitIntersection(p);
    if (isMatch) matchCount++;

    const px = toX(p.identity);
    const py = toY(p.coverage);
    if (px < padL - 10 || px > padL + plotW + 10 || py < padT - 10 || py > padT + plotH + 10) return;

    const ev = Number(p.evalue) || 1.0;
    const basePass = (ev <= 1e-5 && p.coverage >= 0.80 && p.identity >= 0.30 && p.identity <= 0.95);
    const whatifPass = (ev <= 1e-5 && p.coverage >= curMinCov && p.identity >= curMinId && p.identity <= 0.95);
    const isNewlyQualified = searchWhatIfState.active && (whatifPass && !basePass);
    const isDropped = searchWhatIfState.active && (!whatifPass && basePass);

    let col = '#10b981';
    if (isNewlyQualified) {
      col = '#00f0ff';
    } else if (isDropped) {
      col = '#f43f5e';
    } else if (searchScatterMode === 'source') {
      col = (p.source && p.source.includes('UniRef')) ? '#38bdf8' : '#a855f7';
    } else if (searchScatterMode === 'cap') {
      if (p.status === 'selected') col = '#10b981';
      else if (p.status === 'excl_cap') col = '#f59e0b';
      else if (p.status === 'excl_dup') col = '#06b6d4';
      else col = '#64748b';
    } else if (searchScatterMode === 'evalue') {
      const evalue = Number(p.evalue) || 1.0;
      if (evalue > 1e-5) {
        col = '#ef4444';
      } else {
        const logE = -Math.log10(Math.max(1e-100, evalue));
        if (logE < 15) col = '#eab308';
        else if (logE < 30) col = '#10b981';
        else if (logE < 60) col = '#06b6d4';
        else col = '#6366f1';
      }
    } else if (searchScatterMode === 'bit_score') {
      const bs = Number(p.bit_score) || 0;
      if (bs < 100) col = '#64748b';
      else if (bs < 180) col = '#38bdf8';
      else if (bs < 260) col = '#10b981';
      else if (bs < 360) col = '#f59e0b';
      else col = '#ef4444';
    } else {
      if (p.status === 'selected') col = '#10b981';
      else if (p.status === 'excl_cov') col = '#f59e0b';
      else if (p.status === 'excl_low_id') col = '#a855f7';
      else if (p.status === 'excl_high_id') col = '#ec4899';
      else if (p.status === 'excl_dup' || p.status === 'excl_cap') col = '#06b6d4';
      else col = '#ef4444';
    }

    const isTargetSel = selectedScatterTarget && p.target === selectedScatterTarget;

    if (isNewlyQualified) {
      ctx.beginPath();
      ctx.arc(px, py, 6.0, 0, Math.PI * 2);
      ctx.fillStyle = 'rgba(0, 240, 255, 0.28)';
      ctx.fill();
    }

    ctx.beginPath();
    let r = p.status === 'selected' ? 3.0 : 2.5;
    if (isNewlyQualified || isDropped) {
      r = 4.0;
    }
    if (hasIntersection) {
      r = isMatch ? (p.status === 'selected' ? 4.5 : 3.8) : 2.0;
    }
    if (isTargetSel) {
      r = 6.0;
    }

    ctx.arc(px, py, r, 0, Math.PI * 2);
    ctx.fillStyle = col;

    if (hasIntersection) {
      ctx.globalAlpha = isMatch ? 0.95 : 0.12;
    } else {
      ctx.globalAlpha = p.status === 'selected' ? 0.88 : (isNewlyQualified ? 1.0 : 0.72);
    }
    ctx.fill();

    if (isTargetSel) {
      ctx.strokeStyle = '#fde047';
      ctx.lineWidth = 2.5;
      ctx.stroke();
    } else if (isDropped) {
      ctx.strokeStyle = '#ffffff';
      ctx.lineWidth = 1.5;
      ctx.stroke();
    } else if (hasIntersection && isMatch) {
      ctx.strokeStyle = '#ffffff';
      ctx.lineWidth = 1.2;
      ctx.stroke();
    }

    screenPts.push({
      x: px,
      y: py,
      data: p,
      col: col,
      isMatch: isMatch,
      isNewlyQualified: isNewlyQualified,
      isDropped: isDropped,
    });
  });
  ctx.globalAlpha = 1.0;
  ctx.restore();

  // Outer border & axis titles
  ctx.strokeStyle = '#334155';
  ctx.lineWidth = 1;
  ctx.strokeRect(padL, padT, plotW, plotH);

  ctx.fillStyle = '#cbd5e1';
  ctx.font = 'bold 11px sans-serif';
  ctx.textAlign = 'center';
  ctx.fillText('Sequence Identity to Query (%)', padL + plotW / 2, H - 4);

  ctx.save();
  ctx.translate(14, padT + plotH / 2);
  ctx.rotate(-Math.PI / 2);
  ctx.fillText('Query Coverage (%)', 0, 0);
  ctx.restore();

  // Synchronize intuition HUD and badges
  updateIntersectionDOM();

  // Mouse wheel zoom
  canvas.onwheel = (e) => {
    e.preventDefault();
    const rect = canvas.getBoundingClientRect();
    const scaleX = W / rect.width;
    const scaleY = H / rect.height;
    const mx = (e.clientX - rect.left) * scaleX;
    const my = (e.clientY - rect.top) * scaleY;
    if (mx < padL || mx > padL + plotW || my < padT || my > padT + plotH) return;

    const mDataX = fromX(mx);
    const mDataY = fromY(my);
    const zoomFactor = e.deltaY < 0 ? 0.82 : 1.22;

    let newXMin = mDataX - (mDataX - scatterZoom.xMin) * zoomFactor;
    let newXMax = mDataX + (scatterZoom.xMax - mDataX) * zoomFactor;
    let newYMin = mDataY - (mDataY - scatterZoom.yMin) * zoomFactor;
    let newYMax = mDataY + (scatterZoom.yMax - mDataY) * zoomFactor;

    if (newXMax - newXMin < 0.02 || newYMax - newYMin < 0.02) return;
    if (newXMax - newXMin > 1.25 || newYMax - newYMin > 1.25) {
      newXMin = 0.0; newXMax = 1.0; newYMin = 0.0; newYMax = 1.0;
    }

    scatterZoom.xMin = Math.max(-0.05, Math.min(1.05, newXMin));
    scatterZoom.xMax = Math.max(-0.05, Math.min(1.05, newXMax));
    scatterZoom.yMin = Math.max(-0.05, Math.min(1.05, newYMin));
    scatterZoom.yMax = Math.max(-0.05, Math.min(1.05, newYMax));

    drawSearchScatterCanvas(d);
  };

  // Mouse pan initiation
  canvas.onmousedown = (e) => {
    if (e.button !== 0) return;
    scatterZoom.isPanning = true;
    scatterZoom.panStartX = e.clientX;
    scatterZoom.panStartY = e.clientY;
    scatterZoom.initXMin = scatterZoom.xMin;
    scatterZoom.initXMax = scatterZoom.xMax;
    scatterZoom.initYMin = scatterZoom.yMin;
    scatterZoom.initYMax = scatterZoom.yMax;
    canvas.style.cursor = 'grabbing';
  };

  canvas.ondblclick = () => {
    resetScatterZoom();
  };

  // Mouse move: panning or hovering
  canvas.onmousemove = rafThrottle((e) => {
    const rect = canvas.getBoundingClientRect();
    const scaleX = W / rect.width;
    const scaleY = H / rect.height;
    const mx = (e.clientX - rect.left) * scaleX;
    const my = (e.clientY - rect.top) * scaleY;

    if (scatterZoom.isPanning) {
      const dx = (e.clientX - scatterZoom.panStartX) * scaleX;
      const dy = (e.clientY - scatterZoom.panStartY) * scaleY;
      const dDataX = (dx / plotW) * (scatterZoom.initXMax - scatterZoom.initXMin);
      const dDataY = (dy / plotH) * (scatterZoom.initYMax - scatterZoom.initYMin);
      scatterZoom.xMin = scatterZoom.initXMin - dDataX;
      scatterZoom.xMax = scatterZoom.initXMax - dDataX;
      scatterZoom.yMin = scatterZoom.initYMin + dDataY;
      scatterZoom.yMax = scatterZoom.initYMax + dDataY;
      drawSearchScatterCanvas(d);
      return;
    }

    let best = null, bestD = 100;
    for (const sp of screenPts) {
      const dist = Math.hypot(sp.x - mx, sp.y - my);
      const effectiveDist = (hasIntersection && sp.isMatch) ? dist - 8 : dist;
      if (effectiveDist < bestD) { bestD = effectiveDist; best = sp; }
    }

    const info = document.getElementById('scatterHoverInfo');
    const tooltip = document.getElementById('scatterTooltip');

    if (best && bestD < 14) {
      const p = best.data;
      const idPct = (p.identity * 100).toFixed(1);
      const covPct = (p.coverage * 100).toFixed(1);

      // Real-time upstream-to-downstream synchronization
      if (p.status !== 'selected') {
        setGhostHit(p, false);
      } else if (p.sequence_id) {
        if (!activeGhostHit || !activeGhostHit.isLocked) {
          clearGhostHit();
        }
        highlightMsaRowHover(p.sequence_id);
      }

      if (info) {
        const matchTag = (hasIntersection && best.isMatch) ? ' • <span style="color:#38bdf8; font-weight:700;">★ Matches Intersection</span>' : '';
        info.innerHTML = `<b>${p.target}</b> (${p.source}) • ID: <b style="color:#34d399;">${idPct}%</b> • Cov: <b style="color:#38bdf8;">${covPct}%</b> • <span style="color:${best.col}; font-weight:600;">${p.reason}</span>${matchTag}`;
      }

      if (tooltip) {
        tooltip.style.display = 'block';
        tooltip.style.left = `${e.clientX - rect.left}px`;
        tooltip.style.top = `${e.clientY - rect.top - 8}px`;
        let matchBadge = '';
        if (best.isNewlyQualified) {
          matchBadge = `<div style="color:#00f0ff; font-weight:700; font-size:10.5px; margin-bottom:3px; background:rgba(0,240,255,0.12); padding:2px 6px; border-radius:3px; border:1px solid rgba(0,240,255,0.3);">✨ NEWLY QUALIFIED BY WHAT-IF</div>`;
        } else if (best.isDropped) {
          matchBadge = `<div style="color:#f43f5e; font-weight:700; font-size:10.5px; margin-bottom:3px; background:rgba(244,63,94,0.12); padding:2px 6px; border-radius:3px; border:1px solid rgba(244,63,94,0.3);">⚠️ DROPPED BY WHAT-IF FILTER</div>`;
        } else if (hasIntersection && best.isMatch) {
          matchBadge = `<div style="color:#38bdf8; font-weight:700; font-size:10px; margin-bottom:2px;">★ Matches Active Intersection</div>`;
        }
        const actionPrompt = p.status === 'selected'
          ? `<div style="color:#fde047; font-size:9.5px; margin-top:3px; border-top:1px solid rgba(255,255,255,0.1); padding-top:2px;">👉 Click to jump to row <b>${p.sequence_id}</b> in MSA matrix</div>`
          : `<div style="color:#f87171; font-size:9.5px; margin-top:3px; border-top:1px solid rgba(255,255,255,0.1); padding-top:2px;">👉 Click to pin Ghost Footprint over Query</div>`;
        tooltip.innerHTML = `
          ${matchBadge}
          <div style="font-weight:700; color:#38bdf8; margin-bottom:2px;">${p.target}</div>
          <div style="color:#cbd5e1; font-size:10px; margin-bottom:3px;">${p.source}</div>
          <div style="display:flex; gap:8px;">
            <span>Identity: <b style="color:#34d399;">${idPct}%</b></span>
            <span>Coverage: <b style="color:#38bdf8;">${covPct}%</b></span>
          </div>
          <div style="color:#94a3b8; font-size:10px; margin-top:2px;">Bit score: ${p.bit_score || 'N/A'} • E-value: ${p.evalue ? Number(p.evalue).toExponential(2) : 'N/A'}</div>
          <div style="color:${best.col}; font-weight:600; margin-top:3px; font-size:10px; border-top:1px solid rgba(255,255,255,0.1); padding-top:2px;">${p.reason}</div>
          ${actionPrompt}
        `;
      }
    } else {
      if (tooltip) tooltip.style.display = 'none';
      if (info) {
        info.innerHTML = `Hover any hit point to inspect • Scroll wheel to zoom • Drag to pan • Double-click to reset`;
      }
      if (activeGhostHit && !activeGhostHit.isLocked) {
        clearGhostHit();
      }
    }
  });

  canvas.onclick = (e) => {
    const rect = canvas.getBoundingClientRect();
    const scaleX = W / rect.width;
    const scaleY = H / rect.height;
    const mx = (e.clientX - rect.left) * scaleX;
    const my = (e.clientY - rect.top) * scaleY;

    let best = null, bestD = 100;
    for (const sp of screenPts) {
      const dist = Math.hypot(sp.x - mx, sp.y - my);
      const effectiveDist = (hasIntersection && sp.isMatch) ? dist - 8 : dist;
      if (effectiveDist < bestD) { bestD = effectiveDist; best = sp; }
    }

    if (best && bestD < 14) {
      const p = best.data;
      selectedScatterTarget = p.target;
      if (p.status === 'selected' && p.sequence_id) {
        selectedMsaSeqId = p.sequence_id;
        clearGhostHit();
        jumpMsaToSequence(p.sequence_id);
      } else {
        setGhostHit(p, true); // Lock ghost hit footprint
      }
      drawSearchScatterCanvas(d);
    }
  };

  canvas.onmouseleave = () => {
    const tooltip = document.getElementById('scatterTooltip');
    if (tooltip) tooltip.style.display = 'none';
    const info = document.getElementById('scatterHoverInfo');
    if (info) {
      info.innerHTML = `Hover any hit point to inspect • Scroll wheel to zoom • Drag to pan • Double-click to reset`;
    }
    if (activeGhostHit && !activeGhostHit.isLocked) {
      clearGhostHit();
    }
  };
}

// ----------------------------------------------------------------------------
// Canvas 2: Multi-Track MSA Depth, Shannon Entropy & Masking Profile
// ----------------------------------------------------------------------------
function drawMsaProfileCanvas(d) {
  const canvas = document.getElementById('canvasMsaProfile');
  if (!canvas) return;
  const hd = getHiDPIContext(canvas, 1120, 260);
  const ctx = hd.ctx;
  const W = hd.width, H = hd.height;
  ctx.clearRect(0, 0, W, H);

  const profiles = d.position_profiles || [];
  const L = profiles.length || 1;
  const padL = 48, padR = 16;
  const plotW = W - padL - padR;
  const barW = Math.max(2, plotW / L);

  // Ghost Footprint Spotlight Overlay
  if (activeGhostHit) {
    const span = parseGhostSpan(activeGhostHit.q_span, L);
    const gx1 = padL + (span.start - 1) * (plotW / L);
    const gx2 = padL + span.end * (plotW / L);

    ctx.fillStyle = 'rgba(239, 68, 68, 0.12)';
    if (gx1 > padL) ctx.fillRect(padL, 0, gx1 - padL, H);
    if (gx2 < padL + plotW) ctx.fillRect(gx2, 0, padL + plotW - gx2, H);

    ctx.fillStyle = 'rgba(245, 158, 11, 0.18)';
    ctx.fillRect(gx1, 0, Math.max(4, gx2 - gx1), H);
    ctx.strokeStyle = '#f59e0b';
    ctx.lineWidth = 1.5;
    ctx.setLineDash([4, 3]);
    ctx.strokeRect(gx1, 0, Math.max(4, gx2 - gx1), H);
    ctx.setLineDash([]);

    ctx.fillStyle = '#fef08a';
    ctx.font = 'bold 10px sans-serif';
    ctx.textAlign = 'center';
    ctx.fillText(`👻 GHOST FOOTPRINT: Aligned Residues ${span.start}..${span.end} (${activeGhostHit.target})`, (gx1 + gx2) / 2, 11);
  }

  // Track Y ranges:
  // Track 1 (Occupancy %): y = 14..84 (height 70)
  // Track 2 (Shannon Entropy 0..4.32 bits): y = 104..174 (height 70)
  // Track 3 (Insertions removed & Masked cells): y = 194..242 (height 48)
  const maxIns = Math.max(1, ...profiles.map(p => p.insertions_removed_before || 0));
  const maxMask = Math.max(1, ...profiles.map(p => p.masked_count || 0));

  ctx.fillStyle = '#94a3b8';
  ctx.font = '10px sans-serif';
  ctx.fillText('Occupancy', 2, 48);
  ctx.fillText('Entropy', 6, 140);
  ctx.fillText('Trim/Mask', 2, 220);

  profiles.forEach((p, idx) => {
    const x = padL + idx * (plotW / L);
    const isSel = p.pos === selectedResidue;

    // Track 1: Occupancy %
    const occH = (p.occupancy_pct / 100) * 68;
    ctx.fillStyle = isSel ? '#f59e0b' : '#10b981';
    ctx.fillRect(x, 82 - occH, Math.max(1.5, barW - 1), occH);

    // Track 2: Entropy (bits, max 4.32)
    const entH = Math.min(1.0, p.entropy / 4.322) * 68;
    ctx.fillStyle = isSel ? '#f59e0b' : '#38bdf8';
    ctx.fillRect(x, 172 - entH, Math.max(1.5, barW - 1), entH);

    // Track 3: Insertions removed (purple) & Masked count (red)
    if (p.insertions_removed_before > 0) {
      const insH = (p.insertions_removed_before / maxIns) * 42;
      ctx.fillStyle = '#a855f7';
      ctx.fillRect(x, 240 - insH, Math.max(2, barW - 1), insH);
    }
    if (p.masked_count > 0) {
      const mH = Math.max(8, (p.masked_count / maxMask) * 42);
      ctx.fillStyle = '#ef4444';
      ctx.fillRect(x, 240 - mH, Math.max(3, barW), mH);
    }

    if (p.pos === 1 || p.pos % 10 === 0 || p.pos === L) {
      ctx.fillStyle = '#94a3b8';
      ctx.font = '9.5px monospace';
      ctx.fillText(p.pos, x, H - 4);
    }
  });

  canvas.onmousemove = rafThrottle(e => {
    const rect = canvas.getBoundingClientRect();
    const mx = (e.clientX - rect.left) * (W / rect.width);
    const colIdx = Math.floor(((mx - padL) / plotW) * L);
    if (colIdx >= 0 && colIdx < L) {
      const p = profiles[colIdx];
      const lbl = document.getElementById('msaProfileHover');
      if (lbl) {
        lbl.innerHTML = `<b>Pos ${p.pos} (${p.query_aa})</b> | Occ: <b>${p.occupancy_pct}%</b> | Entropy: <b>${p.entropy} bits</b> | Trimmed Ins: <b>${p.insertions_removed_before}</b> | Masked: <b>${p.masked_count}</b> | AAs: ${p.top_aas}`;
      }
    }
  });

  canvas.onclick = e => {
    const rect = canvas.getBoundingClientRect();
    const mx = (e.clientX - rect.left) * (W / rect.width);
    const colIdx = Math.floor(((mx - padL) / plotW) * L);
    if (colIdx >= 0 && colIdx < L) {
      broadcastEntitySelect('residue', colIdx + 1);
      drawMsaProfileCanvas(d);
    }
  };
}

// ----------------------------------------------------------------------------
// Canvas 2B: High-Performance Canvas MSA Alignment & PHACE Masking Viewer
// ----------------------------------------------------------------------------
function setMsaColorMode(mode) {
  msaViewerColorMode = mode;
  ['chemistry', 'identity', 'masked_only'].forEach(m => {
    const btn = document.getElementById(`btnMsaColor_${m}`);
    if (btn) btn.classList.toggle('active', m === mode);
  });
  msaCachedMinimapData = null; // Clear minimap raster cache
  if (msaActiveData) drawMsaViewerCanvas(msaActiveData);
}

function setMsaFilterMode(mode) {
  msaViewerFilterMode = mode;
  msaViewerStartRow = 0; // Reset vertical offset
  ['all', 'masked_only'].forEach(m => {
    const btn = document.getElementById(`btnMsaFilter_${m}`);
    if (btn) btn.classList.toggle('active', m === mode);
  });
  msaCachedMinimapData = null; // Invalidate minimap cache for filtered sequences
  if (msaActiveData) drawMsaViewerCanvas(msaActiveData);
}

function setMsaColOffset(val) {
  msaViewerStartCol = parseInt(val, 10) || 0;
  if (msaActiveData) drawMsaViewerCanvas(msaActiveData);
}

function setMsaRowOffset(val) {
  msaViewerStartRow = parseInt(val, 10) || 0;
  if (msaActiveData) drawMsaViewerCanvas(msaActiveData);
}

function getFilteredMsaSequences(d) {
  let fullAli = d.full_alignment;
  if (!fullAli && currentManifest && currentManifest.shared) {
    if (d.$shared && d.$shared.full_alignment && currentManifest.shared[d.$shared.full_alignment]) {
      fullAli = currentManifest.shared[d.$shared.full_alignment];
    } else {
      for (const [k, v] of Object.entries(currentManifest.shared)) {
        if (k.startsWith('full_alignment@')) {
          fullAli = v;
          break;
        }
      }
    }
  }

  let seqs = [];
  if (fullAli && fullAli.seq_ids && fullAli.masked_seqs) {
    const maskedMap = fullAli.masked_cells || {};
    const origMap = fullAli.original_residues || {};
    for (let i = 0; i < fullAli.seq_ids.length; i++) {
      const sid = fullAli.seq_ids[i];
      const seq = fullAli.masked_seqs[i];
      const mList = maskedMap[sid] || [];
      seqs.push({
        id: sid,
        seq: seq,
        maskedSet: new Set(mList),
        hasMasked: mList.length > 0,
        origMap: origMap
      });
    }
  } else if (d.alignment_rows) {
    for (const r of d.alignment_rows) {
      seqs.push({
        id: r.id,
        seq: r.masked_seq || r.trimmed_seq,
        maskedSet: new Set(r.masked_positions || []),
        hasMasked: (r.masked_positions || []).length > 0,
        origMap: {}
      });
    }
  }

  if (msaViewerFilterMode === 'masked_only') {
    seqs = seqs.filter(s => s.hasMasked);
  }
  return seqs;
}

function computeMsaConsensus(querySeq, seqs, L) {
  if (!seqs || seqs.length === 0) return querySeq;
  const consensus = [];
  for (let col = 0; col < L; col++) {
    const counts = {};
    for (let s = 0; s < seqs.length; s++) {
      const ch = seqs[s].seq[col] || '-';
      if (ch !== '-') counts[ch] = (counts[ch] || 0) + 1;
    }
    let bestChar = querySeq[col] || '-';
    let bestCount = 0;
    for (const [char, cnt] of Object.entries(counts)) {
      if (cnt > bestCount) {
        bestCount = cnt;
        bestChar = char;
      }
    }
    consensus.push(bestChar);
  }
  return consensus.join('');
}

function drawMsaViewerCanvas(d) {
  msaActiveData = d;
  const canvasMinimap = document.getElementById('canvasMsaMinimap');
  const canvasGrid = document.getElementById('canvasMsaGrid');
  if (!canvasGrid) return;

  let fullAli = d.full_alignment;
  if (!fullAli && currentManifest && currentManifest.shared) {
    if (d.$shared && d.$shared.full_alignment && currentManifest.shared[d.$shared.full_alignment]) {
      fullAli = currentManifest.shared[d.$shared.full_alignment];
    } else {
      for (const [k, v] of Object.entries(currentManifest.shared)) {
        if (k.startsWith('full_alignment@')) {
          fullAli = v;
          break;
        }
      }
    }
  }

  const querySeq = (fullAli && fullAli.query_seq) ? fullAli.query_seq : (currentManifest ? currentManifest.sequence : (d.alignment_rows && d.alignment_rows[0] ? d.alignment_rows[0].trimmed_seq : ''));
  const queryId = (fullAli && fullAli.query_id) ? fullAli.query_id : (d.alignment_rows && d.alignment_rows[0] ? d.alignment_rows[0].id : 'query');
  const L = querySeq.length || d.trimmed_cols || 1;
  const filteredSeqs = getFilteredMsaSequences(d);
  const totalSeqs = filteredSeqs.length;
  const consensusSeq = computeMsaConsensus(querySeq, filteredSeqs, L);

  const visCols = 55;
  const visRows = 18;

  // Clamp offsets
  msaViewerStartCol = Math.max(0, Math.min(Math.max(0, L - visCols), msaViewerStartCol));
  msaViewerStartRow = Math.max(0, Math.min(Math.max(0, totalSeqs - visRows), msaViewerStartRow));

  // Update slider bounds & values
  const colSlider = document.getElementById('msaColSlider');
  if (colSlider) {
    colSlider.max = Math.max(0, L - visCols);
    colSlider.value = msaViewerStartCol;
  }
  const seqSlider = document.getElementById('msaSeqSlider');
  if (seqSlider) {
    seqSlider.max = Math.max(0, totalSeqs - visRows);
    seqSlider.value = msaViewerStartRow;
  }
  const coordLbl = document.getElementById('msaMinimapCoord');
  if (coordLbl) {
    coordLbl.textContent = `Showing Pos ${msaViewerStartCol + 1}..${Math.min(L, msaViewerStartCol + visCols)} | Seqs ${msaViewerStartRow + 1}..${Math.min(totalSeqs, msaViewerStartRow + visRows)} of ${totalSeqs}`;
  }

  // Chemistry color lookup
  const chemColors = {
    A: '#d97706', V: '#d97706', I: '#d97706', L: '#d97706', M: '#d97706', F: '#b45309', W: '#b45309', Y: '#b45309',
    S: '#059669', T: '#059669', N: '#059669', Q: '#059669',
    K: '#2563eb', R: '#2563eb', H: '#1d4ed8',
    D: '#dc2626', E: '#dc2626',
    C: '#eab308', G: '#7c3aed', P: '#ec4899',
    '-': '#0f172a'
  };

  // 1. Draw Minimap
  if (canvasMinimap) {
    const hdMini = getHiDPIContext(canvasMinimap, 1120, 75);
    const mCtx = hdMini.ctx;
    const mW = hdMini.width, mH = hdMini.height;
    mCtx.clearRect(0, 0, mW, mH);

    const padL = 135;
    const plotW = mW - padL - 10;
    const plotH = mH - 12;

    // Background track
    mCtx.fillStyle = '#060a14';
    mCtx.fillRect(padL, 6, plotW, plotH);

    // Draw cached offscreen or render
    const cacheKey = `${d.protein_id || (currentManifest ? currentManifest.target_id : '')}_${msaViewerFilterMode}_${msaViewerColorMode}_${totalSeqs}`;
    if (!msaCachedMinimapData || msaCachedMinimapData.key !== cacheKey) {
      const offCanvas = document.createElement('canvas');
      offCanvas.width = plotW;
      offCanvas.height = plotH;
      const offCtx = offCanvas.getContext('2d');
      offCtx.fillStyle = '#060a14';
      offCtx.fillRect(0, 0, plotW, plotH);

      if (totalSeqs > 0 && L > 0) {
        for (let py = 0; py < plotH; py++) {
          const sIdx = Math.min(totalSeqs - 1, Math.floor((py / plotH) * totalSeqs));
          const sObj = filteredSeqs[sIdx];
          const sSeq = sObj.seq;
          const mSet = sObj.maskedSet;

          for (let px = 0; px < plotW; px++) {
            const cIdx = Math.min(L - 1, Math.floor((px / plotW) * L));
            const pos = cIdx + 1;
            const ch = sSeq[cIdx] || '-';

            if (mSet.has(pos)) {
              offCtx.fillStyle = '#ef4444'; // Red dot for masked
              offCtx.fillRect(px, py, 1.5, 1.5);
            } else if (ch !== '-') {
              if (msaViewerColorMode === 'identity') {
                offCtx.fillStyle = (ch === querySeq[cIdx]) ? '#38bdf8' : '#1e293b';
              } else if (msaViewerColorMode === 'masked_only') {
                offCtx.fillStyle = '#0b1120';
              } else {
                // chemistry
                offCtx.fillStyle = chemColors[ch] || '#38bdf8';
              }
              offCtx.fillRect(px, py, 1, 1);
            }
          }
        }
      }
      msaCachedMinimapData = { key: cacheKey, canvas: offCanvas };
    }

    if (msaCachedMinimapData && msaCachedMinimapData.canvas) {
      mCtx.drawImage(msaCachedMinimapData.canvas, padL, 6);
    }

    // Left label for minimap
    mCtx.fillStyle = '#64748b';
    mCtx.font = '10px sans-serif';
    mCtx.textAlign = 'left';
    mCtx.fillText(`Overview (1..${L})`, 10, mH / 2 + 3);

    // Active residue line
    if (selectedResidue >= 1 && selectedResidue <= L) {
      const resX = padL + ((selectedResidue - 1) / L) * plotW;
      mCtx.strokeStyle = '#f59e0b';
      mCtx.lineWidth = 1.5;
      mCtx.beginPath();
      mCtx.moveTo(resX, 6);
      mCtx.lineTo(resX, 6 + plotH);
      mCtx.stroke();
    }

    // Viewport bounding box
    const boxX = padL + (msaViewerStartCol / L) * plotW;
    const boxW = Math.max(10, (visCols / L) * plotW);
    const boxY = 6 + (totalSeqs > 0 ? (msaViewerStartRow / totalSeqs) * plotH : 0);
    const boxH = Math.max(6, totalSeqs > 0 ? (visRows / totalSeqs) * plotH : plotH);

    mCtx.strokeStyle = '#38bdf8';
    mCtx.lineWidth = 1.5;
    mCtx.fillStyle = 'rgba(56, 189, 248, 0.2)';
    mCtx.fillRect(boxX, boxY, boxW, boxH);
    mCtx.strokeRect(boxX, boxY, boxW, boxH);
  }

  // 2. Draw Main Grid Canvas
  const span = activeGhostHit ? parseGhostSpan(activeGhostHit.q_span, L) : null;
  const hasGhost = !!(activeGhostHit && span);
  const ghostH = hasGhost ? 18 : 0;
  const headerH = 70 + ghostH;

  const hdGrid = getHiDPIContext(canvasGrid, 1120, 420 + ghostH);
  const ctx = hdGrid.ctx;
  const W = hdGrid.width, H = hdGrid.height;
  ctx.clearRect(0, 0, W, H);

  const padL = 150;
  const plotW = W - padL;
  const cellW = plotW / visCols;
  const rowH = 17.5;

  // Header Background
  ctx.fillStyle = '#060a14';
  ctx.fillRect(0, 0, W, headerH);
  ctx.strokeStyle = '#1e293b';
  ctx.lineWidth = 1;
  ctx.strokeRect(0, 0, W, headerH);

  // Column numbers (Y: 0..16)
  ctx.fillStyle = '#64748b';
  ctx.font = '9.5px monospace';
  ctx.textAlign = 'center';
  for (let j = 0; j < visCols; j++) {
    const cIdx = msaViewerStartCol + j;
    if (cIdx >= L) break;
    const pos = cIdx + 1;
    if (pos === 1 || pos % 10 === 0 || pos === L) {
      ctx.fillText(pos, padL + j * cellW + cellW / 2, 12);
    }
  }

  // Query row (Y: 16..34)
  ctx.fillStyle = '#f59e0b';
  ctx.font = 'bold 10px monospace';
  ctx.textAlign = 'left';
  ctx.fillText('Query', 8, 30);
  for (let j = 0; j < visCols; j++) {
    const cIdx = msaViewerStartCol + j;
    if (cIdx >= L) break;
    const ch = querySeq[cIdx] || '-';
    const x = padL + j * cellW;
    const y = 16;
    ctx.fillStyle = '#1e293b';
    ctx.fillRect(x + 0.5, y + 0.5, cellW - 1, 16);
    ctx.fillStyle = '#fbbf24';
    ctx.font = 'bold 11px monospace';
    ctx.textAlign = 'center';
    ctx.fillText(ch, x + cellW / 2, y + 12);
  }

  // Consensus row (Y: 34..52)
  ctx.fillStyle = '#0284c7';
  ctx.font = 'bold 10px monospace';
  ctx.textAlign = 'left';
  ctx.fillText('Consensus', 8, 48);
  for (let j = 0; j < visCols; j++) {
    const cIdx = msaViewerStartCol + j;
    if (cIdx >= L) break;
    const ch = consensusSeq[cIdx] || '-';
    const x = padL + j * cellW;
    const y = 34;
    ctx.fillStyle = '#090e1a';
    ctx.fillRect(x + 0.5, y + 0.5, cellW - 1, 16);
    ctx.fillStyle = '#38bdf8';
    ctx.font = 'bold 11px monospace';
    ctx.textAlign = 'center';
    ctx.fillText(ch, x + cellW / 2, y + 12);
  }

  // Occupancy meter (Y: 52..66)
  const profiles = d.position_profiles || [];
  ctx.fillStyle = '#94a3b8';
  ctx.font = '9px sans-serif';
  ctx.textAlign = 'left';
  ctx.fillText('Occupancy', 8, 62);
  for (let j = 0; j < visCols; j++) {
    const cIdx = msaViewerStartCol + j;
    if (cIdx >= L) break;
    const p = profiles[cIdx];
    const occPct = p ? p.occupancy_pct : 100;
    const x = padL + j * cellW;
    const y = 52;
    ctx.fillStyle = '#0f172a';
    ctx.fillRect(x + 0.5, y + 1, cellW - 1, 12);
    const barH = (occPct / 100) * 12;
    ctx.fillStyle = occPct >= 80 ? '#10b981' : (occPct >= 50 ? '#f59e0b' : '#ef4444');
    ctx.fillRect(x + 0.5, y + 1 + (12 - barH), cellW - 1, barH);
  }

  // Ghost Track (if active, Y: 68..84)
  if (hasGhost) {
    const gy = 68;
    ctx.fillStyle = '#1e1b4b';
    ctx.fillRect(0, gy, padL, 16);
    ctx.strokeStyle = '#ef4444';
    ctx.lineWidth = 1;
    ctx.strokeRect(0, gy, padL, 16);

    ctx.fillStyle = '#f87171';
    ctx.font = 'bold 9px sans-serif';
    ctx.textAlign = 'left';
    ctx.fillText('👻 GHOST HIT', 6, gy + 11.5);

    const covPct = Math.round((activeGhostHit.coverage || (span.end - span.start + 1) / L) * 100);
    ctx.fillStyle = '#cbd5e1';
    ctx.font = '8.5px monospace';
    ctx.textAlign = 'right';
    ctx.fillText(`${covPct}% cov`, padL - 6, gy + 11.5);

    for (let j = 0; j < visCols; j++) {
      const cIdx = msaViewerStartCol + j;
      if (cIdx >= L) break;
      const pos = cIdx + 1;
      const x = padL + j * cellW;
      const isAligned = (pos >= span.start && pos <= span.end);

      if (isAligned) {
        ctx.fillStyle = 'rgba(245, 158, 11, 0.35)';
        ctx.fillRect(x + 0.5, gy + 0.5, cellW - 1, 15);
        ctx.strokeStyle = '#f59e0b';
        ctx.lineWidth = 1;
        ctx.strokeRect(x + 0.5, gy + 0.5, cellW - 1, 15);

        ctx.fillStyle = '#fef08a';
        ctx.font = 'bold 10px monospace';
        ctx.textAlign = 'center';
        ctx.fillText(querySeq[cIdx] || '•', x + cellW / 2, gy + 11.5);
      } else {
        ctx.fillStyle = 'rgba(239, 68, 68, 0.20)';
        ctx.fillRect(x + 0.5, gy + 0.5, cellW - 1, 15);
        ctx.fillStyle = '#ef4444';
        ctx.font = 'bold 8px monospace';
        ctx.textAlign = 'center';
        ctx.fillText('-', x + cellW / 2, gy + 11.5);
      }
    }
  }

  // Sequence rows (Y: headerH..H)
  for (let i = 0; i < visRows; i++) {
    const sIdx = msaViewerStartRow + i;
    if (sIdx >= totalSeqs) break;
    const sObj = filteredSeqs[sIdx];
    const sid = sObj.id;
    const seq = sObj.seq;
    const mSet = sObj.maskedSet;
    const y = headerH + i * rowH;

    const meta = (fullAli && fullAli.seq_metadata && fullAli.seq_metadata[sid]) || null;
    const isSelectedRow = (sid === selectedMsaSeqId);

    // Sequence label background
    ctx.fillStyle = isSelectedRow ? 'rgba(245, 158, 11, 0.25)' : (i % 2 === 0 ? '#0b1120' : '#080c18');
    ctx.fillRect(0, y, padL, rowH);
    ctx.strokeStyle = isSelectedRow ? '#fde047' : '#1e293b';
    ctx.lineWidth = isSelectedRow ? 1.5 : 1;
    ctx.strokeRect(0, y, padL, rowH);

    // Sequence ID
    ctx.fillStyle = isSelectedRow ? '#fef08a' : (sObj.hasMasked ? '#fca5a5' : '#cbd5e1');
    ctx.font = isSelectedRow ? 'bold 10px monospace' : '10px monospace';
    ctx.textAlign = 'left';
    const displayId = sid.length > 13 ? sid.substring(0, 12) + '…' : sid;
    ctx.fillText(displayId, 6, y + 12);

    // Upstream Provenance Chips: Source (UniRef vs Env) & % Identity to Query
    if (meta) {
      const isUni = meta.source === 'UniRef100';
      ctx.fillStyle = isUni ? '#0284c7' : '#9333ea';
      ctx.fillRect(padL - 60, y + 2.5, 13, 12.5);
      ctx.fillStyle = '#ffffff';
      ctx.font = 'bold 8.5px sans-serif';
      ctx.textAlign = 'center';
      ctx.fillText(isUni ? 'U' : 'E', padL - 53.5, y + 11.5);

      const idVal = Math.round((meta.identity || 0) * 100);
      ctx.fillStyle = idVal >= 80 ? '#34d399' : (idVal >= 50 ? '#38bdf8' : '#fbbf24');
      ctx.font = '8.5px monospace';
      ctx.textAlign = 'right';
      ctx.fillText(`${idVal}%`, padL - 24, y + 11.5);
    }

    if (sObj.hasMasked) {
      ctx.fillStyle = '#ef4444';
      ctx.font = 'bold 8.5px sans-serif';
      ctx.textAlign = 'right';
      ctx.fillText(`!`, padL - 6, y + 11.5);
    }

    // Sequence character cells
    for (let j = 0; j < visCols; j++) {
      const cIdx = msaViewerStartCol + j;
      if (cIdx >= L) break;
      const pos = cIdx + 1;
      const ch = seq[cIdx] || '-';
      const x = padL + j * cellW;
      const isMasked = mSet.has(pos);

      // Background color & Letter text color
      let cellBg = '#090e1a';
      let textColor = '#f8fafc';

      if (isMasked) {
        cellBg = '#ef4444';
        textColor = '#ffffff';
      } else if (ch === '-') {
        cellBg = '#090e1a';
        textColor = '#334155';
      } else if (msaViewerColorMode === 'chemistry') {
        cellBg = chemColors[ch] || '#334155';
        textColor = (ch === 'A' || ch === 'V' || ch === 'I' || ch === 'L') ? '#060a14' : '#f8fafc';
      } else if (msaViewerColorMode === 'identity') {
        const isIdentical = (ch === querySeq[cIdx]);
        cellBg = isIdentical ? '#2563eb' : '#1e293b';
        textColor = isIdentical ? '#ffffff' : '#64748b';
      } else {
        // masked_only
        cellBg = '#0f172a';
        textColor = '#475569';
      }
      ctx.fillStyle = cellBg;
      ctx.fillRect(x + 0.5, y + 0.5, cellW - 1, rowH - 1);

      // Masked outline
      if (isMasked) {
        ctx.strokeStyle = '#fef08a';
        ctx.lineWidth = 1.2;
        ctx.strokeRect(x + 0.5, y + 0.5, cellW - 1, rowH - 1);
      }

      // Letter text
      if (ch !== '-' || isMasked) {
        ctx.fillStyle = textColor;
        ctx.font = 'bold 10px monospace';
        ctx.textAlign = 'center';
        const origChar = isMasked && sObj.origMap && sObj.origMap[`${sid}:${pos}`] ? sObj.origMap[`${sid}:${pos}`] : ch;
        ctx.fillText(origChar, x + cellW / 2, y + 12.5);
      } else {
        ctx.fillStyle = '#334155';
        ctx.fillRect(x + cellW / 2 - 1, y + rowH / 2, 2, 2);
      }
    }
  }

  // Active residue vertical highlight line across entire grid
  if (selectedResidue >= msaViewerStartCol + 1 && selectedResidue <= msaViewerStartCol + visCols) {
    const colRel = selectedResidue - 1 - msaViewerStartCol;
    const resX = padL + colRel * cellW;
    ctx.strokeStyle = '#f59e0b';
    ctx.lineWidth = 2;
    ctx.strokeRect(resX, 0, cellW, H);
  }
}

function mountMsaViewerCanvas(d) {
  msaActiveData = d;
  drawMsaViewerCanvas(d);

  const canvasMinimap = document.getElementById('canvasMsaMinimap');
  const canvasGrid = document.getElementById('canvasMsaGrid');
  if (!canvasGrid) return;

  let fullAli = d.full_alignment;
  if (!fullAli && currentManifest && currentManifest.shared) {
    if (d.$shared && d.$shared.full_alignment && currentManifest.shared[d.$shared.full_alignment]) {
      fullAli = currentManifest.shared[d.$shared.full_alignment];
    } else {
      for (const [k, v] of Object.entries(currentManifest.shared)) {
        if (k.startsWith('full_alignment@')) {
          fullAli = v;
          break;
        }
      }
    }
  }

  const querySeq = (fullAli && fullAli.query_seq) ? fullAli.query_seq : (currentManifest ? currentManifest.sequence : (d.alignment_rows && d.alignment_rows[0] ? d.alignment_rows[0].trimmed_seq : ''));
  const L = querySeq.length || d.trimmed_cols || 1;
  const filteredSeqs = getFilteredMsaSequences(d);
  const totalSeqs = filteredSeqs.length;
  const visCols = 55;
  const visRows = 18;

  // Minimap click & drag
  if (canvasMinimap) {
    const padL = 135;
    const handleMiniPointer = e => {
      const rect = canvasMinimap.getBoundingClientRect();
      const scaleX = canvasMinimap.width / rect.width;
      const scaleY = canvasMinimap.height / rect.height;
      const mx = (e.clientX - rect.left) * scaleX;
      const my = (e.clientY - rect.top) * scaleY;
      const plotW = canvasMinimap.width - padL - 10;
      const plotH = canvasMinimap.height - 12;

      if (mx >= padL) {
        const colRatio = Math.max(0, Math.min(1, (mx - padL) / plotW));
        msaViewerStartCol = Math.floor(colRatio * L - visCols / 2);
      }
      const rowRatio = Math.max(0, Math.min(1, Math.max(0, my - 6) / plotH));
      msaViewerStartRow = Math.floor(rowRatio * totalSeqs - visRows / 2);

      drawMsaViewerCanvas(d);
    };

    canvasMinimap.onpointerdown = e => {
      msaMinimapDrag = true;
      canvasMinimap.setPointerCapture(e.pointerId);
      handleMiniPointer(e);
    };
    canvasMinimap.onpointermove = e => {
      if (msaMinimapDrag) handleMiniPointer(e);
    };
    canvasMinimap.onpointerup = e => {
      msaMinimapDrag = false;
      try { canvasMinimap.releasePointerCapture(e.pointerId); } catch(err) {}
    };
  }

  // Grid hover & click
  const padL = 150;
  const plotW = canvasGrid.width - padL;
  const cellW = plotW / visCols;
  const rowH = 17.5;
  const hasGhost = !!(activeGhostHit && parseGhostSpan(activeGhostHit.q_span, L));
  const ghostH = hasGhost ? 18 : 0;
  const headerH = 70 + ghostH;

  canvasGrid.onmousemove = rafThrottle(e => {
    const rect = canvasGrid.getBoundingClientRect();
    const scaleX = canvasGrid.width / rect.width;
    const scaleY = canvasGrid.height / rect.height;
    const mx = (e.clientX - rect.left) * scaleX;
    const my = (e.clientY - rect.top) * scaleY;

    const hud = document.getElementById('msaCellHoverHUD');
    if (!hud) return;

    if (hasGhost && my >= 68 && my < 86) {
      const gSpan = parseGhostSpan(activeGhostHit.q_span, L);
      hud.innerHTML = `👻 <b>Ghost Hit Footprint:</b> ${escapeHtml(activeGhostHit.target)} (${escapeHtml(activeGhostHit.source)}) | Aligned: <b>Residues ${gSpan.start}..${gSpan.end}</b> (${Math.round((gSpan.end-gSpan.start+1)/L*100)}% cov) | <span style="color:#ef4444;">${escapeHtml(activeGhostHit.reason)}</span>`;
      return;
    }

    if (mx >= padL && my >= headerH) {
      const colIdx = msaViewerStartCol + Math.floor((mx - padL) / cellW);
      const rowIdx = msaViewerStartRow + Math.floor((my - headerH) / rowH);
      if (colIdx < L && rowIdx < filteredSeqs.length) {
        const sObj = filteredSeqs[rowIdx];
        const pos = colIdx + 1;
        const qChar = querySeq[colIdx] || '?';
        const ch = sObj.seq[colIdx] || '-';
        const isMasked = sObj.maskedSet.has(pos);
        const origChar = isMasked && sObj.origMap && sObj.origMap[`${sObj.id}:${pos}`] ? sObj.origMap[`${sObj.id}:${pos}`] : ch;

        const profiles = d.position_profiles || [];
        const p = profiles[colIdx] || {};

        const meta = (fullAli && fullAli.seq_metadata && fullAli.seq_metadata[sObj.id]) || null;
        const metaStr = meta ? ` [${meta.source} · ${Math.round(meta.identity*100)}% id · ${Math.round(meta.coverage*100)}% cov]` : '';

        hud.innerHTML = `
          Seq: <b>${sObj.id}</b>${metaStr} | Pos: <b>${pos}</b> (Query: <b>${qChar}</b>) | Residue: <b>${origChar}</b> |
          Occ: <b>${p.occupancy_pct || '?'}%</b> | Entropy: <b>${p.entropy || '?'} bits</b> |
          ${isMasked ? `<span style="color:#ef4444; font-weight:700;">⚠️ Masked to '-' by MSA_Masking.R</span>` : `<span style="color:#34d399;">Active</span>`}
        `;
        return;
      }
    } else if (mx >= padL && my < 70) {
      const colIdx = msaViewerStartCol + Math.floor((mx - padL) / cellW);
      if (colIdx < L) {
        const pos = colIdx + 1;
        const qChar = querySeq[colIdx] || '?';
        const profiles = d.position_profiles || [];
        const p = profiles[colIdx] || {};
        hud.innerHTML = `Pos: <b>${pos}</b> (Query: <b>${qChar}</b>) | Occ: <b>${p.occupancy_pct || '?'}%</b> | Shannon Entropy: <b>${p.entropy || '?'} bits</b> | Trimmed Ins: <b>${p.insertions_removed_before || 0}</b> | Masked: <b>${p.masked_count || 0}</b>`;
        return;
      }
    }
  });

  canvasGrid.onclick = e => {
    const rect = canvasGrid.getBoundingClientRect();
    const scaleX = canvasGrid.width / rect.width;
    const scaleY = canvasGrid.height / rect.height;
    const mx = (e.clientX - rect.left) * scaleX;
    const my = (e.clientY - rect.top) * scaleY;

    if (mx < padL && my >= headerH) {
      const rowIdx = msaViewerStartRow + Math.floor((my - headerH) / rowH);
      if (rowIdx >= 0 && rowIdx < filteredSeqs.length) {
        const sObj = filteredSeqs[rowIdx];
        selectedMsaSeqId = sObj.id;
        const meta = (fullAli && fullAli.seq_metadata && fullAli.seq_metadata[sObj.id]) || null;
        if (meta && meta.target) {
          selectedScatterTarget = meta.target;
          const step1 = currentManifest ? currentManifest.steps[0] : null;
          const sCard = step1 ? step1.visualizations.find(c => c.card_type === 'scatter_2d') : null;
          if (sCard) drawSearchScatterCanvas(sCard.data);
        }
        drawMsaViewerCanvas(d);
        broadcastEntitySelect('sequence', sObj.id);
      }
    } else if (mx >= padL) {
      const colIdx = msaViewerStartCol + Math.floor((mx - padL) / cellW);
      if (colIdx >= 0 && colIdx < L) {
        broadcastEntitySelect('residue', colIdx + 1);
        drawMsaViewerCanvas(d);
      }
    }
  };

  canvasGrid.onwheel = e => {
    e.preventDefault();
    if (e.shiftKey || Math.abs(e.deltaX) > Math.abs(e.deltaY)) {
      const delta = e.deltaX > 0 || e.deltaY > 0 ? 3 : -3;
      msaViewerStartCol = Math.max(0, Math.min(Math.max(0, L - visCols), msaViewerStartCol + delta));
    } else {
      const delta = e.deltaY > 0 ? 3 : -3;
      msaViewerStartRow = Math.max(0, Math.min(Math.max(0, totalSeqs - visRows), msaViewerStartRow + delta));
    }
    drawMsaViewerCanvas(d);
  };
}

function mountMsaViewerCanvas(d) {
  msaActiveData = d;
  drawMsaViewerCanvas(d);

  const canvasMinimap = document.getElementById('canvasMsaMinimap');
  const canvasGrid = document.getElementById('canvasMsaGrid');
  if (!canvasGrid) return;

  const fullAli = d.full_alignment || {};
  const querySeq = fullAli.query_seq || (d.alignment_rows && d.alignment_rows[0] ? d.alignment_rows[0].trimmed_seq : '');
  const L = querySeq.length || d.trimmed_cols || 1;
  const filteredSeqs = getFilteredMsaSequences(d);
  const totalSeqs = filteredSeqs.length;
  const visCols = 55;
  const visRows = 18;

  // Minimap click & drag
  if (canvasMinimap) {
    const padL = 135;
    const handleMiniPointer = e => {
      const rect = canvasMinimap.getBoundingClientRect();
      const scaleX = canvasMinimap.width / rect.width;
      const scaleY = canvasMinimap.height / rect.height;
      const mx = (e.clientX - rect.left) * scaleX;
      const my = (e.clientY - rect.top) * scaleY;
      const plotW = canvasMinimap.width - padL - 10;
      const plotH = canvasMinimap.height - 12;

      if (mx >= padL) {
        const colRatio = Math.max(0, Math.min(1, (mx - padL) / plotW));
        msaViewerStartCol = Math.floor(colRatio * L - visCols / 2);
      }
      const rowRatio = Math.max(0, Math.min(1, Math.max(0, my - 6) / plotH));
      msaViewerStartRow = Math.floor(rowRatio * totalSeqs - visRows / 2);

      drawMsaViewerCanvas(d);
    };

    canvasMinimap.onpointerdown = e => {
      msaMinimapDrag = true;
      canvasMinimap.setPointerCapture(e.pointerId);
      handleMiniPointer(e);
    };
    canvasMinimap.onpointermove = e => {
      if (msaMinimapDrag) handleMiniPointer(e);
    };
    canvasMinimap.onpointerup = e => {
      msaMinimapDrag = false;
      try { canvasMinimap.releasePointerCapture(e.pointerId); } catch(err) {}
    };
  }

  // Grid hover & click
  const padL = 150;
  const plotW = canvasGrid.width - padL;
  const cellW = plotW / visCols;
  const rowH = 17.5;
  const hasGhost = !!(activeGhostHit && parseGhostSpan(activeGhostHit.q_span, L));
  const ghostH = hasGhost ? 18 : 0;
  const headerH = 70 + ghostH;

  canvasGrid.onmousemove = rafThrottle(e => {
    const rect = canvasGrid.getBoundingClientRect();
    const scaleX = canvasGrid.width / rect.width;
    const scaleY = canvasGrid.height / rect.height;
    const mx = (e.clientX - rect.left) * scaleX;
    const my = (e.clientY - rect.top) * scaleY;

    const hud = document.getElementById('msaCellHoverHUD');
    if (!hud) return;

    if (hasGhost && my >= 68 && my < 86) {
      const gSpan = parseGhostSpan(activeGhostHit.q_span, L);
      hud.innerHTML = `👻 <b>Ghost Hit Footprint:</b> ${escapeHtml(activeGhostHit.target)} (${escapeHtml(activeGhostHit.source)}) | Aligned: <b>Residues ${gSpan.start}..${gSpan.end}</b> (${Math.round((gSpan.end-gSpan.start+1)/L*100)}% cov) | <span style="color:#ef4444;">${escapeHtml(activeGhostHit.reason)}</span>`;
      return;
    }

    if (mx >= padL && my >= headerH) {
      const colIdx = msaViewerStartCol + Math.floor((mx - padL) / cellW);
      const rowIdx = msaViewerStartRow + Math.floor((my - headerH) / rowH);
      if (colIdx < L && rowIdx < filteredSeqs.length) {
        const sObj = filteredSeqs[rowIdx];
        const pos = colIdx + 1;
        const qChar = querySeq[colIdx] || '?';
        const ch = sObj.seq[colIdx] || '-';
        const isMasked = sObj.maskedSet.has(pos);
        const origChar = isMasked && sObj.origMap && sObj.origMap[`${sObj.id}:${pos}`] ? sObj.origMap[`${sObj.id}:${pos}`] : ch;

        const profiles = d.position_profiles || [];
        const p = profiles[colIdx] || {};

        const meta = (fullAli && fullAli.seq_metadata && fullAli.seq_metadata[sObj.id]) || null;
        const metaStr = meta ? ` [${meta.source} · ${Math.round(meta.identity*100)}% id · ${Math.round(meta.coverage*100)}% cov]` : '';

        hud.innerHTML = `
          Seq: <b>${sObj.id}</b>${metaStr} | Pos: <b>${pos}</b> (Query: <b>${qChar}</b>) | Residue: <b>${origChar}</b> |
          Occ: <b>${p.occupancy_pct || '?'}%</b> | Entropy: <b>${p.entropy || '?'} bits</b> |
          ${isMasked ? `<span style="color:#ef4444; font-weight:700;">⚠️ Masked to '-' by MSA_Masking.R</span>` : `<span style="color:#34d399;">Active</span>`}
        `;
        return;
      }
    } else if (mx >= padL && my < 70) {
      const colIdx = msaViewerStartCol + Math.floor((mx - padL) / cellW);
      if (colIdx < L) {
        const pos = colIdx + 1;
        const qChar = querySeq[colIdx] || '?';
        const profiles = d.position_profiles || [];
        const p = profiles[colIdx] || {};
        hud.innerHTML = `Pos: <b>${pos}</b> (Query: <b>${qChar}</b>) | Occ: <b>${p.occupancy_pct || '?'}%</b> | Shannon Entropy: <b>${p.entropy || '?'} bits</b> | Trimmed Ins: <b>${p.insertions_removed_before || 0}</b> | Masked: <b>${p.masked_count || 0}</b>`;
        return;
      }
    }
  });

  canvasGrid.onclick = e => {
    const rect = canvasGrid.getBoundingClientRect();
    const scaleX = canvasGrid.width / rect.width;
    const scaleY = canvasGrid.height / rect.height;
    const mx = (e.clientX - rect.left) * scaleX;
    const my = (e.clientY - rect.top) * scaleY;

    if (mx < padL && my >= headerH) {
      const rowIdx = msaViewerStartRow + Math.floor((my - headerH) / rowH);
      if (rowIdx >= 0 && rowIdx < filteredSeqs.length) {
        const sObj = filteredSeqs[rowIdx];
        selectedMsaSeqId = sObj.id;
        const meta = (fullAli && fullAli.seq_metadata && fullAli.seq_metadata[sObj.id]) || null;
        if (meta && meta.target) {
          selectedScatterTarget = meta.target;
          const step1 = currentManifest ? currentManifest.steps[0] : null;
          const sCard = step1 ? step1.visualizations.find(c => c.card_type === 'scatter_2d') : null;
          if (sCard) drawSearchScatterCanvas(sCard.data);
        }
        drawMsaViewerCanvas(d);
        broadcastEntitySelect('sequence', sObj.id);
      }
    } else if (mx >= padL) {
      const colIdx = msaViewerStartCol + Math.floor((mx - padL) / cellW);
      if (colIdx >= 0 && colIdx < L) {
        broadcastEntitySelect('residue', colIdx + 1);
        drawMsaViewerCanvas(d);
      }
    }
  };

  canvasGrid.onwheel = e => {
    e.preventDefault();
    if (e.shiftKey || Math.abs(e.deltaX) > Math.abs(e.deltaY)) {
      const delta = e.deltaX > 0 || e.deltaY > 0 ? 3 : -3;
      msaViewerStartCol = Math.max(0, Math.min(Math.max(0, L - visCols), msaViewerStartCol + delta));
    } else {
      const delta = e.deltaY > 0 ? 3 : -3;
      msaViewerStartRow = Math.max(0, Math.min(Math.max(0, totalSeqs - visRows), msaViewerStartRow + delta));
    }
    drawMsaViewerCanvas(d);
  };
}

// ----------------------------------------------------------------------------
// Canvas 3: Interactive Midpoint-Rooted Phylogram
// ----------------------------------------------------------------------------
function setTreeColorMode(mode) {
  treeColorMode = mode;
  const step = currentManifest.steps[currentStepIndex];
  const card = step.visualizations.find(c => c.card_type === 'tree_view');
  if (card) drawTreePhylogramCanvas(card.data);
}

function adjustTreeZoom(factor) {
  if (factor === 0) treeZoom = 1.0;
  else treeZoom = Math.max(0.6, Math.min(3.0, treeZoom * factor));
  const step = currentManifest.steps[currentStepIndex];
  const card = step.visualizations.find(c => c.card_type === 'tree_view');
  if (card) drawTreePhylogramCanvas(card.data);
}

function drawTreePhylogramCanvas(d) {
  const canvas = document.getElementById('canvasTreePhylogram');
  if (!canvas) return;
  const leaves = d.subtree_leaves || [];
  const edges = d.subtree_edges || [];
  if (leaves.length === 0) return;

  const targetH = Math.round(Math.max(480, leaves.length * 13.5 * treeZoom));
  const hd = getHiDPIContext(canvas, 680, targetH);
  const ctx = hd.ctx;
  const W = hd.width, H = hd.height;
  ctx.clearRect(0, 0, W, H);

  const padL = 24, padR = 235, padT = 24, padB = 30;
  const plotW = W - padL - padR;
  const plotH = H - padT - padB;

  const maxX = Math.max(0.01, ...leaves.map(l => l.x));
  const maxY = Math.max(1, ...leaves.map(l => l.y));

  const toX = x => padL + (x / maxX) * plotW;
  const toY = y => padT + (y / maxY) * plotH;

  // Draw rectangular phylogram edges
  ctx.strokeStyle = '#475569';
  ctx.lineWidth = 1.25;
  edges.forEach(e => {
    const x1 = toX(e.x1), y1 = toY(e.y1);
    const x2 = toX(e.x2), y2 = toY(e.y2);
    const isQueryEdge = e.child_name && e.child_name.startsWith('query_');
    ctx.strokeStyle = isQueryEdge ? '#fbbf24' : '#475569';
    ctx.lineWidth = isQueryEdge ? 2.5 : 1.2;
    ctx.beginPath();
    ctx.moveTo(x1, y1);
    ctx.lineTo(x1, y2);
    ctx.lineTo(x2, y2);
    ctx.stroke();
  });

  // Draw leaves and labels
  const screenLeaves = [];
  leaves.forEach(lf => {
    const lx = toX(lf.x), ly = toY(lf.y);
    const isQuery = lf.name.startsWith('query_');
    let col = '#10b981';
    if (isQuery) {
      col = '#fbbf24';
    } else if (treeColorMode === 'source') {
      col = lf.source === 'UniRef100' ? '#38bdf8' : '#a855f7';
    } else {
      // Identity gradient: 30% -> 95%
      const t = Math.max(0, Math.min(1, (lf.identity - 0.30) / 0.65));
      col = t > 0.6 ? '#10b981' : (t > 0.3 ? '#38bdf8' : '#a855f7');
    }

    ctx.beginPath();
    ctx.arc(lx, ly, isQuery ? 5.5 : 3.2, 0, Math.PI * 2);
    ctx.fillStyle = col;
    ctx.fill();

    ctx.font = isQuery ? 'bold 11.5px monospace' : '10px monospace';
    ctx.fillStyle = isQuery ? '#fde047' : '#cbd5e1';
    const labelText = isQuery
      ? `★ ${lf.name} (Query Anchor)`
      : `${lf.name} | ${lf.target.slice(0, 16)} (${(lf.identity*100).toFixed(0)}%)`;
    ctx.fillText(labelText, lx + 8, ly + 3.5);
    screenLeaves.push({ x: lx, y: ly, data: lf });
  });

  // Scale bar at bottom
  const scaleUnits = 0.5;
  const scalePx = (scaleUnits / maxX) * plotW;
  ctx.strokeStyle = '#94a3b8';
  ctx.lineWidth = 2;
  ctx.beginPath();
  ctx.moveTo(padL, H - 12);
  ctx.lineTo(padL + scalePx, H - 12);
  ctx.stroke();
  ctx.fillStyle = '#94a3b8';
  ctx.font = '10px sans-serif';
  ctx.fillText(`${scaleUnits} substitutions/site`, padL + scalePx + 8, H - 9);

  canvas.onmousemove = rafThrottle(e => {
    const rect = canvas.getBoundingClientRect();
    const mx = (e.clientX - rect.left) * (W / rect.width);
    const my = (e.clientY - rect.top) * (H / rect.height);
    let best = null, bestD = 50;
    for (const sl of screenLeaves) {
      const dist = Math.hypot(sl.x - mx, sl.y - my);
      if (dist < bestD) { bestD = dist; best = sl; }
    }
    const info = document.getElementById('treeHoverInfo');
    if (best && bestD < 18 && info) {
      const l = best.data;
      info.innerHTML = `<b>${l.name}</b> (${l.target}, ${l.source}) | ID: <b>${(l.identity*100).toFixed(1)}%</b> | Root Depth: <b>${l.depth}</b> | Patristic Dist to Query: <b>${l.patristic_to_query}</b>`;
    }
  });
}

// ----------------------------------------------------------------------------
// Canvas 4: Raw L×L PHACE Coevolution Score Heatmap
// ----------------------------------------------------------------------------
// Rasterize the L×L matrix once per (protein, resolution) into an offscreen canvas.
// When L exceeds the device-pixel budget, blocks are max-pooled so strong couplings
// are never dropped by downscaling.
function getPhaceHeatmapRaster(d, R) {
  const cached = _heatmapRasterCache.get(d);
  if (cached && cached.R === R) return cached.canvas;
  const L = phaceMatrix.L, mat = phaceMatrix.data;
  const maxS = Math.max(0.1, d.score_max || 0.5);
  const off = document.createElement('canvas');
  off.width = R; off.height = R;
  const octx = off.getContext('2d');
  const img = octx.createImageData(R, R);
  const px = img.data;
  const scale = L / R;
  for (let a = 0; a < R; a++) {
    const i0 = Math.floor(a * scale), i1 = Math.max(i0 + 1, Math.floor((a + 1) * scale));
    for (let b = 0; b < R; b++) {
      const j0 = Math.floor(b * scale), j1 = Math.max(j0 + 1, Math.floor((b + 1) * scale));
      let v = -Infinity, diagOnly = true;
      for (let i = i0; i < i1; i++) {
        const row = i * L;
        for (let j = j0; j < j1; j++) {
          if (i === j) continue;
          diagOnly = false;
          const x = mat[row + j];
          if (x > v) v = x;
        }
      }
      let r, g, bl;
      if (diagOnly) { r = 0x33; g = 0x41; bl = 0x55; }
      else if (v <= -0.99) { r = 0x09; g = 0x0d; bl = 0x16; }
      else if (v <= 0) { r = 0x13; g = 0x1c; bl = 0x31; }
      else {
        const t = Math.min(1.0, v / maxS);
        r = Math.round(30 + 225 * Math.pow(t, 0.7));
        g = Math.round(60 + 130 * (1 - Math.abs(t - 0.5)));
        bl = Math.round(180 * (1 - t));
      }
      const k = (a * R + b) * 4;
      px[k] = r; px[k + 1] = g; px[k + 2] = bl; px[k + 3] = 255;
    }
  }
  octx.putImageData(img, 0, 0);
  _heatmapRasterCache.set(d, { R, canvas: off });
  return off;
}

function drawPhaceHeatmapCanvas(d) {
  const canvas = document.getElementById('canvasPhaceHeatmap');
  if (!canvas) return;
  const hd = getHiDPIContext(canvas, 420, 420);
  const ctx = hd.ctx;
  const W = hd.width, H = hd.height;
  ctx.clearRect(0, 0, W, H);

  const L = phaceMatrix.L || 1;
  const pad = 28;
  const plotSz = W - pad - 8;
  const cellSz = plotSz / L;

  if (phaceMatrix.data) {
    const R = Math.min(L, Math.round(plotSz * hd.dpr));
    const raster = getPhaceHeatmapRaster(d, R);
    ctx.imageSmoothingEnabled = false;
    ctx.drawImage(raster, pad, 6, plotSz, plotSz);
    ctx.imageSmoothingEnabled = true;
  }

  // Highlight selectedResidue crosshair
  if (selectedResidue >= 1 && selectedResidue <= L) {
    const idx = selectedResidue - 1;
    ctx.strokeStyle = 'rgba(245, 158, 11, 0.65)';
    ctx.lineWidth = 1;
    ctx.strokeRect(pad + idx * cellSz, 6, cellSz, plotSz);
    ctx.strokeRect(pad, 6 + idx * cellSz, plotSz, cellSz);
  }

  const cellAt = e => {
    const rect = canvas.getBoundingClientRect();
    const mx = (e.clientX - rect.left) * (W / rect.width);
    const my = (e.clientY - rect.top) * (H / rect.height);
    return { i: Math.floor((my - 6) / cellSz), j: Math.floor((mx - pad) / cellSz) };
  };

  canvas.onmousemove = rafThrottle(e => {
    const { i, j } = cellAt(e);
    if (i >= 0 && i < L && j >= 0 && j < L) {
      const r1 = getResidueEntity(i + 1), r2 = getResidueEntity(j + 1);
      const sc = phaceScoreAt(i + 1, j + 1);
      const lbl = document.getElementById('phaceHeatmapHover');
      if (lbl && sc !== null) {
        lbl.innerHTML = `Pos ${i+1}${r1.aa} – Pos ${j+1}${r2.aa} | Raw PHACE Score: <b>${sc <= -0.99 ? '-1 (Invariant/Filtered)' : sc.toFixed(4)}</b>`;
      }
    }
  });

  canvas.onclick = e => {
    const { i, j } = cellAt(e);
    if (i >= 0 && i < L && j >= 0 && j < L && i !== j) {
      broadcastPairSelect(Math.min(i + 1, j + 1), Math.max(i + 1, j + 1), phaceScoreAt(i + 1, j + 1));
      drawPhaceHeatmapCanvas(d);
    }
  };
}

// ----------------------------------------------------------------------------
// Canvas 5: L×20 Amino Acid Tolerance Matrix & Branch Change Activity
// ----------------------------------------------------------------------------
function drawToleranceHeatmapCanvas(d) {
  const canvas = document.getElementById('canvasToleranceHeatmap');
  if (!canvas) return;
  const hd = getHiDPIContext(canvas, 760, 340);
  const ctx = hd.ctx;
  const W = hd.width, H = hd.height;
  ctx.clearRect(0, 0, W, H);

  const tolMat = d.tolerance_matrix || [];
  const aas = d.aa_order || [];
  const L = tolMat.length || 1;
  const padL = 28, padR = 10, topH = 240;
  const plotW = W - padL - padR;
  const cellW = plotW / L;
  const cellH = topH / 20;

  // Draw 20 amino acid labels on left
  ctx.font = 'bold 9.5px monospace';
  aas.forEach((aa, aIdx) => {
    ctx.fillStyle = '#94a3b8';
    ctx.fillText(aa, 8, 10 + aIdx * cellH);
  });

  // Draw L x 20 tolerance grid
  for (let i = 0; i < L; i++) {
    const row = tolMat[i] || [];
    for (let aIdx = 0; aIdx < 20; aIdx++) {
      const v = row[aIdx] || 0;
      if (v <= 0.01) {
        ctx.fillStyle = '#090d16';
      } else {
        const g = Math.round(45 + 175 * v);
        const b = Math.round(90 + 150 * v);
        ctx.fillStyle = `rgb(16, ${g}, ${b})`;
      }
      ctx.fillRect(padL + i * cellW, aIdx * cellH, Math.ceil(cellW), Math.ceil(cellH - 0.5));
    }
  }

  // Bottom Track: TotalChange branch activity per position
  const tc = (d.total_change_summary && d.total_change_summary.pos_active_branches) || [];
  const maxBr = Math.max(1, ...tc);
  ctx.fillStyle = '#94a3b8';
  ctx.font = '9.5px sans-serif';
  ctx.fillText('BrChg', 2, 290);

  for (let i = 0; i < L; i++) {
    const cnt = tc[i] || 0;
    const bh = (cnt / maxBr) * 65;
    ctx.fillStyle = (i + 1 === selectedResidue) ? '#f59e0b' : '#3b82f6';
    ctx.fillRect(padL + i * cellW, 325 - bh, Math.max(1.5, cellW - 0.8), bh);
  }

  // Highlight selectedResidue column
  if (selectedResidue >= 1 && selectedResidue <= L) {
    ctx.strokeStyle = '#f59e0b';
    ctx.lineWidth = 1.5;
    ctx.strokeRect(padL + (selectedResidue - 1) * cellW, 0, Math.max(2, cellW), H - 12);
  }

  canvas.onclick = e => {
    const rect = canvas.getBoundingClientRect();
    const mx = (e.clientX - rect.left) * (W / rect.width);
    const pos = Math.floor(((mx - padL) / plotW) * L) + 1;
    if (pos >= 1 && pos <= L) {
      broadcastEntitySelect('residue', pos);
      drawToleranceHeatmapCanvas(d);
      renderResidueToleranceDetail(d, pos);
    }
  };
}

function renderResidueToleranceDetail(d, pos) {
  const box = document.getElementById('residueToleranceDetailBox');
  if (!box) return;
  const r = getResidueEntity(pos);
  const aas = d.aa_order || [];
  const tolRow = (d.tolerance_matrix && d.tolerance_matrix[pos - 1]) || [];
  const msa1 = (d.msa1_profile && d.msa1_profile[pos - 1]) || {};
  const tcBr = (d.total_change_summary && d.total_change_summary.pos_active_branches && d.total_change_summary.pos_active_branches[pos - 1]) || 0;

  const pairs = aas.map((aa, i) => ({ aa, val: tolRow[i] || 0 })).sort((a, b) => b.val - a.val);
  const bars = pairs.slice(0, 10).map(p => `
    <div style="display:flex; align-items:center; gap:6px; font-size:11px;">
      <span style="width:22px; font-family:monospace; font-weight:700; color:${p.aa===r.aa?'#fbbf24':'#e2e8f0'};">${p.aa}</span>
      <div style="flex:1; background:#050811; height:11px; border-radius:3px; overflow:hidden;">
        <div style="width:${(p.val*100).toFixed(1)}%; height:100%; background:${p.val>=0.5?'#10b981':'#3b82f6'};"></div>
      </div>
      <span style="width:36px; text-align:right; font-family:monospace;">${p.val.toFixed(2)}</span>
    </div>
  `).join('');

  box.innerHTML = `
    <div style="font-size:13px; font-weight:700; color:#38bdf8; border-bottom:1px solid #1e293b; padding-bottom:6px;">
      🔬 Position ${pos} (Query AA: ${r.aa}) — PHACE Phase Breakdown
    </div>
    <div style="font-size:11.5px; color:#cbd5e1; display:flex; flex-direction:column; gap:4px;">
      <div>• <b>MSA1 Recoding (MSA1.R):</b> Tolerable <code>'C'</code>: <b>${msa1.tolerable_C_pct ?? 0}%</b> | Intolerable <code>'A'</code>: <b>${msa1.intolerable_A_pct ?? 0}%</b> | Gap <code>'-'</code>: <b>${msa1.gap_G_pct ?? 0}%</b></div>
      <div>• <b>Active Tree Branches (Δ &ge; 0.5):</b> <b>${tcBr}</b> branches mutated at Pos ${pos}</div>
    </div>
    <div style="font-size:11.5px; font-weight:600; color:#94a3b8; margin-top:4px;">Top 10 Tolerated Amino Acids at Pos ${pos}:</div>
    <div style="display:flex; flex-direction:column; gap:4px;">${bars}</div>
  `;
}

// ----------------------------------------------------------------------------
// Canvas 6: 1:1 Coordinate Map & Consecutive Cβ–Cβ Bond Geometry Check
// ----------------------------------------------------------------------------
function drawMappingProfileCanvas(d) {
  const canvas = document.getElementById('canvasMappingProfile');
  if (!canvas) return;
  const hd = getHiDPIContext(canvas, 540, 150);
  const ctx = hd.ctx;
  const W = hd.width, H = hd.height;
  ctx.clearRect(0, 0, W, H);

  const rows = d.mapping_rows || [];
  const L = rows.length || 1;
  const padL = 38, padR = 12, padT = 14, padB = 22;
  const plotW = W - padL - padR;
  const plotH = H - padT - padB;

  const toX = pos => padL + ((pos - 1) / Math.max(1, L - 1)) * plotW;
  const toY = dist => padT + (1.0 - Math.min(10.0, Math.max(0, dist)) / 10.0) * plotH;

  // Green physical gate band: 3.0 to 7.0 Å
  const y7 = toY(7.0), y3 = toY(3.0);
  ctx.fillStyle = 'rgba(16, 185, 129, 0.13)';
  ctx.fillRect(padL, y7, plotW, y3 - y7);
  ctx.strokeStyle = '#10b981';
  ctx.setLineDash([4, 3]);
  ctx.beginPath(); ctx.moveTo(padL, y7); ctx.lineTo(padL + plotW, y7); ctx.stroke();
  ctx.beginPath(); ctx.moveTo(padL, y3); ctx.lineTo(padL + plotW, y3); ctx.stroke();
  ctx.setLineDash([]);

  ctx.fillStyle = '#94a3b8';
  ctx.font = '10px sans-serif';
  ctx.fillText('7.0 Å', 4, y7 + 3);
  ctx.fillText('3.0 Å', 4, y3 + 3);

  rows.forEach(r => {
    const x = toX(r.pos);
    if (!r.mapped) {
      ctx.fillStyle = '#ef4444';
      ctx.fillRect(x - 1.5, padT, 3, plotH);
    } else if (r.next_cb_dist !== null && r.next_cb_dist !== undefined) {
      const y = toY(r.next_cb_dist);
      ctx.beginPath();
      ctx.arc(x, y, r.pos === selectedResidue ? 4.5 : 2.5, 0, Math.PI * 2);
      ctx.fillStyle = r.pos === selectedResidue ? '#f59e0b' : '#38bdf8';
      ctx.fill();
    }
  });

  canvas.onclick = e => {
    const rect = canvas.getBoundingClientRect();
    const mx = (e.clientX - rect.left) * (W / rect.width);
    const pos = Math.round(((mx - padL) / plotW) * (L - 1)) + 1;
    if (pos >= 1 && pos <= L) {
      broadcastEntitySelect('residue', pos);
      drawMappingProfileCanvas(d);
    }
  };
}

// ----------------------------------------------------------------------------
// STEP 6: 3Dmol.js Molecular Viewer + Atom & Covalent Bond Inspector
// ----------------------------------------------------------------------------
function parsePdbAtomsByResno(pdbText) {
  const byRes = {};
  const lines = (pdbText || '').split('\n');
  for (const line of lines) {
    if (!line.startsWith('ATOM  ')) continue;
    const alt = line.substring(16, 17).trim();
    if (alt !== '' && alt !== 'A' && alt !== '1') continue;
    const serial = parseInt(line.substring(6, 11).trim(), 10);
    const atom = line.substring(12, 16).trim();
    const resn = line.substring(17, 20).trim();
    const chain = line.substring(21, 22).trim();
    const resi = line.substring(22, 26).trim();
    const x = parseFloat(line.substring(30, 38));
    const y = parseFloat(line.substring(38, 46));
    const z = parseFloat(line.substring(46, 54));
    const occ = parseFloat(line.substring(54, 60)) || 1.0;
    const b = parseFloat(line.substring(60, 66)) || 0.0;
    const elem = (line.length >= 78 ? line.substring(76, 78).trim() : '') || atom[0];
    if (!byRes[resi]) byRes[resi] = [];
    byRes[resi].push({ serial, atom, resn, chain, resi, x, y, z, occ, b, elem });
  }
  return byRes;
}

function computeCovalentBondsForResidue(resiStr) {
  const atoms = pdbAtomsByResno[String(resiStr)] || [];
  const bonds = [];
  for (let i = 0; i < atoms.length; i++) {
    for (let j = i + 1; j < atoms.length; j++) {
      const a1 = atoms[i], a2 = atoms[j];
      const dist = Math.hypot(a1.x - a2.x, a1.y - a2.y, a1.z - a2.z);
      // Standard covalent bond length cutoff for C/N/O/S heavy atoms (1.10 to 1.92 Å)
      if (dist >= 1.05 && dist <= 1.92) {
        bonds.push({
          a1: a1.atom,
          e1: a1.elem,
          a2: a2.atom,
          e2: a2.elem,
          length: dist.toFixed(3),
          type: 'Intramolecular Covalent'
        });
      }
    }
  }
  // Check peptide bond C(i-1) - N(i) and C(i) - N(i+1)
  const resNum = parseInt(resiStr, 10);
  if (!isNaN(resNum)) {
    const prevAtoms = pdbAtomsByResno[String(resNum - 1)] || [];
    const nextAtoms = pdbAtomsByResno[String(resNum + 1)] || [];
    const nAtom = atoms.find(a => a.atom === 'N');
    const cAtom = atoms.find(a => a.atom === 'C');
    const prevC = prevAtoms.find(a => a.atom === 'C');
    const nextN = nextAtoms.find(a => a.atom === 'N');
    if (nAtom && prevC) {
      const d = Math.hypot(nAtom.x - prevC.x, nAtom.y - prevC.y, nAtom.z - prevC.z);
      if (d <= 1.65) {
        bonds.unshift({ a1: `C (Res ${resNum-1})`, e1: 'C', a2: 'N', e2: 'N', length: d.toFixed(3), type: 'Peptide Bond (i-1 → i)' });
      }
    }
    if (cAtom && nextN) {
      const d = Math.hypot(cAtom.x - nextN.x, cAtom.y - nextN.y, cAtom.z - nextN.z);
      if (d <= 1.65) {
        bonds.push({ a1: 'C', e1: 'C', a2: `N (Res ${resNum+1})`, e2: 'N', length: d.toFixed(3), type: 'Peptide Bond (i → i+1)' });
      }
    }
  }
  return bonds;
}

function mount3DStructureInspector(d) {
  pdbAtomsByResno = parsePdbAtomsByResno(d.pdb_content);
  const container = document.getElementById('viewport3D');
  if (!container || typeof $3Dmol === 'undefined') return;

  try {
    const existingCanvas = container.querySelector('canvas');
    if (molViewer && existingCanvas) {
      molViewer.clear();
    } else {
      container.innerHTML = '';
      molViewer = $3Dmol.createViewer(container, { backgroundColor: '#050811' });
    }

    molViewer.addModel(d.pdb_content, 'pdb');

    // Hover tooltip showing Residue + Atom Name + Coordinates
    molViewer.setHoverable({}, true,
      function(atom, viewer) {
        if (!atom.label) {
          const alignPos = pdbResnoToPos[String(atom.resi)] || '?';
          atom.label = viewer.addLabel(
            `${atom.resn} ${atom.resi} (MSA Pos ${alignPos}) • Atom ${atom.atom} [${atom.elem}]`,
            {
              position: atom,
              backgroundColor: 'rgba(15, 23, 42, 0.92)',
              fontColor: '#38bdf8',
              fontSize: 11,
              borderRadius: 4
            }
          );
        }
      },
      function(atom, viewer) {
        if (atom.label) {
          viewer.removeLabel(atom.label);
          delete atom.label;
        }
      }
    );

    // Click handler on any atom in 3D
    molViewer.setClickable({}, true, function(atom) {
      selectedAtomName = atom.atom;
      const alignPos = pdbResnoToPos[String(atom.resi)];
      if (alignPos) {
        selectedResidue = alignPos;
        updateEntityBanner();
      }
      refresh3DScene(d);
      renderAtomInspectorDrawer(d, alignPos || selectedResidue, atom.resi);
    });

    refresh3DScene(d);
    molViewer.zoomTo();
    molViewer.render();
  } catch (err) {
    console.error('3D structure initialization error:', err);
    molViewer = null;
    container.innerHTML = `
      <div style="display:flex; flex-direction:column; align-items:center; justify-content:center; height:100%; color:#94a3b8; padding:24px; text-align:center;">
        <div style="font-size:28px; margin-bottom:8px;">⚠️</div>
        <div style="font-weight:700; color:#f87171; font-size:14px; margin-bottom:6px;">3D Molecular Viewer Notice</div>
        <div style="font-size:12px; max-width:440px; line-height:1.45; margin-bottom:14px; color:#cbd5e1;">
          WebGL context was temporarily unavailable in your browser (${escapeHtml(err.message || String(err))}).
          The atomic coordinates and 2D contact matrix below are still available.
        </div>
        <button class="mini-btn active" style="padding:6px 14px;" onclick="mount3DStructureInspector(currentManifest.steps[currentStepIndex].visualizations.find(c => c.card_type === 'structure_3d').data)">
          🔄 Retry 3D Viewer
        </button>
      </div>
    `;
  }

  renderAtomInspectorDrawer(d, selectedResidue);
}

function getStructCardData() {
  const step = currentManifest && currentManifest.steps && currentManifest.steps[currentStepIndex];
  const card = step && step.visualizations && step.visualizations.find(c => c.card_type === 'structure_3d');
  return card ? card.data : null;
}

function getDistanceColor(dist) {
  if (dist <= 6.0) return '#10b981'; // Emerald (tight contact / salt-bridge / core packing)
  if (dist <= 8.0) return '#06b6d4'; // Cyan (strict contact boundary)
  if (dist <= 10.0) return '#f59e0b'; // Amber (intermediate contact)
  if (dist <= 12.0) return '#f97316'; // Orange (near contact)
  return '#ef4444'; // Coral red (distant / non-contact)
}

// Memoized: the all-pairs scan is O(P²) and used to rerun on every slider tick / selection.
function computeCalculatedDistances(d, maxDist, minSep, fromPos) {
  const key = `${maxDist}|${minSep}|${fromPos || ''}`;
  if (_distanceCache.d === d && _distanceCache.key === key) return _distanceCache.value;
  const value = _computeCalculatedDistancesRaw(d, maxDist, minSep, fromPos);
  _distanceCache = { d, key, value };
  return value;
}

function _computeCalculatedDistancesRaw(d, maxDist, minSep, fromPos) {
  const lookup = (d && d.pos_3d_lookup) || {};
  const positions = Object.keys(lookup).map(Number).sort((a, b) => a - b);
  const results = [];

  let sumDist = 0;
  let minDist = null;
  let maxD = null;

  if (fromPos !== null && fromPos !== undefined && fromPos > 0) {
    const p1 = Number(fromPos);
    const c1 = lookup[p1];
    if (c1) {
      const r1 = getResidueEntity(p1);
      for (const p2 of positions) {
        if (p1 === p2) continue;
        const sep = Math.abs(p1 - p2);
        if (sep < minSep) continue;
        const c2 = lookup[p2];
        if (!c2) continue;
        const dist = Math.hypot(c1.x - c2.x, c1.y - c2.y, c1.z - c2.z);
        if (dist <= maxDist) {
          const minP = Math.min(p1, p2), maxP = Math.max(p1, p2);
          const r2 = getResidueEntity(p2);
          const sc = phaceScoreAt(minP, maxP);
          results.push({
            pos1: minP,
            pos2: maxP,
            aa1: r1.pos === minP ? r1.aa : r2.aa,
            aa2: r1.pos === minP ? r2.aa : r1.aa,
            pdb_res1: r1.pos === minP ? r1.pdb_resno : r2.pdb_resno,
            pdb_res2: r1.pos === minP ? r2.pdb_resno : r1.pdb_resno,
            distance: Number(dist.toFixed(2)),
            separation: sep,
            score: sc,
            type: dist < 8.0 ? 'tp' : (dist < 12.0 ? 'near' : 'fp'),
            coord1: [lookup[minP].x, lookup[minP].y, lookup[minP].z],
            coord2: [lookup[maxP].x, lookup[maxP].y, lookup[maxP].z],
          });
          sumDist += dist;
          if (minDist === null || dist < minDist) minDist = dist;
          if (maxD === null || dist > maxD) maxD = dist;
        }
      }
    }
  } else {
    for (let i = 0; i < positions.length; i++) {
      const p1 = positions[i];
      const c1 = lookup[p1];
      const r1 = getResidueEntity(p1);
      for (let j = i + 1; j < positions.length; j++) {
        const p2 = positions[j];
        const sep = p2 - p1;
        if (sep < minSep) continue;
        const c2 = lookup[p2];
        const dist = Math.hypot(c1.x - c2.x, c1.y - c2.y, c1.z - c2.z);
        if (dist <= maxDist) {
          const r2 = getResidueEntity(p2);
          const sc = phaceScoreAt(p1, p2);
          results.push({
            pos1: p1,
            pos2: p2,
            aa1: r1.aa,
            aa2: r2.aa,
            pdb_res1: r1.pdb_resno,
            pdb_res2: r2.pdb_resno,
            distance: Number(dist.toFixed(2)),
            separation: sep,
            score: sc,
            type: dist < 8.0 ? 'tp' : (dist < 12.0 ? 'near' : 'fp'),
            coord1: [c1.x, c1.y, c1.z],
            coord2: [c2.x, c2.y, c2.z],
          });
          sumDist += dist;
          if (minDist === null || dist < minDist) minDist = dist;
          if (maxD === null || dist > maxD) maxD = dist;
        }
      }
    }
  }
  results.sort((a, b) => a.distance - b.distance);
  const meanDist = results.length > 0 ? (sumDist / results.length) : null;
  return { pairs: results, minDist, maxDist: maxD, meanDist };
}

function refresh3DScene(d) {
  if (!d) d = getStructCardData();
  if (!d || !molViewer) return;
  molViewer.removeAllShapes();
  molViewer.removeAllLabels();

  // Base structure style
  let cartoonStyle = { color: '#38bdf8', opacity: 0.90 };
  if (viewer3DState.colorMode === 'spectrum') {
    cartoonStyle = { colorscheme: 'sinebow', opacity: 0.92 };
  } else if (viewer3DState.colorMode === 'secondary') {
    cartoonStyle = { colorscheme: 'ssJmol', opacity: 0.92 };
  }

  if (viewer3DState.style === 'cartoon') {
    molViewer.setStyle({}, { cartoon: cartoonStyle });
  } else if (viewer3DState.style === 'sticks') {
    molViewer.setStyle({}, {
      cartoon: { ...cartoonStyle, opacity: 0.65 },
      stick: { radius: 0.12, colorscheme: 'Jmol' }
    });
  } else if (viewer3DState.style === 'ballstick') {
    molViewer.setStyle({}, {
      stick: { radius: 0.16, colorscheme: 'Jmol' },
      sphere: { scale: 0.24, colorscheme: 'Jmol' }
    });
  }

  // Highlight selectedResidue in bright gold ball-and-stick with atom labels
  const selResno = posToPdbResno[selectedResidue];
  if (selResno !== undefined && selResno !== null) {
    molViewer.setStyle({ resi: selResno }, {
      cartoon: { color: '#f59e0b' },
      stick: { radius: 0.24, colorscheme: 'Jmol' },
      sphere: { scale: 0.30, colorscheme: 'Jmol' }
    });
    const resAtoms = pdbAtomsByResno[String(selResno)] || [];
    resAtoms.forEach(a => {
      const isClickedAtom = (selectedAtomName && a.atom === selectedAtomName);
      if (isClickedAtom) {
        molViewer.addSphere({
          center: { x: a.x, y: a.y, z: a.z },
          radius: 0.65,
          color: '#38bdf8',
          alpha: 0.65
        });
      }
      molViewer.addLabel(a.atom, {
        position: { x: a.x, y: a.y, z: a.z },
        backgroundColor: isClickedAtom ? '#0284c7' : 'rgba(15, 23, 42, 0.82)',
        fontColor: isClickedAtom ? '#ffffff' : '#fde047',
        fontSize: isClickedAtom ? 11 : 9.5,
        borderRadius: 3
      });
    });
  }

  // --------------------------------------------------------------------------
  // 1. Calculated Physical Distances Layer (Filtered by Threshold ≤ X Å)
  // --------------------------------------------------------------------------
  let distData = { pairs: [], minDist: null, maxDist: null, meanDist: null };
  if (viewer3DState.distanceMode !== 'off') {
    distData = computeCalculatedDistances(
      d,
      viewer3DState.distanceThreshold,
      viewer3DState.distanceMinSep,
      viewer3DState.distanceMode === 'active' ? selectedResidue : null
    );

    const isScopeActive = viewer3DState.distanceMode === 'active';
    const numPairs = distData.pairs.length;
    const MAX_3D_DIST_SHAPES = 600;
    const renderPairs = numPairs > MAX_3D_DIST_SHAPES
      ? distData.pairs.slice(0, MAX_3D_DIST_SHAPES)
      : distData.pairs;
    if (selectedPair && numPairs > MAX_3D_DIST_SHAPES) {
      const selP = distData.pairs.find(p => p.pos1 === selectedPair.pos1 && p.pos2 === selectedPair.pos2);
      if (selP && !renderPairs.includes(selP)) renderPairs.push(selP);
    }

    // Render calculated distance measurement cylinders
    renderPairs.forEach((p, idx) => {
      const isPairSelected = selectedPair && selectedPair.pos1 === p.pos1 && selectedPair.pos2 === p.pos2;
      const col = getDistanceColor(p.distance);

      molViewer.addCylinder({
        start: { x: p.coord1[0], y: p.coord1[1], z: p.coord1[2] },
        end: { x: p.coord2[0], y: p.coord2[1], z: p.coord2[2] },
        radius: isPairSelected ? 0.28 : (isScopeActive ? 0.18 : 0.13),
        color: isPairSelected ? '#38bdf8' : col,
        alpha: isPairSelected ? 1.0 : (isScopeActive ? 0.88 : 0.75),
        dashed: false,
        fromCap: 1,
        toCap: 1
      });

      // 3D floating distance measurement labels
      if (viewer3DState.showDistLabels) {
        const shouldLabel = isScopeActive || numPairs <= 40 || idx < 25 || isPairSelected;
        if (shouldLabel) {
          const midX = (p.coord1[0] + p.coord2[0]) / 2;
          const midY = (p.coord1[1] + p.coord2[1]) / 2;
          const midZ = (p.coord1[2] + p.coord2[2]) / 2;
          molViewer.addLabel(`${p.distance.toFixed(1)} Å`, {
            position: { x: midX, y: midY, z: midZ },
            backgroundColor: isPairSelected ? '#0284c7' : 'rgba(15, 23, 42, 0.88)',
            fontColor: isPairSelected ? '#ffffff' : col,
            fontSize: isPairSelected ? 11.5 : 9.5,
            borderRadius: 3
          });
        }
      }
    });

    // Update small toolbar badge and HUD text
    const badgeSmall = document.getElementById('distBadgeSmall');
    if (badgeSmall) {
      badgeSmall.textContent = `≤${viewer3DState.distanceThreshold.toFixed(1)}Å (${numPairs})`;
      badgeSmall.style.background = '#0284c7';
    }
    const hudBadge = document.getElementById('distHUDStats');
    if (hudBadge) {
      const meanStr = distData.meanDist !== null ? ` • Mean: ${distData.meanDist.toFixed(1)} Å` : '';
      const capStr = numPairs > 600 ? ` (3D showing closest 600)` : '';
      hudBadge.innerHTML = `Showing <b>${numPairs}</b> pairs ≤ <b>${viewer3DState.distanceThreshold.toFixed(1)} Å</b>${capStr}${meanStr}`;
    }
  } else {
    const badgeSmall = document.getElementById('distBadgeSmall');
    if (badgeSmall) {
      badgeSmall.textContent = 'OFF';
      badgeSmall.style.background = '#334155';
    }
    const hudBadge = document.getElementById('distHUDStats');
    if (hudBadge) hudBadge.innerHTML = 'Distances Hidden';
  }

  // Update active residue label in distance toolbar
  const activeResSpan = document.getElementById('distActiveResLabel');
  if (activeResSpan) activeResSpan.textContent = selectedResidue;

  // --------------------------------------------------------------------------
  // 2. Active Residue Pair Spotlight (if any pair is selected)
  // --------------------------------------------------------------------------
  if (selectedPair) {
    const resno1 = posToPdbResno[selectedPair.pos1];
    const resno2 = posToPdbResno[selectedPair.pos2];
    if (resno1 && resno2) {
      molViewer.setStyle({ resi: [resno1, resno2] }, {
        cartoon: { color: '#38bdf8' },
        stick: { radius: 0.24, colorscheme: 'Jmol' },
        sphere: { scale: 0.28, colorscheme: 'Jmol' }
      });
      const c1 = d.pos_3d_lookup && d.pos_3d_lookup[selectedPair.pos1];
      const c2 = d.pos_3d_lookup && d.pos_3d_lookup[selectedPair.pos2];
      if (c1 && c2) {
        molViewer.addCylinder({
          start: { x: c1.x, y: c1.y, z: c1.z },
          end: { x: c2.x, y: c2.y, z: c2.z },
          radius: 0.28,
          color: '#38bdf8',
          dashed: false,
          fromCap: 1,
          toCap: 1
        });
        molViewer.addLabel(
          `Pos ${selectedPair.pos1}–${selectedPair.pos2}: ${selectedPair.distance !== undefined ? selectedPair.distance + ' Å' : ''} (Score ${selectedPair.score ?? '—'})`,
          {
            position: { x: (c1.x + c2.x) / 2, y: (c1.y + c2.y) / 2, z: (c1.z + c2.z) / 2 },
            backgroundColor: '#0284c7',
            fontColor: '#ffffff',
            fontSize: 11.5,
            borderRadius: 4
          }
        );
      }
    }
  }

  // --------------------------------------------------------------------------
  // 3. Overlay Top-K or Threshold PHACE / DCA Predicted Coevolution Contacts
  // --------------------------------------------------------------------------
  if (viewer3DState.topKMode !== 'none') {
    const mc = d.methods_comparison || (currentManifest && currentManifest.steps && currentManifest.steps[currentStepIndex] && currentManifest.steps[currentStepIndex].visualizations.find(c => c.card_type === 'validation_charts')?.data?.methods_comparison);

    if (viewer3DState.compareOverlay && mc && mc.methods && mc.methods.our_dca && mc.methods.paper_phace) {
      // DUAL COMPARE OVERLAY MODE: Our DCA (Cyan) + Paper PHACE (Purple) + Shared (Gold)
      const L = d.length || 100;
      const kMap = {
        L10: Math.max(3, Math.floor(L / 10)),
        L5: Math.max(5, Math.floor(L / 5)),
        L2: Math.max(10, Math.floor(L / 2)),
        L: L,
        '2L': L * 2,
        all: 99999
      };
      const kCut = kMap[viewer3DState.topKMode] || Math.max(5, Math.floor(L / 5));
      const lookup = d.pos_3d_lookup || {};

      const dcaList = (mc.methods.our_dca.top_contacts || []).slice(0, kCut);
      const paperList = (mc.methods.paper_phace.top_contacts || []).slice(0, kCut);

      const dcaKeys = new Set(dcaList.map(c => `${Math.min(c.pos1, c.pos2)}_${Math.max(c.pos1, c.pos2)}`));
      const paperKeys = new Set(paperList.map(c => `${Math.min(c.pos1, c.pos2)}_${Math.max(c.pos1, c.pos2)}`));

      const allMerged = new Map();
      dcaList.forEach(c => {
        const k = `${Math.min(c.pos1, c.pos2)}_${Math.max(c.pos1, c.pos2)}`;
        allMerged.set(k, { ...c, is_dca: true, is_paper: paperKeys.has(k) });
      });
      paperList.forEach(c => {
        const k = `${Math.min(c.pos1, c.pos2)}_${Math.max(c.pos1, c.pos2)}`;
        if (!allMerged.has(k)) {
          allMerged.set(k, { ...c, is_dca: false, is_paper: true });
        }
      });

      let sharedCount = 0;
      allMerged.forEach(c => {
        const c1 = c.coord1 || (lookup[c.pos1] ? [lookup[c.pos1].x, lookup[c.pos1].y, lookup[c.pos1].z] : null);
        const c2 = c.coord2 || (lookup[c.pos2] ? [lookup[c.pos2].x, lookup[c.pos2].y, lookup[c.pos2].z] : null);
        if (!c1 || !c2) return;

        let col = '#38bdf8'; // Cyan for Our DCA
        let rad = 0.15;
        let alpha = 0.85;

        if (c.is_dca && c.is_paper) {
          col = '#fde047'; // Bright Gold for Shared
          rad = 0.25;
          alpha = 1.0;
          sharedCount++;
        } else if (c.is_paper) {
          col = '#c084fc'; // Purple for Paper PHACE
          rad = 0.15;
          alpha = 0.85;
        }

        molViewer.addCylinder({
          start: { x: c1[0], y: c1[1], z: c1[2] },
          end: { x: c2[0], y: c2[1], z: c2[2] },
          radius: rad,
          color: col,
          alpha: alpha,
          fromCap: 1,
          toCap: 1
        });
      });

      const badge = document.getElementById('active3DMethodBadge');
      if (badge) {
        badge.innerHTML = `⚡ Overlay: <b style="color:#38bdf8;">Our DCA (${dcaList.length})</b> + <b style="color:#c084fc;">Paper PHACE (${paperList.length})</b> &bull; <b style="color:#fde047;">${sharedCount} shared pairs</b>`;
      }
    } else {
      // SINGLE ACTIVE METHOD MODE (Our PHACE, Our DCA, Paper PHACE, Paper GaussDCA, or Paper DCA)
      const contacts = getFilteredCoevolutionPredictions(d);
      const lookup = d.pos_3d_lookup || {};
      contacts.forEach(c => {
        const c1 = c.coord1 || (lookup[c.pos1] ? [lookup[c.pos1].x, lookup[c.pos1].y, lookup[c.pos1].z] : null);
        const c2 = c.coord2 || (lookup[c.pos2] ? [lookup[c.pos2].x, lookup[c.pos2].y, lookup[c.pos2].z] : null);
        if (!c1 || !c2) return;
        if (c.type === 'tp' && !viewer3DState.showTP) return;
        if (c.type === 'near' && !viewer3DState.showNear) return;
        if (c.type === 'fp' && !viewer3DState.showFP) return;

        const col = c.type === 'tp' ? '#10b981' : (c.type === 'near' ? '#f59e0b' : '#ef4444');
        molViewer.addCylinder({
          start: { x: c1[0], y: c1[1], z: c1[2] },
          end: { x: c2[0], y: c2[1], z: c2[2] },
          radius: c.type === 'tp' ? 0.17 : 0.12,
          color: col,
          alpha: 0.82,
          fromCap: 1,
          toCap: 1
        });
      });
    }
  }

  molViewer.render();
}

function renderAtomInspectorDrawer(d, alignPos, explicitResno) {
  if (!d) d = getStructCardData();
  const drawer = document.getElementById('atomInspectorDrawer');
  if (!drawer || !d) return;

  const r = getResidueEntity(alignPos !== undefined ? alignPos : selectedResidue);
  const resno = explicitResno !== undefined ? explicitResno : r.pdb_resno;

  // Compute calculated distances for current settings
  const distData = computeCalculatedDistances(
    d,
    viewer3DState.distanceThreshold,
    viewer3DState.distanceMinSep,
    viewer3DState.distanceMode === 'active' ? selectedResidue : null
  );

  const tabHeader = `
    <div class="drawer-tab-bar">
      <button class="drawer-tab-btn ${viewer3DState.drawerTab === 'distances' ? 'active' : ''}" onclick="switchDrawerTab('distances')">
        📏 Calculated Distances <span class="badge ${distData.pairs.length > 0 ? 'dist-badge-cyan' : ''}" id="drawerDistBadge" style="font-size:10px; margin-left:3px;">${distData.pairs.length}</span>
      </button>
      <button class="drawer-tab-btn ${viewer3DState.drawerTab === 'atoms' ? 'active' : ''}" onclick="switchDrawerTab('atoms')">
        ⚛️ Residue &amp; Atoms
      </button>
    </div>
  `;

  if (viewer3DState.drawerTab === 'distances') {
    drawer.innerHTML = tabHeader + renderDrawerDistancesContent(d, distData);
    return;
  }

  // Atoms & Bonds Tab
  const atoms = resno !== null && resno !== undefined ? (pdbAtomsByResno[String(resno)] || []) : [];
  const bonds = resno !== null && resno !== undefined ? computeCovalentBondsForResidue(resno) : [];

  const atomRows = atoms.map(a => {
    const isSelAtom = selectedAtomName === a.atom;
    return `
      <tr onclick="highlightSingleAtomIn3D('${a.atom}')" style="${isSelAtom ? 'background:rgba(56,189,248,0.22);' : ''}">
        <td style="font-family:monospace;">${a.serial}</td>
        <td style="font-family:monospace; font-weight:700; color:#fde047;">${a.atom}</td>
        <td><b>${a.elem}</b></td>
        <td style="font-family:monospace;">(${a.x.toFixed(2)}, ${a.y.toFixed(2)}, ${a.z.toFixed(2)})</td>
        <td style="font-family:monospace;">${a.b.toFixed(1)}</td>
      </tr>
    `;
  }).join('');

  const bondRows = bonds.map(b => `
    <tr>
      <td style="font-family:monospace; font-weight:700; color:#38bdf8;">${b.a1} — ${b.a2}</td>
      <td>${b.e1}–${b.e2}</td>
      <td style="font-family:monospace; font-weight:700; color:#34d399;">${b.length} Å</td>
      <td style="color:var(--text-muted);">${b.type}</td>
    </tr>
  `).join('');

  drawer.innerHTML = tabHeader + `
    <div style="border-bottom:1px solid #1e293b; padding-bottom:8px;">
      <div style="font-size:13.5px; font-weight:700; color:#38bdf8;">
        ⚛️ Residue &amp; Atom Inspector — Pos ${r.pos} (${r.aa})
      </div>
      <div style="font-size:11.5px; color:#cbd5e1; margin-top:4px;">
        PDB Chain <b>${d.chain}</b> • Residue <b>${resno ?? 'Unmapped'}</b> • Conservation: <b>${((r.conservation||0)*100).toFixed(0)}%</b>
      </div>
      ${r.tolerated_aas ? `<div style="font-size:11px; color:#94a3b8; margin-top:2px;">Evolutionary Tolerated AAs: <b style="color:#34d399;">${r.tolerated_aas}</b></div>` : ''}
    </div>

    <div style="font-size:12px; font-weight:700; color:#f8fafc; margin-top:4px;">
      1. Atomic Coordinates (${atoms.length} heavy atoms — click row to spotlight atom)
    </div>
    <div class="table-container" style="max-height:175px;">
      <table>
        <thead><tr><th>#</th><th>Atom</th><th>Elem</th><th> Coordinates (x, y, z) Å</th><th>B-fac</th></tr></thead>
        <tbody>${atomRows || '<tr><td colspan="5">Residue unmapped in PDB crystal structure.</td></tr>'}</tbody>
      </table>
    </div>

    <div style="font-size:12px; font-weight:700; color:#f8fafc; margin-top:4px;">
      2. Covalent &amp; Peptide Bonds (${bonds.length} bonds detected)
    </div>
    <div class="table-container" style="max-height:160px;">
      <table>
        <thead><tr><th>Bond Atoms</th><th>Elements</th><th>Length</th><th>Bond Type</th></tr></thead>
        <tbody>${bondRows || '<tr><td colspan="4">No bonds available.</td></tr>'}</tbody>
      </table>
    </div>
  `;
}

function renderDrawerDistancesContent(d, distData) {
  const isScopeActive = viewer3DState.distanceMode === 'active';
  const scopeLabel = isScopeActive
    ? `From Active Residue Pos ${selectedResidue}`
    : `All Structure Pairs (Whole Protein)`;

  let pairs = distData.pairs || [];
  if (viewer3DState.distFilterText) {
    const q = viewer3DState.distFilterText.toLowerCase();
    pairs = pairs.filter(p =>
      String(p.pos1).includes(q) ||
      String(p.pos2).includes(q) ||
      p.aa1.toLowerCase().includes(q) ||
      p.aa2.toLowerCase().includes(q) ||
      (p.pdb_res1 && String(p.pdb_res1).includes(q)) ||
      (p.pdb_res2 && String(p.pdb_res2).includes(q))
    );
  }

  const MAX_DRAWER_ROWS = 400;
  const totalFiltered = pairs.length;
  const shownPairs = totalFiltered > MAX_DRAWER_ROWS ? pairs.slice(0, MAX_DRAWER_ROWS) : pairs;

  const rows = shownPairs.map((p, idx) => {
    const isSel = selectedPair && selectedPair.pos1 === p.pos1 && selectedPair.pos2 === p.pos2;
    const badgeCls = p.distance <= 6.0 ? 'dist-badge-emerald'
      : (p.distance <= 8.0 ? 'dist-badge-cyan'
      : (p.distance <= 10.0 ? 'dist-badge-amber'
      : (p.distance <= 12.0 ? 'dist-badge-orange' : 'dist-badge-red')));
    const classLabel = p.distance < 8.0 ? 'Strict (&lt;8Å)' : (p.distance < 12.0 ? 'Near (8–12Å)' : 'Distant (&ge;12Å)');

    return `
      <tr class="dist-row ${isSel ? 'active' : ''}" onclick="selectDistancePairFromDrawer(${p.pos1}, ${p.pos2}, ${p.distance}, ${p.score})">
        <td style="font-family:monospace; font-size:10.5px; color:#94a3b8;">${idx + 1}</td>
        <td style="font-family:monospace; font-weight:700;">
          <span style="color:#38bdf8;">${p.pos1}${p.aa1}</span> ↔ <span style="color:#38bdf8;">${p.pos2}${p.aa2}</span>
        </td>
        <td>
          <span class="dist-badge ${badgeCls}">${p.distance.toFixed(2)} Å</span>
        </td>
        <td style="font-family:monospace; font-size:10.5px; color:#cbd5e1;">${p.separation}</td>
        <td style="font-family:monospace; font-size:10.5px; color:${p.score !== null ? (p.score >= 0.1 ? '#34d399' : '#cbd5e1') : '#64748b'};">
          ${p.score !== null ? p.score.toFixed(4) : '—'}
        </td>
        <td style="font-size:10px; color:var(--text-muted);">${classLabel}</td>
      </tr>
    `;
  }).join('');

  return `
    <div style="border-bottom:1px solid #1e293b; padding-bottom:8px;">
      <div style="display:flex; justify-content:space-between; align-items:center;">
        <span style="font-size:13px; font-weight:700; color:#38bdf8;">
          📏 Calculated Distances (≤ ${viewer3DState.distanceThreshold.toFixed(1)} Å)
        </span>
        <span class="badge dist-badge-cyan">${distData.pairs.length} pairs</span>
      </div>
      <div style="font-size:11px; color:#cbd5e1; margin-top:4px;">
        Scope: <b>${scopeLabel}</b> • Min: <b>${distData.minDist !== null ? distData.minDist.toFixed(2) + ' Å' : '—'}</b> • Mean: <b>${distData.meanDist !== null ? distData.meanDist.toFixed(2) + ' Å' : '—'}</b>
      </div>
    </div>

    <div style="margin-top:6px; margin-bottom:6px;">
      <input type="text" id="drawerDistSearch" placeholder="🔍 Filter residue or AA (e.g. 43, 73, ASP)..."
        value="${escapeHtml(viewer3DState.distFilterText)}"
        oninput="filterDrawerDistances(this.value)"
        style="width:100%; padding:5px 8px; font-size:11px; background:#0f172a; border:1px solid #1e293b; border-radius:4px; color:#f8fafc;">
    </div>

    <div class="table-container" style="max-height:360px;">
      <table>
        <thead>
          <tr>
            <th>#</th>
            <th>Residue Pair</th>
            <th>Distance</th>
            <th>|i–j|</th>
            <th>PHACE Score</th>
            <th>Class</th>
          </tr>
        </thead>
        <tbody>
          ${rows || '<tr><td colspan="6" style="text-align:center; padding:16px; color:#94a3b8;">No pairs found matching the distance threshold and search filter.</td></tr>'}
        </tbody>
      </table>
    </div>
    <div style="font-size:10.5px; color:#94a3b8; margin-top:4px; text-align:right;">
      ${totalFiltered > MAX_DRAWER_ROWS ? `<span style="float:left; color:#f59e0b;">Showing closest ${MAX_DRAWER_ROWS} of ${totalFiltered} pairs (use filter to narrow)</span>` : ''}💡 Click any row to focus &amp; measure in 3D
    </div>
  `;
}

function highlightSingleAtomIn3D(atomName) {
  selectedAtomName = atomName;
  const d = getStructCardData();
  if (d) {
    refresh3DScene(d);
    renderAtomInspectorDrawer(d, selectedResidue);
  }
}

function update3DStyle(style) {
  viewer3DState.style = style;
  document.querySelectorAll('#group3DStyle .mini-btn').forEach(b => {
    b.classList.toggle('active', b.getAttribute('data-style') === style);
  });
  const d = getStructCardData();
  if (d) refresh3DScene(d);
}

function update3DColorMode(colorMode) {
  viewer3DState.colorMode = colorMode;
  document.querySelectorAll('#group3DColor .mini-btn').forEach(b => {
    b.classList.toggle('active', b.getAttribute('data-color') === colorMode);
  });
  const d = getStructCardData();
  if (d) refresh3DScene(d);
}

function getFilteredCoevolutionPredictions(d) {
  if (!d || !d.top_contacts) return [];
  if (viewer3DState.topKMode === 'none' && coevFilterMode === 'topk') {
    return [];
  }

  if (coevFilterMode === 'topk') {
    const kMode = viewer3DState.topKMode || 'L5';
    if (kMode === 'none') return [];
    const L = d.length || (d.top_contacts ? d.top_contacts.length : 100);
    const kMap = {
      L10: d.k_L10 || Math.max(3, Math.floor(L / 10)),
      L5: d.k_L5 || Math.max(5, Math.floor(L / 5)),
      L2: d.k_L2 || Math.max(10, Math.floor(L / 2)),
      L: d.k_L || L,
      '2L': d.k_2L || Math.min(d.top_contacts.length, L * 2),
      all: (d.top_contacts || []).length
    };
    const kCut = kMap[kMode] || d.k_L5 || 28;
    return (d.top_contacts || []).slice(0, kCut);
  } else {
    // Threshold mode
    if (currentPhaceThreshold === null) return d.top_contacts || [];
    return (d.top_contacts || []).filter(c => c.score >= currentPhaceThreshold);
  }
}

function setUnifiedPredictionCutoff(kMode) {
  coevFilterMode = 'topk';
  viewer3DState.topKMode = kMode;
  contactMapTopK = kMode;

  const step = currentManifest && currentManifest.steps && currentManifest.steps[currentStepIndex];
  if (!step) return;

  const structCard = step.visualizations.find(c => c.card_type === 'structure_3d');
  const matCard = step.visualizations.find(c => c.card_type === 'contact_matrix');
  const perfCard = step.visualizations.find(c => c.card_type === 'validation_charts');

  // Sync button active classes in 3D toolbar
  document.querySelectorAll('#group3DTopK .mini-btn').forEach(b => {
    b.classList.toggle('active', b.getAttribute('data-topk') === kMode);
  });

  // Sync button active classes in 2D Contact Map toolbar
  document.querySelectorAll('#groupContactMapTopK .mini-btn').forEach(b => {
    b.classList.toggle('active', b.getAttribute('data-cmtopk') === kMode);
  });

  // If top-K cutoff is chosen, update threshold slider to match score of cutoff
  const cardWithContacts = structCard || matCard;
  if (kMode !== 'none' && cardWithContacts && cardWithContacts.data && cardWithContacts.data.top_contacts) {
    const d = cardWithContacts.data;
    const L = d.length || d.top_contacts.length;
    const kMap = {
      L10: d.k_L10 || Math.max(3, Math.floor(L / 10)),
      L5: d.k_L5 || Math.max(5, Math.floor(L / 5)),
      L2: d.k_L2 || Math.max(10, Math.floor(L / 2)),
      L: d.k_L || L,
      '2L': d.k_2L || Math.min(d.top_contacts.length, L * 2),
      all: (d.top_contacts || []).length
    };
    const cut = kMap[kMode];
    if (cut && d.top_contacts[cut - 1]) {
      currentPhaceThreshold = d.top_contacts[cut - 1].score;
      const slider = document.getElementById('phaceThresholdSlider');
      if (slider) slider.value = currentPhaceThreshold;
      const lbl = document.getElementById('phaceThresholdVal');
      if (lbl) lbl.innerText = (currentPhaceThreshold >= 0 ? '+' : '') + currentPhaceThreshold.toFixed(4);
    }
  }

  // Refresh 3D scene
  if (structCard) refresh3DScene(structCard.data);

  // Redraw Contact Matrix
  if (matCard) {
    drawSplitContactMatrixCanvas(matCard.data);
  }

  // Update Performance studio HUD & curves
  if (perfCard) {
    const protoData = getActivePerfData(perfCard.data);
    const curPt = findClosestThresholdPoint(protoData.sweep, currentPhaceThreshold);
    updatePhaceHUDDOM(curPt, protoData);
    drawPhaceThresholdCurvesCanvas(perfCard.data);
  }

  // Update table highlight
  updateTopContactsTableHighlight(currentPhaceThreshold);
}

function update3DTopK(kMode) {
  setUnifiedPredictionCutoff(kMode);
}

function toggle3DContactType(type, checked) {
  if (type === 'TP') viewer3DState.showTP = checked;
  if (type === 'Near') viewer3DState.showNear = checked;
  if (type === 'FP') viewer3DState.showFP = checked;
  const d = getStructCardData();
  if (d) refresh3DScene(d);
}

function toggleCalculatedDistancesMode() {
  const d = getStructCardData();
  if (viewer3DState.distanceMode === 'off') {
    viewer3DState.distanceMode = 'all';
  } else if (viewer3DState.distanceMode === 'all') {
    viewer3DState.distanceMode = 'active';
  } else {
    viewer3DState.distanceMode = 'off';
  }
  const isDistActive = viewer3DState.distanceMode !== 'off';
  const strip = document.getElementById('distanceToolbarStrip');
  if (strip) strip.style.display = isDistActive ? '' : 'none';

  const btnToggle = document.getElementById('btnToggleDistances');
  if (btnToggle) btnToggle.classList.toggle('active', isDistActive);

  syncDistanceScopeButtons();
  if (d) {
    refresh3DScene(d);
    renderAtomInspectorDrawer(d, selectedResidue);
  }
}

function syncDistanceScopeButtons() {
  document.querySelectorAll('#groupDistScope .mini-btn').forEach(b => {
    b.classList.toggle('active', b.getAttribute('data-distscope') === viewer3DState.distanceMode);
  });
}

function setDistanceScope(scope) {
  viewer3DState.distanceMode = scope;
  const isDistActive = scope !== 'off';
  const strip = document.getElementById('distanceToolbarStrip');
  if (strip) strip.style.display = isDistActive ? '' : 'none';

  const btnToggle = document.getElementById('btnToggleDistances');
  if (btnToggle) btnToggle.classList.toggle('active', isDistActive);

  syncDistanceScopeButtons();
  const d = getStructCardData();
  if (d) {
    refresh3DScene(d);
    renderAtomInspectorDrawer(d, selectedResidue);
  }
}

function onDistanceThresholdSliderChange(val) {
  const num = parseFloat(val);
  viewer3DState.distanceThreshold = num;
  const label = document.getElementById('distThresholdVal');
  if (label) label.textContent = `≤ ${num.toFixed(1)} Å`;

  document.querySelectorAll('#groupDistPresets .dist-chip').forEach(b => {
    const chipVal = parseFloat(b.getAttribute('data-distchip'));
    b.classList.toggle('active', Math.abs(chipVal - num) < 0.2);
  });

  scheduleFrame('distThrSlider', () => {
    const d = getStructCardData();
    if (d) {
      refresh3DScene(d);
      renderAtomInspectorDrawer(d, selectedResidue);
    }
  });
}

function setDistanceThresholdPreset(val) {
  const num = parseFloat(val);
  viewer3DState.distanceThreshold = num;
  const slider = document.getElementById('distThresholdSlider');
  if (slider) slider.value = num;
  const label = document.getElementById('distThresholdVal');
  if (label) label.textContent = `≤ ${num.toFixed(1)} Å`;

  document.querySelectorAll('#groupDistPresets .dist-chip').forEach(b => {
    const chipVal = parseFloat(b.getAttribute('data-distchip'));
    b.classList.toggle('active', Math.abs(chipVal - num) < 0.2);
  });

  const d = getStructCardData();
  if (d) {
    refresh3DScene(d);
    renderAtomInspectorDrawer(d, selectedResidue);
  }
}

function setDistanceMinSep(sep) {
  viewer3DState.distanceMinSep = parseInt(sep, 10);
  document.querySelectorAll('#groupDistSep .mini-btn').forEach(b => {
    b.classList.toggle('active', parseInt(b.getAttribute('data-sep'), 10) === viewer3DState.distanceMinSep);
  });
  const d = getStructCardData();
  if (d) {
    refresh3DScene(d);
    renderAtomInspectorDrawer(d, selectedResidue);
  }
}

function toggleDistLabels(checked) {
  viewer3DState.showDistLabels = checked;
  const d = getStructCardData();
  if (d) refresh3DScene(d);
}

function switchDrawerTab(tab) {
  viewer3DState.drawerTab = tab;
  const d = getStructCardData();
  if (d) renderAtomInspectorDrawer(d, selectedResidue);
}

function filterDrawerDistances(text) {
  viewer3DState.distFilterText = text;
  const d = getStructCardData();
  if (d) renderAtomInspectorDrawer(d, selectedResidue);
}

function selectDistancePairFromDrawer(pos1, pos2, dist, score) {
  const type = dist < 8.0 ? 'tp' : (dist < 12.0 ? 'near' : 'fp');
  broadcastPairSelect(pos1, pos2, score, dist, type);
}

function zoomToSelected3D() {
  if (!molViewer) return;
  const selResno = posToPdbResno[selectedResidue];
  if (selResno !== undefined && selResno !== null) {
    molViewer.zoomTo({ resi: selResno }, 500);
  }
}

function reset3DCamera() {
  if (!molViewer) return;
  molViewer.zoomTo({}, 500);
}

// ----------------------------------------------------------------------------
// Canvas 7: 2D Sequence-Ordered Split Contact Map
// ----------------------------------------------------------------------------
function setContactMapTopK(kMode) {
  setUnifiedPredictionCutoff(kMode);
}

function drawSplitContactMatrixCanvas(d) {
  const canvas = document.getElementById('canvasContactMatrix');
  if (!canvas) return;
  const hd = getHiDPIContext(canvas, 460, 440);
  const ctx = hd.ctx;
  const W = hd.width, H = hd.height;
  ctx.clearRect(0, 0, W, H);

  const L = d.length || 1;
  const pad = 32;
  const plotSz = Math.min(W, H) - pad - 12;
  const toP = pos => (pos - 1) / Math.max(1, L - 1) * plotSz;

  // Frame & diagonal
  ctx.fillStyle = '#050811';
  ctx.fillRect(pad, 8, plotSz, plotSz);
  ctx.strokeStyle = '#334155';
  ctx.strokeRect(pad, 8, plotSz, plotSz);
  ctx.beginPath();
  ctx.moveTo(pad, 8);
  ctx.lineTo(pad + plotSz, 8 + plotSz);
  ctx.stroke();

  // 1. Background: Ground truth physical contacts (<12Å and <8Å) on both triangles
  (d.true_near_12A || []).forEach(pt => {
    const [p1, p2] = pt;
    ctx.fillStyle = 'rgba(71, 85, 105, 0.35)';
    ctx.fillRect(pad + toP(p1) - 1.5, 8 + toP(p2) - 1.5, 3, 3);
    ctx.fillRect(pad + toP(p2) - 1.5, 8 + toP(p1) - 1.5, 3, 3);
  });

  (d.true_contacts_8A || []).forEach(pt => {
    const [p1, p2] = pt;
    ctx.fillStyle = 'rgba(56, 189, 248, 0.42)';
    ctx.fillRect(pad + toP(p1) - 2, 8 + toP(p2) - 2, 4, 4);
    ctx.fillRect(pad + toP(p2) - 2, 8 + toP(p1) - 2, 4, 4);
  });

  // 2. Overlay PHACE predictions (unified with 3D viewer & threshold studio)
  const topPreds = (contactMapTopK === 'none') ? [] : getFilteredCoevolutionPredictions(d);
  const clickTargets = [];

  const defaultHoverMsg = (contactMapTopK === 'none')
    ? 'Predictions hidden • Showing physical contacts (<8Å / <12Å)'
    : `Showing <b>${topPreds.length}</b> predictions • Click any dot to highlight in 3D`;
  const lblHover = document.getElementById('contactMapHover');
  if (lblHover) lblHover.innerHTML = defaultHoverMsg;

  topPreds.forEach(c => {
    const x1 = pad + toP(c.pos2), y1 = 8 + toP(c.pos1); // Upper triangle
    const x2 = pad + toP(c.pos1), y2 = 8 + toP(c.pos2); // Lower triangle
    const col = c.type === 'tp' ? '#10b981' : (c.type === 'near' ? '#f59e0b' : '#ef4444');

    [{ x: x1, y: y1 }, { x: x2, y: y2 }].forEach(pt => {
      ctx.beginPath();
      ctx.arc(pt.x, pt.y, 4.2, 0, Math.PI * 2);
      ctx.fillStyle = col;
      ctx.fill();
      ctx.strokeStyle = '#050811';
      ctx.lineWidth = 1;
      ctx.stroke();
      clickTargets.push({ x: pt.x, y: pt.y, c });
    });
  });

  // Axis ticks
  ctx.fillStyle = '#94a3b8';
  ctx.font = '10px monospace';
  for (let p = 1; p <= L; p += Math.max(10, Math.round(L / 6))) {
    const off = toP(p);
    ctx.fillText(p, pad + off - 6, 8 + plotSz + 14);
    ctx.fillText(p, 4, 12 + off);
  }

  canvas.onmousemove = rafThrottle(e => {
    const rect = canvas.getBoundingClientRect();
    const mx = (e.clientX - rect.left) * (W / rect.width);
    const my = (e.clientY - rect.top) * (H / rect.height);
    let best = null, bestD = 30;
    for (const t of clickTargets) {
      const dist = Math.hypot(t.x - mx, t.y - my);
      if (dist < bestD) { bestD = dist; best = t; }
    }
    const lbl = document.getElementById('contactMapHover');
    if (best && bestD < 10 && lbl) {
      const c = best.c;
      lbl.innerHTML = `#${c.rank}: <b>Pos ${c.pos1}${c.aa1}–${c.pos2}${c.aa2}</b> | Score: <b>${c.score}</b> | Dist: <b>${c.distance} Å</b> (${c.type.toUpperCase()})`;
    } else if (lbl && bestD >= 10) {
      lbl.innerHTML = defaultHoverMsg;
    }
  });

  canvas.onmouseleave = () => {
    const lbl = document.getElementById('contactMapHover');
    if (lbl) lbl.innerHTML = defaultHoverMsg;
  };

  canvas.onclick = e => {
    const rect = canvas.getBoundingClientRect();
    const mx = (e.clientX - rect.left) * (W / rect.width);
    const my = (e.clientY - rect.top) * (H / rect.height);
    let best = null, bestD = 30;
    for (const t of clickTargets) {
      const dist = Math.hypot(t.x - mx, t.y - my);
      if (dist < bestD) { bestD = dist; best = t; }
    }
    if (best && bestD < 12) {
      const c = best.c;
      broadcastPairSelect(c.pos1, c.pos2, c.score, c.distance, c.type);
    }
  };
}

// ----------------------------------------------------------------------------
// Canvas 8: PHACE Score vs Physical Distance Scatter Plot
// ----------------------------------------------------------------------------
function drawScoreVsDistanceCanvas(d) {
  const canvas = document.getElementById('canvasScoreVsDist');
  if (!canvas) return;
  const hd = getHiDPIContext(canvas, 480, 180);
  const ctx = hd.ctx;
  const W = hd.width, H = hd.height;
  ctx.clearRect(0, 0, W, H);

  const pts = d.scatter_pairs || [];
  if (pts.length === 0) return;

  const padL = 36, padR = 12, padT = 12, padB = 24;
  const plotW = W - padL - padR;
  const plotH = H - padT - padB;

  const maxScore = Math.max(0.2, ...pts.map(p => p.score));
  const minScore = Math.min(-0.1, ...pts.map(p => p.score));
  const maxDist = Math.min(45, Math.max(20, ...pts.map(p => p.distance)));

  const toX = s => padL + ((s - minScore) / (maxScore - minScore + 1e-9)) * plotW;
  const toY = dist => padT + (1.0 - Math.min(maxDist, dist) / maxDist) * plotH;

  // 8Å contact threshold and 16Å non-contact threshold lines
  const y8 = toY(8.0), y16 = toY(16.0);
  ctx.strokeStyle = '#10b981';
  ctx.setLineDash([4, 3]);
  ctx.beginPath(); ctx.moveTo(padL, y8); ctx.lineTo(padL + plotW, y8); ctx.stroke();
  ctx.strokeStyle = '#ef4444';
  ctx.beginPath(); ctx.moveTo(padL, y16); ctx.lineTo(padL + plotW, y16); ctx.stroke();
  ctx.setLineDash([]);

  ctx.fillStyle = '#34d399';
  ctx.font = '9.5px sans-serif';
  ctx.fillText('8Å Contact', 2, y8 + 3);
  ctx.fillStyle = '#f87171';
  ctx.fillText('16Å Non-C', 2, y16 + 3);

  pts.forEach(p => {
    const x = toX(p.score), y = toY(p.distance);
    ctx.beginPath();
    ctx.arc(x, y, p.is_top ? 3.0 : 2.0, 0, Math.PI * 2);
    ctx.fillStyle = p.type === 'tp' ? '#10b981' : (p.type === 'near' ? '#f59e0b' : (p.is_top ? '#ef4444' : '#475569'));
    ctx.globalAlpha = p.is_top ? 0.9 : 0.45;
    ctx.fill();
  });
  ctx.globalAlpha = 1.0;

  ctx.fillStyle = '#94a3b8';
  ctx.font = '10px sans-serif';
  ctx.fillText('PHACE Coevolution Score (WCCC) →', W / 2 - 75, H - 5);
}

// ----------------------------------------------------------------------------
// Canvas 9: Interactive MCC & F1 vs PHACE Threshold Curve
// ----------------------------------------------------------------------------
function drawPhaceThresholdCurvesCanvas(d) {
  const canvas = document.getElementById('canvasPhacePerfCurve');
  if (!canvas) return;
  const hd = getHiDPIContext(canvas, 480, 210);
  const ctx = hd.ctx, W = hd.width, H = hd.height;
  ctx.clearRect(0, 0, W, H);

  const protoData = getActivePerfData(d);
  const sweep = protoData.sweep || [];
  if (sweep.length === 0) return;

  const padL = 40, padR = 24, padT = 20, padB = 30;
  const plotW = W - padL - padR;
  const plotH = H - padT - padB;

  const minS = protoData.min_score !== undefined ? protoData.min_score : 0;
  const maxS = protoData.max_score !== undefined ? protoData.max_score : 1;
  const sRange = Math.max(1e-5, maxS - minS);

  const toX = s => padL + ((s - minS) / sRange) * plotW;
  const toY = val => padT + (1.0 - Math.max(0.0, Math.min(1.0, val))) * plotH;

  // Grid lines
  ctx.strokeStyle = '#1e293b';
  ctx.lineWidth = 1;
  for (let v = 0.0; v <= 1.001; v += 0.25) {
    const y = toY(v);
    ctx.beginPath(); ctx.moveTo(padL, y); ctx.lineTo(padL + plotW, y); ctx.stroke();
    ctx.fillStyle = '#64748b';
    ctx.font = '9.5px sans-serif';
    ctx.fillText(v.toFixed(2), 8, y + 3);
  }

  // Draw F1 Curve (Amber)
  ctx.beginPath();
  sweep.forEach((pt, idx) => {
    const x = toX(pt.threshold), y = toY(pt.f1);
    if (idx === 0) ctx.moveTo(x, y); else ctx.lineTo(x, y);
  });
  ctx.strokeStyle = '#f59e0b';
  ctx.lineWidth = 2.2;
  ctx.stroke();

  // Draw MCC Curve (Sky Blue)
  ctx.beginPath();
  sweep.forEach((pt, idx) => {
    const x = toX(pt.threshold), y = toY(pt.mcc);
    if (idx === 0) ctx.moveTo(x, y); else ctx.lineTo(x, y);
  });
  ctx.strokeStyle = '#38bdf8';
  ctx.lineWidth = 2.4;
  ctx.stroke();

  // Highlight Peak MCC
  if (protoData.best_mcc) {
    const mx = toX(protoData.best_mcc.threshold);
    const my = toY(protoData.best_mcc.mcc);
    ctx.fillStyle = '#38bdf8';
    ctx.beginPath(); ctx.arc(mx, my, 4.5, 0, Math.PI * 2); ctx.fill();
    ctx.fillStyle = '#f8fafc';
    ctx.font = 'bold 9.5px sans-serif';
    ctx.fillText(`Peak MCC ${protoData.best_mcc.mcc}`, Math.min(W - 90, mx - 20), my - 8);
  }

  // Highlight Peak F1
  if (protoData.best_f1) {
    const fx = toX(protoData.best_f1.threshold);
    const fy = toY(protoData.best_f1.f1);
    ctx.fillStyle = '#f59e0b';
    ctx.beginPath(); ctx.arc(fx, fy, 4, 0, Math.PI * 2); ctx.fill();
  }

  // Draw Vertical Slider Cursor at currentPhaceThreshold
  if (currentPhaceThreshold !== null) {
    const cx = toX(currentPhaceThreshold);
    ctx.strokeStyle = '#10b981';
    ctx.lineWidth = 1.8;
    ctx.setLineDash([4, 3]);
    ctx.beginPath(); ctx.moveTo(cx, padT); ctx.lineTo(cx, padT + plotH); ctx.stroke();
    ctx.setLineDash([]);

    // Marker knob on top
    ctx.fillStyle = '#10b981';
    ctx.beginPath(); ctx.arc(cx, padT, 4, 0, Math.PI * 2); ctx.fill();

    const curPt = findClosestThresholdPoint(sweep, currentPhaceThreshold);
    ctx.fillStyle = '#34d399';
    ctx.font = 'bold 10px sans-serif';
    ctx.fillText(`τ=${currentPhaceThreshold.toFixed(3)} (MCC ${curPt.mcc})`, Math.min(W - 130, Math.max(padL + 5, cx - 40)), padT + 14);
  }

  // Legend
  ctx.fillStyle = '#38bdf8';
  ctx.font = 'bold 10px sans-serif';
  ctx.fillText('— MCC', W - 120, padT + 12);
  ctx.fillStyle = '#f59e0b';
  ctx.fillText('— F1 Score', W - 70, padT + 12);

  // X Axis Label
  ctx.fillStyle = '#94a3b8';
  ctx.font = '10px sans-serif';
  ctx.fillText(`Score Threshold (τ): ${minS.toFixed(3)} → ${maxS.toFixed(3)} (Click plot to slide)`, W / 2 - 120, H - 8);

  // Click on plot to slide threshold
  canvas.onclick = e => {
    const rect = canvas.getBoundingClientRect();
    const mx = (e.clientX - rect.left) * (W / rect.width);
    if (mx >= padL && mx <= padL + plotW) {
      const clickVal = minS + ((mx - padL) / plotW) * sRange;
      const slider = document.getElementById('phaceThresholdSlider');
      if (slider) slider.value = clickVal;
      onPhaceThresholdSliderInput(clickVal);
    }
  };
}

// ----------------------------------------------------------------------------
// Canvas 10: ROC & Precision-Recall Curves with Truth Baselines & Hover HUD
// ----------------------------------------------------------------------------
function drawPhaceRocPrCanvas(d) {
  const canvas = document.getElementById('canvasPhaceRocPr');
  if (!canvas) return;
  const hd = getHiDPIContext(canvas, 540, 230);
  const ctx = hd.ctx, W = hd.width, H = hd.height;
  ctx.clearRect(0, 0, W, H);

  const protoData = getActivePerfData(d);
  const rocPts = protoData.roc_pts || [];
  const seqRocPts = protoData.seq_roc_pts || [];
  const prPts = protoData.pr_pts || [];
  const seqPrPts = protoData.seq_pr_pts || [];

  const padL = 36, padR = 14, padT = 30, padB = 26;
  const gap = 34;
  const subW = (W - padL - padR - gap) / 2;
  const subH = H - padT - padB;

  // Helper grid drawer
  function drawPlotGrid(x0, y0, w, h) {
    ctx.fillStyle = '#060a14';
    ctx.fillRect(x0, y0, w, h);
    ctx.strokeStyle = '#1e293b';
    ctx.lineWidth = 1;
    ctx.strokeRect(x0, y0, w, h);

    ctx.strokeStyle = 'rgba(255, 255, 255, 0.04)';
    ctx.beginPath();
    [0.25, 0.50, 0.75].forEach(frac => {
      // Horizontal
      ctx.moveTo(x0, y0 + frac * h);
      ctx.lineTo(x0 + w, y0 + frac * h);
      // Vertical
      ctx.moveTo(x0 + frac * w, y0);
      ctx.lineTo(x0 + frac * w, y0 + h);
    });
    ctx.stroke();
  }

  // =========================================================================
  // 1. LEFT SUBPLOT: ROC Curve (PHACE vs Sequence Separation vs Random 0.50)
  // =========================================================================
  const x1 = padL, y1 = padT;
  drawPlotGrid(x1, y1, subW, subH);

  // Subplot Header
  ctx.fillStyle = '#f8fafc';
  ctx.font = 'bold 11px sans-serif';
  ctx.fillText('Receiver Operating Characteristic (ROC)', x1, y1 - 12);

  // Diagonal Random Reference (AUC = 0.50)
  ctx.setLineDash([3, 3]);
  ctx.strokeStyle = '#475569';
  ctx.lineWidth = 1;
  ctx.beginPath();
  ctx.moveTo(x1, y1 + subH);
  ctx.lineTo(x1 + subW, y1);
  ctx.stroke();
  ctx.setLineDash([]);

  // Sequence Separation Baseline Curve (-|pos1 - pos2|)
  if (seqRocPts.length > 0) {
    ctx.beginPath();
    seqRocPts.forEach((pt, i) => {
      const px = x1 + Math.max(0, Math.min(1, pt.fpr)) * subW;
      const py = y1 + (1.0 - Math.max(0, Math.min(1, pt.tpr))) * subH;
      if (i === 0) ctx.moveTo(px, py); else ctx.lineTo(px, py);
    });
    ctx.setLineDash([4, 3]);
    ctx.strokeStyle = '#fb923c';
    ctx.lineWidth = 1.8;
    ctx.stroke();
    ctx.setLineDash([]);
  }

  // PHACE ROC Curve
  if (rocPts.length > 0) {
    ctx.beginPath();
    rocPts.forEach((pt, i) => {
      const px = x1 + Math.max(0, Math.min(1, pt.fpr)) * subW;
      const py = y1 + (1.0 - Math.max(0, Math.min(1, pt.tpr))) * subH;
      if (i === 0) ctx.moveTo(px, py); else ctx.lineTo(px, py);
    });
    ctx.strokeStyle = '#38bdf8';
    ctx.lineWidth = 2.4;
    ctx.stroke();
  }

  // ROC Legend & Badges (top-left inside plot)
  const legX1 = x1 + 8, legY1 = y1 + 14;
  ctx.fillStyle = 'rgba(6, 10, 20, 0.85)';
  ctx.fillRect(legX1 - 4, legY1 - 10, 150, 48);
  ctx.strokeStyle = '#1e293b';
  ctx.strokeRect(legX1 - 4, legY1 - 10, 150, 48);

  // Line 1: PHACE AUC
  ctx.fillStyle = '#38bdf8';
  ctx.font = 'bold 10.5px sans-serif';
  ctx.fillText(`● PHACE AUC: ${protoData.auc ?? '-'}`, legX1, legY1 + 2);

  // Line 2: Seq-Sep AUC
  ctx.fillStyle = '#fb923c';
  ctx.font = '9.5px sans-serif';
  ctx.fillText(`╌╌ Seq-Sep: ${protoData.seq_auc ?? '-'}`, legX1, legY1 + 16);

  // Line 3: Random Baseline & Delta
  ctx.fillStyle = '#94a3b8';
  ctx.fillText(`╌╌ Random: 0.500`, legX1, legY1 + 30);

  const deltaAuc = protoData.delta_auc !== undefined ? protoData.delta_auc : (protoData.auc && protoData.seq_auc ? (protoData.auc - protoData.seq_auc) : null);
  if (deltaAuc !== null) {
    const isPos = deltaAuc >= 0;
    ctx.fillStyle = isPos ? '#34d399' : '#f87171';
    ctx.font = 'bold 9.5px monospace';
    ctx.fillText(`${isPos ? '+' : ''}${deltaAuc.toFixed(3)} vs Seq`, legX1 + 84, legY1 + 16);
  }

  // Ticks & Axis Labels
  ctx.fillStyle = '#64748b';
  ctx.font = '9px monospace';
  ctx.fillText('0', x1 - 10, y1 + subH);
  ctx.fillText('1.0', x1 - 18, y1 + 6);
  ctx.fillText('0', x1, y1 + subH + 12);
  ctx.fillText('1.0', x1 + subW - 14, y1 + subH + 12);

  ctx.fillStyle = '#94a3b8';
  ctx.font = '9.5px sans-serif';
  ctx.fillText('False Positive Rate (FPR) →', x1 + subW / 2 - 50, y1 + subH + 16);

  // =========================================================================
  // 2. RIGHT SUBPLOT: Precision-Recall Curve (PHACE vs Seq-Sep vs Random Prior)
  // =========================================================================
  const x2 = x1 + subW + gap, y2 = padT;
  drawPlotGrid(x2, y2, subW, subH);

  // Subplot Header
  ctx.fillStyle = '#f8fafc';
  ctx.font = 'bold 11px sans-serif';
  ctx.fillText('Precision-Recall (PR) Curve', x2, y2 - 12);

  // Horizontal Random Prior Baseline (e.g. 2.0% or 50.0%)
  const priorVal = protoData.prior !== undefined ? protoData.prior : 2.0;
  const clampedPrior = Math.max(0.1, Math.min(100, priorVal));
  const priorY = y2 + (1.0 - clampedPrior / 100) * subH;

  ctx.setLineDash([3, 3]);
  ctx.strokeStyle = '#ef4444';
  ctx.lineWidth = 1.2;
  ctx.beginPath();
  ctx.moveTo(x2, priorY);
  ctx.lineTo(x2 + subW, priorY);
  ctx.stroke();
  ctx.setLineDash([]);

  // Prior Label next to line
  ctx.fillStyle = '#ef4444';
  ctx.font = '8.5px monospace';
  ctx.fillText(`Prior ${clampedPrior.toFixed(1)}%`, x2 + subW - 55, priorY > y2 + 12 ? priorY - 3 : priorY + 11);

  // Sequence Separation PR Curve
  if (seqPrPts.length > 0) {
    ctx.beginPath();
    seqPrPts.forEach((pt, i) => {
      const px = x2 + (Math.max(0, Math.min(100, pt.recall)) / 100) * subW;
      const py = y2 + (1.0 - Math.max(0, Math.min(100, pt.precision)) / 100) * subH;
      if (i === 0) ctx.moveTo(px, py); else ctx.lineTo(px, py);
    });
    ctx.setLineDash([4, 3]);
    ctx.strokeStyle = '#fb923c';
    ctx.lineWidth = 1.8;
    ctx.stroke();
    ctx.setLineDash([]);
  }

  // PHACE PR Curve
  if (prPts.length > 0) {
    ctx.beginPath();
    prPts.forEach((pt, i) => {
      const px = x2 + (Math.max(0, Math.min(100, pt.recall)) / 100) * subW;
      const py = y2 + (1.0 - Math.max(0, Math.min(100, pt.precision)) / 100) * subH;
      if (i === 0) ctx.moveTo(px, py); else ctx.lineTo(px, py);
    });
    ctx.strokeStyle = '#34d399';
    ctx.lineWidth = 2.4;
    ctx.stroke();
  }

  // PR Legend & Badges (top-right inside plot)
  const legX2 = x2 + subW - 156, legY2 = y2 + 14;
  ctx.fillStyle = 'rgba(6, 10, 20, 0.85)';
  ctx.fillRect(legX2 - 4, legY2 - 10, 154, 48);
  ctx.strokeStyle = '#1e293b';
  ctx.strokeRect(legX2 - 4, legY2 - 10, 154, 48);

  // Line 1: PHACE PR AUC
  ctx.fillStyle = '#34d399';
  ctx.font = 'bold 10.5px sans-serif';
  ctx.fillText(`● PHACE PR: ${protoData.aupr ?? '-'}`, legX2, legY2 + 2);

  // Line 2: Seq-Sep PR AUC
  ctx.fillStyle = '#fb923c';
  ctx.font = '9.5px sans-serif';
  ctx.fillText(`╌╌ Seq-Sep: ${protoData.seq_aupr ?? '-'}`, legX2, legY2 + 16);

  // Line 3: Random Prior & Fold Enrichment
  ctx.fillStyle = '#ef4444';
  ctx.fillText(`╌╌ Prior: ${clampedPrior.toFixed(1)}%`, legX2, legY2 + 30);

  const enrichment = protoData.aupr ? (protoData.aupr / (clampedPrior / 100)).toFixed(1) : null;
  if (enrichment !== null) {
    ctx.fillStyle = '#38bdf8';
    ctx.font = 'bold 9.5px monospace';
    ctx.fillText(`${enrichment}x over prior`, legX2 + 82, legY2 + 2);
  }

  // Ticks & Axis Labels
  ctx.fillStyle = '#64748b';
  ctx.font = '9px monospace';
  ctx.fillText('0%', x2 - 16, y2 + subH);
  ctx.fillText('100%', x2 - 25, y2 + 6);
  ctx.fillText('0', x2, y2 + subH + 12);
  ctx.fillText('1.0', x2 + subW - 14, y2 + subH + 12);

  ctx.fillStyle = '#94a3b8';
  ctx.font = '9.5px sans-serif';
  ctx.fillText('Recall (Sensitivity) →', x2 + subW / 2 - 45, y2 + subH + 16);
}

function mountPhacePerformanceStudio(d) {
  if (phacePerfTab === 'curves') {
    drawPhaceThresholdCurvesCanvas(d);
  } else if (phacePerfTab === 'roc_pr') {
    drawPhaceRocPrCanvas(d);
  } else if (phacePerfTab === 'summary') {
    drawScoreVsDistanceCanvas(d);
  }
}

// ============================================================================
// Synchronized Brushing & Entity Bus Broadcast
// ============================================================================
function broadcastEntitySelect(type, id) {
  if (type === 'residue') {
    selectedResidue = parseInt(id, 10);
    selectedAtomName = null;
    updateEntityBanner();

    // Update sequence ribbon highlights if mounted
    document.querySelectorAll('.seq-cell').forEach(el => el.classList.remove('brush-active'));
    const activeCell = document.getElementById(`seq_cell_${selectedResidue}`);
    if (activeCell) activeCell.classList.add('brush-active');

    // Re-render current step's interactive views
    const step = currentManifest.steps[currentStepIndex];
    const structCard = step.visualizations.find(c => c.card_type === 'structure_3d');
    if (structCard) {
      refresh3DScene(structCard.data);
      renderAtomInspectorDrawer(structCard.data, selectedResidue);
    }
    const tolCard = step.visualizations.find(c => c.card_type === 'tolerance_heatmap');
    if (tolCard) {
      drawToleranceHeatmapCanvas(tolCard.data);
      renderResidueToleranceDetail(tolCard.data, selectedResidue);
    }
    const msaProfCard = step.visualizations.find(c => c.card_type === 'msa_profile');
    if (msaProfCard) drawMsaProfileCanvas(msaProfCard.data);
    const msaViewCard = step.visualizations.find(c => c.card_type === 'msa_viewer');
    if (msaViewCard) drawMsaViewerCanvas(msaViewCard.data);
  }
}

function broadcastPairSelect(pos1, pos2, score, distance, type) {
  selectedResidue = pos1;
  selectedPair = { pos1, pos2, score, distance, type };
  selectedAtomName = null;
  updateEntityBanner();

  const step = currentManifest.steps[currentStepIndex];
  const structCard = step.visualizations.find(c => c.card_type === 'structure_3d');
  if (structCard) {
    refresh3DScene(structCard.data);
    renderAtomInspectorDrawer(structCard.data, pos1);
    const r1 = posToPdbResno[pos1], r2 = posToPdbResno[pos2];
    if (molViewer && r1 && r2) {
      molViewer.zoomTo({ resi: [r1, r2] }, 500);
    }
  }
}

function escapeHtml(str) {
  return String(str || '')
    .replace(/&/g, '&amp;')
    .replace(/</g, '&lt;')
    .replace(/>/g, '&gt;');
}

// ============================================================================
// Steps 1 & 2 Cockpit Studio (Synchronized Homology & Alignment Cockpit)
// ============================================================================
function toggleCockpitMode() {
  const btn = document.getElementById('cockpitToggleBtn');
  const stepper = document.getElementById('stepperBar');
  const area = document.getElementById('contentArea');

  if (isCockpitMode) {
    isCockpitMode = false;
    if (btn) {
      btn.innerText = '🔬 Steps 1+2 Cockpit';
      btn.style.background = 'rgba(168, 85, 247, 0.15)';
      btn.style.borderColor = '#a855f7';
      btn.style.color = '#c084fc';
    }
    if (stepper) stepper.style.display = 'flex';
    renderStepper();
    showStep(currentStepIndex);
  } else {
    isCockpitMode = true;
    if (isComparisonMode) {
      isComparisonMode = false;
      const cBtn = document.getElementById('compareToggleBtn');
      if (cBtn) {
        cBtn.innerText = '⚖️ Compare Normal vs Boring';
        cBtn.style.background = 'rgba(56, 189, 248, 0.12)';
        cBtn.style.borderColor = '#38bdf8';
      }
    }
    dispose3DViewer();
    if (btn) {
      btn.innerText = '✕ Exit Cockpit View';
      btn.style.background = '#a855f7';
      btn.style.borderColor = '#c084fc';
      btn.style.color = '#ffffff';
    }
    if (stepper) stepper.style.display = 'flex';
    renderStepper();
    renderCockpitView();
  }
}

function renderCockpitView() {
  if (!currentManifest) return;
  const pId = currentManifest.target_id || 'O15392';
  const step1 = currentManifest.steps[0];
  const step2 = currentManifest.steps[1];
  if (!step1 || !step2) return;

  const scatterCard = step1.visualizations.find(c => c.card_type === 'scatter_2d');
  const funnelCard = step1.visualizations.find(c => c.card_type === 'search_funnel');
  const seqCard = step1.visualizations.find(c => c.card_type === 'sequence_viewer');
  const profileCard = step2.visualizations.find(c => c.card_type === 'msa_profile');
  const viewerCard = step2.visualizations.find(c => c.card_type === 'msa_viewer');

  const area = document.getElementById('contentArea');
  if (!area) return;

  area.innerHTML = `
    <div class="cockpit-header-banner">
      <div>
        <div style="font-size:15px; font-weight:800; color:#f8fafc; display:flex; align-items:center; gap:8px;">
          <span>🔬 Homology & Alignment Cockpit: Real-Time Upstream-to-Downstream Linkage</span>
          <span style="font-size:11px; background:#a855f7; color:white; padding:1px 7px; border-radius:4px; font-weight:700;">${escapeHtml(pId)}</span>
        </div>
        <div style="font-size:11.5px; color:#cbd5e1; margin-top:3px;">
          Hover or click <b>Accepted dots (Green)</b> to immediately jump to and highlight their row in the MSA. 
          Hover <b>Rejected dots (Red/Yellow)</b> to project real-time <b>Ghost Footprints</b> over the Query alignment and position ruler.
        </div>
      </div>
      <div style="display:flex; align-items:center; gap:8px;">
        <button class="mini-btn" style="border:1px solid var(--border); padding:4px 10px; font-size:11px; cursor:pointer;" onclick="clearGhostHit(); resetScatterZoom();">🔄 Reset View</button>
        <button class="mini-btn highlight" style="border:1px solid #ef4444; color:#fca5a5; background:rgba(239,68,68,0.15); padding:4px 10px; font-size:11px; font-weight:700; cursor:pointer;" onclick="toggleCockpitMode()">✕ Exit Cockpit</button>
      </div>
    </div>

    <div class="cockpit-layout">
      <!-- LEFT COLUMN: Step 1 (Homolog Search & Acceptance Landscape) -->
      <div class="cockpit-column">
        <div class="visual-card span-12" id="card_search_scatter_card">
          <div class="visual-header">
            <span class="visual-title">1. Upstream Homology Landscape (Accepted vs. Filter Exclusions)</span>
            <span class="visual-subtitle">Hover hits to link with alignment on right</span>
          </div>
          <div id="body_search_scatter_card" class="visual-body">
            ${renderCardHTML(scatterCard)}
          </div>
        </div>

        <div class="visual-card span-12" id="card_query_seq_card">
          <div class="visual-header">
            <span class="visual-title">Query Sequence & Ghost Footprint Target</span>
          </div>
          <div id="body_query_seq_card" class="visual-body">
            <div id="ghostFootprintCallout"></div>
            ${renderCardHTML(seqCard)}
          </div>
        </div>

        <div class="visual-card span-12 collapsed" id="card_search_funnel_card">
          <div class="visual-header" onclick="toggleCardCollapse('search_funnel_card')">
            <div class="visual-title-wrap">
              <span class="collapse-icon" id="collapse_icon_search_funnel_card">▶</span>
              <span class="visual-title">Search Funnel Breakdown</span>
            </div>
          </div>
          <div id="body_search_funnel_card" class="visual-body">
            ${renderCardHTML(funnelCard)}
          </div>
        </div>
      </div>

      <!-- RIGHT COLUMN: Step 2 (Alignment Profile & Canvas MSA Viewer) -->
      <div class="cockpit-column">
        <div class="visual-card span-12" id="card_msa_viewer_card">
          <div class="visual-header">
            <span class="visual-title">2. Downstream MSA Matrix & Query-Anchored Masking</span>
            <span class="visual-subtitle">Sticky Query + Row Provenance Chips + Live Ghost Track</span>
          </div>
          <div id="body_msa_viewer_card" class="visual-body">
            ${renderCardHTML(viewerCard)}
          </div>
        </div>

        <div class="visual-card span-12" id="card_msa_profile_card">
          <div class="visual-header">
            <span class="visual-title">Neff Informational Depth, Occupancy & Shannon Entropy</span>
          </div>
          <div id="body_msa_profile_card" class="visual-body">
            ${renderCardHTML(profileCard)}
          </div>
        </div>
      </div>
    </div>
  `;

  setTimeout(() => {
    try {
      if (scatterCard) mountInteractiveCard(scatterCard);
      if (viewerCard) mountInteractiveCard(viewerCard);
      if (profileCard) mountInteractiveCard(profileCard);
    } catch (e) {
      console.error('Error mounting cockpit cards:', e);
    }
  }, 30);
}

// ============================================================================
// Pipeline Comparison Mode (Normal vs Boring)
// ============================================================================
let isComparisonMode = false;
let currentComparisonData = null;

async function toggleComparisonMode() {
  const btn = document.getElementById('compareToggleBtn');
  const stepper = document.getElementById('stepperBar');
  const area = document.getElementById('contentArea');

  if (isComparisonMode) {
    isComparisonMode = false;
    if (btn) {
      btn.innerText = '⚖️ Compare Normal vs Boring';
      btn.style.background = 'rgba(56, 189, 248, 0.12)';
      btn.style.borderColor = '#38bdf8';
    }
    if (stepper) stepper.style.display = 'flex';
    showStep(currentStepIndex);
  } else {
    isComparisonMode = true;
    dispose3DViewer();
    if (btn) {
      btn.innerText = '🔙 Return to Pipeline Steps';
      btn.style.background = 'rgba(245, 158, 11, 0.2)';
      btn.style.borderColor = '#f59e0b';
    }
    if (stepper) stepper.style.display = 'none';

    area.innerHTML = '<div style="padding: 32px; color: var(--text-muted); font-size: 14px;">⏳ Loading comprehensive pipeline comparison between <b>Normal</b> and <b>Boring</b>...</div>';

    try {
      let comp = null;
      const compText = readDataIsland('bg-comparison-O15392');
      if (compText) {
        comp = JSON.parse(compText);
      } else if (window.PRELOADED_COMPARISONS && window.PRELOADED_COMPARISONS['O15392']) {
        comp = window.PRELOADED_COMPARISONS['O15392'];
      } else {
        const resp = await fetch('/api/comparison/O15392');
        if (resp.ok) comp = await resp.json();
      }
      if (!comp) throw new Error('Could not load comparison data');
      currentComparisonData = comp;
      renderComparisonDashboard(comp);
    } catch (err) {
      area.innerHTML = `<div style="padding: 24px; color: var(--danger);">Failed to load pipeline comparison: ${escapeHtml(err.message)}</div>`;
    }
  }
}

function renderComparisonDashboard(comp) {
  const area = document.getElementById('contentArea');
  const m = comp.metrics;
  const pId = comp.protein_id;

  const html = `
    <div class="comp-container">
      <div class="comp-header-box">
        <div style="display:flex; justify-content:space-between; align-items:flex-start; flex-wrap:wrap; gap:12px;">
          <div>
            <div style="font-size:20px; font-weight:800; color:#f8fafc; display:flex; align-items:center; gap:8px;">
              <span>⚖️ Pipeline Comparative Audit: Normal vs Boring</span>
              <span class="comp-badge-boring" style="font-size:12px;">Protein: ${escapeHtml(pId)}</span>
            </div>
            <div style="font-size:13px; color:var(--text-muted); margin-top:6px; line-height:1.5;">
              Comparing the standard <b>Boring Pipeline</b> (Reference Proteomes, 90% clustering, full-sequence MAFFT, IQ-TREE ML search, 2QFA @ 1.40 Å)
              against the multi-layered <b>Normal Pipeline</b> (ColabFold env search, stripped sequences, IQ-TREE --fast, 3UED @ 2.70 Å).
            </div>
          </div>
          <div style="display:flex; gap:8px;">
            <button class="mini-btn" style="border:1px solid #10b981; color:#34d399; background:rgba(16,185,129,0.15); font-weight:700; padding:6px 12px; cursor:pointer;" onclick="loadProtein('${pId}_boring'); toggleComparisonMode();">
              🔬 Inspect Boring Pipeline (${pId}_boring)
            </button>
            <button class="mini-btn" style="border:1px solid #38bdf8; color:#38bdf8; background:rgba(56,189,248,0.15); font-weight:700; padding:6px 12px; cursor:pointer;" onclick="loadProtein('${pId}'); toggleComparisonMode();">
              🔬 Inspect Normal Pipeline (${pId})
            </button>
          </div>
        </div>
      </div>

      <!-- KPI Scorecards -->
      <div class="comp-kpi-grid">
        <div class="comp-kpi-card" style="border-left: 4px solid #10b981;">
          <div class="comp-kpi-title">Top-L/5 Precision (k=${comp.k_l5})</div>
          <div class="comp-kpi-val-row">
            <div>
              <div style="font-size:11px; color:#34d399; font-weight:700;">BORING PIPELINE</div>
              <div class="comp-kpi-val" style="color:#34d399;">${(m.boring_pipeline_raw.top_l5_prec * 100).toFixed(1)}%</div>
            </div>
            <div style="text-align:right;">
              <div style="font-size:11px; color:#38bdf8; font-weight:700;">NORMAL PIPELINE</div>
              <div class="comp-kpi-val" style="color:#38bdf8;">${(m.normal_pipeline.top_l5_prec * 100).toFixed(1)}%</div>
            </div>
          </div>
          <div style="font-size:11px; color:var(--text-muted); margin-top:6px; border-top:1px solid var(--border); padding-top:4px;">
            <b>Delta:</b> <span style="color:#34d399; font-weight:700;">+${((m.boring_pipeline_raw.top_l5_prec - m.normal_pipeline.top_l5_prec) * 100).toFixed(1)}%</span> vs Normal | <span style="color:#fbbf24;">${(m.seq_sep_baseline.top_l5_prec * 100).toFixed(1)}%</span> Seq Sep | <span style="color:var(--text-muted);">${(m.random_prior * 100).toFixed(1)}%</span> Prior
          </div>
        </div>

        <div class="comp-kpi-card" style="border-left: 4px solid #38bdf8;">
          <div class="comp-kpi-title">PR-AUC (Strict CASP Protocol)</div>
          <div class="comp-kpi-val-row">
            <div>
              <div style="font-size:11px; color:#34d399; font-weight:700;">BORING PIPELINE</div>
              <div class="comp-kpi-val" style="color:#34d399;">${m.boring_pipeline_raw.pr_auc.toFixed(4)}</div>
            </div>
            <div style="text-align:right;">
              <div style="font-size:11px; color:#38bdf8; font-weight:700;">NORMAL PIPELINE</div>
              <div class="comp-kpi-val" style="color:#38bdf8;">${m.normal_pipeline.pr_auc.toFixed(4)}</div>
            </div>
          </div>
          <div style="font-size:11px; color:var(--text-muted); margin-top:6px; border-top:1px solid var(--border); padding-top:4px;">
            <b>Baseline:</b> <span style="color:#fbbf24;">${m.seq_sep_baseline.pr_auc.toFixed(4)}</span> Seq Sep | <span style="color:var(--text-muted);">${m.random_prior.toFixed(4)}</span> Prior (Boring achieves <b>5.1x</b> enrichment)
          </div>
        </div>

        <div class="comp-kpi-card" style="border-left: 4px solid #f59e0b;">
          <div class="comp-kpi-title">Structure Resolution & Mapping</div>
          <div class="comp-kpi-val-row">
            <div>
              <div style="font-size:11px; color:#34d399; font-weight:700;">BORING (2QFA)</div>
              <div class="comp-kpi-val" style="color:#34d399;">1.40 Å</div>
            </div>
            <div style="text-align:right;">
              <div style="font-size:11px; color:#38bdf8; font-weight:700;">NORMAL (3UED)</div>
              <div class="comp-kpi-val" style="color:#38bdf8;">2.70 Å</div>
            </div>
          </div>
          <div style="font-size:11px; color:var(--text-muted); margin-top:6px; border-top:1px solid var(--border); padding-top:4px;">
            <b>Fix:</b> Boring picks true ultra-high res crystal monomer; Normal was biased by greedy 100% vs 98% coverage tiebreaker.
          </div>
        </div>

        <div class="comp-kpi-card" style="border-left: 4px solid #a855f7;">
          <div class="comp-kpi-title">Phylogenetic Stability Gate</div>
          <div class="comp-kpi-val-row">
            <div>
              <div style="font-size:11px; color:#34d399; font-weight:700;">BORING PIPELINE</div>
              <div class="comp-kpi-val" style="color:#34d399; font-size:16px;">RF = 0.4177</div>
            </div>
            <div style="text-align:right;">
              <div style="font-size:11px; color:#38bdf8; font-weight:700;">NORMAL PIPELINE</div>
              <div class="comp-kpi-val" style="color:#38bdf8; font-size:16px;">Untested</div>
            </div>
          </div>
          <div style="font-size:11px; color:var(--text-muted); margin-top:6px; border-top:1px solid var(--border); padding-top:4px;">
            <b>Audited:</b> Boring tested 2 independent seeds (416/996 bipartitions differ); Normal ran unverified --fast heuristic.
          </div>
        </div>
      </div>

      <!-- Stage-by-Stage Architectural Diff Table -->
      <div class="card" style="padding:16px;">
        <h3 style="margin-bottom:12px; font-size:15px; color:#f8fafc;">📋 Stage-by-Stage Architectural Differences</h3>
        <table class="comp-table">
          <thead>
            <tr>
              <th style="width:70px;">Stage</th>
              <th style="width:160px;">Process Name</th>
              <th>Normal Pipeline Implementation</th>
              <th>Boring Pipeline Implementation</th>
              <th style="width:240px;">Scientific Verdict / Impact</th>
            </tr>
          </thead>
          <tbody>
            ${comp.stages_diff.map(s => `
              <tr>
                <td style="font-weight:700; font-family:monospace; color:var(--text-muted);">Stage ${s.stage}</td>
                <td style="font-weight:700; color:#f8fafc;">${escapeHtml(s.title)}</td>
                <td style="background:rgba(56,189,248,0.03);">
                  ${Object.entries(s.normal).map(([k, v]) => `<div><b style="color:var(--text-muted); font-size:11px;">${k.replace(/_/g, ' ')}:</b> ${escapeHtml(String(v))}</div>`).join('')}
                </td>
                <td style="background:rgba(16,185,129,0.03);">
                  ${Object.entries(s.boring).map(([k, v]) => `<div><b style="color:var(--text-muted); font-size:11px;">${k.replace(/_/g, ' ')}:</b> ${escapeHtml(String(v))}</div>`).join('')}
                </td>
                <td style="font-size:11.5px; color:#94a3b8; line-height:1.4;">
                  ${escapeHtml(s.impact)}
                </td>
              </tr>
            `).join('')}
          </tbody>
        </table>
      </div>

      <!-- Comprehensive Benchmark Performance Table -->
      <div class="card" style="padding:16px;">
        <h3 style="margin-bottom:12px; font-size:15px; color:#f8fafc;">📊 Strict Contact Prediction Benchmark Performance (<= 8.0 Å vs >= 16.0 Å)</h3>
        <table class="comp-table">
          <thead>
            <tr>
              <th>Method / Model</th>
              <th>Structure Target</th>
              <th style="text-align:right;">Strict Pairs</th>
              <th style="text-align:right;">ROC AUC</th>
              <th style="text-align:right;">PR-AUC</th>
              <th style="text-align:right;">Top-L/5 Precision</th>
              <th style="text-align:right;">Top-L Precision</th>
              <th>Verdict</th>
            </tr>
          </thead>
          <tbody>
            <tr>
              <td style="color:var(--text-muted);">Random Class Prior</td>
              <td>—</td>
              <td style="text-align:right; font-family:monospace;">${m.boring_pipeline_raw.n_strict_pairs.toLocaleString()}</td>
              <td style="text-align:right; font-family:monospace;">0.5000</td>
              <td style="text-align:right; font-family:monospace;">${m.random_prior.toFixed(4)}</td>
              <td style="text-align:right; font-family:monospace;">${(m.random_prior * 100).toFixed(1)}%</td>
              <td style="text-align:right; font-family:monospace;">${(m.random_prior * 100).toFixed(1)}%</td>
              <td><span style="color:var(--text-muted); font-size:11px;">Uninformative baseline</span></td>
            </tr>
            <tr>
              <td style="font-weight:700; color:#fbbf24;">Sequence Separation (-|i-j|)</td>
              <td>2QFA (1.40 Å)</td>
              <td style="text-align:right; font-family:monospace;">${m.boring_pipeline_raw.n_strict_pairs.toLocaleString()}</td>
              <td style="text-align:right; font-family:monospace; font-weight:700; color:#fbbf24;">${m.seq_sep_baseline.roc_auc.toFixed(4)}</td>
              <td style="text-align:right; font-family:monospace;">${m.seq_sep_baseline.pr_auc.toFixed(4)}</td>
              <td style="text-align:right; font-family:monospace;">${(m.seq_sep_baseline.top_l5_prec * 100).toFixed(1)}%</td>
              <td style="text-align:right; font-family:monospace;">—</td>
              <td><span style="color:#fbbf24; font-size:11px;">High ROC AUC due to distant non-contacts; lower Top-L/5 precision</span></td>
            </tr>
            <tr>
              <td style="font-weight:700; color:#38bdf8;">Normal Pipeline (Raw PHACE)</td>
              <td>${m.normal_pipeline.pdb}</td>
              <td style="text-align:right; font-family:monospace;">${m.normal_pipeline.n_strict_pairs.toLocaleString()}</td>
              <td style="text-align:right; font-family:monospace;">${m.normal_pipeline.roc_auc.toFixed(4)}</td>
              <td style="text-align:right; font-family:monospace;">${m.normal_pipeline.pr_auc.toFixed(4)}</td>
              <td style="text-align:right; font-family:monospace;">${(m.normal_pipeline.top_l5_prec * 100).toFixed(1)}%</td>
              <td style="text-align:right; font-family:monospace;">${(m.normal_pipeline.top_l_prec * 100).toFixed(1)}%</td>
              <td><span style="color:#38bdf8; font-size:11px;">Tied to 2.70 Å multimer; evaluated on unregularized alignment</span></td>
            </tr>
            <tr style="background:rgba(16,185,129,0.06); font-weight:700;">
              <td style="color:#34d399;">🌟 Boring Pipeline (Raw PHACE)</td>
              <td>${m.boring_pipeline_raw.pdb}</td>
              <td style="text-align:right; font-family:monospace;">${m.boring_pipeline_raw.n_strict_pairs.toLocaleString()}</td>
              <td style="text-align:right; font-family:monospace;">${m.boring_pipeline_raw.roc_auc.toFixed(4)}</td>
              <td style="text-align:right; font-family:monospace; color:#34d399;">${m.boring_pipeline_raw.pr_auc.toFixed(4)}</td>
              <td style="text-align:right; font-family:monospace; color:#34d399;">${(m.boring_pipeline_raw.top_l5_prec * 100).toFixed(1)}%</td>
              <td style="text-align:right; font-family:monospace; color:#34d399;">${(m.boring_pipeline_raw.top_l_prec * 100).toFixed(1)}%</td>
              <td><span style="color:#34d399; font-size:11px;"><b>Highest Precision</b>: Beats Sequence Separation baseline by +7.1%</span></td>
            </tr>
            <tr>
              <td style="color:#a7f3d0;">Boring Pipeline (Rectified APC)</td>
              <td>${m.boring_pipeline_apc.pdb}</td>
              <td style="text-align:right; font-family:monospace;">${m.boring_pipeline_raw.n_strict_pairs.toLocaleString()}</td>
              <td style="text-align:right; font-family:monospace;">${m.boring_pipeline_apc.roc_auc.toFixed(4)}</td>
              <td style="text-align:right; font-family:monospace;">${m.boring_pipeline_apc.pr_auc.toFixed(4)}</td>
              <td style="text-align:right; font-family:monospace; color:#34d399;">${(m.boring_pipeline_apc.top_l5_prec * 100).toFixed(1)}%</td>
              <td style="text-align:right; font-family:monospace;">${(m.boring_pipeline_apc.top_l_prec * 100).toFixed(1)}%</td>
              <td><span style="color:#a7f3d0; font-size:11px;">Matches 35.7% Top-L/5 precision while subtracting background noise</span></td>
            </tr>
          </tbody>
        </table>
      </div>

      <!-- Consensus Residue Pairs Breakdown -->
      <div class="card" style="padding:16px;">
        <h3 style="margin-bottom:12px; font-size:15px; color:#f8fafc;">🔗 Canonical Residue Pair Overlap in Top-L/5 Predictions</h3>
        <div style="font-size:13px; color:var(--text-muted); margin-bottom:12px; line-height:1.5;">
          Both pipelines independently identified <b>4 consensus structural contacts</b> mapped to identical PDB coordinates in XIAP BIR2 domain:
        </div>
        <div style="display:flex; flex-wrap:wrap; gap:10px;">
          ${comp.common_pairs.map(p => `
            <div style="background:var(--bg-hover); border:1px solid #10b981; border-radius:6px; padding:8px 12px; font-family:monospace; font-size:13px; color:#34d399; display:flex; align-items:center; gap:8px;">
              <span>✅ <b>Residues ${p[0]}–${p[1]}</b></span>
            </div>
          `).join('')}
        </div>
        <div style="font-size:12px; color:var(--text-muted); margin-top:14px; line-height:1.5;">
          • <b>Residues 42–60:</b> Hydrophobic packing in BIR domain core.<br>
          • <b>Residues 43–53:</b> Conserved zinc-chelating finger loop constraint.<br>
          • <b>Residues 55–64:</b> Aromatic stacking stabilizing the central beta-hairpin.<br>
          • <b>Residues 60–67:</b> BIR domain structural signature contact.
        </div>
      </div>
    </div>
  `;

  area.innerHTML = html;
}

// ============================================================================
// STEP 7: Exact Mathematical Decomposition & What-If Intuition Engine
// ============================================================================

let mathTotalChangeF64 = null;
let mathBundle = null;
let mathB = 0;
let mathL = 0;
let mathNumBranchNorm = 0;
let mathWbBase = null;
let mathBranchLabels = [];
let mathBranchLengths = [];
let mathPosMeta = [];
let mathEvalPairs = null;
let mathVerificationPairs = null;
let mathVerificationResult = null;
let mathBaselineMetrics = null;
let mathActivePair = { pos1: 4, pos2: 10 };
let mathActivePairBreakdown = null;

let whatIfState = {
  active: false,
  singletonCutoff: 0.50,
  wBranchCutoff: 0.50,
  minActivitySum: 1.00,
  contactDistThreshold: 8.0,
  topKMode: 'L5',
  excludedBranches: new Set(),
  lastMetrics: null,
  lastRecalcTimeMs: 0,
  rankChanges: []
};

let mathP1Buf = null;
let mathP2Buf = null;
let mathWBuf = null;

function openMathStudio(pos1, pos2) {
  if (pos1 && pos2) {
    mathActivePair = { pos1: Math.min(pos1, pos2), pos2: Math.max(pos1, pos2) };
  }
  const mathStepIdx = (currentManifest && currentManifest.steps || []).findIndex(s => s.step_id === '07_math_and_whatif');
  showStep(mathStepIdx >= 0 ? mathStepIdx : (currentManifest.steps.length - 1));
}

function initMathEngine(bundle, totalChangeArray = null) {
  function toArray(v) { if (v === null || v === undefined) return []; return Array.isArray(v) ? v : [v]; }
  if (totalChangeArray) {
    mathTotalChangeF64 = totalChangeArray;
  }
  mathBundle = bundle;
  mathB = bundle.num_branches || 0;
  mathL = bundle.num_positions || 0;
  mathNumBranchNorm = bundle.num_branch_norm || (mathB - 1);
  mathWbBase = new Float64Array(bundle.weight_branch_base || []);
  mathBranchLabels = bundle.branch_labels || [];
  mathBranchLengths = bundle.branch_lengths || [];
  mathPosMeta = (bundle.positions || []).map(p => ({
    cons: p.cons !== undefined ? p.cons : 2,
    sing: new Set(toArray(p.sing)),
    gap_X: new Set(toArray(p.gap_X)),
    gap_dd: new Set(toArray(p.gap_dd)),
    gap_br: new Set(toArray(p.gap_br)),
    aa_changes: p.aa_changes || {}
  }));
  mathEvalPairs = bundle.eval_pairs || null;
  mathVerificationPairs = bundle.verification_pairs || null;

  mathP1Buf = new Float64Array(mathB);
  mathP2Buf = new Float64Array(mathB);
  mathWBuf = new Float64Array(mathB);

  // Default active pair
  if (bundle.eval_pairs && bundle.eval_pairs.pos1 && bundle.eval_pairs.pos1.length > 0) {
    mathActivePair = { pos1: bundle.eval_pairs.pos1[0], pos2: bundle.eval_pairs.pos2[0] };
  }

  runMathVerification();
  calculateBaselineMetrics();
}

function computeExactPHACEPair(pos1, pos2, opts = {}) {
  const m1 = mathPosMeta[pos1 - 1], m2 = mathPosMeta[pos2 - 1];
  if (!m1 || !m2 || Math.min(m1.cons, m2.cons) === 1) {
    return { score: -1, isInvariant: true, branchContribs: null };
  }

  let union = m1.gap_br.size, inter = 0;
  for (const x of m2.gap_br) { if (m1.gap_br.has(x)) inter++; else union++; }
  const weight_inc1 = Math.max(1 - (union - inter) / mathNumBranchNorm, 0);

  const off1 = (pos1 - 1) * mathB, off2 = (pos2 - 1) * mathB;
  for (let b = 0; b < mathB; b++) {
    mathP1Buf[b] = mathTotalChangeF64[off1 + b];
    mathP2Buf[b] = mathTotalChangeF64[off2 + b];
  }

  if (opts.excludedBranches && opts.excludedBranches.size > 0) {
    for (const b of opts.excludedBranches) {
      if (b >= 1 && b <= mathB) {
        mathP1Buf[b - 1] = 0;
        mathP2Buf[b - 1] = 0;
      }
    }
  }

  const sCut = opts.singletonCutoff ?? 0.5;
  const maskedSing1 = [], maskedSing2 = [];
  for (let b = 0; b < mathB; b++) {
    const bIdx = b + 1;
    const diff = mathP1Buf[b] - mathP2Buf[b];
    if (diff >= sCut && m1.sing.has(bIdx)) {
      mathP1Buf[b] = 0; mathP2Buf[b] = 0; maskedSing1.push(bIdx);
    } else if (diff <= -sCut && m2.sing.has(bIdx)) {
      mathP1Buf[b] = 0; mathP2Buf[b] = 0; maskedSing2.push(bIdx);
    }
  }

  const maskedGap1 = [], maskedGap2 = [];
  for (let b = 0; b < mathB; b++) {
    const bIdx = b + 1;
    if (m1.gap_X.has(bIdx) && !m2.gap_dd.has(bIdx) && !m2.gap_X.has(bIdx)) {
      mathP1Buf[b] = 0; maskedGap1.push(bIdx);
    }
    if (m2.gap_X.has(bIdx) && !m1.gap_dd.has(bIdx) && !m1.gap_X.has(bIdx)) {
      mathP2Buf[b] = 0; maskedGap2.push(bIdx);
    }
  }

  let sum1 = 0, sum2 = 0, max1 = 0, max2 = 0;
  for (let b = 0; b < mathB; b++) {
    const v1 = mathP1Buf[b], v2 = mathP2Buf[b];
    sum1 += v1; sum2 += v2;
    if (v1 > max1) max1 = v1;
    if (v2 > max2) max2 = v2;
  }
  const minAct = opts.minActivitySum ?? 1.0;
  if (sum1 < minAct || sum2 < minAct || max1 < 0.5 || max2 < 0.5) {
    return { score: -1, isFiltered: true, sum1, sum2, max1, max2, branchContribs: null };
  }

  const wbCut = opts.wBranchCutoff ?? 0.5;
  let sumW = 0, sumWY = 0, sumWX = 0;
  for (let b = 0; b < mathB; b++) {
    const v1 = mathP1Buf[b], v2 = mathP2Buf[b];
    const df = Math.abs(v1 - v2);
    const wb = df >= wbCut ? 1.0 : mathWbBase[b];
    let cc = Math.max(v1, v2);
    if (cc === 0) cc = 1.0;
    const w = Math.sqrt(wb * cc);
    mathWBuf[b] = w;
    sumW += w;
    sumWY += w * v1;
    sumWX += w * v2;
  }
  const my = sumWY / sumW, mx = sumWX / sumW;

  let cov = 0, sy = 0, sx = 0;
  for (let b = 0; b < mathB; b++) {
    const dy = mathP1Buf[b] - my, dx = mathP2Buf[b] - mx;
    const w = mathWBuf[b];
    cov += w * dy * dx;
    sy += w * dy * dy;
    sx += w * dx * dx;
  }
  const denom = sy + sx + (my - mx) * (my - mx);
  const wcc = (2 * cov) / denom;
  const score = wcc * weight_inc1;

  const branchContribs = new Float64Array(mathB);
  const factor = (2 * weight_inc1) / denom;
  let sumC = 0;
  const sigContribs = [];
  for (let b = 0; b < mathB; b++) {
    const cb = factor * mathWBuf[b] * (mathP1Buf[b] - my) * (mathP2Buf[b] - mx);
    branchContribs[b] = cb;
    sumC += cb;
    if (Math.abs(cb) >= 1e-4) {
      sigContribs.push({
        branch: b + 1,
        label: mathBranchLabels[b] || `Branch_${b + 1}`,
        length: mathBranchLengths[b] || 0.0,
        aa1: m1.aa_changes[String(b + 1)] || "--",
        aa2: m2.aa_changes[String(b + 1)] || "--",
        cb: cb,
        p1: mathP1Buf[b],
        p2: mathP2Buf[b],
        w: mathWBuf[b]
      });
    }
  }

  sigContribs.sort((a, b) => Math.abs(b.cb) - Math.abs(a.cb));

  return {
    score,
    sumC,
    weight_inc1,
    union,
    inter,
    my,
    mx,
    sy,
    sx,
    denom,
    cov,
    wcc,
    factor,
    maskedSing1,
    maskedSing2,
    maskedGap1,
    maskedGap2,
    branchContribs,
    sigContribs
  };
}

function runMathVerification() {
  if (!mathTotalChangeF64) return;
  const pairsSource = (mathVerificationPairs && mathVerificationPairs.pos1 && mathVerificationPairs.pos1.length > 0)
    ? mathVerificationPairs
    : mathEvalPairs;
  if (!pairsSource || !pairsSource.pos1) return;

  const nTotal = pairsSource.pos1.length;
  // Test stratified sample of up to 100 pairs across score range for instant verification
  const step = Math.max(1, Math.floor(nTotal / 100));
  let maxDiff = 0;
  let passedCount = 0;
  let testCount = 0;

  for (let i = 0; i < nTotal; i += step) {
    testCount++;
    const p1 = pairsSource.pos1[i], p2 = pairsSource.pos2[i];
    const exp = pairsSource.r_score !== undefined ? pairsSource.r_score[i] : pairsSource.expected_score[i];
    const res = computeExactPHACEPair(p1, p2);
    const diff = Math.abs(res.score - exp);
    if (diff > maxDiff) maxDiff = diff;
    if (diff <= 1e-6) passedCount++;
  }

  mathVerificationResult = {
    total: testCount,
    passed: passedCount,
    maxDiff: maxDiff,
    allMatch: maxDiff < 1e-6
  };
}

function calculateBaselineMetrics() {
  if (!mathEvalPairs) return;
  mathBaselineMetrics = evaluateMetricSet(mathEvalPairs.r_score, 8.0, 'L5');
}

function evaluateMetricSet(scores, contactDistThreshold = 8.0, topKMode = 'L5') {
  if (!mathEvalPairs) return null;
  const n = mathEvalPairs.pos1.length;
  const dists = mathEvalPairs.distance;

  const labeled = [];
  for (let i = 0; i < n; i++) {
    const d = dists[i];
    if (d <= contactDistThreshold) labeled.push({ idx: i, y: 1, s: scores[i] });
    else if (d >= 16.0) labeled.push({ idx: i, y: 0, s: scores[i] });
  }

  labeled.sort((a, b) => b.s - a.s);

  const P = labeled.filter(x => x.y === 1).length;
  const N = labeled.length - P;

  let rocAuc = 0, prAuc = 0;
  let prevFPR = 0, prevTPR = 0, prevRec = 0, prevPrec = 1;
  const rocPoints = [{ fpr: 0, tpr: 0 }];
  const prPoints = [{ rec: 0, prec: 1 }];

  let tp = 0, fp = 0;
  let bestMcc = -1, bestF1 = 0;

  for (let i = 0; i < labeled.length; i++) {
    if (labeled[i].y === 1) tp++;
    else fp++;

    const tpr = P > 0 ? tp / P : 0;
    const fpr = N > 0 ? fp / N : 0;
    const prec = tp + fp > 0 ? tp / (tp + fp) : 1;
    const rec = tpr;

    rocAuc += (fpr - prevFPR) * (tpr + prevTPR) / 2;
    prAuc += (rec - prevRec) * (prec + prevPrec) / 2;

    const tn = N - fp;
    const fn = P - tp;
    const denom = Math.sqrt((tp + fp) * (tp + fn) * (tn + fp) * (tn + fn));
    const mcc = denom > 0 ? (tp * tn - fp * fn) / denom : 0;
    const f1 = (2 * prec * rec) / (prec + rec || 1e-9);

    if (mcc > bestMcc) bestMcc = mcc;
    if (f1 > bestF1) bestF1 = f1;

    prevFPR = fpr;
    prevTPR = tpr;
    prevRec = rec;
    prevPrec = prec;

    if (i % 25 === 0 || i === labeled.length - 1) {
      rocPoints.push({ fpr, tpr });
      prPoints.push({ rec, prec });
    }
  }

  const allIdx = Array.from({ length: n }, (_, i) => i);
  allIdx.sort((a, b) => scores[b] - scores[a]);

  let kVal = Math.max(5, Math.floor(mathL / 5));
  if (topKMode === 'L10') kVal = Math.max(3, Math.floor(mathL / 10));
  else if (topKMode === 'L2') kVal = Math.max(10, Math.floor(mathL / 2));
  else if (topKMode === 'L') kVal = mathL;
  else if (topKMode === '2L') kVal = Math.min(n, mathL * 2);

  let topKHits = 0;
  for (let i = 0; i < kVal; i++) {
    if (dists[allIdx[i]] <= contactDistThreshold) topKHits++;
  }
  const topKPrec = (topKHits / kVal) * 100;

  return {
    rocAuc: Math.max(0, Math.min(1, rocAuc)),
    prAuc: Math.max(0, Math.min(1, prAuc)),
    bestMcc: Math.max(-1, Math.min(1, bestMcc)),
    bestF1: Math.max(0, Math.min(1, bestF1)),
    topKPrec: topKPrec,
    topKHits: topKHits,
    kVal: kVal,
    topKMode: topKMode,
    rocPoints,
    prPoints,
    totalLabeled: labeled.length,
    numPos: P,
    numNeg: N,
    sortedIndices: allIdx
  };
}

function runWhatIfRecalculation() {
  if (!mathEvalPairs || !mathTotalChangeF64) return;
  const n = mathEvalPairs.pos1.length;
  const newScores = new Float64Array(n);
  const opts = {
    singletonCutoff: whatIfState.singletonCutoff,
    wBranchCutoff: whatIfState.wBranchCutoff,
    minActivitySum: whatIfState.minActivitySum,
    excludedBranches: whatIfState.excludedBranches
  };

  const t0 = performance.now();
  for (let i = 0; i < n; i++) {
    const p1 = mathEvalPairs.pos1[i];
    const p2 = mathEvalPairs.pos2[i];
    newScores[i] = computeExactPHACEPair(p1, p2, opts).score;
  }
  const t1 = performance.now();

  const newMetrics = evaluateMetricSet(newScores, whatIfState.contactDistThreshold, whatIfState.topKMode);
  whatIfState.lastMetrics = newMetrics;
  whatIfState.lastRecalcTimeMs = t1 - t0;
  whatIfState.active = (
    whatIfState.excludedBranches.size > 0 ||
    whatIfState.singletonCutoff !== 0.50 ||
    whatIfState.wBranchCutoff !== 0.50 ||
    whatIfState.minActivitySum !== 1.00 ||
    whatIfState.contactDistThreshold !== 8.0 ||
    whatIfState.topKMode !== 'L5'
  );

  // Compute rank changes
  computePairRankMovements(newScores);

  // Update DOM components
  updateWhatIfDOM();
}

function computePairRankMovements(newScores) {
  if (!mathBaselineMetrics || !mathEvalPairs) return;
  const n = mathEvalPairs.pos1.length;
  const baseSorted = mathBaselineMetrics.sortedIndices;
  const baseRank = new Int32Array(n);
  for (let r = 0; r < n; r++) baseRank[baseSorted[r]] = r + 1;

  const newSorted = Array.from({ length: n }, (_, i) => i);
  newSorted.sort((a, b) => newScores[b] - newScores[a]);
  const newRank = new Int32Array(n);
  for (let r = 0; r < n; r++) newRank[newSorted[r]] = r + 1;

  const kVal = whatIfState.lastMetrics ? whatIfState.lastMetrics.kVal : Math.max(5, Math.floor(mathL / 5));
  const changes = [];
  for (let i = 0; i < n; i++) {
    const bR = baseRank[i], nR = newRank[i];
    const shift = bR - nR; // positive = promoted
    const dist = mathEvalPairs.distance[i];
    const isContact = dist <= whatIfState.contactDistThreshold;
    const enteredTopK = bR > kVal && nR <= kVal;
    const droppedTopK = bR <= kVal && nR > kVal;

    if (Math.abs(shift) >= 5 || enteredTopK || droppedTopK) {
      changes.push({
        idx: i,
        pos1: mathEvalPairs.pos1[i],
        pos2: mathEvalPairs.pos2[i],
        baseRank: bR,
        newRank: nR,
        shift: shift,
        baseScore: mathEvalPairs.r_score[i],
        newScore: newScores[i],
        distance: dist,
        isContact: isContact,
        enteredTopK,
        droppedTopK
      });
    }
  }

  changes.sort((a, b) => Math.abs(b.shift) - Math.abs(a.shift));
  whatIfState.rankChanges = changes.slice(0, 30);
}

function toggleWhatIfBranch(branchIdx) {
  if (whatIfState.excludedBranches.has(branchIdx)) {
    whatIfState.excludedBranches.delete(branchIdx);
  } else {
    whatIfState.excludedBranches.add(branchIdx);
  }
  updateWhatIfTagCloud();
  runWhatIfRecalculation();
  // Also refresh waterfall active breakdown
  updateMathActivePairBreakdown();
}

function resetWhatIfState() {
  whatIfState.singletonCutoff = 0.50;
  whatIfState.wBranchCutoff = 0.50;
  whatIfState.minActivitySum = 1.00;
  whatIfState.contactDistThreshold = 8.0;
  whatIfState.topKMode = 'L5';
  whatIfState.excludedBranches.clear();
  whatIfState.active = false;

  const s1 = document.getElementById('wiSliderSing'); if (s1) s1.value = 0.50;
  const s2 = document.getElementById('wiSliderWb'); if (s2) s2.value = 0.50;
  const s3 = document.getElementById('wiSliderAct'); if (s3) s3.value = 1.00;
  const s4 = document.getElementById('wiSliderDist'); if (s4) s4.value = 8.0;
  const val1 = document.getElementById('wiValSing'); if (val1) val1.innerText = '0.50';
  const val2 = document.getElementById('wiValWb'); if (val2) val2.innerText = '0.50';
  const val3 = document.getElementById('wiValAct'); if (val3) val3.innerText = '1.00';
  const val4 = document.getElementById('wiValDist'); if (val4) val4.innerText = '8.0 Å';

  updateWhatIfTagCloud();
  runWhatIfRecalculation();
  updateMathActivePairBreakdown();
}

function excludeTopNegativeBranchesForPair() {
  if (!mathActivePairBreakdown || !mathActivePairBreakdown.sigContribs) return;
  const negs = mathActivePairBreakdown.sigContribs.filter(c => c.cb < -0.001);
  negs.slice(0, 5).forEach(c => whatIfState.excludedBranches.add(c.branch));
  updateWhatIfTagCloud();
  runWhatIfRecalculation();
  updateMathActivePairBreakdown();
}

function excludeLongOutlierBranches() {
  for (let b = 0; b < mathB; b++) {
    if (mathBranchLengths[b] > 0.5) whatIfState.excludedBranches.add(b + 1);
  }
  updateWhatIfTagCloud();
  runWhatIfRecalculation();
  updateMathActivePairBreakdown();
}

function updateWhatIfTagCloud() {
  const container = document.getElementById('whatIfTagCloud');
  if (!container) return;
  if (whatIfState.excludedBranches.size === 0) {
    container.innerHTML = `<span style="color:var(--text-muted); font-size:11px;">No branches excluded. Click any branch in the table below or choose a preset to simulate branch excision.</span>`;
    return;
  }
  container.innerHTML = Array.from(whatIfState.excludedBranches).map(b => {
    const lbl = mathBranchLabels[b - 1] || `Branch ${b}`;
    return `
      <span class="whatif-tag">
        🚫 ${escapeHtml(lbl)} (b${b})
        <span class="whatif-tag-remove" onclick="toggleWhatIfBranch(${b})">×</span>
      </span>
    `;
  }).join(' ');
}

function updateWhatIfDOM() {
  const mBase = mathBaselineMetrics;
  const mNew = whatIfState.lastMetrics || mBase;
  if (!mBase || !mNew) return;

  function renderDelta(valNew, valBase, higherIsBetter = true, isPct = false) {
    const diff = valNew - valBase;
    const sign = diff > 0 ? '+' : '';
    const diffStr = isPct ? `${sign}${diff.toFixed(1)}%` : `${sign}${diff.toFixed(4)}`;
    if (Math.abs(diff) < 1e-4) return `<span class="whatif-delta neutral">±0.0000 (No change)</span>`;
    const improved = higherIsBetter ? diff > 0 : diff < 0;
    const cls = improved ? 'improved' : 'degraded';
    const arrow = improved ? '▲' : '▼';
    return `<span class="whatif-delta ${cls}">${arrow} ${diffStr}</span>`;
  }

  // Delta cards
  const elRoc = document.getElementById('wiCardRoc');
  if (elRoc) {
    elRoc.innerHTML = `
      <div class="whatif-metric-label">Strict ROC AUC</div>
      <div class="whatif-metric-val">${mNew.rocAuc.toFixed(4)}</div>
      <div>${renderDelta(mNew.rocAuc, mBase.rocAuc, true)}</div>
      <div style="font-size:10px; color:var(--text-muted); margin-top:2px;">Baseline: ${mBase.rocAuc.toFixed(4)}</div>
    `;
  }

  const elPr = document.getElementById('wiCardPr');
  if (elPr) {
    elPr.innerHTML = `
      <div class="whatif-metric-label">Strict PR AUC</div>
      <div class="whatif-metric-val">${mNew.prAuc.toFixed(4)}</div>
      <div>${renderDelta(mNew.prAuc, mBase.prAuc, true)}</div>
      <div style="font-size:10px; color:var(--text-muted); margin-top:2px;">Baseline: ${mBase.prAuc.toFixed(4)}</div>
    `;
  }

  const elMcc = document.getElementById('wiCardMcc');
  if (elMcc) {
    elMcc.innerHTML = `
      <div class="whatif-metric-label">Max MCC</div>
      <div class="whatif-metric-val">${mNew.bestMcc.toFixed(4)}</div>
      <div>${renderDelta(mNew.bestMcc, mBase.bestMcc, true)}</div>
      <div style="font-size:10px; color:var(--text-muted); margin-top:2px;">Baseline: ${mBase.bestMcc.toFixed(4)}</div>
    `;
  }

  const elPrec = document.getElementById('wiCardPrec');
  if (elPrec) {
    elPrec.innerHTML = `
      <div class="whatif-metric-label">Top-${mNew.topKMode} Precision</div>
      <div class="whatif-metric-val">${mNew.topKPrec.toFixed(1)}%</div>
      <div>${renderDelta(mNew.topKPrec, mBase.topKPrec, true, true)}</div>
      <div style="font-size:10px; color:var(--text-muted); margin-top:2px;">Hits: ${mNew.topKHits}/${mNew.kVal} (Base: ${mBase.topKHits}/${mBase.kVal})</div>
    `;
  }

  // Draw Canvases
  const cRoc = document.getElementById('canvasDualRoc');
  if (cRoc) drawDualCurveCanvas(cRoc, mBase.rocPoints, mNew.rocPoints, 'ROC', '#38bdf8');

  const cPr = document.getElementById('canvasDualPr');
  if (cPr) drawDualCurveCanvas(cPr, mBase.prPoints, mNew.prPoints, 'PR', '#34d399');

  // Pair Movement Table
  const tBody = document.getElementById('whatIfMovementBody');
  if (tBody) {
    if (whatIfState.rankChanges.length === 0) {
      tBody.innerHTML = `<tr><td colspan="7" style="text-align:center; color:var(--text-muted); padding:16px;">No significant pair rank shifts under current settings. Modify a cutoff slider or exclude a branch above.</td></tr>`;
    } else {
      tBody.innerHTML = whatIfState.rankChanges.map(c => {
        const arrow = c.shift > 0 ? '▲' : '▼';
        const cls = c.shift > 0 ? 'color:#34d399; font-weight:700;' : 'color:#f87171; font-weight:700;';
        let badge = '';
        if (c.enteredTopK) badge = `<span style="background:rgba(16,185,129,0.2); color:#34d399; padding:1px 6px; border-radius:3px; font-size:10px; font-weight:700;">★ Promoted to Top-K</span>`;
        else if (c.droppedTopK) badge = `<span style="background:rgba(239,68,68,0.2); color:#f87171; padding:1px 6px; border-radius:3px; font-size:10px; font-weight:700;">Dropped from Top-K</span>`;
        const distBadge = c.distance <= 8.0 ? `<span style="color:#34d399; font-weight:700;">${c.distance.toFixed(1)}Å (TP)</span>` : (c.distance <= 12.0 ? `<span style="color:#fbbf24;">${c.distance.toFixed(1)}Å (Near)</span>` : `<span style="color:#f87171;">${c.distance.toFixed(1)}Å (FP)</span>`);

        return `
          <tr style="cursor:pointer;" onclick="selectMathPair(${c.pos1}, ${c.pos2})">
            <td style="font-family:monospace; font-weight:700; color:#38bdf8;">${c.pos1} – ${c.pos2}</td>
            <td style="font-family:monospace;">#${c.baseRank}</td>
            <td style="font-family:monospace; font-weight:700; color:#f8fafc;">#${c.newRank}</td>
            <td style="font-family:monospace; ${cls}">${arrow} ${c.shift > 0 ? '+' : ''}${c.shift}</td>
            <td>${distBadge}</td>
            <td style="font-family:monospace;">${c.baseScore.toFixed(4)} → <b style="color:#f8fafc;">${c.newScore.toFixed(4)}</b></td>
            <td>${badge}</td>
          </tr>
        `;
      }).join('');
    }
  }
}

function drawDualCurveCanvas(canvas, basePoints, newPoints, mode, colorSolid) {
  if (!canvas) return;
  const ctx = canvas.getContext('2d');
  const w = canvas.width, h = canvas.height;
  ctx.clearRect(0, 0, w, h);

  const pad = { top: 12, right: 14, bottom: 24, left: 32 };
  const plotW = w - pad.left - pad.right;
  const plotH = h - pad.top - pad.bottom;

  // Grid
  ctx.strokeStyle = 'rgba(51, 65, 85, 0.4)';
  ctx.lineWidth = 1;
  ctx.strokeRect(pad.left, pad.top, plotW, plotH);

  ctx.beginPath();
  ctx.setLineDash([2, 4]);
  for (let s = 0.25; s < 1.0; s += 0.25) {
    const y = pad.top + plotH * (1 - s);
    ctx.moveTo(pad.left, y); ctx.lineTo(pad.left + plotW, y);
    const x = pad.left + plotW * s;
    ctx.moveTo(x, pad.top); ctx.lineTo(x, pad.top + plotH);
  }
  ctx.stroke();
  ctx.setLineDash([]);

  // Random Diagonal for ROC or class prior for PR
  if (mode === 'ROC') {
    ctx.beginPath();
    ctx.strokeStyle = 'rgba(148, 163, 184, 0.35)';
    ctx.moveTo(pad.left, pad.top + plotH);
    ctx.lineTo(pad.left + plotW, pad.top);
    ctx.stroke();
  }

  function drawPoints(pts, strokeStyle, isDashed = false) {
    if (!pts || pts.length === 0) return;
    ctx.beginPath();
    ctx.strokeStyle = strokeStyle;
    ctx.lineWidth = 2;
    if (isDashed) ctx.setLineDash([4, 3]);
    else ctx.setLineDash([]);

    pts.forEach((p, idx) => {
      const xVal = mode === 'ROC' ? p.fpr : p.rec;
      const yVal = mode === 'ROC' ? p.tpr : p.prec;
      const px = pad.left + Math.max(0, Math.min(1, xVal)) * plotW;
      const py = pad.top + (1 - Math.max(0, Math.min(1, yVal))) * plotH;
      if (idx === 0) ctx.moveTo(px, py);
      else ctx.lineTo(px, py);
    });
    ctx.stroke();
    ctx.setLineDash([]);
  }

  // Draw Baseline Curve (Dashed gray)
  drawPoints(basePoints, 'rgba(148, 163, 184, 0.7)', true);

  // Draw What-If Curve (Solid bright)
  drawPoints(newPoints, colorSolid, false);

  // Axis Labels
  ctx.fillStyle = '#94a3b8';
  ctx.font = '9px monospace';
  ctx.fillText('0', pad.left - 10, pad.top + plotH + 4);
  ctx.fillText('1', pad.left - 10, pad.top + 8);
  ctx.fillText('1', pad.left + plotW - 4, pad.top + plotH + 16);

  ctx.font = '10px sans-serif';
  if (mode === 'ROC') {
    ctx.fillText('False Positive Rate (FPR)', pad.left + plotW / 2 - 50, pad.top + plotH + 18);
  } else {
    ctx.fillText('Recall', pad.left + plotW / 2 - 20, pad.top + plotH + 18);
  }
}

function selectMathPair(pos1, pos2) {
  mathActivePair = { pos1: Math.min(pos1, pos2), pos2: Math.max(pos1, pos2) };
  updateMathActivePairBreakdown();
}

function updateMathActivePairBreakdown() {
  const p1 = mathActivePair.pos1, p2 = mathActivePair.pos2;
  const opts = {
    singletonCutoff: whatIfState.singletonCutoff,
    wBranchCutoff: whatIfState.wBranchCutoff,
    minActivitySum: whatIfState.minActivitySum,
    excludedBranches: whatIfState.excludedBranches
  };

  const res = computeExactPHACEPair(p1, p2, opts);
  mathActivePairBreakdown = res;

  // Update Status Banner & Formula Box
  const pairInfoEl = document.getElementById('mathPairInfoBox');
  if (pairInfoEl) {
    const r1 = getResidueEntity(p1), r2 = getResidueEntity(p2);
    let distVal = '—', labelTag = `<span style="color:var(--text-muted);">Unmapped</span>`;
    if (mathEvalPairs) {
      for (let i = 0; i < mathEvalPairs.pos1.length; i++) {
        if (mathEvalPairs.pos1[i] === p1 && mathEvalPairs.pos2[i] === p2) {
          const d = mathEvalPairs.distance[i];
          distVal = `${d.toFixed(2)} Å`;
          if (d <= 8.0) labelTag = `<span style="background:rgba(16,185,129,0.2); color:#34d399; padding:2px 8px; border-radius:4px; font-weight:700;">🟢 TRUE POSITIVE (≤ 8.0 Å)</span>`;
          else if (d <= 12.0) labelTag = `<span style="background:rgba(245,158,11,0.2); color:#fbbf24; padding:2px 8px; border-radius:4px; font-weight:700;">🟠 NEAR CONTACT (8–12 Å)</span>`;
          else labelTag = `<span style="background:rgba(239,68,68,0.2); color:#f87171; padding:2px 8px; border-radius:4px; font-weight:700;">🔴 FALSE POSITIVE (> 12 Å)</span>`;
          break;
        }
      }
    }

    pairInfoEl.innerHTML = `
      <div style="display:flex; justify-content:space-between; align-items:center; flex-wrap:wrap; gap:8px;">
        <div style="font-size:15px; font-weight:800; color:#f8fafc;">
          Residue Pair: <span style="color:#38bdf8;">Pos ${p1} ${r1.aa}</span> – <span style="color:#38bdf8;">Pos ${p2} ${r2.aa}</span>
          <span style="font-size:12px; font-weight:400; color:var(--text-muted); margin-left:8px;">(|Δpos| = ${p2 - p1})</span>
        </div>
        <div>${labelTag}</div>
      </div>
      <div style="display:grid; grid-template-columns:repeat(4, 1fr); gap:8px; margin-top:8px;">
        <div style="background:var(--card-alt); padding:8px 10px; border-radius:5px; border:1px solid var(--border);">
          <div style="font-size:10px; color:var(--text-muted); text-transform:uppercase;">PHACE WCCC Score</div>
          <div style="font-size:14px; font-weight:800; color:#38bdf8; font-family:monospace;">${res.score > -0.99 ? res.score.toFixed(6) : '-1.000 (Filtered)'}</div>
        </div>
        <div style="background:var(--card-alt); padding:8px 10px; border-radius:5px; border:1px solid var(--border);">
          <div style="font-size:10px; color:var(--text-muted); text-transform:uppercase;">Sum of Branch Contribs ∑C_b</div>
          <div style="font-size:14px; font-weight:800; color:#34d399; font-family:monospace;">${res.sumC !== undefined ? res.sumC.toFixed(6) : '—'}</div>
        </div>
        <div style="background:var(--card-alt); padding:8px 10px; border-radius:5px; border:1px solid var(--border);">
          <div style="font-size:10px; color:var(--text-muted); text-transform:uppercase;">Exact Identity Error</div>
          <div style="font-size:14px; font-weight:800; color:#34d399; font-family:monospace;">${res.sumC !== undefined ? Math.abs(res.score - res.sumC).toExponential(2) : '0.00'}</div>
        </div>
        <div style="background:var(--card-alt); padding:8px 10px; border-radius:5px; border:1px solid var(--border);">
          <div style="font-size:10px; color:var(--text-muted); text-transform:uppercase;">Physical Cβ–Cβ Distance</div>
          <div style="font-size:14px; font-weight:800; color:#f8fafc; font-family:monospace;">${distVal}</div>
        </div>
      </div>
    `;
  }

  // Formula box
  const formulaEl = document.getElementById('mathFormulaDetail');
  if (formulaEl && res.denom) {
    formulaEl.innerHTML = `
      <div><b>Exact WCCC Formula & Branch Decomposition:</b></div>
      <div style="margin:6px 0; color:#94a3b8;">
        Score = [ 2 · w_inc / (σ₁² + σ₂² + (p̄₁ - p̄₂)²) ] · ∑_b [ W_b · (p₁(b) - p̄₁) · (p₂(b) - p̄₂) ]
      </div>
      <div style="display:grid; grid-template-columns:repeat(3, 1fr); gap:6px; margin-top:8px; font-size:11px;">
        <div>• <b>w_inc:</b> <span class="math-var-chip">${res.weight_inc1.toFixed(4)}</span> (Union: ${res.union}, Inter: ${res.inter})</div>
        <div>• <b>Weighted Mean p̄₁:</b> <span class="math-var-chip">${res.my.toFixed(4)}</span></div>
        <div>• <b>Weighted Mean p̄₂:</b> <span class="math-var-chip">${res.mx.toFixed(4)}</span></div>
        <div>• <b>Variance σ₁²:</b> <span class="math-var-chip">${res.sy.toFixed(4)}</span></div>
        <div>• <b>Variance σ₂²:</b> <span class="math-var-chip">${res.sx.toFixed(4)}</span></div>
        <div>• <b>Denominator:</b> <span class="math-var-chip">${res.denom.toFixed(4)}</span></div>
      </div>
      <div style="margin-top:8px; color:#cbd5e1; font-size:11px;">
        • <b>Masking zero-outs:</b> Singletons suppressed: <b>${res.maskedSing1.length + res.maskedSing2.length}</b> branches; Gap discordances suppressed: <b>${res.maskedGap1.length + res.maskedGap2.length}</b> branches.
      </div>
    `;
  }

  // Update Causal Ribbon active values
  updateCausalRibbonPills(p1, p2, res);

  // Update Waterfall Chart & Table
  renderWaterfallChartAndTable(res);
}

function updateCausalRibbonPills(p1, p2, res) {
  const r1 = getResidueEntity(p1), r2 = getResidueEntity(p2);
  const p1El = document.getElementById('cn1_sub'); if (p1El) p1El.innerText = `Pos ${p1}${r1.aa} & ${p2}${r2.aa}`;
  const p2El = document.getElementById('cn2_sub'); if (p2El) p2El.innerText = `LG+R4 FreeRate`;
  const p3El = document.getElementById('cn3_sub'); if (p3El) p3El.innerText = `Dominant & Tol`;
  const p4El = document.getElementById('cn4_sub'); if (p4El) p4El.innerText = `${mathB.toLocaleString()} branches`;
  const p5El = document.getElementById('cn5_sub'); if (p5El) p5El.innerText = `${(res.maskedSing1||[]).length + (res.maskedGap1||[]).length} masked`;
  const p6El = document.getElementById('cn6_sub'); if (p6El) p6El.innerText = res.sigContribs && res.sigContribs[0] ? `${res.sigContribs[0].cb > 0 ? '+' : ''}${res.sigContribs[0].cb.toFixed(4)}` : '—';
  const p7El = document.getElementById('cn7_sub'); if (p7El) p7El.innerText = `Sc: ${res.score.toFixed(4)}`;
  const p8El = document.getElementById('cn8_sub'); if (p8El) p8El.innerText = `L/5 Candidate`;
  const p9El = document.getElementById('cn9_sub'); if (p9El) p9El.innerText = `CB-CB Geometry`;
  const p10El = document.getElementById('cn10_sub'); if (p10El) p10El.innerText = `ROC/PR/MCC`;
}

function renderWaterfallChartAndTable(res) {
  const container = document.getElementById('waterfallListBody');
  if (!container) return;

  if (!res.sigContribs || res.sigContribs.length === 0) {
    container.innerHTML = `<div style="padding:16px; color:var(--text-muted); text-align:center;">No significant branch changes (score is zero or pair was filtered out).</div>`;
    return;
  }

  const maxAbsCb = Math.max(0.0001, ...res.sigContribs.map(c => Math.abs(c.cb)));

  container.innerHTML = res.sigContribs.slice(0, 30).map(c => {
    const isPos = c.cb >= 0;
    const barWidth = Math.min(100, (Math.abs(c.cb) / maxAbsCb) * 100);
    const isExcl = whatIfState.excludedBranches.has(c.branch);
    const exclBtnText = isExcl ? '✓ Excluded' : '🚫 Exclude';
    const exclBtnStyle = isExcl ? 'background:rgba(239,68,68,0.3); border-color:#ef4444; color:#fca5a5;' : '';

    return `
      <div class="waterfall-row" style="${isExcl ? 'opacity:0.4; text-decoration:line-through;' : ''}">
        <div style="font-family:monospace; font-weight:700; color:#38bdf8;" title="${escapeHtml(c.label)}">
          b${c.branch} <span style="font-size:10px; color:var(--text-muted); font-weight:400;">(${c.label.substring(0, 10)})</span>
        </div>
        <div class="waterfall-bar-track">
          <div class="waterfall-bar-fill ${isPos ? 'positive' : 'negative'}" style="width:${barWidth}%;"></div>
        </div>
        <div style="font-family:monospace; font-weight:700; text-align:right; color:${isPos ? '#34d399' : '#f87171'};">
          ${isPos ? '+' : ''}${c.cb.toFixed(5)}
        </div>
        <div style="font-size:10px; color:var(--text-muted); text-align:center;">
          ${escapeHtml(c.aa1)} / ${escapeHtml(c.aa2)}
        </div>
        <div>
          <button class="mini-btn" style="padding:1px 6px; font-size:10px; ${exclBtnStyle}" onclick="toggleWhatIfBranch(${c.branch})">
            ${exclBtnText}
          </button>
        </div>
      </div>
    `;
  }).join('');
}

function renderMathStudioHTML(card, d) {
  const p1 = mathActivePair.pos1, p2 = mathActivePair.pos2;
  const vStatus = mathVerificationResult || { passed: 0, total: 0, allMatch: false, maxDiff: 0 };
  const badgeCls = vStatus.allMatch ? 'passed' : 'warning';
  const badgeIcon = vStatus.allMatch ? '✓' : '⚠️';
  const badgeText = vStatus.allMatch
    ? `Bit-Exact Verification Passed: ${vStatus.passed}/${vStatus.total} pairs match R output within 1e-6 (Max diff: ${vStatus.maxDiff.toExponential(2)})`
    : `Verification Check: ${vStatus.passed}/${vStatus.total} match within 1e-6`;

  return `
    <div class="math-studio-container">
      <!-- 1. Hero Provenance Banner -->
      <div class="math-hero-banner">
        <div class="math-hero-top">
          <div class="math-hero-title">
            <span>⚡ Exact Mathematical Decomposition & What-If Intuition Engine</span>
          </div>
          <div class="math-verify-badge ${badgeCls}">
            <span>${badgeIcon} ${badgeText}</span>
          </div>
        </div>
        <div class="math-hero-desc">
          Every branch's exact contribution to a residue pair's score is computed via the Weighted Concordance Correlation (WCCC) formula with <b>0% approximation error</b> (sum of branch contributions <code>∑ C_b ≡ Score</code>).
          Switch off branches, clades, or tune cutoffs below to immediately watch family-wide <b>ROC, PR, MCC, and Top-L/5 precision</b> shift in real time.
        </div>
      </div>

      <!-- 2. The 10-Stage Bi-directional Causal Chain Ribbon -->
      <div class="causal-ribbon-card">
        <div class="causal-ribbon-header">
          <span>🔗 Bi-Directional Causal Chain (Hover or click any node to inspect that level)</span>
          <span style="font-size:11px; color:#38bdf8; font-weight:600;">Linked Upstream ⇄ Downstream</span>
        </div>
        <div class="causal-ribbon-track">
          <div class="causal-node active" id="cn_1" onclick="showStep(1)" title="Step 2: MSA query-anchored trimming & residue columns">
            <span class="causal-node-num">1. MSA Column</span>
            <span class="causal-node-title">Alignment Sites</span>
            <span class="causal-node-sub" id="cn1_sub">Pos ${p1} & ${p2}</span>
          </div>
          <div class="causal-arrow">⇄</div>
          <div class="causal-node" id="cn_2" onclick="showStep(2)" title="Step 3: IQ-TREE 3 ancestral sequence reconstruction under LG+R4">
            <span class="causal-node-num">2. Ancestral State</span>
            <span class="causal-node-title">Tree Nodes</span>
            <span class="causal-node-sub" id="cn2_sub">LG+R4 ASR</span>
          </div>
          <div class="causal-arrow">⇄</div>
          <div class="causal-node" id="cn_3" onclick="showStep(3)" title="Step 4: 20-AA ToleranceScore.R & MSA1 recoding">
            <span class="causal-node-num">3. Tolerance</span>
            <span class="causal-node-title">AA Tolerance</span>
            <span class="causal-node-sub" id="cn3_sub">Dominant & Tol</span>
          </div>
          <div class="causal-arrow">⇄</div>
          <div class="causal-node" id="cn_4" title="Per-branch change extracted via Part1_MSA1 & Part1_MSA2">
            <span class="causal-node-num">4. Branch Change</span>
            <span class="causal-node-title">Tree Mutations</span>
            <span class="causal-node-sub" id="cn4_sub">${mathB.toLocaleString()} branches</span>
          </div>
          <div class="causal-arrow">⇄</div>
          <div class="causal-node" id="cn_5" title="Singleton masking, gap discordance masking & branch weights">
            <span class="causal-node-num">5. Masks & Weights</span>
            <span class="causal-node-title">Heuristic Filters</span>
            <span class="causal-node-sub" id="cn5_sub">Singletons & Gaps</span>
          </div>
          <div class="causal-arrow">⇄</div>
          <div class="causal-node active" id="cn_6" title="Exact branch contribution C_b to pair score">
            <span class="causal-node-num">6. Branch Contribs</span>
            <span class="causal-node-title">∑ C_b = Score</span>
            <span class="causal-node-sub" id="cn6_sub" style="color:#34d399; font-weight:700;">Exact Sum</span>
          </div>
          <div class="causal-arrow">⇄</div>
          <div class="causal-node" id="cn_7" onclick="showStep(3)" title="WCCC Coevolution Score">
            <span class="causal-node-num">7. WCCC Score</span>
            <span class="causal-node-title">Pair Coevolution</span>
            <span class="causal-node-sub" id="cn7_sub">Score</span>
          </div>
          <div class="causal-arrow">⇄</div>
          <div class="causal-node" id="cn_8" onclick="showStep(5)" title="Global pair ranking among sep >= 6">
            <span class="causal-node-num">8. Pair Rank</span>
            <span class="causal-node-title">Top-K Standing</span>
            <span class="causal-node-sub" id="cn8_sub">L/5 Candidate</span>
          </div>
          <div class="causal-arrow">⇄</div>
          <div class="causal-node" id="cn_9" onclick="showStep(5)" title="Step 6: True physical 3D spatial contact in experimental PDB structure">
            <span class="causal-node-num">9. 3D Contact</span>
            <span class="causal-node-title">PDB Ground Truth</span>
            <span class="causal-node-sub" id="cn9_sub">CB–CB Geometry</span>
          </div>
          <div class="causal-arrow">⇄</div>
          <div class="causal-node" id="cn_10" title="Step 6: Family-wide benchmark metrics">
            <span class="causal-node-num">10. Benchmark</span>
            <span class="causal-node-title">AUC, PR & MCC</span>
            <span class="causal-node-sub" id="cn10_sub">ROC/PR/MCC</span>
          </div>
        </div>
      </div>

      <!-- 3. Active Pair Causal Breakdown Box -->
      <div class="math-subcard">
        <div class="math-subcard-header">
          <div class="math-subcard-title">
            <span>🎯 Active Residue Pair Inspector</span>
          </div>
          <div style="display:flex; align-items:center; gap:8px;">
            <label style="font-size:11px; color:var(--text-muted); font-weight:600;">Select Top Prediction:</label>
            <select class="mini-btn" style="padding:2px 8px; font-size:11px;" id="mathPairSelect" onchange="const p = this.value.split('_'); selectMathPair(parseInt(p[0]), parseInt(p[1]));">
              ${(d.top_contacts || []).slice(0, 30).map(c => `
                <option value="${c.pos1}_${c.pos2}" ${c.pos1 === p1 && c.pos2 === p2 ? 'selected' : ''}>
                  Rank #${c.rank}: Pos ${c.pos1}${c.aa1}–${c.pos2}${c.aa2} (${c.distance}Å, Sc: ${c.score}, ${c.type.toUpperCase()})
                </option>
              `).join('')}
            </select>
          </div>
        </div>

        <div id="mathPairInfoBox">
          <!-- Populated by updateMathActivePairBreakdown() -->
        </div>

        <div class="math-formula-box" id="mathFormulaDetail">
          <!-- Populated by updateMathActivePairBreakdown() -->
        </div>
      </div>

      <!-- 4. Studio 2-Column Main Workspace -->
      <div class="math-studio-grid">
        <!-- LEFT COLUMN: Exact Branch Waterfall & Contributions Table -->
        <div class="math-subcard">
          <div class="math-subcard-header">
            <div class="math-subcard-title">
              <span>🌊 Branch Contributions Waterfall (∑ C_b ≡ Score)</span>
            </div>
            <button class="mini-btn" style="padding:2px 8px; font-size:10.5px; border-color:#ef4444; color:#fca5a5;" onclick="excludeTopNegativeBranchesForPair()" title="Exclude top negative branches pulling this pair's score down">
              🚫 Exclude Negative Branches
            </button>
          </div>

          <div style="font-size:11px; color:var(--text-muted); line-height:1.4;">
            Green bars show concordant evolutionary branches driving the pair score <b>UP</b>. Red bars show discordant mutations pulling the score <b>DOWN</b>.
          </div>

          <div class="waterfall-scroll" id="waterfallListBody">
            <!-- Populated by renderWaterfallChartAndTable() -->
          </div>
        </div>

        <!-- RIGHT COLUMN: What-If Recalculation Engine & ROC/PR Shift -->
        <div class="math-subcard">
          <div class="math-subcard-header">
            <div class="math-subcard-title">
              <span>🧪 What-If Recalculation Engine</span>
            </div>
            <button class="mini-btn" style="padding:2px 8px; font-size:10.5px;" onclick="resetWhatIfState()" title="Restore default pipeline parameters">
              🔄 Reset What-If
            </button>
          </div>

          <!-- Controls Panel -->
          <div class="whatif-controls-panel">
            <div class="whatif-slider-group">
              <label for="wiSliderSing">Singleton Cutoff:</label>
              <input type="range" id="wiSliderSing" min="0.0" max="1.0" step="0.05" value="0.50" oninput="whatIfState.singletonCutoff = parseFloat(this.value); document.getElementById('wiValSing').innerText = parseFloat(this.value).toFixed(2); runWhatIfRecalculation();">
              <span class="whatif-slider-val" id="wiValSing">0.50</span>
            </div>

            <div class="whatif-slider-group">
              <label for="wiSliderWb">Discordance Cutoff:</label>
              <input type="range" id="wiSliderWb" min="0.0" max="1.0" step="0.05" value="0.50" oninput="whatIfState.wBranchCutoff = parseFloat(this.value); document.getElementById('wiValWb').innerText = parseFloat(this.value).toFixed(2); runWhatIfRecalculation();">
              <span class="whatif-slider-val" id="wiValWb">0.50</span>
            </div>

            <div class="whatif-slider-group">
              <label for="wiSliderAct">Min Activity Sum:</label>
              <input type="range" id="wiSliderAct" min="0.0" max="3.0" step="0.10" value="1.00" oninput="whatIfState.minActivitySum = parseFloat(this.value); document.getElementById('wiValAct').innerText = parseFloat(this.value).toFixed(2); runWhatIfRecalculation();">
              <span class="whatif-slider-val" id="wiValAct">1.00</span>
            </div>

            <div class="whatif-slider-group">
              <label for="wiSliderDist">Physical Contact Gate:</label>
              <input type="range" id="wiSliderDist" min="6.0" max="15.0" step="0.5" value="8.0" oninput="whatIfState.contactDistThreshold = parseFloat(this.value); document.getElementById('wiValDist').innerText = parseFloat(this.value).toFixed(1) + ' Å'; runWhatIfRecalculation();">
              <span class="whatif-slider-val" id="wiValDist">8.0 Å</span>
            </div>

            <div style="display:flex; justify-content:space-between; align-items:center; margin-top:2px; flex-wrap:wrap; gap:6px;">
              <span style="font-size:11px; font-weight:700; color:#cbd5e1;">Top-K Mode:</span>
              <div style="display:flex; gap:6px;">
                ${['L10', 'L5', 'L2', 'L'].map(k => `
                  <button class="mini-btn ${whatIfState.topKMode === k ? 'active' : ''}" style="padding:1px 7px; font-size:10px;" onclick="whatIfState.topKMode = '${k}'; this.parentElement.querySelectorAll('button').forEach(b=>b.classList.remove('active')); this.classList.add('active'); runWhatIfRecalculation();">
                    Top-${k}
                  </button>
                `).join('')}
              </div>
            </div>

            <!-- Excluded Branches Cloud -->
            <div style="display:flex; flex-direction:column; gap:4px; margin-top:4px;">
              <div style="display:flex; justify-content:space-between; align-items:center;">
                <span style="font-size:11px; font-weight:700; color:#cbd5e1;">Excluded Tree Branches in What-If:</span>
                <button class="mini-btn" style="padding:1px 6px; font-size:10px;" onclick="excludeLongOutlierBranches()">
                  Exclude Outliers (>0.5)
                </button>
              </div>
              <div class="whatif-tag-cloud" id="whatIfTagCloud">
                <!-- Populated by updateWhatIfTagCloud() -->
              </div>
            </div>
          </div>

          <!-- Comparative Performance Delta Dashboard -->
          <div class="whatif-metric-cards">
            <div class="whatif-metric-card" id="wiCardRoc">
              <!-- ROC Delta Card -->
            </div>
            <div class="whatif-metric-card" id="wiCardPr">
              <!-- PR Delta Card -->
            </div>
            <div class="whatif-metric-card" id="wiCardMcc">
              <!-- MCC Delta Card -->
            </div>
            <div class="whatif-metric-card" id="wiCardPrec">
              <!-- Top-K Precision Delta Card -->
            </div>
          </div>

          <!-- Dual Comparative Curve Canvases -->
          <div style="display:grid; grid-template-columns:1fr 1fr; gap:10px; margin-top:4px;">
            <div style="background:var(--card-alt); border:1px solid var(--border); border-radius:6px; padding:8px;">
              <div style="font-size:10.5px; font-weight:700; color:#38bdf8; margin-bottom:4px; display:flex; justify-content:space-between;">
                <span>ROC Curve</span>
                <span style="font-size:9.5px; color:var(--text-muted);"><span style="color:#94a3b8;">-- Base</span> vs <span style="color:#38bdf8;">— What-If</span></span>
              </div>
              <canvas id="canvasDualRoc" width="220" height="150" style="width:100%; height:150px; display:block;"></canvas>
            </div>

            <div style="background:var(--card-alt); border:1px solid var(--border); border-radius:6px; padding:8px;">
              <div style="font-size:10.5px; font-weight:700; color:#34d399; margin-bottom:4px; display:flex; justify-content:space-between;">
                <span>PR Curve</span>
                <span style="font-size:9.5px; color:var(--text-muted);"><span style="color:#94a3b8;">-- Base</span> vs <span style="color:#34d399;">— What-If</span></span>
              </div>
              <canvas id="canvasDualPr" width="220" height="150" style="width:100%; height:150px; display:block;"></canvas>
            </div>
          </div>
        </div>
      </div>

      <!-- 5. Re-ranked Pair Movement Audit Table -->
      <div class="math-subcard">
        <div class="math-subcard-header">
          <div class="math-subcard-title">
            <span>📈 Pair Rank Movements Audit (Who entered or dropped from Top-K after What-If changes)</span>
          </div>
          <span style="font-size:11px; color:var(--text-muted);">Click any row to inspect its exact branch breakdown above</span>
        </div>
        <div class="table-container" style="max-height:240px; overflow-y:auto;">
          <table>
            <thead>
              <tr>
                <th>Pair (pos1–pos2)</th>
                <th>Base Rank</th>
                <th>What-If Rank</th>
                <th>Shift (Δ)</th>
                <th>Distance (Å)</th>
                <th>Score (Base → What-If)</th>
                <th>Event</th>
              </tr>
            </thead>
            <tbody id="whatIfMovementBody">
              <!-- Populated by updateWhatIfDOM() -->
            </tbody>
          </table>
        </div>
      </div>
    </div>
  `;
}

function mountMathStudioCard(d) {
  // If math engine isn't initialized yet, initialize it
  if (!mathBundle && d.math_bundle) {
    initMathEngine(d.math_bundle);
  }

  // Set default active pair if needed
  if (d.default_pair && (!mathActivePair || !mathActivePair.pos1)) {
    mathActivePair = { pos1: d.default_pair.pos1, pos2: d.default_pair.pos2 };
  }

  updateWhatIfTagCloud();
  updateMathActivePairBreakdown();
  runWhatIfRecalculation();
}

window.addEventListener('DOMContentLoaded', initWorkbench);

window.addEventListener('resize', rafThrottle(() => {
  const step = currentManifest ? currentManifest.steps[currentStepIndex] : null;
  if (!step) return;
  const scatterCard = step.visualizations.find(c => c.card_type === 'scatter_2d');
  if (scatterCard && !collapsedCards.has(scatterCard.card_id)) {
    drawSearchScatterCanvas(scatterCard.data);
  }
}));
