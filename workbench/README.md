# BioGlass Workbench — Interconnected Pipeline Studio

## 1. The Core Philosophy

Building one-off custom visualizations for every single script is fragile and does not scale. Conversely, expecting an AI or software to magically take 100% arbitrary raw code and understand everything without any structure is unrealistic.

**The Sweet Spot**: A **standardized pipeline specification + modular visual cards + synchronized entity bus**.
- Instead of rigid dashboards, the system defines a clean **Manifest Contract** (`schema.py`).
- Any pipeline (Phylogenetics, Bulk RNA-seq, Single-Cell, Spatial) is adapted into steps and artifacts.
- When you or an AI want a new visualization, you don't rebuild the app—you simply emit a new **`VisualizationCard`**, and the studio mounts it into the interconnected system.

---

## 2. System Architecture

```
workbench/
├── schema.py               # Universal data contract (Manifest, Step, Card, Entity)
├── app.py                  # Zero-dependency interactive web studio (http.server + WebGL)
├── adapters/
│   ├── phace_adapter.py    # Adapter for PHACE coevolution & contact pipeline
│   ├── (future) rnaseq_adapter.py
│   └── (future) scrna_adapter.py
└── README.md               # This architectural guide
```

### The 3 Core Pillars

### Pillar 1: The Manifest Contract (`schema.py`)
A pipeline run is a tree of discrete transformation steps. Each step tracks:
- **Code & Command**: What script ran, with what flags (`script_command`).
- **Inputs & Outputs**: Exact file lineage (`input_artifacts`, `output_artifacts`).
- **Metrics**: Key counts and filter cutoffs (`metrics`).
- **Visual Cards**: One or more modular visualizations (`visualizations`).
- **AI Digest**: Context summary provided to the AI tutor (`ai_step_summary`).

### Pillar 2: Synchronized Brushing & Linking (The Entity Bus)
Views are not isolated pictures; they are **interconnected through shared biological entities**:
- When you click **Residue 67** in the 3D Molecular Viewer:
  1. The 3D viewer highlights the residue in orange.
  2. The Sequence view highlights position 67.
  3. The Contact Map focuses on pairs containing residue 67.
  4. The Hub Profile highlights residue 67's degree.

### Pillar 3: AI-Extensible Card Protocol
When you ask the AI: *"Create a new visualization of sequence entropy along the chain"*, the AI does not modify the web application. It emits a standard `VisualizationCard`:

```python
VisualizationCard(
    card_id="entropy_profile",
    title="Shannon Entropy Profile",
    card_type=CardType.BAR_PROFILE,
    description="Sequence conservation variability per residue",
    data={"residues": [1, 2, 3, ...], "entropy": [0.12, 1.45, 0.05, ...]},
    linked_entity_type=EntityType.RESIDUE,
    ai_context="High entropy indicates variable positions; low entropy indicates conserved functional sites."
)
```
The studio mounts this card into the grid, fully wired into the entity bus.

---

## 3. How to Run the Prototype Studio

From the repository root (`/home/ramin/PHACE`):

```bash
/home/ramin/miniforge3/envs/drone_env/bin/python workbench/app.py 8080
```

Then open your browser at:
👉 **`http://localhost:8080`**

### What You Can Do in the UI:
1. **Switch Proteins**: Use the top dropdown to switch between `O15392`, `P06681`, `P49821`, etc.
2. **Step Through the Pipeline**: Click across the top stepper bar:
   - `Step 1`: Query Sequence intake & amino acid composition.
   - `Step 2`: Homolog Search (MMseqs2 / ColabFold) with identity vs coverage distribution.
   - `Step 3`: Alignment & Trimming (query-anchored preservation).
   - `Step 4`: Phylogenetic Tree inference (FastTree LG model).
   - `Step 5`: Structure Screening & Selection audit (`structure_choice.txt`).
   - `Step 6`: 3D Molecular Structure (Clickable residues/atoms in 3D WebGL).
   - `Step 7`: PHACE Coevolution Validation (Top-L/5 contacts, Hub profile).

---

## 4. Blueprint for "Argon 4" Development

When continuing work on this system in **argon 4**, focus on these high-leverage extensions:

1. **Live LLM API Integration**:
   - Hook `workbench/app.py`'s `generateStepGroundedResponse` to an actual LLM endpoint (e.g. Gemini 1.5/2.0, Claude 3.5, or a local Ollama model).
   - Pass the `step.ai_step_summary`, `step.script_command`, and `step.metrics` as system context.
2. **Dynamic AI Card Synthesis**:
   - Allow the user to type: *"Plot the distribution of sequence separation for true positives vs false positives."*
   - The LLM writes a Python snippet that queries `pairs_df`, returns a `VisualizationCard` dictionary, and dynamically injects it into the DOM.
3. **Domain Adapters**:
   - Write `workbench/adapters/bulk_rnaseq_adapter.py` (mapping FastQC $\rightarrow$ STAR $\rightarrow$ DESeq2 Volcano/PCA).
   - Write `workbench/adapters/scrna_adapter.py` (mapping CellRanger $\rightarrow$ Scanpy QC $\rightarrow$ UMAP clustering).
