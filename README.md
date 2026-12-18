# PHACE Exploration & Interactive Visualizer

This little project evolved from an intro-to-ML class homework. Here I first tried to reproduce the PHACE (*Phylogenetic Analysis of Co-Evolution*, Kuru et al.) benchmark results using an automated MSA, phylogenetic tree, and structure-mapping pipeline.

After making sure the alignment and tree-building pipeline was clean, I originally planned to train deep learning models on PHACE-derived features or GNNs on the phylogenetic trees themselves.

## Post-AlphaFold Shift

I realized that static 3D contact prediction is just a proxy for coevolution, and after AlphaFold memorized the PDB, there is little point in benchmaxing on static crystal structures.

If tree-based coevolution is still useful, that utility should show up in non-static biology: fold-switching proteins, cryptic pockets, intrinsically disordered regions (IDRs), and functional conformational changes (especially in GPCRs).

### 1. Fold-Switching Proteins (PHACE vs. GaussDCA vs. ESM-2)
I tested 6 dual-conformation fold-switchers (KaiB, RfaH, XCL1, Mad2, CLIC1, Selecase) against contacts unique to each conformation (`metamorphic_study/`):
- **GaussDCA** consistently beat raw **PHACE** on structural contact precision.
- **ESM-2 650M Categorical Jacobian** dominated both on shared structural contacts (AUROC `0.88–0.99`), *but* locked onto only **one** of the two conformations in all 6 proteins, missing the alternate fold.

### 2. Gap-Driven PHACE Scores
Using the interactive visualizer (`workbench/app.py`), I repeatedly saw that top-scoring PHACE pairs were conserved columns sharing just 4–5 small gaps across the MSA (`X-` transitions on the tree), rather than textbook amino acid substitutions.

When I downweighted/removed `X-` gap transitions in PHACE's scoring (`analysis/eval_gap_downweighting.R`), monomer 3D contact prediction actually **improved** across our 182-protein benchmark (`Top-L/5`: `13.6% → 15.9%`, strict `AUROC`: `0.617 → 0.632`, `AUPR`: `0.067 → 0.087`) — confirming that gap coincidences were adding noise rather than true structural contact signal.

*(Visualizer demo GIF showing gap-driven top PHACE pairs coming soon.)*

## Thoughts for the Future

I think phylogenetic trees may still carry signal beyond flat MSAs, especially for clade-specific conformational preferences, but residue-pair scoring alone misses what sequences are telling us — particularly in IDRs, cryptic pockets, and functional conformational changes (such as brain GPCRs) where exact amino acid conservation is blurred while higher-level functional or structural constraints remain.

---

## Repository Contents

- **`workbench/`** — Interactive local web visualizer (`python3 workbench/app.py 8080`) for inspecting MSAs, phylogenetic trees, tolerance/gap transitions, pair WCCC scoring, and 3D structures side-by-side.
- **`run_pipeline.py`**, **`ID_to_MSA/`**, **`PHACE_Codes/`**, **`distances/`** — End-to-end pipeline from UniProt ID → homolog search/alignment/masking → IQ-TREE + PHACE → SIFTS/PDB $C_\beta$ distance mapping & GaussDCA.
- **`analysis/eval_gap_downweighting.R`** — Evaluation of original vs. gap-downweighted PHACE scoring.
- **`metamorphic_study/`** — Target verification, MSA/tree/DCA/PHACE runner, and clade-level fold-switcher evaluation scripts.

## Attribution

Core PHACE R scripts in `PHACE_Codes/` are adapted from [CompGenomeLab/PHACE](https://github.com/CompGenomeLab/PHACE) under the MIT License (`LICENSE`).
