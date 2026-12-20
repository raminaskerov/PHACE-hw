# Homework
This little project evolved from an intro-to-ML class homework. Here I first tried to reproduce the PHACE (*Phylogenetic Analysis of Co-Evolution*, Kuru et al.) results shown in the paper.

After making sure that the alignment and tree-building pipeline was clean, I planned to use deep learning models (transformers on PHACE-derived features or GNNs on the trees themselves) to improve those results.

# Post-AlphaFold
I realized that contact prediction is just a proxy for coevolution, and after AlphaFold largely solved static structure prediction, it makes little sense to benchmax on static PDB structures.

If tree-based coevolution is still useful, that utility should show up in non-static biology: fold-switchers, cryptic pockets, IDRs, and functional conformational changes (especially in GPCRs).

I looked at true positive rates on both PDB conformations of fold-switchers like KaiB, and checked whether monomer false positives correspond to real inter-chain contacts in biological homomers. There was real signal in both, though GaussDCA and the Categorical Jacobian of ESM-2 650M consistently beat PHACE.

From the visualizer, I constantly saw that top-scoring PHACE pairs were conserved columns sharing just 4–5 small gaps across the MSA (`X-` transitions on the tree), showing gaps dominating over regular amino acid substitutions. In principle that doesn't have to be wrong, but textbook coevolution examples are about substitutions — so I tested capping/downweighting gap transitions in PHACE's scoring to see what happens.

# Thoughts for future
I think phylogenetic trees may still carry signal beyond flat MSAs, but residue-pair scoring alone misses what sequences tell us — especially for IDRs, cryptic pockets, and functional conformational changes where exact amino acid conservation is blurred while higher-level functional or structural constraints remain. Deep learning approaches may help there.

# Repo contents
- **`workbench/`** — Local web visualizer (`python3 workbench/app.py 8080`) for inspecting MSAs, trees, WCCC pair breakdowns, and monomer/multimer 3D structures.
- **`run_pipeline.py`**, **`ID_to_MSA/`**, **`PHACE_Codes/`**, **`distances/`** — End-to-end pipeline: UniProt ID → homolog search/alignment/masking → IQ-TREE + PHACE → SIFTS/PDB $C_\beta$ distance mapping & GaussDCA.
- **`analysis/`** — Evaluation scripts (see `analysis/README.md` for notes):
  - `eval_benchmark.py` — Monomer benchmark comparing PHACE, GaussDCA, published PHACE/DCA results, and ESM-2 650M Categorical Jacobian.
  - `eval_multimer_interchain.py` — Biological homomer vs. monomeric crystal-control inter-chain contact evaluation.
  - `eval_gap_downweighting.R` — Original vs. gap-capped/AA-gated PHACE evaluation.
- **`results/`** — Per-protein summary CSVs from the scripts above (`cohort_benchmark_metrics.csv`, `multimer_interchain_proteins.csv`, `multimer_interchain_rescued_pairs.csv`).
- **`metamorphic_eval/`** — Fold-switcher evaluation scripts and summary CSVs (KaiB, RfaH, XCL1, Mad2, CLIC1, Selecase).

# Attribution
Core PHACE R scripts in `PHACE_Codes/` are adapted from [CompGenomeLab/PHACE](https://github.com/CompGenomeLab/PHACE) under the MIT License (`LICENSE`).
