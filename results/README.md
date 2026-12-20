I called this a reproduction, though the pair-level Spearman correlation between my PHACE scores and the paper's published PHACE scores was low (median `0.13` across the 242 cluster-capped proteins; `0.37` on the 16 earlier local runs - their MSA was E-value capped). My GaussDCA and the paper's GaussDCA also differed (median Spearman `0.19` across the 242; `0.26` on the 16 local runs). The main suspect is MSA differences, and since aggregate contact-prediction trends match (our results slightly better than the paper's published scores on Top-L/5), I don't think the pipeline has major problems about MSA. 

I tried different things about how to construct MSAs. Due to E-value capping, effective seq count was little. This hurt more especially in longer proteins. I tried clustering based capping so whenever there was 1000< homologs in 30-95 id | 80%< coverage area, it maximized divergence in sequences, thus increased effective sequence count. This improved results as well, especially for GaussDCA (paired on the same 16 proteins, PHACE went from AUROC 0.675 / Top-L/5 8.7% to 0.690 / 10.0%; across cohorts median Meff rose from 193 to 733 and GaussDCA Top-L/5 went from 19.2% to 50.2%).

Also there's interesting result about sequence separation correlation. I couldn't find out why paper's results were correlating with sequence separation much while mine's not. 


### Monomer contacts. 113 proteins

| Method | AUROC | AUPR | Top-L/5 (`<= 8 Å`) |
|---|---:|---:|---:|
| ESM-2 650M CatJac | 0.909 | 0.551 | 68.6% |
| GaussDCA | 0.732 | 0.242 | 46.8% |
| Paper GaussDCA | 0.659 | 0.115 | 26.6% |
| PHACE | 0.610 | 0.075 | 14.0% |
| Paper PHACE | 0.638 | 0.080 | 10.6% |

DCA was consistently outperforming PHACE especially in deep MSAs (overall averages below). Downweighting gaps didn't close that difference - that was mostly about DCA's indirect coupling cleansing. DCA's APC compensates for trees. Even results were similar in shallow MSAs (shallow vs. deep table below) where I expected PHACE will have advantage because of precise evolutionary information. 

### Shallow vs. deep MSAs (inside matched `N = 113`)

Shallow has median `Meff = 66`. 25 proteins. 

Deep has median `Meff = 921`. 88 proteins with `Meff>=150`

| Method | Sh. AUROC | Sh. AUPR | Sh. Top-L/5 | Deep AUROC | Deep AUPR | Deep Top-L/5 |
|---|---:|---:|---:|---:|---:|---:|
| ESM-2 650M CatJac | 0.826 | 0.384 | 47.0% | 0.931 | 0.594 | 74.8% |
| GaussDCA | 0.606 | 0.065 | 8.8% | 0.765 | 0.288 | 57.6% |
| PHACE | 0.604 | 0.068 | 7.2% | 0.611 | 0.077 | 16.0% |

MSA deepness has big effect. Especially for GaussDCA. 

### Multimer inter-chain contacts (`N = 59` bio homo-oligomers vs `N = 10` crystal controls)

| Method | Bio IC-AUROC | Bio IC-AUPR | Hard monomer FPs (`>= 16 Å`) rescued | Crystal ctrl rescued |
|---|---:|---:|---:|---:|
| ESM-2 650M CatJac | 0.760 | 0.106 | 37 / 134 (27.6%) | 0 / 7 (0.0%) |
|  GaussDCA | 0.661 | 0.062 | 56 / 548 (10.2%) | 0 / 60 (0.0%) |
| PHACE | 0.563 | 0.018 | 19 / 979 (1.9%) | 0 / 129 (0.0%) |

*(Full pool without ESM restriction — `N = 119` bio homo-oligomers: GaussDCA IC-AUROC `0.693`, `13.9%` hard FPs rescued vs PHACE `0.582`, `1.8%` rescued; `N = 39` crystal controls: `0.7%` vs `0.3%`.)*

Also different proxies show similar results. Higher rate of false positives showed up as inter chain contacts in DCA. Even though it is weaker, the signal is present in PHACE as well. 

### Fold-switchers (AUROC on Shared / Fold A / Fold B)

| Protein | PHACE (Sh / A / B) | GaussDCA (Sh / A / B) | ESM-2 CatJac (Sh / A / B) |
|---|---|---|---|
| KaiB | 0.45 / 0.37 / 0.52 | 0.75 / 0.53 / 0.74 | 0.96 / 0.56 / 0.93 |
| RfaH | 0.64 / 0.50 / 0.59 | 0.80 / 0.63 / 0.74 | 0.99 / 0.61 / 0.88 |
| XCL1 | 0.75 / 0.59 / 0.55 | 0.76 / 0.78 / 0.48 | 0.91 / 0.93 / 0.58 |
| Mad2 | 0.66 / 0.65 / 0.61 | 0.76 / 0.54 / 0.66 | 0.88 / 0.71 / 0.53 |
| CLIC1 | 0.61 / 0.72 / 0.51 | 0.73 / 0.74 / 0.57 | 0.97 / 0.98 / 0.65 |
| Selecase | 0.63 / 0.57 / 0.56 | 0.70 / 0.60 / 0.49 | 0.98 / 0.97 / 0.65 |

Fold switcher performance was also similar. But ESM had more imbalanced performance. This was mostly because the classic training set distribution issue in DL models. While both PHACE and DCA had more balanced performance even though lower than ESM in both conformations.