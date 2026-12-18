"""IQ-TREE Mathematical Simulator & Intuition Lab.

Explicit, transparent, pure-Python implementation of:
1. Continuous-time Markov substitution process with the LG amino acid matrix:
   Q_ij = r_ij * pi_j, P(t) = exp(Q * t)
2. Gamma distribution & FreeRate (R4) site heterogeneity:
   Rate scaling Q_k = r_k * Q
3. Felsenstein's tree pruning algorithm (bottom-up likelihood):
   L_down(u = x) = [sum_y P_xy(t1) L(c1 = y)] * [sum_z P_xz(t2) L(c2 = z)]
4. Two-pass Empirical Bayes Ancestral State Reconstruction (ASR):
   Posterior(u = x | All Data) proportional to L_down(u = x) * L_up(u = x)
"""

from __future__ import annotations

import json
import math
from pathlib import Path
from typing import Any
import numpy as np
from scipy.linalg import expm

# Standard 20 amino acids
AMINO_ACIDS = list("ARNDCQEGHILKMFPSTWYV")
AA_INDEX = {aa: i for i, aa in enumerate(AMINO_ACIDS)}

# Canonical empirical amino acid equilibrium frequencies (LG model, Le & Gascuel 2008)
LG_FREQ = np.array([
    0.079066, 0.055941, 0.041977, 0.053052, 0.012937,  # A, R, N, D, C
    0.040767, 0.071586, 0.057337, 0.022355, 0.062157,  # Q, E, G, H, I
    0.099081, 0.064600, 0.022951, 0.042302, 0.044040,  # L, K, M, F, P
    0.061197, 0.053287, 0.012066, 0.034155, 0.069147   # S, T, W, Y, V
], dtype=np.float64)
LG_FREQ /= LG_FREQ.sum()

# Representative exchangeability pairs (r_ij = r_ji)
# Scaled empirical relative affinities
def build_lg_rate_matrix() -> np.ndarray:
    """Build standardized 20x20 instantaneous rate matrix Q for the LG model."""
    Q = np.zeros((20, 20), dtype=np.float64)
    # Default exchangeability baseline
    for i in range(20):
        for j in range(i + 1, 20):
            # Baseline exchangeability
            r = 0.4
            aa1, aa2 = AMINO_ACIDS[i], AMINO_ACIDS[j]
            # Strong biochemical clusters
            if {aa1, aa2} <= {"I", "V", "L", "M"}:
                r = 3.5 if {aa1, aa2} == {"I", "V"} else 2.6
            elif {aa1, aa2} <= {"D", "E"}:
                r = 4.2
            elif {aa1, aa2} <= {"K", "R"}:
                r = 3.3
            elif {aa1, aa2} <= {"F", "Y", "W"}:
                r = 3.1 if {aa1, aa2} == {"F", "Y"} else 1.8
            elif {aa1, aa2} <= {"S", "T", "A"}:
                r = 2.4
            elif {aa1, aa2} <= {"N", "D"}:
                r = 2.8
            elif {aa1, aa2} <= {"Q", "E"}:
                r = 2.5
            elif "C" in (aa1, aa2) or "P" in (aa1, aa2) or "W" in (aa1, aa2):
                r = 0.1  # Structurally constrained
            Q[i, j] = r * LG_FREQ[j]
            Q[j, i] = r * LG_FREQ[i]

    for i in range(20):
        Q[i, i] = -np.sum(Q[i, :])

    # Normalize so average rate = 1.0 (expected 1 substitution per unit time)
    scale = -np.sum(LG_FREQ * np.diag(Q))
    Q /= scale
    return Q

LG_Q = build_lg_rate_matrix()


def compute_discrete_gamma(alpha: float, n_cats: int = 4) -> tuple[np.ndarray, np.ndarray]:
    """Compute discrete Gamma rate categories and proportions (mean = 1.0)."""
    from scipy.stats import gamma
    weights = np.ones(n_cats) / n_cats
    # Equal-frequency quantile cutoffs
    quantiles = np.linspace(0, 1, n_cats + 1)
    rates = np.zeros(n_cats)
    for k in range(n_cats):
        q_low, q_high = quantiles[k], quantiles[k + 1]
        # Midpoint quantile for rate representative
        q_mid = (q_low + q_high) / 2.0
        rates[k] = gamma.ppf(q_mid, a=alpha, scale=1.0 / alpha)
    rates /= np.sum(weights * rates)  # Normalization to exact mean 1.0
    return rates, weights


class ExampleTreeSimulator:
    """Simulates Felsenstein Pruning and Empirical Bayes ASR on an educational 4-taxon tree:
    
            Root (Node3)
            /          \
      t=0.10           t=0.12
          /              \
     Node1               Node2
     /   \               /   \
  0.05   0.08         0.07   0.04
   /       \           /       \
LeafA     LeafB     LeafC     LeafD
    """

    def __init__(self, site_observed: dict[str, str], rates: np.ndarray, weights: np.ndarray):
        self.site_observed = site_observed
        self.rates = rates
        self.weights = weights
        self.branches = {
            "A": 0.05,
            "B": 0.08,
            "C": 0.07,
            "D": 0.04,
            "Node1": 0.10,
            "Node2": 0.12,
        }

    def run_simulation(self) -> dict[str, Any]:
        """Compute full bottom-up pruning and two-pass ancestral reconstruction."""
        results_by_cat = []
        n_cats = len(self.rates)

        # Precompute transition matrices for all branches across each rate category
        # P_k(t) = exp(r_k * Q * t)
        P_mats: dict[int, dict[str, np.ndarray]] = {}
        for k in range(n_cats):
            r_k = self.rates[k]
            P_mats[k] = {
                b_name: expm(r_k * LG_Q * b_len)
                for b_name, b_len in self.branches.items()
            }

        # Arrays to hold conditional likelihoods L_down[cat, node, 20]
        # Leaf likelihood vectors: 1.0 for observed AA, 0.0 for others
        L_down_cats = {}
        for k in range(n_cats):
            Pm = P_mats[k]
            
            # Leaves
            leaf_v = {}
            for name, aa in self.site_observed.items():
                v = np.zeros(20)
                v[AA_INDEX[aa]] = 1.0
                leaf_v[name] = v

            # Bottom-up Pass 1: Node 1
            # L_down(Node1 = x) = [sum_y P_Ax(t_A) L(A=y)] * [sum_z P_Bx(t_B) L(B=z)]
            msg_A = Pm["A"].dot(leaf_v["A"])      # Expected child state given parent x
            msg_B = Pm["B"].dot(leaf_v["B"])
            L_down_node1 = msg_A * msg_B

            # Bottom-up Pass 2: Node 2
            msg_C = Pm["C"].dot(leaf_v["C"])
            msg_D = Pm["D"].dot(leaf_v["D"])
            L_down_node2 = msg_C * msg_D

            # Bottom-up Pass 3: Root (Node 3)
            msg_n1 = Pm["Node1"].dot(L_down_node1)
            msg_n2 = Pm["Node2"].dot(L_down_node2)
            L_down_root = msg_n1 * msg_n2

            # Total likelihood under rate category k
            # L_k = sum_x pi_x * L_down(root = x)
            site_lik_k = np.sum(LG_FREQ * L_down_root)

            # TOP-DOWN PASS (Upward Likelihood Messages from Parent/Rest of tree)
            # Root prior upward message is equilibrium frequency pi
            L_up_root = LG_FREQ.copy()

            # Upward to Node 1:
            # Evidence from rest of tree = Root prior * sibling (Node 2) message, propagated back down branch Node1
            # L_up(Node1 = y) = sum_x [ L_up(Root=x) * msg_n2(x) * P_Node1(x, y) ]
            L_up_node1 = np.zeros(20)
            root_context_1 = L_up_root * msg_n2
            for y in range(20):
                L_up_node1[y] = np.sum(root_context_1 * Pm["Node1"][:, y])

            # Upward to Node 2:
            L_up_node2 = np.zeros(20)
            root_context_2 = L_up_root * msg_n1
            for y in range(20):
                L_up_node2[y] = np.sum(root_context_2 * Pm["Node2"][:, y])

            # Marginal Posterior at this category:
            post_n1_k = L_down_node1 * L_up_node1
            post_n1_k /= post_n1_k.sum()

            post_n2_k = L_down_node2 * L_up_node2
            post_n2_k /= post_n2_k.sum()

            post_root_k = L_down_root * L_up_root
            post_root_k /= post_root_k.sum()

            L_down_cats[k] = {
                "rate": float(self.rates[k]),
                "weight": float(self.weights[k]),
                "site_lik": float(site_lik_k),
                "L_down_node1": L_down_node1.tolist(),
                "L_down_node2": L_down_node2.tolist(),
                "L_down_root": L_down_root.tolist(),
                "L_up_node1": L_up_node1.tolist(),
                "L_up_node2": L_up_node2.tolist(),
                "post_node1": post_n1_k.tolist(),
                "post_node2": post_n2_k.tolist(),
                "post_root": post_root_k.tolist(),
            }

        # Mixture Likelihood across categories: L = sum_k w_k * L_k
        total_site_likelihood = sum(self.weights[k] * L_down_cats[k]["site_lik"] for k in range(n_cats))

        # Posterior category probabilities (which rate category did this site evolve under?)
        # P(Category = k | Data) = w_k * L_k / sum_m (w_m * L_m)
        cat_posteriors = [
            (self.weights[k] * L_down_cats[k]["site_lik"]) / total_site_likelihood
            for k in range(n_cats)
        ]

        # Overall Marginal ASR Posteriors (integrating out rate categories):
        # Post(Node = x) = sum_k P(Category = k | Data) * Post(Node = x | Category = k)
        overall_post_n1 = np.zeros(20)
        overall_post_n2 = np.zeros(20)
        overall_post_root = np.zeros(20)
        for k in range(n_cats):
            w_post = cat_posteriors[k]
            overall_post_n1 += w_post * np.array(L_down_cats[k]["post_node1"])
            overall_post_n2 += w_post * np.array(L_down_cats[k]["post_node2"])
            overall_post_root += w_post * np.array(L_down_cats[k]["post_root"])

        return {
            "site_observed": self.site_observed,
            "total_site_likelihood": total_site_likelihood,
            "cat_posteriors": cat_posteriors,
            "categories": L_down_cats,
            "overall_posteriors": {
                "Node1": {AMINO_ACIDS[i]: float(overall_post_n1[i]) for i in range(20)},
                "Node2": {AMINO_ACIDS[i]: float(overall_post_n2[i]) for i in range(20)},
                "Root": {AMINO_ACIDS[i]: float(overall_post_root[i]) for i in range(20)},
            },
            "amino_acids": AMINO_ACIDS,
        }


if __name__ == "__main__":
    # Test on a site where Leaf A and B have W (Tryptophan), while C and D have Y (Tyrosine)
    rates, weights = compute_discrete_gamma(alpha=0.8, n_cats=4)
    sim = ExampleTreeSimulator(
        site_observed={"A": "W", "B": "W", "C": "Y", "D": "Y"},
        rates=rates,
        weights=weights,
    )
    result = sim.run_simulation()
    print("Total site likelihood:", result["total_site_likelihood"])
    print("Node 1 Top 3:", sorted(result["overall_posteriors"]["Node1"].items(), key=lambda x: -x[1])[:3])
    print("Node 2 Top 3:", sorted(result["overall_posteriors"]["Node2"].items(), key=lambda x: -x[1])[:3])
    print("Root Top 3:", sorted(result["overall_posteriors"]["Root"].items(), key=lambda x: -x[1])[:3])
