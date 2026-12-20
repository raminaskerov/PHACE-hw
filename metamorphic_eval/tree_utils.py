"""Self-contained phylogenetic tree and FASTA helpers for metamorphic_study."""
from __future__ import annotations

from pathlib import Path
import numpy as np
from ete3 import Tree


def read_fasta_dict(path: Path) -> dict[str, str]:
    seqs, name, cur = {}, None, []
    for line in path.read_text(encoding="utf-8", errors="ignore").splitlines():
        if line.startswith(">"):
            if name is not None:
                seqs[name] = "".join(cur)
            name = line[1:].strip().split()[0]
            cur = []
        else:
            cur.append(line.strip())
    if name is not None:
        seqs[name] = "".join(cur)
    return seqs


def fast_tree_topology(tree_path: Path) -> dict:
    """Lightweight tree loader (post-order topology without O(N^2) patristic matrix)."""
    t = Tree(str(tree_path), format=1)
    leaves = t.get_leaves()
    leaf_names = [lf.name for lf in leaves]
    nodes = list(t.traverse("postorder"))
    node_to_idx = {nd: i for i, nd in enumerate(nodes)}
    children_idx = [[node_to_idx[ch] for ch in nd.children] for nd in nodes]
    is_leaf = [nd.is_leaf() for nd in nodes]
    leaf_idx_in_nodes = [node_to_idx[lf] for lf in leaves]
    branch_lens = np.array([float(nd.dist or 0.0) for nd in nodes], dtype=np.float64)
    return {
        "leaf_names": leaf_names,
        "n_leaves": len(leaves),
        "n_nodes": len(nodes),
        "children_idx": children_idx,
        "is_leaf": is_leaf,
        "leaf_idx_in_nodes": leaf_idx_in_nodes,
        "branch_lens": branch_lens,
    }


def apply_apc(mat: np.ndarray) -> np.ndarray:
    """Standard Average Product Correction on a symmetric LxL score matrix (diagonal zeroed)."""
    M = mat.copy()
    np.fill_diagonal(M, 0.0)
    clean = np.where(np.isfinite(M), M, 0.0)
    L = M.shape[0]
    row_mean = clean.sum(axis=1) / max(1, L - 1)
    tot_mean = clean.sum() / max(1, L * (L - 1))
    if abs(tot_mean) < 1e-12:
        return M
    apc = clean - np.outer(row_mean, row_mean) / tot_mean
    np.fill_diagonal(apc, 0.0)
    return apc


def precompute_tree_structures(tree_path: Path) -> dict:
    """Precompute post-order topology, subtree leaf fractions, and pairwise node/leaf patristic distances."""
    t = Tree(str(tree_path), format=1)
    leaves = t.get_leaves()
    leaf_names = [lf.name for lf in leaves]
    n_leaves = len(leaves)

    nodes = list(t.traverse("postorder"))
    n_nodes = len(nodes)
    node_to_idx = {nd: i for i, nd in enumerate(nodes)}
    children_idx = [[node_to_idx[ch] for ch in nd.children] for nd in nodes]
    is_leaf = [nd.is_leaf() for nd in nodes]
    leaf_idx_in_nodes = [node_to_idx[lf] for lf in leaves]
    leaf_name_to_pos = {name: i for i, name in enumerate(leaf_names)}

    depth = np.zeros(n_nodes, dtype=np.float64)
    for nd in t.traverse("preorder"):
        idx = node_to_idx[nd]
        if nd.up is not None:
            p_i = node_to_idx[nd.up]
            depth[idx] = depth[p_i] + float(nd.dist or 0.0)

    subtree_leaf_count = np.zeros(n_nodes, dtype=np.int32)
    subtree_nodes: list[np.ndarray] = [np.empty(0, dtype=np.int32)] * n_nodes
    subtree_leaves: list[np.ndarray] = [np.empty(0, dtype=np.int32)] * n_nodes
    lca_depth_nodes = np.zeros((n_nodes, n_nodes), dtype=np.float32)

    for idx in range(n_nodes):
        d_here = np.float32(depth[idx])
        lca_depth_nodes[idx, idx] = d_here
        if is_leaf[idx]:
            li = leaf_name_to_pos[nodes[idx].name]
            subtree_leaf_count[idx] = 1
            subtree_leaves[idx] = np.array([li], dtype=np.int32)
            subtree_nodes[idx] = np.array([idx], dtype=np.int32)
        else:
            ch_n = [subtree_nodes[c] for c in children_idx[idx]]
            ch_l = [subtree_leaves[c] for c in children_idx[idx]]
            subtree_leaf_count[idx] = sum(subtree_leaf_count[c] for c in children_idx[idx])
            all_desc = np.concatenate(ch_n)
            lca_depth_nodes[idx, all_desc] = d_here
            lca_depth_nodes[all_desc, idx] = d_here
            for a_i in range(len(ch_n)):
                na = ch_n[a_i]
                for b_i in range(a_i + 1, len(ch_n)):
                    nb = ch_n[b_i]
                    lca_depth_nodes[np.ix_(na, nb)] = d_here
                    lca_depth_nodes[np.ix_(nb, na)] = d_here
            subtree_nodes[idx] = np.append(all_desc, np.int32(idx))
            subtree_leaves[idx] = np.concatenate(ch_l)

    node_patristic = (depth[:, None] + depth[None, :] - 2.0 * lca_depth_nodes).astype(np.float32)
    np.fill_diagonal(node_patristic, 0.0)
    li_arr = np.array(leaf_idx_in_nodes, dtype=np.int32)
    leaf_patristic = node_patristic[np.ix_(li_arr, li_arr)]
    triu_l = leaf_patristic[np.triu_indices(n_leaves, k=1)]
    mean_leaf_dist = float(triu_l.mean()) if len(triu_l) else 1.0

    non_root = np.arange(n_nodes - 1, dtype=np.int32)
    br_sub = node_patristic[np.ix_(non_root, non_root)]
    triu_b = br_sub[np.triu_indices(len(non_root), k=1)]
    mean_branch_dist = float(triu_b.mean()) if len(triu_b) else 1.0

    subtree_leaf_frac = subtree_leaf_count.astype(np.float64) / max(1, n_leaves)

    return {
        "leaf_names": leaf_names,
        "n_leaves": n_leaves,
        "n_nodes": n_nodes,
        "children_idx": children_idx,
        "is_leaf": is_leaf,
        "leaf_idx_in_nodes": leaf_idx_in_nodes,
        "node_patristic": node_patristic,
        "leaf_patristic": leaf_patristic,
        "mean_leaf_dist": max(mean_leaf_dist, 1e-8),
        "mean_branch_dist": max(mean_branch_dist, 1e-8),
        "subtree_leaf_frac": subtree_leaf_frac,
    }


def fitch_assign_and_count(leaf_states: list[str], tree_struct: dict) -> tuple[int, np.ndarray]:
    """Standard Fitch parsimony treating gaps '-' as missing/wildcard so gaps never create fake AA changes."""
    n_nodes = tree_struct["n_nodes"]
    children_idx = tree_struct["children_idx"]
    is_leaf = tree_struct["is_leaf"]
    leaf_pos_map = {node_idx: lf_i for lf_i, node_idx in enumerate(tree_struct["leaf_idx_in_nodes"])}

    sets: list[set[str]] = [set() for _ in range(n_nodes)]
    n_trans = 0

    for idx in range(n_nodes):
        if is_leaf[idx]:
            st = leaf_states[leaf_pos_map[idx]]
            sets[idx] = set() if st == "-" else {st}
        else:
            ch_sets = [sets[c] for c in children_idx[idx] if sets[c]]
            if not ch_sets:
                sets[idx] = set()
            else:
                inter = set.intersection(*ch_sets)
                if inter:
                    sets[idx] = inter
                else:
                    sets[idx] = set.union(*ch_sets)
                    n_trans += 1

    assigned: list[str | None] = [None] * n_nodes
    changed = np.zeros(n_nodes, dtype=bool)
    root = n_nodes - 1
    if sets[root]:
        assigned[root] = sorted(sets[root])[0]

    for idx in range(n_nodes - 1, -1, -1):
        p_state = assigned[idx]
        for c in children_idx[idx]:
            if not sets[c]:
                assigned[c] = p_state
            elif p_state is not None and p_state in sets[c]:
                assigned[c] = p_state
            else:
                assigned[c] = sorted(sets[c])[0]
                if p_state is not None:
                    changed[c] = True

    return n_trans, changed


def score_pair_tree_distribution(
    col_i: np.ndarray,
    col_j: np.ndarray,
    changed_i: np.ndarray,
    changed_j: np.ndarray,
    tree_struct: dict,
    min_minor_leaves: int = 5,
) -> dict[str, float | int | str]:
    """Compute per-pair phylogenetic distribution metrics for co-transition branches."""
    co_mask = changed_i & changed_j
    co_idx = np.where(co_mask)[0]
    n_co = int(len(co_idx))
    n_union = int((changed_i | changed_j).sum())
    branch_jaccard = float(n_co / max(1, n_union))

    if n_co >= 2:
        sub_b = tree_struct["node_patristic"][np.ix_(co_idx, co_idx)]
        tri_b = sub_b[np.triu_indices(n_co, k=1)]
        co_branch_disp = float(tri_b.mean() / tree_struct["mean_branch_dist"])

        n_nodes = tree_struct["n_nodes"]
        ch_idx = tree_struct["children_idx"]
        co_sub = co_mask.astype(np.int32).copy()
        for idx in range(n_nodes):
            chs = ch_idx[idx]
            if chs:
                s = co_sub[idx]
                for c in chs:
                    s += co_sub[c]
                co_sub[idx] = s

        thresh_75 = int(np.ceil(0.75 * n_co))
        qual = np.where(co_sub >= thresh_75)[0]
        lf_frac = tree_struct["subtree_leaf_frac"]
        min_clade_frac_75 = float(lf_frac[qual].min()) if len(qual) else 1.0

        small_clades = np.where(lf_frac <= 0.35)[0]
        top_clade35_frac = float(co_sub[small_clades].max() / n_co) if len(small_clades) else 0.0
    else:
        co_branch_disp = np.nan
        min_clade_frac_75 = np.nan
        top_clade35_frac = np.nan

    valid = (col_i != "-") & (col_j != "-")
    pat_ratio = np.nan
    n_minor = 0
    if valid.sum() >= min_minor_leaves:
        vi, ci = np.unique(col_i[valid], return_counts=True)
        dom_i = vi[np.argmax(ci)]
        vj, cj = np.unique(col_j[valid], return_counts=True)
        dom_j = vj[np.argmax(cj)]
        minor_idx = np.where(valid & (col_i != dom_i) & (col_j != dom_j))[0]
        n_minor = int(len(minor_idx))
        if n_minor >= min_minor_leaves:
            sub_l = tree_struct["leaf_patristic"][np.ix_(minor_idx, minor_idx)]
            tri_l = sub_l[np.triu_indices(n_minor, k=1)]
            pat_ratio = float(tri_l.mean() / tree_struct["mean_leaf_dist"])

    if n_co == 0:
        regime = "Zero_CoTrans"
    elif n_co <= 2:
        regime = "Rare_Hitchhike"
    elif n_co == 3:
        regime = "Moderate_3"
    else:
        if (min_clade_frac_75 <= 0.35) or (co_branch_disp < 0.55):
            regime = "Clade_Convergent"
        else:
            regime = "TreeWide_Convergent"

    return {
        "n_co_branches": n_co,
        "branch_jaccard": round(branch_jaccard, 4),
        "co_branch_disp": round(co_branch_disp, 4) if np.isfinite(co_branch_disp) else np.nan,
        "min_clade_frac_75": round(min_clade_frac_75, 4) if np.isfinite(min_clade_frac_75) else np.nan,
        "top_clade35_frac": round(top_clade35_frac, 4) if np.isfinite(top_clade35_frac) else np.nan,
        "patristic_ratio": round(pat_ratio, 4) if np.isfinite(pat_ratio) else np.nan,
        "n_minor_leaves": n_minor,
        "regime": regime,
    }
