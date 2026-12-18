#!/usr/bin/env Rscript
# Clean R exporter that converts RData and IQ-TREE .state checkpoints into
# transparent JSON/TSV/RDS caches for the PHACE Engine Simulator (Stages 2, 3, 4, 5).

suppressPackageStartupMessages({
  library(jsonlite)
})

args <- commandArgs(trailingOnly = TRUE)
mode <- args[1]

if (mode == "phace") {
  suppressPackageStartupMessages({
    library(bio3d)
    library(ape)
    library(tidytree)
    library(stringr)
  })
  phace_dir <- args[2]
  acc <- args[3]
  out_json <- args[4]

  phace_rdata <- file.path(phace_dir, sprintf("%s_PHACE.RData", acc))
  tc_rdata <- file.path(phace_dir, sprintf("%s_TotalChange.RData", acc))
  msa_file <- file.path(phace_dir, sprintf("%s_MaskedMSA.fasta", acc))
  msa1_file <- file.path(phace_dir, "MSA1", sprintf("%s_MSA1.fasta", acc))
  nwk_file <- file.path(phace_dir, sprintf("%s_MSA1.treefile", acc))
  state_base_file <- file.path(phace_dir, sprintf("%s_BASE.state", acc))
  state_msa1_file <- file.path(phace_dir, sprintf("%s_MSA1.state", acc))
  state_msa2_file <- file.path(phace_dir, sprintf("%s_MSA2.state", acc))

  res <- list(available = FALSE, cache_version = 3L)

  if (file.exists(phace_rdata)) {
    load(phace_rdata) # loads 'mat' (Pos1, Pos2, PHACE_Score)
    scores_tsv <- file.path(phace_dir, "sim_phace_scores.tsv")
    write.table(mat, file = scores_tsv, sep = "\t", row.names = FALSE, quote = FALSE)
    res$available <- TRUE
    res$n_pairs <- nrow(mat)
  }

  if (file.exists(tc_rdata)) {
    load(tc_rdata) # loads 'mat_of_changes'
    tc_raw <- mat_of_changes$total_change
    aa_raw <- mat_of_changes$aa_change
    aff_num_raw <- mat_of_changes$aff_branch_num
    aff_br_raw <- mat_of_changes$aff_branches
    info_raw <- mat_of_changes$info

    n_br <- nrow(tc_raw)
    total_pos <- ncol(tc_raw)
    mat_num <- matrix(as.numeric(tc_raw), nrow = n_br, ncol = total_pos)

    row_means <- rowMeans(mat_num)
    general_mean <- mean(mat_num)
    row_means[which(row_means < general_mean)] <- general_mean
    row_means <- row_means / general_mean
    weight_branch_base <- 1 / row_means

    # Precompute singleton matrix exactly as PHACE.R lines 79-105
    is_singleton_mat <- matrix(FALSE, nrow = n_br, ncol = total_pos)
    cons_vec <- rep(2L, total_pos)
    msa_org <- NULL
    if (file.exists(msa_file)) {
      fasta_org <- read.fasta(file = msa_file)
      msa_org <- fasta_org$ali
      rn_msa_org <- rownames(msa_org)
      cons_vec <- as.integer(apply(msa_org, 2, function(col) length(unique(col))))
      for (p in 1:total_pos) {
        eff_1_idx <- which(as.numeric(aff_num_raw[, p]) == 1)
        if (length(eff_1_idx) > 0) {
          for (b in eff_1_idx) {
            aff_br <- setdiff(unlist(strsplit(aff_br_raw[b, p], "-")), "0")
            if (length(aff_br) == 1) {
              idx_lf <- match(aff_br, rn_msa_org)
              if (!is.na(idx_lf)) {
                alt <- msa_org[idx_lf, p]
                if (sum(msa_org[, p] == alt) == 1) {
                  is_singleton_mat[b, p] <- TRUE
                }
              }
            }
          }
        }
      }
    }

    # Extract tree topology, ToleranceScore.R midpoint root & Gaussian weights, and ASR states
    branch_id_vec <- as.character(info_raw[, 2])
    parent_id_vec <- rep("Node1", n_br)
    branch_d_root <- rep(0, n_br)
    branch_w_tol <- rep(1, n_br)
    root_node_label <- "Node1"
    root_mid_label <- "Node1"
    mean_d_root <- 1.0

    leaf_ids <- character(0)
    leaf_d_root <- numeric(0)
    leaf_w_tol <- numeric(0)
    msa_org_ordered <- NULL
    msa1_ordered <- NULL

    node_ids <- character(0)
    node_d_root <- numeric(0)
    node_w_tol <- numeric(0)
    node_base_state <- NULL
    node_base_p1 <- NULL
    node_base_top2 <- NULL
    node_msa1_state <- NULL
    node_msa1_pC <- NULL
    node_msa2_pG <- NULL

    if (file.exists(nwk_file)) {
      tr_org <- read.tree(nwk_file)
      tree_info <- as.data.frame(as_tibble(tr_org))
      num_leaves <- length(tr_org$tip.label)
      num_nodes <- tr_org$Nnode

      dd_node <- dist.nodes(tr_org)
      if (num_nodes > 1) {
        internal_indices <- (num_leaves + 1):(num_leaves + num_nodes)
        internal_leaf_dists <- dd_node[internal_indices, 1:num_leaves, drop = FALSE]
        root_mid <- internal_indices[which.min(apply(internal_leaf_dists, 1, max))]
      } else {
        root_mid <- num_leaves + 1
      }
      d_n <- dd_node[root_mid, ]
      mean_d_root <- mean(d_n)
      weights_tol <- exp(-d_n^2 / mean_d_root^2)

      root_node_label <- as.character(tree_info$label[num_leaves + 1])
      root_mid_label <- as.character(tree_info$label[root_mid])

      # Map branches (all rows in tree_info except root row num_leaves + 1)
      br_rows <- tree_info[-(num_leaves + 1), , drop = FALSE]
      parent_id_vec <- as.character(tree_info$label[br_rows$parent])
      branch_d_root <- round(as.numeric(d_n[br_rows$node]), 4)
      branch_w_tol <- round(as.numeric(weights_tol[br_rows$node]), 4)

      # Leaves in tip order
      leaf_ids <- as.character(tr_org$tip.label)
      leaf_d_root <- round(as.numeric(d_n[1:num_leaves]), 4)
      leaf_w_tol <- round(as.numeric(weights_tol[1:num_leaves]), 4)

      if (!is.null(msa_org) && all(leaf_ids %in% rownames(msa_org))) {
        msa_org_ordered <- msa_org[leaf_ids, , drop = FALSE]
      }
      if (file.exists(msa1_file)) {
        fa1 <- read.fasta(file = msa1_file)
        if (all(leaf_ids %in% rownames(fa1$ali))) {
          msa1_ordered <- fa1$ali[leaf_ids, , drop = FALSE]
        }
      }

      # Internal nodes in tree_info order (num_leaves + 1 .. num_leaves + num_nodes)
      node_rows <- (num_leaves + 1):(num_leaves + num_nodes)
      node_ids <- as.character(tree_info$label[node_rows])
      node_d_root <- round(as.numeric(d_n[node_rows]), 4)
      node_w_tol <- round(as.numeric(weights_tol[node_rows]), 4)
      nodes_raxml <- as.integer(gsub("Node", "", node_ids, fixed = TRUE))

      # 1. Read _MSA1.state (A, C probabilities)
      if (file.exists(state_msa1_file)) {
        x1 <- read.table(file = state_msa1_file, sep = "\t", header = TRUE, fill = TRUE)
        n_idx1 <- as.integer(str_remove(x1[, 1], "Node"))
        ord1 <- order(n_idx1, x1$Site)
        x1_ord <- x1[ord1, , drop = FALSE]
        st1_mat <- matrix(as.character(x1_ord$State), nrow = num_nodes, ncol = total_pos, byrow = TRUE)
        pC1_mat <- matrix(round(as.numeric(x1_ord$p_C), 4), nrow = num_nodes, ncol = total_pos, byrow = TRUE)
        node_msa1_state <- st1_mat[nodes_raxml, , drop = FALSE]
        node_msa1_pC <- pC1_mat[nodes_raxml, , drop = FALSE]
      }

      # 2. Read _MSA2.state (C, G probabilities)
      if (file.exists(state_msa2_file)) {
        x2 <- read.table(file = state_msa2_file, sep = "\t", header = TRUE, fill = TRUE)
        n_idx2 <- as.integer(str_remove(x2[, 1], "Node"))
        ord2 <- order(n_idx2, x2$Site)
        x2_ord <- x2[ord2, , drop = FALSE]
        pG2_mat <- matrix(round(as.numeric(x2_ord$p_G), 4), nrow = num_nodes, ncol = total_pos, byrow = TRUE)
        node_msa2_pG <- pG2_mat[nodes_raxml, , drop = FALSE]
      }

      # 3. Read _BASE.state (20-AA ancestral probabilities)
      if (file.exists(state_base_file)) {
        xb <- read.table(file = state_base_file, sep = "\t", header = TRUE, fill = TRUE)
        n_idxb <- as.integer(str_remove(xb[, 1], "Node"))
        ordb <- order(n_idxb, xb$Site)
        xb_ord <- xb[ordb, , drop = FALSE]
        aa_cols <- gsub("p_", "", colnames(xb_ord)[4:ncol(xb_ord)], fixed = TRUE)
        p_mat <- data.matrix(xb_ord[, 4:ncol(xb_ord), drop = FALSE])

        # Vectorized top-1 and top-2 extraction across all (num_nodes * total_pos) rows
        max1_idx <- max.col(p_mat, ties.method = "first")
        p1_vals <- round(p_mat[cbind(seq_len(nrow(p_mat)), max1_idx)], 3)
        p_mat_copy <- p_mat
        p_mat_copy[cbind(seq_len(nrow(p_mat_copy)), max1_idx)] <- -1
        max2_idx <- max.col(p_mat_copy, ties.method = "first")
        p2_vals <- round(p_mat_copy[cbind(seq_len(nrow(p_mat_copy)), max2_idx)], 2)
        top2_str <- ifelse(p2_vals >= 0.01, paste0(aa_cols[max2_idx], ":", p2_vals), "")

        stb_mat <- matrix(as.character(xb_ord$State), nrow = num_nodes, ncol = total_pos, byrow = TRUE)
        p1b_mat <- matrix(p1_vals, nrow = num_nodes, ncol = total_pos, byrow = TRUE)
        t2b_mat <- matrix(top2_str, nrow = num_nodes, ncol = total_pos, byrow = TRUE)

        node_base_state <- stb_mat[nodes_raxml, , drop = FALSE]
        node_base_p1 <- p1b_mat[nodes_raxml, , drop = FALSE]
        node_base_top2 <- t2b_mat[nodes_raxml, , drop = FALSE]
      }
    }

    pos_total_change <- colSums(mat_num)
    pos_max_change <- apply(mat_num, 2, max)
    pos_active_branches <- apply(mat_num >= 0.1, 2, sum)
    pos_gap_X_branches <- apply(aa_raw == "X-", 2, sum)
    pos_gap_dd_branches <- apply(aa_raw == "--", 2, sum)
    pos_ac_branches <- apply(aa_raw != "--" & aa_raw != "X-" & mat_num >= 0.1, 2, sum)
    pos_singletons <- apply(is_singleton_mat, 2, sum)

    res$n_branches <- n_br
    res$total_pos <- total_pos
    res$root_node_label <- root_node_label
    res$root_mid_label <- root_mid_label
    res$mean_d_root <- round(mean_d_root, 4)
    res$general_mean_change <- round(general_mean, 6)
    res$pos_total_change <- round(as.numeric(pos_total_change), 4)
    res$pos_max_change <- round(as.numeric(pos_max_change), 4)
    res$pos_active_branches <- as.integer(pos_active_branches)
    res$pos_gap_X_branches <- as.integer(pos_gap_X_branches)
    res$pos_gap_dd_branches <- as.integer(pos_gap_dd_branches)
    res$pos_ac_branches <- as.integer(pos_ac_branches)
    res$pos_singletons <- as.integer(pos_singletons)

    gap_aff_by_pos <- vector("list", total_pos)
    for (p_idx in seq_len(total_pos)) {
      w_idx <- which(aa_raw[, p_idx] == "X-")
      if (length(w_idx) > 0) {
        gap_aff_by_pos[[p_idx]] <- setdiff(unlist(strsplit(aff_br_raw[w_idx, p_idx], "-")), "0")
      } else {
        gap_aff_by_pos[[p_idx]] <- character(0)
      }
    }

    br_rds <- file.path(phace_dir, "sim_branch_cache.rds")
    saveRDS(list(
      version = 3L,
      mat_num = mat_num,
      aa_change = aa_raw,
      aff_branch_num = matrix(as.integer(aff_num_raw), nrow = n_br, ncol = total_pos),
      gap_aff_by_pos = gap_aff_by_pos,
      branch_len = as.numeric(info_raw[, 1]),
      branch_id = branch_id_vec,
      parent_id = parent_id_vec,
      branch_d_root = branch_d_root,
      branch_w_tol = branch_w_tol,
      weight_branch_base = as.numeric(weight_branch_base),
      is_singleton_mat = is_singleton_mat,
      cons_vec = cons_vec,
      root_node_label = root_node_label,
      root_mid_label = root_mid_label,
      mean_d_root = mean_d_root,
      leaf_ids = leaf_ids,
      leaf_d_root = leaf_d_root,
      leaf_w_tol = leaf_w_tol,
      msa_org_ordered = msa_org_ordered,
      msa1_ordered = msa1_ordered,
      node_ids = node_ids,
      node_d_root = node_d_root,
      node_w_tol = node_w_tol,
      node_base_state = node_base_state,
      node_base_p1 = node_base_p1,
      node_base_top2 = node_base_top2,
      node_msa1_state = node_msa1_state,
      node_msa1_pC = node_msa1_pC,
      node_msa2_pG = node_msa2_pG
    ), file = br_rds, compress = FALSE)
  }

  writeLines(toJSON(res, auto_unbox = TRUE, digits = 6), out_json)

} else if (mode == "pair_detail") {
  phace_dir <- args[2]
  acc <- args[3]
  i1 <- as.integer(args[4])
  i2 <- as.integer(args[5])

  br_rds <- file.path(phace_dir, "sim_branch_cache.rds")
  cache <- readRDS(br_rds)
  mat_num <- cache$mat_num
  aa_change <- cache$aa_change
  aff_num <- cache$aff_branch_num
  w_base <- cache$weight_branch_base
  sing_mat <- cache$is_singleton_mat
  cons_vec <- cache$cons_vec
  n_br <- nrow(mat_num)

  p1_raw <- mat_num[, i1]
  p2_raw <- mat_num[, i2]
  p1 <- p1_raw
  p2 <- p2_raw

  # 1. Gap incompatibility weight_inc1
  if (!is.null(cache$gap_aff_by_pos)) {
    br1 <- cache$gap_aff_by_pos[[i1]]
    br2 <- cache$gap_aff_by_pos[[i2]]
  } else {
    aff_br <- cache$aff_branches
    w1 <- which(aa_change[, i1] == "X-")
    br1 <- if (length(w1) > 0) setdiff(unlist(strsplit(aff_br[w1, i1], "-")), "0") else character(0)
    w2 <- which(aa_change[, i2] == "X-")
    br2 <- if (length(w2) > 0) setdiff(unlist(strsplit(aff_br[w2, i2], "-")), "0") else character(0)
  }
  ww <- length(unique(c(br1, br2)))
  com_ww <- length(intersect(br1, br2))
  weight_inc1 <- max(1 - (ww - com_ww) / n_br, 0)

  # 2. Singleton zeroing (exact PHACE.R lines 148-166)
  dif_tot <- p1 - p2
  loc1 <- which(dif_tot >= 0.5)
  loc2 <- which(dif_tot <= -0.5)
  z1 <- if (length(loc1) > 0) loc1[sing_mat[loc1, i1]] else integer(0)
  z2 <- if (length(loc2) > 0) loc2[sing_mat[loc2, i2]] else integer(0)
  if (length(z1) > 0) { p1[z1] <- 0; p2[z1] <- 0 }
  if (length(z2) > 0) { p1[z2] <- 0; p2[z2] <- 0 }

  # 3. Incompatible gap zeroing (exact PHACE.R lines 168-175)
  gap_X1 <- (aa_change[, i1] == "X-")
  gap_dd1 <- (aa_change[, i1] == "--")
  gap_X2 <- (aa_change[, i2] == "X-")
  gap_dd2 <- (aa_change[, i2] == "--")

  inc_gap1 <- which(gap_X1 & !gap_dd2 & !gap_X2)
  inc_gap2 <- which(gap_X2 & !gap_dd1 & !gap_X1)
  if (length(inc_gap1) > 0) p1[inc_gap1] <- 0
  if (length(inc_gap2) > 0) p2[inc_gap2] <- 0

  # Track exact zeroing reason per branch (0=none, 1=singleton_pos1, 2=singleton_pos2, 3=inc_gap_pos1, 4=inc_gap_pos2)
  z_flag <- integer(n_br)
  if (length(z1) > 0) z_flag[z1] <- 1L
  if (length(z2) > 0) z_flag[z2] <- 2L
  if (length(inc_gap1) > 0) z_flag[inc_gap1] <- 3L
  if (length(inc_gap2) > 0) z_flag[inc_gap2] <- 4L

  # 4. Branch weights & WCCC (exact PHACE.R lines 177-187)
  df <- abs(p1 - p2)
  w_branch <- w_base
  w_branch[df >= 0.5] <- 1
  cc <- pmax(p1, p2)
  cc[cc == 0] <- 1
  W <- sqrt(w_branch * cc)

  mean_p1 <- weighted.mean(p1, W)
  mean_p2 <- weighted.mean(p2, W)
  cov_terms <- W * (p1 - mean_p1) * (p2 - mean_p2)
  cov_w <- sum(cov_terms)
  var_p1 <- sum(W * (p1 - mean_p1)^2)
  var_p2 <- sum(W * (p2 - mean_p2)^2)
  denom <- var_p1 + var_p2 + (mean_p1 - mean_p2)^2
  raw_wccc <- if (denom > 0) (2 * cov_w / denom) else 0
  active_gate <- (min(cons_vec[i1], cons_vec[i2]) > 1 && sum(p1) >= 1 && sum(p2) >= 1 && max(p1) >= 0.5 && max(p2) >= 0.5)
  final_score <- if (active_gate) (raw_wccc * weight_inc1) else -1

  active_idx <- which(pmax(p1_raw, p2_raw) >= 0.05)
  if (length(active_idx) > 250) {
    ord <- order(pmax(p1_raw[active_idx], p2_raw[active_idx]), decreasing = TRUE)
    active_idx <- active_idx[ord[1:250]]
  }

  parent_vec <- if (!is.null(cache$parent_id)) cache$parent_id else rep("", n_br)
  branches_df <- data.frame(
    branch_idx = active_idx,
    branch_id = cache$branch_id[active_idx],
    parent_id = parent_vec[active_idx],
    branch_len = round(cache$branch_len[active_idx], 5),
    c1_raw = round(p1_raw[active_idx], 4),
    c2_raw = round(p2_raw[active_idx], 4),
    c1_eff = round(p1[active_idx], 4),
    c2_eff = round(p2[active_idx], 4),
    aa1 = aa_change[active_idx, i1],
    aa2 = aa_change[active_idx, i2],
    aff1 = as.integer(aff_num[active_idx, i1]),
    aff2 = as.integer(aff_num[active_idx, i2]),
    z_flag = z_flag[active_idx],
    weight = round(W[active_idx], 4),
    cov_contrib = round(cov_terms[active_idx], 4)
  )

  # Build full-tree residue-level resolution payload (compact parallel arrays)
  tree_res <- list(available = FALSE)
  if (!is.null(cache$version) && cache$version >= 2L) {
    tree_res <- list(
      available = TRUE,
      root_label = cache$root_node_label,
      root_mid_label = cache$root_mid_label,
      mean_d_root = round(cache$mean_d_root, 4),
      branches = list(
        id = cache$branch_id,
        parent = cache$parent_id,
        len = round(cache$branch_len, 5),
        d_root = cache$branch_d_root,
        w_tol = cache$branch_w_tol,
        w_base = round(w_base, 3),
        c1_raw = round(p1_raw, 3),
        c2_raw = round(p2_raw, 3),
        c1_eff = round(p1, 3),
        c2_eff = round(p2, 3),
        aa1 = as.character(aa_change[, i1]),
        aa2 = as.character(aa_change[, i2]),
        aff1 = as.integer(aff_num[, i1]),
        aff2 = as.integer(aff_num[, i2]),
        sing1 = as.integer(sing_mat[, i1]),
        sing2 = as.integer(sing_mat[, i2]),
        z_flag = z_flag,
        W = round(W, 3),
        cov = round(cov_terms, 4)
      ),
      nodes = list(
        id = cache$node_ids,
        d_root = cache$node_d_root,
        w_tol = cache$node_w_tol,
        b1_aa = if (!is.null(cache$node_base_state)) as.character(cache$node_base_state[, i1]) else character(0),
        b1_p = if (!is.null(cache$node_base_p1)) as.numeric(cache$node_base_p1[, i1]) else numeric(0),
        b1_2 = if (!is.null(cache$node_base_top2)) as.character(cache$node_base_top2[, i1]) else character(0),
        m1_s1 = if (!is.null(cache$node_msa1_state)) as.character(cache$node_msa1_state[, i1]) else character(0),
        m1_pC1 = if (!is.null(cache$node_msa1_pC)) as.numeric(cache$node_msa1_pC[, i1]) else numeric(0),
        m2_pG1 = if (!is.null(cache$node_msa2_pG)) as.numeric(cache$node_msa2_pG[, i1]) else numeric(0),
        b2_aa = if (!is.null(cache$node_base_state)) as.character(cache$node_base_state[, i2]) else character(0),
        b2_p = if (!is.null(cache$node_base_p1)) as.numeric(cache$node_base_p1[, i2]) else numeric(0),
        b2_2 = if (!is.null(cache$node_base_top2)) as.character(cache$node_base_top2[, i2]) else character(0),
        m1_s2 = if (!is.null(cache$node_msa1_state)) as.character(cache$node_msa1_state[, i2]) else character(0),
        m1_pC2 = if (!is.null(cache$node_msa1_pC)) as.numeric(cache$node_msa1_pC[, i2]) else numeric(0),
        m2_pG2 = if (!is.null(cache$node_msa2_pG)) as.numeric(cache$node_msa2_pG[, i2]) else numeric(0)
      ),
      leaves = list(
        id = cache$leaf_ids,
        d_root = cache$leaf_d_root,
        w_tol = cache$leaf_w_tol,
        aa1 = if (!is.null(cache$msa_org_ordered)) as.character(cache$msa_org_ordered[, i1]) else character(0),
        m1_1 = if (!is.null(cache$msa1_ordered)) as.character(cache$msa1_ordered[, i1]) else character(0),
        aa2 = if (!is.null(cache$msa_org_ordered)) as.character(cache$msa_org_ordered[, i2]) else character(0),
        m1_2 = if (!is.null(cache$msa1_ordered)) as.character(cache$msa1_ordered[, i2]) else character(0)
      )
    )
  }

  out <- list(
    pos1 = i1,
    pos2 = i2,
    n_branches = n_br,
    sum_c1 = round(sum(p1), 3),
    sum_c2 = round(sum(p2), 3),
    max_c1 = round(max(p1), 3),
    max_c2 = round(max(p2), 3),
    cochange_branches = sum(p1 >= 0.2 & p2 >= 0.2),
    singleton_zeroed_1 = length(z1),
    singleton_zeroed_2 = length(z2),
    gap_zeroed_1 = length(inc_gap1),
    gap_zeroed_2 = length(inc_gap2),
    weight_inc_gap = round(weight_inc1, 4),
    weighted_mean_1 = round(mean_p1, 5),
    weighted_mean_2 = round(mean_p2, 5),
    weighted_cov = round(cov_w, 4),
    weighted_var_1 = round(var_p1, 4),
    weighted_var_2 = round(var_p2, 4),
    raw_wccc = round(raw_wccc, 4),
    active_gate = active_gate,
    exact_phace_score = round(final_score, 5),
    active_branches = branches_df,
    tree_resolution = tree_res
  )
  cat(toJSON(out, auto_unbox = TRUE, digits = 5))

} else if (mode == "structure") {
  dist_rdata <- args[2]
  out_json <- args[3]
  load(dist_rdata)

  colnames(dist)[1:3] <- c("pos1", "pos2", "distance")
  dist$pos1 <- as.integer(dist$pos1)
  dist$pos2 <- as.integer(dist$pos2)
  dist$distance <- round(as.numeric(dist$distance), 4)

  consec <- dist[abs(dist$pos2 - dist$pos1) == 1, , drop = FALSE]
  pairs_ge6 <- dist[abs(dist$pos2 - dist$pos1) >= 6 & !is.na(dist$distance), , drop = FALSE]

  map_list <- list()
  if (exists("mapping")) {
    # Enrich mapping with 3D (x, y, z) coordinates for CA and CB from the PDB file
    struct_dir <- dirname(dist_rdata)
    pdb_file <- NULL
    if (exists("metadata") && !is.null(metadata$pdb_file) && file.exists(metadata$pdb_file)) {
      pdb_file <- metadata$pdb_file
    } else {
      bname <- basename(dist_rdata)
      pdb_prefix <- sub("_Dist_.*\\.RData$", "", bname)
      cand_pdb <- file.path(struct_dir, paste0(pdb_prefix, ".pdb"))
      if (file.exists(cand_pdb)) pdb_file <- cand_pdb
    }

    n_map <- nrow(mapping)
    mapping$ca_x <- rep(NA_real_, n_map)
    mapping$ca_y <- rep(NA_real_, n_map)
    mapping$ca_z <- rep(NA_real_, n_map)
    mapping$cb_x <- rep(NA_real_, n_map)
    mapping$cb_y <- rep(NA_real_, n_map)
    mapping$cb_z <- rep(NA_real_, n_map)
    mapping$bfactor <- rep(NA_real_, n_map)

    if (!is.null(pdb_file) && file.exists(pdb_file)) {
      tryCatch({
        pdb <- bio3d::read.pdb(pdb_file, rm.alt = TRUE, ATOM.only = TRUE, verbose = FALSE)
        atoms <- pdb$atom
        if (!"insert" %in% colnames(atoms)) atoms$insert <- ""
        atoms$chain[is.na(atoms$chain)] <- ""
        atoms$insert[is.na(atoms$insert)] <- ""
        atoms$resno <- as.character(atoms$resno)

        for (r_i in which(mapping$mapped)) {
          ch <- as.character(mapping$pdb_chain[r_i])
          rn <- as.character(mapping$pdb_resno[r_i])
          ins <- if (is.na(mapping$pdb_insertion_code[r_i])) "" else as.character(mapping$pdb_insertion_code[r_i])
          at_target <- if (is.na(mapping$atom_name[r_i])) "CB" else as.character(mapping$atom_name[r_i])

          res_mask <- (atoms$chain == ch & atoms$resno == rn & atoms$insert == ins)
          ca_idx <- which(res_mask & atoms$elety == "CA")
          cb_idx <- which(res_mask & atoms$elety == at_target)
          if (length(cb_idx) == 0L) cb_idx <- ca_idx

          if (length(ca_idx) > 0L) {
            i_ca <- ca_idx[[1]]
            mapping$ca_x[r_i] <- round(as.numeric(atoms$x[i_ca]), 3)
            mapping$ca_y[r_i] <- round(as.numeric(atoms$y[i_ca]), 3)
            mapping$ca_z[r_i] <- round(as.numeric(atoms$z[i_ca]), 3)
            if ("b" %in% colnames(atoms)) {
              mapping$bfactor[r_i] <- round(as.numeric(atoms$b[i_ca]), 2)
            }
          }
          if (length(cb_idx) > 0L) {
            i_cb <- cb_idx[[1]]
            mapping$cb_x[r_i] <- round(as.numeric(atoms$x[i_cb]), 3)
            mapping$cb_y[r_i] <- round(as.numeric(atoms$y[i_cb]), 3)
            mapping$cb_z[r_i] <- round(as.numeric(atoms$z[i_cb]), 3)
          }
        }
      }, error = function(e) {})
    }
    map_list <- mapping
  }

  out <- list(
    cache_version = 2L,
    consecutive = consec,
    pairs_ge6 = pairs_ge6,
    mapping = map_list
  )
  writeLines(toJSON(out, auto_unbox = TRUE, digits = 4), out_json)
}
