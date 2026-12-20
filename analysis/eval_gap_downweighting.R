#!/usr/bin/env Rscript
# Evaluates original PHACE (full gap contribution) vs gap-downweighted PHACE
# where X- gap transitions are zeroed when computing the substitution-only score
# and positive scores are capped at 1.5x the substitution-only score.

suppressPackageStartupMessages({
  library(parallel)
  library(stats)
})

wccc_vec <- function(p1, p2, w) {
  sw <- sum(w)
  if (sw <= 0) return(0)
  wn <- w / sw
  m1 <- sum(wn * p1); m2 <- sum(wn * p2)
  d1 <- p1 - m1; d2 <- p2 - m2
  denom <- sum(wn * d1 * d1) + sum(wn * d2 * d2) + (m1 - m2)^2
  if (denom <= 0) return(0)
  (2 * sum(wn * d1 * d2)) / denom
}

calc_auroc <- function(y, s) {
  n1 <- sum(y == 1)
  n0 <- sum(y == 0)
  if (n1 == 0 || n0 == 0) return(NA_real_)
  r <- rank(s, ties.method = "average")
  (sum(r[y == 1]) - n1 * (n1 + 1) / 2) / (as.numeric(n1) * as.numeric(n0))
}

calc_aupr <- function(y, s) {
  n1 <- sum(y == 1)
  if (n1 == 0) return(NA_real_)
  ord <- order(-s)
  yo <- y[ord]
  tp <- cumsum(yo == 1)
  prec <- tp / seq_along(yo)
  sum(prec[yo == 1]) / n1
}

args <- commandArgs(trailingOnly = TRUE)
ckpt_root <- if (length(args) >= 1) args[1] else "Data/checkpoints"
pairs_root <- if (length(args) >= 2) args[2] else "Data/pairs"
out_csv <- if (length(args) >= 3) args[3] else "results/gap_downweighting_metrics.csv"

proteins <- sort(basename(dirname(dirname(dirname(dirname(
  Sys.glob(file.path(ckpt_root, "*", "sim_runs", "neff_cluster_cap", "phace", "sim_branch_cache.rds"))
))))))
if (length(proteins) == 0) {
  stop("No sim_branch_cache.rds files found under ", ckpt_root)
}
n_cores <- min(6L, parallel::detectCores())

res <- vector("list", length(proteins))
names(res) <- proteins

for (prot in proteins) {
  sim <- readRDS(file.path(ckpt_root, prot, "sim_runs", "neff_cluster_cap", "phace", "sim_branch_cache.rds"))
  pairs <- read.csv(file.path(pairs_root, sprintf("%s_pairs.csv", prot)), stringsAsFactors = FALSE)
  L <- ncol(sim$mat_num)

  mat_aa <- sim$mat_num
  mat_aa[sim$aa_change == "X-"] <- 0
  is_sing <- sim$is_singleton_mat
  w_base <- sim$weight_branch_base

  pos_idx <- which(pairs$phace_score > 0)
  nc <- length(pos_idx)
  s_aa_pos <- numeric(nc)
  if (nc > 0) {
    chunks <- split(pos_idx, cut(seq_len(nc), breaks = min(n_cores, nc), labels = FALSE))
    out_l <- mclapply(chunks, function(idxs) {
      out <- numeric(length(idxs))
      for (m in seq_along(idxs)) {
        k <- idxs[m]
        i <- pairs$pos1[k]; j <- pairs$pos2[k]
        p1 <- mat_aa[, i]; p2 <- mat_aa[, j]
        dif <- p1 - p2
        l1 <- which(dif >= 0.5)
        if (length(l1) > 0) { z1 <- l1[is_sing[l1, i]]; if (length(z1) > 0) { p1[z1] <- 0; p2[z1] <- 0 } }
        l2 <- which(dif <= -0.5)
        if (length(l2) > 0) { z2 <- l2[is_sing[l2, j]]; if (length(z2) > 0) { p1[z2] <- 0; p2[z2] <- 0 } }
        if (sum(p1) >= 1 && sum(p2) >= 1 && max(p1) >= 0.5 && max(p2) >= 0.5) {
          df <- abs(p1 - p2)
          wb <- w_base; wb[df >= 0.5] <- 1
          cc <- pmax(p1, p2); cc[cc == 0] <- 1
          out[m] <- wccc_vec(p1, p2, sqrt(wb * cc))
        }
      }
      out
    }, mc.cores = n_cores)
    s_aa_pos <- unlist(out_l, use.names = FALSE)
  }

  s_full <- pairs$phace_score
  s_mid <- ifelse(s_full <= 0, s_full, 0)
  s_mid[pos_idx] <- ifelse(s_aa_pos > 0, pmin(s_full[pos_idx], 1.5 * s_aa_pos), 0)

  bin_mask <- !is.na(pairs$contact_label)
  y_bin <- pairs$contact_label[bin_mask]
  neg_dist <- -pairs$distance_angstrom

  topL5 <- min(max(1L, floor(L / 5)), nrow(pairs))
  pL5_full <- mean(pairs$distance_angstrom[order(-s_full)][1:topL5] <= 8.0)
  pL5_mid  <- mean(pairs$distance_angstrom[order(-s_mid)][1:topL5] <= 8.0)

  row <- data.frame(
    protein_id = prot,
    L = L,
    n_pairs = nrow(pairs),
    auroc_full = calc_auroc(y_bin, s_full[bin_mask]),
    auroc_mid  = calc_auroc(y_bin, s_mid[bin_mask]),
    aupr_full  = calc_aupr(y_bin, s_full[bin_mask]),
    aupr_mid   = calc_aupr(y_bin, s_mid[bin_mask]),
    pcc_full   = cor(s_full, neg_dist, method = "pearson"),
    pcc_mid    = cor(s_mid, neg_dist, method = "pearson"),
    spear_full = cor(s_full, neg_dist, method = "spearman"),
    spear_mid  = cor(s_mid, neg_dist, method = "spearman"),
    topL5_full = pL5_full,
    topL5_mid  = pL5_mid,
    stringsAsFactors = FALSE
  )
  res[[prot]] <- row
  cat(sprintf("%-7s AUROC: %.4f->%.4f | AUPR: %.4f->%.4f | PCC: %.4f->%.4f | Spear: %.4f->%.4f | TopL5: %.3f->%.3f\n",
              prot, row$auroc_full, row$auroc_mid, row$aupr_full, row$aupr_mid,
              row$pcc_full, row$pcc_mid, row$spear_full, row$spear_mid, row$topL5_full, row$topL5_mid))
}

df_res <- do.call(rbind, res)
dir.create(dirname(out_csv), recursive = TRUE, showWarnings = FALSE)
write.csv(df_res, out_csv, row.names = FALSE)
cat(sprintf("\nSaved per-protein metrics (%d proteins) -> %s\n", nrow(df_res), out_csv))
cat(sprintf("\n=== Mean across %d proteins (paired Wilcoxon p-value) ===\n", nrow(df_res)))
for (m in c("auroc", "aupr", "pcc", "spear", "topL5")) {
  a <- df_res[[paste0(m, "_full")]]
  b <- df_res[[paste0(m, "_mid")]]
  wt <- wilcox.test(b, a, paired = TRUE)
  cat(sprintf("%-6s: full=%.4f -> mid=%.4f (diff=%+.4f, wins=%d/%d, Wilcoxon p=%.4f)\n",
              m, mean(a), mean(b), mean(b - a), sum(b > a), nrow(df_res), wt$p.value))
}
