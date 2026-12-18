library(ape)
library(Biostrings)
library(tidytree)
library(stringr)
library(dplyr)
library(bio3d)
library(mltools)
library(parallel)
library("irr")

args <- commandArgs(trailingOnly = TRUE)
id <- args[1]
n_cores <- if (length(args) >= 2) as.numeric(args[2]) else as.numeric(Sys.getenv("PHACE_THREADS", unset = parallel::detectCores()))
if (is.na(n_cores) || n_cores < 1) n_cores <- parallel::detectCores()

cat(sprintf("[%s] Initializing optimized multi-core PHACE calculation using %d CPU cores...\n", id, n_cores))

aa_to_num <- function(aa) {
  amino_acids <- c("G", "A", "L", "M", "F", "W", "K", "Q", "E", "S", "P", "V", "I", "C", "Y", "H", "R", "N", "D", "T")
  num <- sapply(aa, function(a){ifelse(sum(amino_acids %in% a) == 1, as.numeric(which(amino_acids %in% a)), 21)})
  return(num)
}

num_to_aa <- function(num) {
  amino_acids <- c("G", "A", "L", "M", "F", "W", "K", "Q", "E", "S", "P", "V", "I", "C", "Y", "H", "R", "N", "D", "T")
  aa <- ifelse(num == 21, 21, amino_acids[num])
  return(aa)
}

wccc <- function(Y, X, W) {
  cov_w <- sum(W * (Y - weighted.mean(Y, W)) * (X - weighted.mean(X, W)))
  sd_Y_w <- sqrt(sum(W * (Y - weighted.mean(Y, W))^2))
  sd_X_w <- sqrt(sum(W * (X - weighted.mean(X, W))^2))
  wcc <- 2 * cov_w / (sd_Y_w^2 + sd_X_w^2 + (weighted.mean(Y, W) - weighted.mean(X, W))^2)
  return(wcc)
}

file_fasta <- sprintf("%s_MSA1.fasta", id)
file_fasta_org <- sprintf("%s_MaskedMSA.fasta", id)
file_nwk <- sprintf("%s_MSA1.treefile", id)

tr_org <- read.tree(file_nwk)
tree_info <- as.data.frame(as_tibble(tr_org))

# Read fasta file, MSA
fasta <- read.fasta(file = file_fasta)
msa <- fasta$ali

fasta_org <- read.fasta(file = file_fasta_org)
msa_org <- fasta_org$ali

# Align tip order
names_all <- tr_org[["tip.label"]]
msa <- msa[names_all, ]

total_pos <- length(msa[1, ])
num_branch <- length(tree_info$branch.length) - 1

load(sprintf("%s_TotalChange.RData", id))
mat_total_change <- mat_of_changes$total_change
mat_aa_change <- mat_of_changes$aa_change
mat_aff_branch_num <- mat_of_changes$aff_branch_num
mat_aff_branches <- mat_of_changes$aff_branches
mat_info <- mat_of_changes$info

mat_num <- matrix(as.numeric(mat_total_change), nrow = nrow(mat_total_change), ncol = ncol(mat_total_change))
row_means <- rowMeans(mat_num)
general_mean <- mean(mat_num)
row_means[which(row_means < general_mean)] <- general_mean
row_means <- row_means / general_mean
weight_branch_base <- 1 / row_means

# ------------------------------------------------------------------------------
# Precompute static per-position structures to avoid billions of redundant ops
# ------------------------------------------------------------------------------
t_pre0 <- Sys.time()
cons_vec <- apply(msa_org, 2, function(col) length(unique(col)))
br_list <- vector("list", total_pos)
is_singleton_mat <- matrix(FALSE, nrow = nrow(mat_total_change), ncol = total_pos)
rn_msa_org <- rownames(msa_org)

for (p in 1:total_pos) {
  w <- which(mat_aa_change[, p] == "X-")
  if (length(w) > 0) {
    br_list[[p]] <- setdiff(unlist(strsplit(mat_aff_branches[w, p], "-")), "0")
  } else {
    br_list[[p]] <- character(0)
  }

  eff_1_idx <- which(as.numeric(mat_aff_branch_num[, p]) == 1)
  if (length(eff_1_idx) > 0) {
    for (b in eff_1_idx) {
      aff_br <- setdiff(unlist(strsplit(mat_aff_branches[b, p], "-")), "0")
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

is_gap_X <- (mat_aa_change == "X-")
is_gap_dashdash <- (mat_aa_change == "--")

t_pre1 <- Sys.time()
total_pairs <- as.numeric(total_pos) * (total_pos - 1) / 2
cat(sprintf("[%s] Setup completed in %.2fs. Evaluating %d positions (%d pairs) across %d cores...\n",
            id, as.numeric(difftime(t_pre1, t_pre0, units = "secs")), total_pos, total_pairs, n_cores))

# ------------------------------------------------------------------------------
# Parallel pair evaluation across i1
# ------------------------------------------------------------------------------
compute_i1 <- function(i1) {
  n_pairs_i1 <- total_pos - i1
  res_p1 <- rep(i1, n_pairs_i1)
  res_p2 <- (i1 + 1):total_pos
  res_scores <- numeric(n_pairs_i1)

  br1 <- br_list[[i1]]
  cons1 <- cons_vec[i1]
  p1_base <- mat_num[, i1]
  sing1 <- is_singleton_mat[, i1]
  gap_X1 <- is_gap_X[, i1]
  gap_dd1 <- is_gap_dashdash[, i1]

  for (idx in 1:n_pairs_i1) {
    i2 <- res_p2[idx]
    cons2 <- cons_vec[i2]

    if (min(cons1, cons2) == 1) {
      res_scores[idx] <- -1
      next
    }

    br2 <- br_list[[i2]]
    ww <- length(unique(c(br1, br2)))
    com_ww <- length(intersect(br1, br2))
    weight_inc1 <- max(1 - (ww - com_ww) / num_branch, 0)

    p1 <- p1_base
    p2 <- mat_num[, i2]

    dif_tot <- p1 - p2
    loc1 <- which(dif_tot >= 0.5)
    loc2 <- which(dif_tot <= -0.5)

    if (length(loc1) > 0) {
      z1 <- loc1[sing1[loc1]]
      if (length(z1) > 0) {
        p1[z1] <- 0
        p2[z1] <- 0
      }
    }

    if (length(loc2) > 0) {
      z2 <- loc2[is_singleton_mat[loc2, i2]]
      if (length(z2) > 0) {
        p1[z2] <- 0
        p2[z2] <- 0
      }
    }

    gap_X2 <- is_gap_X[, i2]
    gap_dd2 <- is_gap_dashdash[, i2]

    inc_gap1 <- which(gap_X1 & !gap_dd2 & !gap_X2)
    inc_gap2 <- which(gap_X2 & !gap_dd1 & !gap_X1)

    if (length(inc_gap1) > 0) p1[inc_gap1] <- 0
    if (length(inc_gap2) > 0) p2[inc_gap2] <- 0

    if (sum(p1) >= 1 && sum(p2) >= 1 && max(p1) >= 0.5 && max(p2) >= 0.5) {
      df <- abs(p1 - p2)
      w_branch <- weight_branch_base
      w_branch[df >= 0.5] <- 1
      cc <- pmax(p1, p2)
      cc[cc == 0] <- 1
      w_branch2 <- sqrt(w_branch * cc)
      res_scores[idx] <- wccc(p1, p2, w_branch2) * weight_inc1
    } else {
      res_scores[idx] <- -1
    }
  }

  if (i1 %% 100 == 0 || i1 == (total_pos - 1)) {
    cat(sprintf("[%s] Position %d / %d completed\n", id, i1, total_pos - 1))
  }

  list(Pos1 = res_p1, Pos2 = res_p2, PHACE_Score = res_scores)
}

t_loop0 <- Sys.time()
res_list <- mclapply(1:(total_pos - 1), compute_i1, mc.cores = n_cores)
t_loop1 <- Sys.time()

cat(sprintf("[%s] All pairs computed in %.2fs. Assembling final table...\n",
            id, as.numeric(difftime(t_loop1, t_loop0, units = "secs"))))

mat <- data.frame(
  Pos1 = unlist(lapply(res_list, function(x) x$Pos1)),
  Pos2 = unlist(lapply(res_list, function(x) x$Pos2)),
  PHACE_Score = unlist(lapply(res_list, function(x) x$PHACE_Score))
)

save(mat, file = sprintf("%s_PHACE.RData", id))
cat(sprintf("[%s] Successfully saved %s_PHACE.RData (%d rows).\n", id, id, nrow(mat)))
