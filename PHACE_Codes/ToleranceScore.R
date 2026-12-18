#!/usr/bin/env Rscript
library(ape)
library(tidytree)
library(stringr)
library(dplyr)
library(bio3d)
library(Peptides)
library(parallel)

args <- commandArgs(trailingOnly = TRUE)

aa_to_num <- function(aa) {
  amino_acids <- c("G","A","L","M","F","W","K","Q","E","S","P","V","I","C","Y","H","R","N","D","T")
  aa <- toupper(aa)
  res <- match(aa, amino_acids)
  res[is.na(res)] <- 21
  return(res)
}

num_to_aa <- function(num) {
  amino_acids <- c("G","A","L","M","F","W","K","Q","E","S","P","V","I","C","Y","H","R","N","D","T")
  aa <- ifelse(num == 21, "X", amino_acids[num])
  return(aa)
}

id <- args[1]
file_fasta <- args[2]
file_nwk <- args[3]
file_rst <- args[4]
n_cores <- if (length(args) >= 5) as.numeric(args[5]) else as.numeric(Sys.getenv("PHACE_THREADS", unset = parallel::detectCores()))
if (is.na(n_cores) || n_cores < 1) n_cores <- parallel::detectCores()

if (!all(file.exists(file_fasta, file_nwk, file_rst))) {
  stop("One or more input files do not exist. Check your paths.")
}

output_name <- id

# Read tree file, NWK
tr_org <- read.tree(file_nwk)
tree_info <- as.data.frame(as_tibble(tr_org))

# Read state file
x <- read.table(file = file_rst, sep = "\t", header = TRUE, fill = TRUE)
x[, 1] <- as.numeric(str_remove(x[, 1], "Node"))
colnames(x)[4:ncol(x)] <- gsub("p_", replacement = "", x = colnames(x)[4:ncol(x)], fixed = TRUE)

# Read fasta file, MSA
fasta <- read.fasta(file = file_fasta)
msa <- fasta$ali

if (all(is.na(tree_info$label)) || length(tree_info$label) == 0) {
  stop("tree_info$label is empty. Check that your .nwk file includes node labels (Node1, Node2, etc.).")
}
expected_cols <- 23
if (ncol(x) != expected_cols) {
  stop("Unexpected number of columns in ASR file. Expected ", expected_cols, " but got ", ncol(x))
}
if (nrow(msa) != length(tr_org$tip.label)) {
  stop("MSA and tree tip label counts do not match.")
}

names_all <- tr_org[["tip.label"]]
msa <- msa[names_all, ]
num_leaves <- length(names_all)
num_nodes <- tr_org[["Nnode"]]

nodes_raxml <- as.numeric(gsub(pattern = "Node", replacement = "", x = tree_info[num_leaves + 1:num_nodes, "label"]))
names(nodes_raxml) <- tree_info[num_leaves + 1:num_nodes, "node"]

total_pos <- max(x$Site)
positions <- 1:total_pos

# Precompute phylogenetic distances and weights ONCE instead of repeating per position
dd_node <- dist.nodes(tr_org)
if (num_nodes > 1) {
  internal_indices <- (num_leaves + 1):(num_leaves + num_nodes)
  internal_leaf_dists <- dd_node[internal_indices, 1:num_leaves, drop = FALSE]
  root_mid <- internal_indices[which.min(apply(internal_leaf_dists, 1, max))]
} else {
  root_mid <- num_leaves + 1
}

d_n <- dd_node[root_mid, ]
param <- mean(d_n)
weights <- exp(-d_n^2 / param^2)
weight_leaf <- weights[1:num_leaves]
weight_node <- weights[(num_leaves + 1):length(weights)]

chosen_leaves_parent_idx <- tree_info[1:num_leaves, "parent"] - num_leaves
chosen_nodes2 <- as.matrix(tree_info[(num_leaves + 2):(num_leaves + num_nodes), c("parent", "node")])
cn1_idx <- chosen_nodes2[, 1] - num_leaves
cn2_idx <- chosen_nodes2[, 2] - num_leaves
root_node_mid <- root_mid - num_leaves

probs_order <- aa_to_num(colnames(x)[4:ncol(x)])
probs_all <- data.matrix(x[, 4:ncol(x)])
node_info_all <- as.numeric(x[, 1])

compute_tol_ps <- function(ps) {
  rows_for_ps <- ps + total_pos * (0:(num_nodes - 1))
  ix <- order(node_info_all[rows_for_ps])
  probs_not_ordered <- probs_all[rows_for_ps[ix], , drop = FALSE]
  matrix_prob <- matrix(0, num_nodes, 20)
  matrix_prob[, probs_order] <- probs_not_ordered
  matrix_prob <- matrix_prob[nodes_raxml, , drop = FALSE]
  matrix_prob[matrix_prob < 0.01] <- 0

  position_num <- aa_to_num(msa[, ps])
  prob_leaves <- matrix(0, num_leaves, 20)
  valid_lf <- which(position_num <= 20)
  prob_leaves[cbind(valid_lf, position_num[valid_lf])] <- 1
  gaps <- which(position_num == 21)

  if (num_nodes == 1) {
    diff_leaves <- prob_leaves - do.call(rbind, replicate(num_leaves, matrix_prob, simplify = FALSE))
    score <- as.numeric(matrix_prob)
  } else {
    diff_leaves <- prob_leaves - matrix_prob[chosen_leaves_parent_idx, , drop = FALSE]
    diff_nodes <- matrix_prob[cn1_idx, , drop = FALSE] - matrix_prob[cn2_idx, , drop = FALSE]
    diff_nodes[diff_nodes < 0] <- 0
    w_nodes <- weight_node[cn1_idx]
    score <- colSums(diff_nodes * w_nodes) + matrix_prob[root_node_mid, ]
  }

  if (length(gaps) > 0) {
    diff_leaves[gaps, ] <- 0
  }
  diff_leaves[diff_leaves < 0] <- 0
  score <- score + colSums(diff_leaves * weight_leaf)
  score / (num_nodes + num_leaves)
}

res_scores <- mclapply(positions, compute_tol_ps, mc.cores = n_cores)
scores <- do.call(rbind, res_scores)

tolerance_scores <- cbind(positions, scores)
colnames(tolerance_scores) <- c("Pos/AA", num_to_aa(1:20))

write.csv(tolerance_scores, quote = FALSE, row.names = FALSE, paste0("ToleranceScores/", output_name, ".csv"))
