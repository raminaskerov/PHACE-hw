library(ape)
library(Biostrings)
library(tidytree)
library(stringr)
library(dplyr)
library(bio3d)
library(parallel)

args <- commandArgs(trailingOnly = TRUE)
id <- args[1]
n_cores <- if (length(args) >= 2) as.numeric(args[2]) else as.numeric(Sys.getenv("PHACE_THREADS", unset = parallel::detectCores()))
if (is.na(n_cores) || n_cores < 1) n_cores <- parallel::detectCores()

aa_to_num <- function(aa) {
  amino_acids <- c("C", "G")
  res <- match(aa, amino_acids)
  res[is.na(res)] <- 21
  return(res)
}

num_to_aa <- function(num) {
  amino_acids <- c("C", "G")
  aa <- ifelse(num == 21, 21, amino_acids[num])
  return(aa)
}

file_fasta <- sprintf("%s_MSA2.fasta", id)
file_nwk <- sprintf("%s_MSA2.treefile", id)
file_rst <- sprintf("%s_MSA2.state", id)

tr_org <- read.tree(file_nwk)
x <- read.table(file = file_rst, sep = "\t", header = TRUE, fill = TRUE)
x[, 1] <- as.numeric(str_remove(x[, 1], "Node"))
colnames(x)[4:ncol(x)] <- gsub("p_", replacement = "", x = colnames(x)[4:ncol(x)], fixed = TRUE)
states <- x[, c(1:3)]
x <- x[, c(1:3, 5:6)]

tree_info <- as.data.frame(as_tibble(tr_org))
fasta <- read.fasta(file = file_fasta)
names_all <- tr_org[["tip.label"]]
msa <- fasta$ali[names_all, ]

print(c(id, dim(msa)))

num_leaves <- length(names_all)
num_nodes <- tr_org[["Nnode"]]
nodes_raxml <- as.numeric(gsub(pattern = "Node", replacement = "", x = tree_info[num_leaves + 1:num_nodes, "label"]))
names(nodes_raxml) <- tree_info[num_leaves + 1:num_nodes, "node"]
total_pos <- max(x$Site)

ord_states <- order(states[, 1], states[, 2])
fasta_node <- matrix(states[ord_states, 3], nrow = num_nodes, ncol = total_pos, byrow = TRUE)
fasta_node <- fasta_node[nodes_raxml, ]

num_branch <- length(tree_info$branch.length) - 1
chosen_nodes2_base <- as.matrix(tree_info[-(num_leaves + 1), c("parent", "node")])
conn_left_base <- chosen_nodes2_base[, 2]
conn_right_base <- chosen_nodes2_base[, 1]
cc <- which(tree_info$parent == tree_info$node)
root_nodee <- tree_info$parent[cc]

chosen_nodes2_full <- rbind(c(0, root_nodee), chosen_nodes2_base)
label_branch_full <- c("Node0", tree_info$label[-(num_leaves + 1)])
conn_left_full <- chosen_nodes2_full[, 2]
conn_right_full <- chosen_nodes2_full[, 1]
num_branch_full <- num_branch + 1

level_branches <- list(1L)
ii_all <- as.numeric(tree_info$node[(num_leaves + 1)])
lvl <- 2
while (any(ii_all > num_leaves)) {
  ndd <- ii_all[ii_all > num_leaves]
  b_indices <- integer(0)
  next_ii <- numeric(0)
  for (nd in ndd) {
    ii <- which(conn_right_base == nd)
    if (length(ii) > 0) {
      b_indices <- c(b_indices, ii + 1L)
      next_ii <- c(next_ii, conn_left_base[ii])
    }
  }
  level_branches[[lvl]] <- b_indices
  ii_all <- next_ii
  lvl <- lvl + 1
}

step_lc <- unlist(rev(level_branches))
parent_branch_lookup <- match(conn_right_full, conn_left_full, nomatch = 0L)
step_prev <- parent_branch_lookup[step_lc]

rr_cols <- aa_to_num(colnames(x)[4:ncol(x)])
probs_all <- data.matrix(x[, 4:ncol(x)])
node_info_all <- as.numeric(x[, 1])
lf_vec <- chosen_nodes2_full[, 1]
rg_vec <- chosen_nodes2_full[, 2]

compute_pos_msa2 <- function(ps) {
  b1 <- ps + total_pos * (0:(num_nodes - 1))
  node_sub <- node_info_all[b1]
  ix <- order(node_sub)
  probs <- probs_all[b1[ix], , drop = FALSE]
  matrix_prob <- matrix(0, num_nodes, 2)
  matrix_prob[, rr_cols] <- probs
  matrix_prob <- matrix_prob[nodes_raxml, , drop = FALSE]

  pos_col <- msa[, ps]
  position_num <- aa_to_num(pos_col)
  prob_leaves <- matrix(0, num_leaves, 2)
  valid_lf <- which(position_num <= 2)
  prob_leaves[cbind(valid_lf, position_num[valid_lf])] <- 1
  all_prob <- rbind(prob_leaves, matrix_prob)

  tab <- table(pos_col)
  faa <- names(which(tab == max(tab)))
  if (length(faa) == 2) {
    faa <- "C"
    fa <- c(1, 0)
  } else if (faa == "G") {
    fa <- c(0, 1)
  } else {
    fa <- c(1, 0)
  }

  all_aa <- c(pos_col, fasta_node[, ps])
  first_aa <- c(faa, all_aa[lf_vec[-1]])
  second_aa <- all_aa[rg_vec]

  d_mat <- rbind(
    all_prob[rg_vec[1], ] - fa,
    all_prob[rg_vec[-1], , drop = FALSE] - all_prob[lf_vec[-1], , drop = FALSE]
  )
  diff <- pmax(d_mat[, 1], 0) + pmax(d_mat[, 2], 0)

  same <- (first_aa == second_aa)
  mat2 <- ifelse(same, "--", paste0(first_aa, second_aa))
  num_of_ch <- ifelse(same, 0, 1)
  aff_brs <- ifelse(same, "0", label_branch_full)

  for (k in seq_along(step_lc)) {
    lc <- step_lc[k]
    if (mat2[lc] == "--") {
      keep <- num_of_ch[lc] + 1
      keep_lf <- paste(label_branch_full[lc], aff_brs[lc], sep = "-")
      num_of_ch[lc] <- 0
      aff_brs[lc] <- "0"
      p_idx <- step_prev[k]
      if (p_idx > 0) {
        num_of_ch[p_idx] <- num_of_ch[p_idx] + keep
        aff_brs[p_idx] <- paste(aff_brs[p_idx], keep_lf, sep = "-")
      }
    }
  }

  list(
    diff1 = diff[-1],
    mat2 = mat2[-1],
    eff_br = num_of_ch[-1],
    aff_br = aff_brs[-1],
    extra = c(diff[1], mat2[1], num_of_ch[1], aff_brs[1])
  )
}

res_list <- mclapply(1:total_pos, compute_pos_msa2, mc.cores = n_cores)

mat_of_all_changes <- matrix(100, num_branch, total_pos)
mat_of_all_changes <- cbind(tree_info$label[-(num_leaves + 1)], mat_of_all_changes, tree_info$branch.length[-(num_leaves + 1)])
mat_of_aa_changes <- matrix(100, num_branch, total_pos)
mat_of_aa_changes <- cbind(tree_info$label[-(num_leaves + 1)], mat_of_aa_changes, tree_info$branch.length[-(num_leaves + 1)])
mat_of_aff_leaves <- matrix(100, num_branch, total_pos)
mat_of_aff_leaves <- cbind(tree_info$label[-(num_leaves + 1)], mat_of_aff_leaves)
mat_of_aff_branches <- matrix(100, num_branch, total_pos)
mat_of_aff_branches <- cbind(tree_info$label[-(num_leaves + 1)], mat_of_aff_leaves)

mat_of_all_changes_extra <- matrix(100, 1, total_pos)
mat_of_aa_changes_extra <- matrix(100, 1, total_pos)
mat_of_aff_leaves_extra <- matrix(100, 1, total_pos)
mat_of_aff_branches_extra <- matrix(100, 1, total_pos)

for (ps in 1:total_pos) {
  r <- res_list[[ps]]
  mat_of_all_changes[, (ps + 1)] <- r$diff1
  mat_of_aa_changes[, (ps + 1)] <- r$mat2
  mat_of_aff_leaves[, (ps + 1)] <- r$eff_br
  mat_of_aff_branches[, (ps + 1)] <- r$aff_br
  mat_of_all_changes_extra[ps] <- r$extra[1]
  mat_of_aa_changes_extra[ps] <- r$extra[2]
  mat_of_aff_leaves_extra[ps] <- r$extra[3]
  mat_of_aff_branches_extra[ps] <- r$extra[4]
}

mat_of_all_changes <- rbind(c("Node0", mat_of_all_changes_extra, 0), mat_of_all_changes)
mat_of_aa_changes <- rbind(c("Node0", mat_of_aa_changes_extra, 0), mat_of_aa_changes)
mat_of_aff_leaves <- rbind(c("Node0", mat_of_aff_leaves_extra), mat_of_aff_leaves)
mat_of_aff_branches <- rbind(c("Node0", mat_of_aff_branches_extra, 0), mat_of_aff_branches)

data <- list(
  mat_of_all_changes = mat_of_all_changes,
  mat_of_aa_changes = mat_of_aa_changes,
  mat_of_aff_leaves = mat_of_aff_leaves,
  mat_of_aff_branches = mat_of_aff_branches
)

save(data, file = sprintf("Part1_Gap/%s_MSA2.RData", id))
