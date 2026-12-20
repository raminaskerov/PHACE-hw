#!/usr/bin/env Rscript
# Shape and neighbour check for one protein's mapped distances.
#
# Usage (from /home/ramin/PHACE):
#   Rscript distances/check_geometry.R O15392
#   Rscript distances/check_geometry.R Data/checkpoints/O15392/structure/Dist_PDB_O15392.RData
#
# 1. Sequence neighbours: residues consecutive in the structure. Their CB-CB distance has
#    a physical bound. CA-CA between consecutive residues is 3.8 Å and each CA-CB bond is
#    1.53 Å, so CB-CB is at most 3.8 + 2 x 1.53 = 6.9 Å (glycine uses CA, so it is smaller).
#    Anything above 7.0 Å or below 3.0 Å cannot come from correct coordinates. That is a
#    mapping or structure problem.
# 2. Radius of gyration from CB distances, next to the value for a compact globule of the
#    same length. Elongated proteins sit well above it.

UPPER_BOUND_A <- 7.0
LOWER_BOUND_A <- 3.0

args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 1L) stop("Usage: Rscript distances/check_geometry.R <protein_id_or_rdata_path>", call. = FALSE)
id_or_path <- args[[1]]

if (file.exists(id_or_path)) {
  path <- id_or_path
  id <- sub("^Dist_PDB_(.+)\\.RData$", "\\1", basename(path))
} else {
  id <- id_or_path
  candidates <- c(
    file.path("Data", "checkpoints", id, "structure", paste0("Dist_PDB_", id, ".RData")),
    file.path("Dists3", paste0("Dist_PDB_", id, ".RData"))
  )
  existing <- candidates[file.exists(candidates)]
  if (length(existing) == 0L) {
    stop(sprintf("Missing distance RData for %s (checked: %s)", id, paste(candidates, collapse = ", ")), call. = FALSE)
  }
  path <- existing[[1]]
}

e <- new.env()
load(path, envir = e)
d <- e$dist
m <- e$mapping

N <- sum(m$mapped)

# structure residue number of each mapped alignment position
resno <- suppressWarnings(as.integer(m$pdb_resno))
names(resno) <- as.character(m$alignment_position)
d$r1 <- resno[as.character(d$Pos1)]
d$r2 <- resno[as.character(d$Pos2)]

# Sum over all pairs of d^2 equals N^2 * Rg^2 for N points.
rg <- sqrt(sum(d$Distance^2) / N^2)
rg_globular <- 2.2 * N^0.38

adj <- d[!is.na(d$r1) & !is.na(d$r2) & abs(d$r2 - d$r1) == 1, , drop = FALSE]
outside <- adj$Distance > UPPER_BOUND_A | adj$Distance < LOWER_BOUND_A
violations <- sum(outside)

used <- sort(unique(resno[!is.na(resno)]))
numbering_gaps <- sum(diff(used) > 1)

cat(sprintf("%s  chain %s  mapped residues N = %d\n", id, e$metadata$chain, N))
cat(sprintf("structure numbering: %d to %d, %d gaps where residues are missing\n",
            min(used), max(used), numbering_gaps))
cat(sprintf("all CB-CB distances: median %.1f Å, max %.1f Å\n", median(d$Distance), max(d$Distance)))
cat(sprintf("radius of gyration: %.1f Å   (compact globular expectation for N: %.1f Å)\n",
            rg, rg_globular))

if (nrow(adj) > 0L) {
  q <- quantile(adj$Distance, c(0.05, 0.5, 0.95))
  cat(sprintf("sequence neighbours: n = %d; 5%%/50%%/95%%: %.2f / %.2f / %.2f Å\n",
              nrow(adj), q[[1]], q[[2]], q[[3]]))
  cat(sprintf("neighbours outside the physical bound (%.1f-%.1f Å): %d\n",
              LOWER_BOUND_A, UPPER_BOUND_A, violations))
  shown <- if (violations > 0L) adj[outside, , drop = FALSE] else adj
  shown <- shown[order(-shown$Distance), , drop = FALSE]
  cat(if (violations > 0L) "worst violating pairs:\n" else "largest neighbour distances:\n")
  print(head(data.frame(resno_1 = shown$r1, resno_2 = shown$r2,
                        distance = round(shown$Distance, 2)), 6), row.names = FALSE)
}

if (nrow(adj) == 0L) {
  cat("verdict: no consecutive residues in the mapping; neighbour check not possible.\n")
} else if (violations > 0L) {
  cat("verdict: NEIGHBOURS BREAK THE PHYSICAL BOUND. Check the mapping, the structure, and any chain breaks.\n")
} else if (rg > 1.5 * rg_globular) {
  cat("verdict: neighbours are within the physical bound; the protein is elongated relative to a globule. Large distances may be real.\n")
} else {
  cat("verdict: neighbours are within the physical bound and overall size is consistent with a compact protein.\n")
}
