#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(bio3d)
  library(jsonlite)
})

args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 4 || length(args) > 6) {
  stop(
    paste(
      "Usage: Rscript ML/compute_mapped_distances.R",
      "<protein_id> <phace_masked_msa.fasta> <structure.pdb> <output.RData>",
      "[query_fasta_header [pdb_chain]]"
    ),
    call. = FALSE
  )
}

protein_id <- args[[1]]
msa_file <- args[[2]]
pdb_file <- args[[3]]
output_file <- args[[4]]
query_header <- if (length(args) >= 5) args[[5]] else protein_id
requested_chain <- if (length(args) >= 6) args[[6]] else NULL

if (!file.exists(msa_file)) {
  stop(sprintf("MSA file does not exist: %s", msa_file), call. = FALSE)
}
if (!file.exists(pdb_file)) {
  stop(sprintf("PDB file does not exist: %s", pdb_file), call. = FALSE)
}

# 1. Read MSA and extract query sequence
fasta <- bio3d::read.fasta(msa_file, rm.dup = FALSE, to.upper = TRUE)
msa <- fasta$ali
if (is.null(dim(msa)) || nrow(msa) == 0L || ncol(msa) == 0L) {
  stop(sprintf("The MSA is empty or invalid: %s", msa_file), call. = FALSE)
}
headers <- rownames(msa)
query_rows <- which(headers == query_header)
if (length(query_rows) == 0L) {
  query_rows <- which(headers == paste0("query_", protein_id))
}
if (length(query_rows) == 0L) {
  query_rows <- which(headers == protein_id)
}
if (length(query_rows) != 1L) {
  stop(
    sprintf(
      "Expected exactly one FASTA header '%s' in %s; found %d. Pass the exact header as fifth argument.",
      query_header, msa_file, length(query_rows)
    ),
    call. = FALSE
  )
}

query_aligned <- toupper(paste(msa[query_rows, ], collapse = ""))
query_chars <- strsplit(query_aligned, "", fixed = TRUE)[[1]]
is_gap <- query_chars %in% c("-", ".")
query_alignment_positions <- which(!is_gap)
query_sequence <- paste(query_chars[query_alignment_positions], collapse = "")
if (!grepl("^[ACDEFGHIKLMNPQRSTVWY]+$", query_sequence)) {
  stop("The selected MSA sequence contains non-standard amino acids; resolve them before mapping.", call. = FALSE)
}

# 2. Read PDB and clean standard residues
pdb <- bio3d::read.pdb(pdb_file, rm.alt = TRUE, ATOM.only = TRUE, verbose = FALSE)
atoms <- pdb$atom
required_atom_columns <- c("elety", "resid", "chain", "resno", "x", "y", "z")
if (!all(required_atom_columns %in% colnames(atoms))) {
  stop(sprintf("PDB atom table lacks required fields: %s.", paste(setdiff(required_atom_columns, colnames(atoms)), collapse = ", ")), call. = FALSE)
}
if (!"insert" %in% colnames(atoms)) {
  atoms$insert <- ""
}
atoms$chain[is.na(atoms$chain)] <- ""
atoms$insert[is.na(atoms$insert)] <- ""
atoms$aa <- suppressWarnings(bio3d::aa321(toupper(as.character(atoms$resid))))
standard_residues <- c("A", "C", "D", "E", "F", "G", "H", "I", "K", "L",
                       "M", "N", "P", "Q", "R", "S", "T", "V", "W", "Y")
atoms <- atoms[!is.na(atoms$aa) & atoms$aa %in% standard_residues, , drop = FALSE]
if (nrow(atoms) == 0L) {
  stop(sprintf("No standard amino-acid residues found in %s.", pdb_file), call. = FALSE)
}

residue_key <- paste(atoms$chain, atoms$resno, atoms$insert, atoms$aa, sep = "\r")
residue_first <- !duplicated(residue_key)
residues <- atoms[residue_first, c("chain", "resno", "insert", "aa"), drop = FALSE]
residues$chain <- as.character(residues$chain)
residues$resno <- as.character(residues$resno)
residues$insert <- as.character(residues$insert)
residues$aa <- as.character(residues$aa)

chains <- unique(residues$chain)
if (!is.null(requested_chain)) {
  if (!requested_chain %in% chains) {
    stop(sprintf("PDB chain '%s' was not found. Available chains: %s.", requested_chain, paste(ifelse(chains == "", "<blank>", chains), collapse = ", ")), call. = FALSE)
  }
}

# 3. Attempt SIFTS Curated Mapping First
pdb_code <- tolower(sub("\\.pdb$", "", basename(pdb_file)))
use_sifts <- FALSE
sifts_info <- NULL

if (nchar(pdb_code) == 4) {
  tryCatch({
    sifts_url <- sprintf("https://www.ebi.ac.uk/pdbe/api/mappings/uniprot/%s", pdb_code)
    listing_url <- sprintf("https://www.ebi.ac.uk/pdbe/api/pdb/entry/residue_listing/%s", pdb_code)
    
    s_raw <- jsonlite::fromJSON(sifts_url)[[pdb_code]]$UniProt[[protein_id]]$mappings
    l_raw <- jsonlite::fromJSON(listing_url)[[pdb_code]]$molecules
    
    if (!is.null(s_raw) && nrow(s_raw) > 0) {
      if (!is.null(requested_chain)) {
        s_match <- s_raw[s_raw$chain_id == requested_chain, , drop = FALSE]
      } else {
        # Sort by coverage, then identity
        ord <- order(s_raw$coverage, s_raw$identity, decreasing = TRUE)
        s_match <- s_raw[ord, , drop = FALSE]
      }
      
      if (nrow(s_match) > 0) {
        best_s <- s_match[1, ]
        chosen_chain <- best_s$chain_id
        
        # Extract residue listing for chosen chain
        mol_chains <- NULL
        for (m_idx in seq_len(nrow(l_raw))) {
          ch_list <- l_raw$chains[[m_idx]]
          for (c_idx in seq_along(ch_list$chain_id)) {
            if (ch_list$chain_id[[c_idx]] == chosen_chain) {
              mol_chains <- ch_list$residues[[c_idx]]
              break
            }
          }
          if (!is.null(mol_chains)) break
        }
        
        if (!is.null(mol_chains) && nrow(mol_chains) > 0) {
          use_sifts <- TRUE
          sifts_info <- list(
            chain = chosen_chain,
            segments = s_match[s_match$chain_id == chosen_chain, , drop = FALSE],
            coverage = best_s$coverage,
            identity = best_s$identity,
            residues = mol_chains
          )
        }
      }
    }
  }, error = function(e) {
    # Network issue or uncatalogued entry; log and proceed to fallback
    warning(sprintf("SIFTS lookup failed (%s); falling back to Smith-Waterman local alignment.", conditionMessage(e)))
    use_sifts <<- FALSE
  })
}

# 4. Fallback: Smith-Waterman Local Alignment (if SIFTS unavailable)
local_sequence_map <- function(query, subject) {
  query_chars <- strsplit(query, "", fixed = TRUE)[[1]]
  subject_chars <- strsplit(subject, "", fixed = TRUE)[[1]]
  n_query <- length(query_chars)
  n_subject <- length(subject_chars)
  scores <- matrix(0, nrow = n_query + 1L, ncol = n_subject + 1L)
  trace <- matrix(0L, nrow = n_query + 1L, ncol = n_subject + 1L)
  gap_penalty <- -2

  for (i in seq_len(n_query)) {
    for (j in seq_len(n_subject)) {
      diagonal <- scores[i, j] + if (query_chars[i] == subject_chars[j]) 2 else -1
      up <- scores[i, j + 1L] + gap_penalty
      left <- scores[i + 1L, j] + gap_penalty
      candidates <- c(0, diagonal, up, left)
      direction <- which.max(candidates) - 1L
      scores[i + 1L, j + 1L] <- candidates[direction + 1L]
      trace[i + 1L, j + 1L] <- direction
    }
  }

  best <- which(scores == max(scores), arr.ind = TRUE)[1, ]
  i <- best[[1]]
  j <- best[[2]]
  aligned_query <- integer()
  aligned_subject <- integer()

  while (i > 1L && j > 1L && trace[i, j] != 0L) {
    direction <- trace[i, j]
    if (direction == 1L) {
      aligned_query <- c(i - 1L, aligned_query)
      aligned_subject <- c(j - 1L, aligned_subject)
      i <- i - 1L
      j <- j - 1L
    } else if (direction == 2L) {
      i <- i - 1L
    } else {
      j <- j - 1L
    }
  }

  exact_matches <- sum(query_chars[aligned_query] == subject_chars[aligned_subject])
  list(
    query_positions = aligned_query,
    subject_positions = aligned_subject,
    score = max(scores),
    coverage = length(unique(aligned_query)) / n_query,
    identity = if (length(aligned_query) == 0L) 0 else exact_matches / length(aligned_query)
  )
}

mapping <- data.frame(
  alignment_position = seq_len(ncol(msa)),
  query_aa = query_chars,
  pdb_chain = rep("", ncol(msa)),
  pdb_resno = NA_character_,
  pdb_insertion_code = NA_character_,
  structure_aa = NA_character_,
  atom_name = NA_character_,
  mapped = FALSE,
  stringsAsFactors = FALSE
)

atom_rows <- rep(NA_integer_, ncol(msa))

if (use_sifts) {
  # Map using authoritative SIFTS coordinates
  mapping_source <- "SIFTS"
  chosen_chain <- sifts_info$chain
  mapping$pdb_chain <- rep(chosen_chain, ncol(msa))
  
  # Fetch canonical UniProt sequence for coordinate offset reference
  query_fasta_local <- file.path(dirname(msa_file), paste0(protein_id, "_query.fasta"))
  if (file.exists(query_fasta_local)) {
    unp_fasta <- bio3d::read.fasta(query_fasta_local, to.upper = TRUE)
    unp_seq <- paste(unp_fasta$ali[1, ], collapse = "")
  } else {
    unp_url <- sprintf("https://rest.uniprot.org/uniprotkb/%s.fasta", protein_id)
    unp_fasta <- bio3d::read.fasta(unp_url, to.upper = TRUE)
    unp_seq <- paste(unp_fasta$ali[1, ], collapse = "")
  }
  
  match_pos <- regexpr(query_sequence, unp_seq, fixed = TRUE)[1]
  if (match_pos < 1) {
    if (nchar(unp_seq) >= nchar(query_sequence)) {
      score_vec <- sapply(1:(nchar(unp_seq) - nchar(query_sequence) + 1), function(st) {
        sum(strsplit(substr(unp_seq, st, st + nchar(query_sequence) - 1), "")[[1]] == strsplit(query_sequence, "")[[1]])
      })
      match_pos <- which.max(score_vec)
    } else {
      warning(sprintf("Query sequence (%d aa) is longer than UniProt sequence (%d aa); falling back to Smith-Waterman.", nchar(query_sequence), nchar(unp_seq)))
      use_sifts <- FALSE
    }
  }
  
  if (use_sifts) {
  res_table <- sifts_info$residues
  if ("author_insertion_code" %in% colnames(res_table)) {
    res_table$author_insertion_code[is.na(res_table$author_insertion_code)] <- ""
  } else {
    res_table$author_insertion_code <- ""
  }
  
  segs <- sifts_info$segments
  for (q_idx in seq_along(query_alignment_positions)) {
    aln_pos <- query_alignment_positions[q_idx]
    unp_pos <- match_pos + q_idx - 1
    
    for (s_idx in seq_len(nrow(segs))) {
      seg <- segs[s_idx, ]
      if (unp_pos >= seg$unp_start && unp_pos <= seg$unp_end) {
        pdb_start_res <- if (!is.null(seg$start$residue_number) && !is.na(seg$start$residue_number)) {
          seg$start$residue_number
        } else {
          seg$unp_start
        }
        sifts_resno <- (unp_pos - seg$unp_start) + pdb_start_res
        r_match <- which(res_table$residue_number == sifts_resno)
        if (length(r_match) > 0) {
          res_entry <- res_table[r_match[[1]], ]
          if (res_entry$observed_ratio > 0) {
            pdb_res <- as.character(res_entry$author_residue_number)
            pdb_ins <- as.character(res_entry$author_insertion_code)
            std_aa <- suppressWarnings(bio3d::aa321(toupper(res_entry$residue_name)))
            atom_target <- if (std_aa == "G") "CA" else "CB"
            
            at_idx <- which(
              atoms$chain == chosen_chain &
              atoms$resno == pdb_res &
              atoms$insert == pdb_ins &
              atoms$elety == atom_target
            )
            if (length(at_idx) > 0) {
              atom_rows[aln_pos] <- at_idx[[1]]
              mapping$pdb_resno[aln_pos] <- pdb_res
              mapping$pdb_insertion_code[aln_pos] <- pdb_ins
              mapping$structure_aa[aln_pos] <- std_aa
              mapping$atom_name[aln_pos] <- atom_target
              mapping$mapped[aln_pos] <- TRUE
            }
          }
        }
        break
      }
    }
  }
  
  n_mapped <- sum(mapping$mapped)
  actual_ident <- if (n_mapped > 0) {
    sum(mapping$query_aa[mapping$mapped] == mapping$structure_aa[mapping$mapped]) / n_mapped
  } else {
    0.0
  }
  
  if (actual_ident < 0.5) {
    warning(sprintf("SIFTS mapping had low sequence identity (%.3f); falling back to local alignment.", actual_ident))
    use_sifts <- FALSE
    mapping$pdb_chain <- rep("", ncol(msa))
    mapping$pdb_resno <- NA_character_
    mapping$pdb_insertion_code <- NA_character_
    mapping$structure_aa <- NA_character_
    mapping$atom_name <- NA_character_
    mapping$mapped <- FALSE
    atom_rows <- rep(NA_integer_, ncol(msa))
  } else {
    aln_ident <- round(actual_ident, 3)
    aln_cov <- round(n_mapped / length(query_alignment_positions), 3)
  }
  }
}

if (!use_sifts) {
  # Fallback to local sequence alignment
  mapping_source <- "Smith-Waterman fallback"
  message(sprintf("Using %s for %s (%s).", mapping_source, protein_id, basename(pdb_file)))
  candidate_chains <- if (!is.null(requested_chain)) requested_chain else chains
  candidate_alignments <- lapply(candidate_chains, function(chain_id) {
    chain_residues <- residues[residues$chain == chain_id, , drop = FALSE]
    structure_sequence <- paste(chain_residues$aa, collapse = "")
    alignment <- local_sequence_map(query_sequence, structure_sequence)
    list(chain = chain_id, residues = chain_residues, alignment = alignment)
  })
  alignment_scores <- vapply(candidate_alignments, function(x) x$alignment$score, numeric(1))
  best_candidates <- which(alignment_scores == max(alignment_scores))
  if (length(best_candidates) != 1L) {
    tied_chains <- vapply(candidate_alignments[best_candidates], function(x) if (x$chain == "") "<blank>" else x$chain, character(1))
    stop(sprintf("Query sequence maps equally well to multiple PDB chains (%s); rerun with the chain argument.", paste(tied_chains, collapse = ", ")), call. = FALSE)
  }
  chosen <- candidate_alignments[[best_candidates]]
  if (chosen$alignment$coverage < 0.5 || chosen$alignment$identity < 0.5) {
    stop(
      sprintf(
        "Best PDB-chain alignment is too weak (coverage %.3f, identity %.3f); check the MSA sequence and structure.",
        chosen$alignment$coverage, chosen$alignment$identity
      ),
      call. = FALSE
    )
  }
  
  query_to_structure <- rep(NA_integer_, nchar(query_sequence))
  query_to_structure[chosen$alignment$query_positions] <- chosen$alignment$subject_positions
  alignment_to_query <- rep(NA_integer_, ncol(msa))
  alignment_to_query[query_alignment_positions] <- seq_along(query_alignment_positions)
  alignment_to_structure <- rep(NA_integer_, ncol(msa))
  has_query_residue <- !is.na(alignment_to_query)
  alignment_to_structure[has_query_residue] <- query_to_structure[alignment_to_query[has_query_residue]]
  
  chosen_chain <- chosen$chain
  mapping$pdb_chain <- rep(chosen_chain, ncol(msa))
  
  for (alignment_position in which(!is.na(alignment_to_structure))) {
    residue <- chosen$residues[alignment_to_structure[alignment_position], , drop = FALSE]
    atom_name <- if (residue$aa == "G") "CA" else "CB"
    atom_match <- which(
      atoms$chain == chosen_chain &
      atoms$resno == residue$resno &
      atoms$insert == residue$insert &
      atoms$aa == residue$aa &
      atoms$elety == atom_name
    )
    if (length(atom_match) > 0L) {
      atom_rows[alignment_position] <- atom_match[[1]]
      mapping$pdb_resno[alignment_position] <- residue$resno
      mapping$pdb_insertion_code[alignment_position] <- residue$insert
      mapping$structure_aa[alignment_position] <- residue$aa
      mapping$atom_name[alignment_position] <- atom_name
      mapping$mapped[alignment_position] <- TRUE
    }
  }
  aln_ident <- chosen$alignment$identity
  aln_cov <- chosen$alignment$coverage
}

# 5. Compute Euclidean Distances
valid_positions <- which(!is.na(atom_rows))
if (length(valid_positions) < 2L) {
  stop("Fewer than two MSA positions have mapped structure coordinates.", call. = FALSE)
}

pair_indices <- utils::combn(valid_positions, 2L)
atom_indices_1 <- atom_rows[pair_indices[1, ]]
atom_indices_2 <- atom_rows[pair_indices[2, ]]
coordinates_1 <- as.matrix(atoms[atom_indices_1, c("x", "y", "z"), drop = FALSE])
coordinates_2 <- as.matrix(atoms[atom_indices_2, c("x", "y", "z"), drop = FALSE])
dist <- data.frame(
  Pos1 = pair_indices[1, ],
  Pos2 = pair_indices[2, ],
  Distance = sqrt(rowSums((coordinates_1 - coordinates_2)^2))
)

# 6. Physical Neighbour Check (3.0 to 7.0 A)
residue_no <- suppressWarnings(as.integer(mapping$pdb_resno))
names(residue_no) <- as.character(mapping$alignment_position)
neighbour_r1 <- residue_no[as.character(dist$Pos1)]
neighbour_r2 <- residue_no[as.character(dist$Pos2)]
is_neighbour <- !is.na(neighbour_r1) & !is.na(neighbour_r2) & abs(neighbour_r2 - neighbour_r1) == 1
neighbour_distances <- dist$Distance[is_neighbour]

if (length(neighbour_distances) == 0L) {
  stop("No consecutive residues in the mapping; the neighbour check cannot run.", call. = FALSE)
}
bad_neighbours <- sum(neighbour_distances > 7.0 | neighbour_distances < 3.0)
if (bad_neighbours > 0L) {
  stop(
    sprintf(
      "Neighbour check failed: %d of %d consecutive-residue pairs lie outside 3.0-7.0 A (largest %.2f A). Mapping or structure problem.",
      bad_neighbours, length(neighbour_distances), max(neighbour_distances)
    ),
    call. = FALSE
  )
}

# 7. Save RData Output
metadata <- list(
  protein_id = protein_id,
  msa_file = normalizePath(msa_file),
  pdb_file = normalizePath(pdb_file),
  query_header = query_header,
  chain = chosen_chain,
  alignment_identity = aln_ident,
  alignment_coverage = aln_cov,
  mapping_source = mapping_source,
  distance_definition = "C-beta to C-beta, with C-alpha for glycine; Euclidean coordinate distance in Angstroms"
)

output_parent <- dirname(output_file)
if (!dir.exists(output_parent)) {
  dir.create(output_parent, recursive = TRUE)
}
save(dist, mapping, metadata, file = output_file)
message(sprintf(
  "Mapped %d/%d MSA positions (identity %.3f, coverage %.3f) to chain '%s' via %s; saved %d continuous pair distances to %s.",
  sum(mapping$mapped),
  ncol(msa),
  aln_ident,
  aln_cov,
  if (chosen_chain == "") "<blank>" else chosen_chain,
  mapping_source,
  nrow(dist),
  output_file
))
