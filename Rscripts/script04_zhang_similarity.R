# ---------------------------------------------------------------------------
# script04_zhang_similarity.R
#
# Zhang similarity between every compound's aggregated signature and the
# signatures of the benchmark + antimalarial reference compounds
# (Materials and Methods 3.4).
#
# For each cell-type pass the result is a rectangular matrix:
#   rows    = every compound aggregated in that pass
#   columns = the benchmark compounds (script02) plus the antimalarials
# The square sub-block of that matrix is what the ROC benchmark uses; the
# antimalarial columns are what the hit selection uses.
#
# Reads  : Data/CLUE_calculated/<ctype>_reduced_aggregated_drug_ranks.rds
#          Data/CLUE_calculated/reduced_overlap_instances.rds   (script02)
#          Data/CLUE_calculated/AMdrugs_reduced.smiles          (script01)
# Writes : Data/CLUE_calculated/<ctype>_reduced_aggregated_drug_simil.rds
#          Results/table_similarity_dimensions.csv
#
# The most expensive step after script03. Measured at about 1.75 ms per
# column scoring, the cross-cell-line pass is roughly 85 minutes and all ten
# passes together five to eight hours. The first chunk of each pass prints an
# ETA.
#
# Run under SLURM, all ten cell types in parallel (~90 min wall):
#   sbatch --job-name=script04 --array=1-10 --time=12:00:00 \
#          Shscripts/run_rscript.sh Rscripts/script04_zhang_similarity.R
#
# then once more without --array to write the summary table; every pass skips
# on file.exists, so it costs seconds:
#   sbatch --job-name=script04 --time=01:00:00 \
#          Shscripts/run_rscript.sh Rscripts/script04_zhang_similarity.R
#
# Dropping --array altogether runs all ten serially in one job.
# ---------------------------------------------------------------------------

library(tibble)
library(dplyr)

source(here::here("Rscripts", "config.R"))
source(here::here("Rscripts", "utils.R"))

FORCE_RECOMPUTE <- FALSE
# Gene-space suffix for every file this script writes: "" for the published
# feature space, "_bing" and "_landmark" for the sensitivity runs.
tag <- gene_space_tag()

# This is simES()'s default; naming it makes the choice explicit and is what
# wfpaper_final09_cellular_context.R passed by hand.
SIM_FUNCTION <- RCSM::ZhangScore

## ---------------------------------------------------------------------------
## 1. Inputs
## ---------------------------------------------------------------------------

message("[1/3] reading inputs")

am_drugs <- read_am_drugs()

overlap_file <- file.path(DATA_CALC, "reduced_overlap_instances.rds")
if (!file.exists(overlap_file))
  stop("missing ", overlap_file, " -- run script02 first")
instances_overlap <- readRDS(overlap_file)
overlap_drugs <- unique(instances_overlap$drug_name_small)

message(sprintf("  %d benchmark compounds, %d antimalarial references",
                length(overlap_drugs), length(am_drugs)))
message(sprintf("  top/bottom genes per signature: %d", NUM_GENES))
message(sprintf("  gene feature space: %s -> tag '%s'",
                paste(GENE_FEATURE_SPACE, collapse = " + "), tag))

## ---------------------------------------------------------------------------
## 2. Chunked similarity
## ---------------------------------------------------------------------------
## The mock-LFC conversion is done once for the full rank matrix and the chunks
## index into it. The original called rankmatrixTomockLFC() inside simES()'s
## per-compound loop, recomputing the same matrix thousands of times; that
## dominated the runtime.
##
## CHUNK_SIZE now controls only progress granularity and call overhead, not the
## amount of work: the number of ZhangScore column scorings is
## ncol(ranks) x length(query_cols) however the matrix is cut.
##
## The original assembled the result with bind_rows()/bind_cols() on data
## frames, which drops row names; every downstream step indexes this matrix by
## drug name. Here it is preallocated with its dimnames.

simil_chunked <- function(ranks, query_cols, chunk = CHUNK_SIZE,
                          num_genes = NUM_GENES, label = "") {
  n_row <- ncol(ranks)
  n_col <- length(query_cols)

  message(sprintf("    %s converting ranks to mock log-fold changes", label))
  lfc <- rankmatrixTomockLFC(ranks)

  out <- matrix(NA_real_, nrow = n_row, ncol = n_col,
                dimnames = list(colnames(ranks), colnames(ranks)[query_cols]))

  row_starts <- seq.int(1L, n_row, by = chunk)
  col_starts <- seq.int(1L, n_col,  by = chunk)
  total <- length(row_starts) * length(col_starts)

  k  <- 0L
  t0 <- Sys.time()
  for (cs in col_starts) {
    cj <- cs:min(cs + chunk - 1L, n_col)
    qc <- query_cols[cj]
    for (rs in row_starts) {
      ri <- rs:min(rs + chunk - 1L, n_row)

      block <- simES(ranks[, ri, drop = FALSE],
                     ranks[, qc, drop = FALSE],
                     num_genes   = num_genes,
                     simfunction = SIM_FUNCTION,
                     lfc1 = lfc[, ri, drop = FALSE],
                     lfc2 = lfc[, qc, drop = FALSE])

      stopifnot(nrow(block) == length(ri), ncol(block) == length(cj))
      out[ri, cj] <- block

      k <- k + 1L
      if (k == 1L || k %% 25L == 0L || k == total) {
        el <- as.numeric(difftime(Sys.time(), t0, units = "mins"))
        message(sprintf("    %s chunk %4d/%4d  %6.1f min elapsed, ~%.0f min left",
                        label, k, total, el, el / k * (total - k)))
      }
    }
  }
  out
}

## ---------------------------------------------------------------------------
## 3. One pass per cell type
## ---------------------------------------------------------------------------

message("[2/3] computing similarities")

ctypes <- c("all", CORE_CELLS)

# Under `sbatch --array=1-10` each task does one cell type. The passes are
# independent: each reads its own rank file and writes its own output, so they
# can run at the same time without coordination.
array_task <- Sys.getenv("SLURM_ARRAY_TASK_ID", "")
in_array <- nzchar(array_task)
if (in_array) {
  i <- as.integer(array_task)
  stopifnot(!is.na(i), i >= 1L, i <= length(ctypes))
  message(sprintf("  SLURM array task %s of %d: cell type '%s'",
                  array_task, length(ctypes), ctypes[i]))
  ctypes <- ctypes[i]
}

dims <- list()

for (ct in ctypes) {
  out_file <- simil_file(ct)
  if (file.exists(out_file) && !FORCE_RECOMPUTE) {
    message(sprintf("  %-7s already done, skipping", ct))
    sm <- readRDS(out_file)
    dims[[ct]] <- data.frame(cell_type = ct, compounds = nrow(sm),
                             query_compounds = ncol(sm))
    rm(sm)
    next
  }

  rfile <- ranks_file(ct)
  if (!file.exists(rfile)) {
    warning("no rank matrix for ", ct, "; run script03", call. = FALSE)
    next
  }

  ranks <- readRDS(rfile)
  message(sprintf("  %-7s %s genes from %s", ct,
                  format(nrow(ranks), big.mark = ","), basename(rfile)))
  
  cn <- colnames(ranks)

  # Union of the benchmark compounds and the antimalarials, in matrix order.
  query_cols <- sort(union(which(cn %in% overlap_drugs),
                           which(cn %in% am_drugs)))

  am_here <- intersect(am_drugs, cn)
  if (length(am_here) < length(am_drugs))
    message(sprintf("  %-7s %d of %d antimalarials present (%s absent)", ct,
                    length(am_here), length(am_drugs),
                    paste(setdiff(am_drugs, cn), collapse = ", ")))

  message(sprintf("  %-7s %s compounds x %s query compounds",
                  ct, format(ncol(ranks), big.mark = ","),
                  format(length(query_cols), big.mark = ",")))

  sm <- simil_chunked(ranks, query_cols, label = ct)

  stopifnot(!anyNA(sm),
            identical(rownames(sm), colnames(ranks)),
            all(am_here %in% colnames(sm)))

  saveRDS(sm, file = out_file)
  dims[[ct]] <- data.frame(cell_type = ct, compounds = nrow(sm),
                           query_compounds = ncol(sm))
  rm(ranks, sm); gc(verbose = FALSE)
}

## ---------------------------------------------------------------------------
## 4. Summary
## ---------------------------------------------------------------------------
## In array mode each task holds one cell type, so writing the table here would
## have ten tasks racing to overwrite the same file with one row each. Rerun
## the script without --array once the array has finished.

simil_dims <- do.call(rbind, dims)

if (in_array) {
  message("[3/3] array task; skipping the summary table")
  print(simil_dims, row.names = FALSE)
} else {
  message("[3/3] writing summary")
  # save_table(simil_dims, "table_similarity_dimensions")
  save_table(simil_dims, paste0("table_similarity_dimensions", tag))
  print(simil_dims, row.names = FALSE)
}
