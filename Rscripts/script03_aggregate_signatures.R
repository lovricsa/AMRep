# ---------------------------------------------------------------------------
# script03_aggregate_signatures.R
#
# Aggregate the individual Level 5 signatures of each compound into a single
# ranked gene list (Materials and Methods 3.3).
#
# For each compound: rank genes within every signature (rank 1 = most
# over-expressed), take the geometric mean of each gene's ranks across the
# signatures, then rank those means.
#
# Reads  : the level 5 .gctx (see GCTX_FILE in config_local.R)
#          Data/CLUE/geneinfo_beta.txt
#          Data/CLUE_calculated/reduced_instances.rds      (script01)
#          Data/CLUE_calculated/AMdrugs_reduced.smiles     (script01)
# Writes : Data/CLUE_calculated/<ctype>_reduced_aggregated_drug_ranks.rds
#          Data/CLUE_calculated/<ctype>_reduced.log
#          Results/AMdrugs_top_bottom_genes.xlsx
#          Results/table_gene_feature_space.csv
#
# HEAVY. Ten passes (all + nine cell lines) over a 33 GB HDF5 file. Expect
# several hours. Run it under screen/tmux or nohup:
#     nohup Rscript Rscripts/script03_aggregate_signatures.R > agg.log 2>&1 &
#
# Resumable: a cell type whose output file already exists is skipped. Delete
# the .rds to force recomputation, or set FORCE_RECOMPUTE below.
# ---------------------------------------------------------------------------

library(tibble)
library(dplyr)
library(cmapR)

source(here::here("Rscripts", "config.R"))
source(here::here("Rscripts", "utils.R"))

FORCE_RECOMPUTE <- FALSE
PROGRESS_EVERY  <- 100L

require_gctx()

## ---------------------------------------------------------------------------
## 1. Which genes to aggregate over
## ---------------------------------------------------------------------------

message("[1/4] selecting the gene space")

geneinfo <- read.table(file.path(DATA_CLUE, "geneinfo_beta.txt"),
                       sep = "\t", header = TRUE, quote = "")

space_counts <- as.data.frame(table(geneinfo$feature_space),
                              stringsAsFactors = FALSE)
names(space_counts) <- c("feature_space", "genes")
print(space_counts, row.names = FALSE)
save_table(space_counts, "table_gene_feature_space")

# GENE_FEATURE_SPACE is set in config.R.
#
#   "best inferred"                 reproduces the published numbers
#   c("landmark", "best inferred")  is what BING conventionally means
#
# The original code selected feature_space == "best inferred" only, which
# EXCLUDES the 978 directly measured landmark genes - the most reliable
# measurements in the dataset. Materials and Methods 3.3 says aggregation was
# done "for BING genes", and BING normally means landmark plus best inferred.
# Changing this changes every number downstream, so it is a deliberate switch
# rather than a silent fix. See docs/ for the decision.
if (!all(GENE_FEATURE_SPACE %in% geneinfo$feature_space))
  stop("GENE_FEATURE_SPACE contains a value not present in geneinfo_beta.txt",
       call. = FALSE)

gene_rows_wanted <- geneinfo$gene_id[geneinfo$feature_space %in% GENE_FEATURE_SPACE]
message(sprintf("  using feature_space = %s  -> %s genes",
                paste(sQuote(GENE_FEATURE_SPACE), collapse = " + "),
                format(length(gene_rows_wanted), big.mark = ",")))

## ---------------------------------------------------------------------------
## 2. Index the .gctx once
## ---------------------------------------------------------------------------

message("[2/4] reading .gctx metadata")

col_meta <- read_gctx_meta(GCTX_FILE, dim = "column")
row_meta <- read_gctx_meta(GCTX_FILE, dim = "row")

signature_rows <- match(gene_rows_wanted, row_meta[[1]])
if (anyNA(signature_rows)) {
  n_missing <- sum(is.na(signature_rows))
  warning(n_missing, " selected genes are absent from the .gctx and are dropped",
          call. = FALSE)
  signature_rows   <- signature_rows[!is.na(signature_rows)]
  gene_rows_wanted <- gene_rows_wanted[!is.na(signature_rows)]
}

# A named lookup from sig_id to column index. The original used
# which(col_meta[,1] %in% sig_vector) inside the per-drug loop, a linear scan
# of 720,216 entries repeated ~18,000 times. This does it once.
col_index <- setNames(seq_len(nrow(col_meta)), col_meta[[1]])
message(sprintf("  %s signatures x %s genes in the matrix",
                format(nrow(col_meta), big.mark = ","),
                format(nrow(row_meta), big.mark = ",")))

## ---------------------------------------------------------------------------
## 3. Aggregate, per cell type
## ---------------------------------------------------------------------------

message("[3/4] aggregating ranked gene lists")

instances <- list(all = readRDS(file.path(DATA_CALC, "reduced_instances.rds")))
for (ct in CORE_CELLS)
  instances[[ct]] <- instances$all[instances$all$cell_iname == ct, ]

# Gene symbols, in the row order the matrix will come back in.
gene_symbol <- geneinfo$gene_symbol[match(gene_rows_wanted, geneinfo$gene_id)]

for (ctype in names(instances)) {

  out_file <- ranks_file(ctype)
  if (file.exists(out_file) && !FORCE_RECOMPUTE) {
    message(sprintf("  %-7s already done, skipping (%s)", ctype, basename(out_file)))
    next
  }

  log_file <- file.path(DATA_CALC, paste0(ctype, "_reduced.log"))
  if (file.exists(log_file)) unlink(log_file)

  drugs <- unique(instances[[ctype]]$drug_name_small)
  message(sprintf("\n  %-7s %s compounds", ctype, format(length(drugs), big.mark = ",")))
  t0 <- Sys.time()

  res_drug <- list()
  for (k in seq_along(drugs)) {
    drug <- drugs[k]

    sig_vector <- unique(instances[[ctype]]$sig_id[
      instances[[ctype]]$drug_name_small == drug])
    cols <- col_index[sig_vector]
    cols <- cols[!is.na(cols)]          # signatures absent from the matrix

    if (length(cols) == 0L) {
      cat(drug, ": signature is missing\n", sep = "", file = log_file, append = TRUE)
      next
    }

    drug_matrix <- parse_gctx(GCTX_FILE, cid = as.integer(cols),
                              rid = signature_rows)
    cat(sprintf("%s: %d genes x %d signatures\n", drug,
                nrow(drug_matrix@mat), ncol(drug_matrix@mat)),
        file = log_file, append = TRUE)

    # Rank within each signature, most over-expressed first, then take the
    # geometric mean of each gene's ranks and rank those.
    rankmx        <- apply(-drug_matrix@mat, 2, rank)
    rank_geo_mean <- exp(rowMeans(log(rankmx)))
    res_drug[[drug]] <- names(rank_geo_mean)[order(rank_geo_mean)]

    if (k %% PROGRESS_EVERY == 0L) {
      el  <- as.numeric(difftime(Sys.time(), t0, units = "mins"))
      message(sprintf("    %5d / %5d   %5.1f min elapsed, ~%.0f min left",
                      k, length(drugs), el, el / k * (length(drugs) - k)))
    }
  }

  # Assemble: one column per compound, holding each gene's aggregated rank.
  gene_id    <- as.character(row_meta[[1]][signature_rows])
  rank_drug  <- lapply(res_drug, function(ordered_ids) match(gene_id, ordered_ids))
  rank_drug_df <- do.call(cbind, rank_drug)
  rownames(rank_drug_df) <- gene_symbol

  saveRDS(rank_drug_df, file = out_file)
  message(sprintf("    -> %s  (%d genes x %d compounds, %.1f min)",
                  basename(out_file), nrow(rank_drug_df), ncol(rank_drug_df),
                  as.numeric(difftime(Sys.time(), t0, units = "mins"))))
}

## ---------------------------------------------------------------------------
## 4. Top and bottom genes of the antimalarial reference drugs
## ---------------------------------------------------------------------------
## These feed the CLUE online query (script08) and the enrichment analysis.
##
## NOTE: the original took these from `rank_drug_df` as left in memory by the
## loop above, which is the LAST cell type processed (VCAP) rather than the
## cross-cell-line aggregate. Loaded explicitly here.

message("\n[4/4] extracting top and bottom genes for the antimalarials")

rank_all <- readRDS(ranks_file("all"))
am_drugs <- read_am_drugs()

missing_am <- setdiff(am_drugs, colnames(rank_all))
if (length(missing_am))
  warning("antimalarial(s) absent from the aggregate: ",
          paste(missing_am, collapse = ", "), call. = FALSE)
am_drugs <- intersect(am_drugs, colnames(rank_all))

am_top <- list(); am_bottom <- list()
for (am in am_drugs) {
  ranks_sorted <- sort(rank_all[, am], decreasing = FALSE)
  am_top[[am]]    <- names(ranks_sorted)[seq_len(NUM_GENES)]
  am_bottom[[am]] <- names(rev(ranks_sorted))[seq_len(NUM_GENES)]
}

openxlsx::write.xlsx(
  list(upregulated   = as.data.frame(am_top),
       downregulated = as.data.frame(am_bottom)),
  file = file.path(RESFOLDER, "AMdrugs_top_bottom_genes.xlsx"))
message(sprintf("  -> Results/AMdrugs_top_bottom_genes.xlsx (%d drugs x %d genes)",
                length(am_drugs), NUM_GENES))

message("\n", strrep("-", 62))
message("Aggregation complete for: ", paste(names(instances), collapse = ", "))
message(strrep("-", 62))
