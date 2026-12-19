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
# Reads  : the level 5 .gctx (GCTX_FILE, see config_local.R)
#          Data/CLUE/geneinfo_beta.txt
#          Data/CLUE_calculated/reduced_instances.rds    (script01)
#          Data/CLUE_calculated/AMdrugs_reduced.smiles   (script01)
# Writes : Data/CLUE_calculated/<ctype>_reduced_aggregated_drug_ranks.rds
#          Results/AMdrugs_top_bottom_genes.xlsx
#          Results/table_gene_feature_space.csv
#
# READS THE MATRIX IN BATCHES. The signatures are sorted by compound and read
# in blocks of at most BATCH_COLS columns, so the whole job is ~14 hyperslab
# reads rather than one per compound. Each read takes every gene and subsets to
# the chosen feature space afterwards; see the note in the batch loop. All ten
# aggregations (the cross-cell-line "all" plus the nine core cell lines) are
# computed from that single pass.
#
# Run under SLURM:
#   sbatch --job-name=script03 Shscripts/run_rscript.sh \
#          Rscripts/script03_aggregate_signatures.R
# ---------------------------------------------------------------------------

library(tibble)
library(dplyr)
library(cmapR)

source(here::here("Rscripts", "config.R"))
source(here::here("Rscripts", "utils.R"))

FORCE_RECOMPUTE <- FALSE

#' Columns read per hyperslab. All 12,328 genes x 3,000 signatures of doubles
#' is about 296 MB, so this is comfortable within a few GB of RAM. Raise it if
#' memory allows and the job is still I/O bound; lower it if memory is tight.
BATCH_COLS <- 3000L

require_gctx()

## ---------------------------------------------------------------------------
## 1. Which genes to aggregate over
## ---------------------------------------------------------------------------

message("[1/5] selecting the gene space")

geneinfo <- read.table(file.path(DATA_CLUE, "geneinfo_beta.txt"),
                       sep = "\t", header = TRUE, quote = "")

space_counts <- as.data.frame(table(geneinfo$feature_space),
                              stringsAsFactors = FALSE)
names(space_counts) <- c("feature_space", "genes")
print(space_counts, row.names = FALSE)
save_table(space_counts, "table_gene_feature_space")

# GENE_FEATURE_SPACE is set in config.R.
#   "best inferred"                 reproduces the published numbers (9,196)
#   c("landmark", "best inferred")  is what BING conventionally means (10,174)
# The original code used "best inferred" only, which excludes the 978 directly
# measured landmark genes. See docs/open-questions.md.
stopifnot(all(GENE_FEATURE_SPACE %in% geneinfo$feature_space))
gene_ids_wanted <- geneinfo$gene_id[geneinfo$feature_space %in% GENE_FEATURE_SPACE]
message(sprintf("  feature_space = %s  ->  %s genes",
                paste(sQuote(GENE_FEATURE_SPACE), collapse = " + "),
                format(length(gene_ids_wanted), big.mark = ",")))

## ---------------------------------------------------------------------------
## 2. Index the .gctx once
## ---------------------------------------------------------------------------

message("[2/5] reading .gctx metadata")

col_meta <- read_gctx_meta(GCTX_FILE, dim = "column")
row_meta <- read_gctx_meta(GCTX_FILE, dim = "row")

signature_rows <- match(gene_ids_wanted, row_meta[[1]])
keep_gene      <- !is.na(signature_rows)
if (any(!keep_gene))
  warning(sum(!keep_gene), " selected genes are absent from the .gctx",
          call. = FALSE)
signature_rows  <- signature_rows[keep_gene]
gene_ids_wanted <- gene_ids_wanted[keep_gene]
gene_symbol     <- geneinfo$gene_symbol[match(gene_ids_wanted, geneinfo$gene_id)]

col_index <- setNames(seq_len(nrow(col_meta)), col_meta[[1]])
message(sprintf("  %s signatures x %s genes in the matrix",
                format(nrow(col_meta), big.mark = ","),
                format(nrow(row_meta), big.mark = ",")))

## ---------------------------------------------------------------------------
## 3. Plan the read: signatures grouped by compound
## ---------------------------------------------------------------------------

out_files <- vapply(c("all", CORE_CELLS), ranks_file, character(1))
if (all(file.exists(out_files)) && !FORCE_RECOMPUTE) {
  message("All ten rank files already exist; set FORCE_RECOMPUTE <- TRUE to redo.")
} else {

message("[3/5] planning the read")

inst <- readRDS(file.path(DATA_CALC, "reduced_instances.rds"))
sig_tbl <- unique(inst[, c("sig_id", "drug_name_small", "cell_iname")])
sig_tbl$col <- col_index[sig_tbl$sig_id]
missing_sig <- is.na(sig_tbl$col)
if (any(missing_sig)) {
  message(sprintf("  %d signatures are not in the matrix and are dropped",
                  sum(missing_sig)))
  sig_tbl <- sig_tbl[!missing_sig, ]
}

# Sort by compound so that each compound's signatures sit together, then cut
# into batches at compound boundaries.
sig_tbl <- sig_tbl[order(sig_tbl$drug_name_small), ]
drugs   <- unique(sig_tbl$drug_name_small)
n_per   <- as.integer(table(sig_tbl$drug_name_small)[drugs])
batch   <- cumsum(n_per) %/% BATCH_COLS            # same value = same batch
batch_of_drug <- split(drugs, batch)

message(sprintf("  %s signatures of %s compounds in %d batches",
                format(nrow(sig_tbl), big.mark = ","),
                format(length(drugs), big.mark = ","),
                length(batch_of_drug)))

## ---------------------------------------------------------------------------
## 4. One pass over the matrix
## ---------------------------------------------------------------------------
## For each compound the aggregated rank of a gene is its position in the
## ordering of the geometric means. That is exactly rank(..., ties = "first"),
## which the original computed as match(gene_id, names(x)[order(x)]).

message("[4/5] aggregating")

ctypes <- c("all", CORE_CELLS)
res <- setNames(vector("list", length(ctypes)), ctypes)
for (ct in ctypes) res[[ct]] <- list()

aggregate_block <- function(mat) {           # genes x signatures, >= 1 column
  rankmx <- apply(-mat, 2, rank)
  if (is.null(dim(rankmx))) rankmx <- matrix(rankmx, ncol = 1)
  rank(exp(rowMeans(log(rankmx))), ties.method = "first")
}

t0 <- Sys.time(); done <- 0L
for (bi in seq_along(batch_of_drug)) {
  bdrugs <- batch_of_drug[[bi]]
  rows   <- sig_tbl[sig_tbl$drug_name_small %in% bdrugs, ]

  # One hyperslab read for the whole batch, ALL rows. Passing rid as well makes
  # HDF5 select the cross product of scattered rows and columns, which is ~112x
  # slower (measured: 639 s vs 5.7 s for 1,000 columns). Reading every gene and
  # subsetting in memory costs 34 % more bytes and is vastly faster.
  # parse_gctx may reorder columns, so index by sig_id rather than trusting order.
  gct <- suppressMessages(parse_gctx(GCTX_FILE, cid = as.integer(rows$col)))
  mat <- gct@mat[signature_rows, , drop = FALSE]
  rm(gct)

  for (drug in bdrugs) {
    dr <- rows[rows$drug_name_small == drug, ]
    m  <- mat[, dr$sig_id, drop = FALSE]
    res$all[[drug]] <- aggregate_block(m)
    for (ct in intersect(CORE_CELLS, dr$cell_iname)) {
      ids <- dr$sig_id[dr$cell_iname == ct]
      res[[ct]][[drug]] <- aggregate_block(m[, ids, drop = FALSE])
    }
  }
  rm(mat); gc(verbose = FALSE)

  done <- done + length(bdrugs)
  el <- as.numeric(difftime(Sys.time(), t0, units = "mins"))
  message(sprintf("  batch %2d/%2d  %5d/%5d compounds  %5.1f min elapsed, ~%.0f min left",
                  bi, length(batch_of_drug), done, length(drugs), el,
                  el / done * (length(drugs) - done)))
}

## ---------------------------------------------------------------------------
## 5. Assemble and save
## ---------------------------------------------------------------------------

message("[5/5] writing rank matrices")

for (ct in ctypes) {
  m <- do.call(cbind, res[[ct]])
  rownames(m) <- gene_symbol
  storage.mode(m) <- "integer"
  saveRDS(m, file = ranks_file(ct))
  message(sprintf("  %-7s %s genes x %s compounds -> %s", ct,
                  format(nrow(m), big.mark = ","),
                  format(ncol(m), big.mark = ","), basename(ranks_file(ct))))
}

}  # end of the recompute block

## ---------------------------------------------------------------------------
## 6. Top and bottom genes of the antimalarial reference drugs
## ---------------------------------------------------------------------------
## Feeds the CLUE online query and the enrichment analysis.
## NOTE: the original took these from whatever `rank_drug_df` the loop left in
## memory, which was the last cell type processed (VCAP), not the aggregate.

message("\n[6/6] top and bottom genes for the antimalarials")

rank_all <- readRDS(ranks_file("all"))
am_drugs <- read_am_drugs()
absent   <- setdiff(am_drugs, colnames(rank_all))
if (length(absent))
  warning("antimalarial(s) absent from the aggregate: ",
          paste(absent, collapse = ", "), call. = FALSE)
am_drugs <- intersect(am_drugs, colnames(rank_all))

am_top <- list(); am_bottom <- list()
for (am in am_drugs) {
  ordered <- sort(rank_all[, am], decreasing = FALSE)
  am_top[[am]]    <- names(ordered)[seq_len(NUM_GENES)]
  am_bottom[[am]] <- names(rev(ordered))[seq_len(NUM_GENES)]
}
openxlsx::write.xlsx(
  list(upregulated = as.data.frame(am_top),
       downregulated = as.data.frame(am_bottom)),
  file = file.path(RESFOLDER, paste0("AMdrugs_top_bottom_genes", gene_space_tag(), ".xlsx"))
message(sprintf("  -> Results/AMdrugs_top_bottom_genes.xlsx (%d drugs x %d genes)",
                length(am_drugs), NUM_GENES))
