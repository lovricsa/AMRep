# ---------------------------------------------------------------------------
# script05_hit_selection.R   (rewrite of wfpaper_final06, first half)
#
# Select the putative antimalarial hits from the aggregated Zhang similarities
# (Materials and Methods 3.5), for every gene feature space that has been
# computed, and compare them.
#
# A single threshold is taken as the HIT_QUANTILE (0.99) quantile of every
# distinct compound-pair similarity in the cross-cell-line matrix. A compound
# is a hit if its similarity to at least one antimalarial reference reaches
# that threshold. Antimalarials themselves are excluded from their own hits.
#
# The threshold is a quantile of that gene space's own similarity
# distribution, so each gene space is thresholded on its own scale. The three
# hit lists are therefore comparable as selections, not as raw scores.
#
# Reads  : Data/CLUE_calculated/all_reduced_aggregated_drug_simil<tag>.rds
#          Data/CLUE_calculated/reduced_instances.rds          (script01)
#          Data/CLUE_calculated/AMdrugs_reduced.smiles         (script01)
#          Data/CLUE/geneinfo_beta.txt
#          Data/CLUE/touchstone.csv
#          Data/RepurposingHub/repurposing_drugs_20200324.txt
#          data-raw/AMdrugs_hits_final_reference.txt           (optional)
# Writes, per gene space <tag>:
#          Data/CLUE_calculated/am_hits_all<tag>.rds
#          Data/CLUE_calculated/am_hits<tag>.rds
#          Results/table_hits_per_antimalarial<tag>.csv
#          Results/am_hits_supplement<tag>.csv
#          Results/AMdrugs_hits_final<tag>.txt
# and across gene spaces:
#          Results/table_hit_counts_by_gene_space.csv
#          Results/table_hit_comparison.csv
#
# Runs locally in seconds. Gene spaces whose similarity matrix is missing are
# skipped with a message, so this works before the sensitivity runs finish.
#
# Expected result, published gene space: 72 hits, 34 of them in Touchstone.
# ---------------------------------------------------------------------------

library(tibble)
library(dplyr)

source(here::here("Rscripts", "config.R"))
source(here::here("Rscripts", "utils.R"))

#' The gene spaces to compare, in reporting order. The names are what appears
#' in the tables; the values are feature_space levels of geneinfo_beta.txt.
GENE_SPACES <- list(
  "best inferred" = "best inferred",
  "BING"          = c("landmark", "best inferred"),
  "landmark"      = "landmark")

#' Which of them the manuscript's numbers rest on.
PUBLISHED_SPACE <- "best inferred"

#' The published hit list, frozen for comparison. Copy the original
#' AMdrugs_hits_final.txt here once; the script only reads it.
REFERENCE_HITS <- here::here("data-raw", "AMdrugs_hits_final_reference.txt")

## ---------------------------------------------------------------------------
## 1. Inputs that do not depend on the gene space
## ---------------------------------------------------------------------------

message("[1/5] reading inputs")

instances <- readRDS(file.path(DATA_CALC, "reduced_instances.rds"))

geneinfo <- read.table(file.path(DATA_CLUE, "geneinfo_beta.txt"),
                       sep = "\t", header = TRUE, quote = "")

# The antimalarial names are written as drug_name_orig; the similarity matrix
# is keyed on drug_name_small. For these compounds the two coincide, but map
# and check rather than assume.
am_drugs_all <- vapply(read_am_drugs(), drug2lower, character(1),
                       USE.NAMES = FALSE)

moa_hub <- read.table(file.path(DATA_REPURPOSE, "repurposing_drugs_20200324.txt"),
                      header = TRUE, sep = "\t", quote = "", comment.char = "!")
moa_hub <- as_tibble(moa_hub)
moa_hub$drug_name_small <- vapply(moa_hub$pert_iname, drug2lower,
                                  character(1), USE.NAMES = FALSE)

## ---------------------------------------------------------------------------
## 2. The Touchstone set
## ---------------------------------------------------------------------------
## A few Touchstone names carry more than one BRD id. The duplicates are
## collapsed to one row whose ID field joins the ids with "|".

message("[2/5] reading the Touchstone set")

TS <- read.csv(file.path(DATA_CLUE, "touchstone.csv"), header = TRUE, sep = ";")
TS$name_lower <- vapply(TS$Name, drug2lower, character(1), USE.NAMES = FALSE)

name_dupl <- unique(TS$name_lower[duplicated(TS$name_lower)])
# GUARD: -which(duplicated(...)) removes every row when there are none.
dup_rows <- which(duplicated(TS$name_lower))
TS_collapsed <- if (length(dup_rows) > 0) TS[-dup_rows, ] else TS
for (dname in name_dupl) {
  ids <- TS$ID[TS$name_lower == dname]
  TS_collapsed$ID[TS_collapsed$name_lower == dname] <- paste(ids, collapse = "|")
}
TS <- TS_collapsed

message(sprintf("  %s Touchstone compounds (%d names had several BRD ids)",
                format(nrow(TS), big.mark = ","), length(name_dupl)))

## ---------------------------------------------------------------------------
## 3. Hit selection for one gene space
## ---------------------------------------------------------------------------

select_hits <- function(space_name, space) {
  
  tag   <- gene_space_tag(space)
  sfile <- simil_file("all", space)
  
  if (!file.exists(sfile)) {
    message(sprintf("  %-14s no similarity matrix (%s); skipping",
                    space_name, basename(sfile)))
    return(NULL)
  }
  
  simil_res <- readRDS(sfile)
  
  # GUARD: the original indexed this matrix by drug name after building it
  # with bind_rows(), which drops row names. Fail loudly rather than silently
  # selecting the wrong rows.
  if (is.null(rownames(simil_res)) ||
      all(grepl("^[0-9]+$", head(rownames(simil_res)))))
    stop("the similarity matrix at ", sfile, " has no drug names in its rownames")
  
  am_drugs <- intersect(am_drugs_all, colnames(simil_res))
  am_missing <- setdiff(am_drugs_all, colnames(simil_res))
  if (length(am_missing))
    warning(space_name, ": antimalarial(s) absent from the matrix: ",
            paste(am_missing, collapse = ", "), call. = FALSE)
  
  ## -- threshold ------------------------------------------------------------
  ## Every distinct compound pair contributes exactly one value: the square
  ## query-by-query block supplies its strict lower triangle, and the
  ## remaining rows supply all of their values.
  
  query_drugs <- colnames(simil_res)
  other_drugs <- setdiff(rownames(simil_res), query_drugs)
  
  square_vals <- convert_dist2vector(
    as.matrix(simil_res[query_drugs, query_drugs]))
  rect_vals <- if (length(other_drugs) > 0)
    as.vector(as.matrix(simil_res[other_drugs, , drop = FALSE])) else numeric(0)
  all_vals <- c(square_vals, rect_vals)
  
  expected_pairs <- choose(length(query_drugs), 2) +
    length(other_drugs) * length(query_drugs)
  if (length(all_vals) != expected_pairs)
    warning(sprintf("%s: expected %s pair values, got %s (NAs dropped?)",
                    space_name,
                    format(expected_pairs, big.mark = ","),
                    format(length(all_vals), big.mark = ",")), call. = FALSE)
  
  sim_thr <- unname(quantile(all_vals, probs = HIT_QUANTILE))
  
  ## -- hits -----------------------------------------------------------------
  
  am_hits_all <- list()   # lowercase names, every hit
  am_hits     <- list()   # Touchstone display names only
  
  for (am in am_drugs) {
    hits <- rownames(simil_res)[simil_res[, am] >= sim_thr]
    hits <- setdiff(hits, am_drugs)
    am_hits_all[[am]] <- hits
    ts_hits <- hits[hits %in% TS$name_lower]
    am_hits[[am]] <- TS$Name[match(ts_hits, TS$name_lower)]
  }
  
  am_hits_vec <- unique(unlist(am_hits_all, use.names = FALSE))
  am_hits_TS  <- unique(unlist(am_hits,     use.names = FALSE))
  
  per_am <- data.frame(
    antimalarial    = am_drugs,
    hits            = vapply(am_hits_all[am_drugs], length, integer(1)),
    touchstone_hits = vapply(am_hits[am_drugs], length, integer(1)),
    row.names = NULL)
  
  message(sprintf("  %-14s %s genes, threshold %.4f -> %d hits, %d in Touchstone",
                  space_name,
                  format(sum(geneinfo$feature_space %in% space), big.mark = ","),
                  sim_thr, length(am_hits_vec), length(am_hits_TS)))
  
  ## -- per-gene-space outputs ----------------------------------------------
  
  saveRDS(am_hits_all, file.path(DATA_CALC, paste0("am_hits_all", tag, ".rds")))
  saveRDS(am_hits,     file.path(DATA_CALC, paste0("am_hits",     tag, ".rds")))
  
  hits_df <- as_tibble(round(simil_res[am_hits_vec, am_drugs, drop = FALSE], 2),
                       rownames = "drug_name_small")
  hits_df$TS <- ifelse(hits_df$drug_name_small %in% TS$name_lower, "yes", "no")
  
  annot <- instances[instances$drug_name_small %in% am_hits_vec,
                     c("cmap_name", "canonical_smiles", "drug_name_small", "moa")]
  annot <- annot[!duplicated(annot), ]
  
  hits_df <- inner_join(annot, hits_df, by = "drug_name_small")
  hits_df <- hits_df[order(hits_df$cmap_name),
                     c("canonical_smiles", "cmap_name", "drug_name_small",
                       "moa", "TS", am_drugs)]
  write.csv(hits_df,
            file.path(RESFOLDER, paste0("am_hits_supplement", tag, ".csv")),
            row.names = FALSE)
  
  # The Touchstone hits with both mechanism annotations side by side: the CMap
  # one carried by the instances, and the Drug Repurposing Hub's.
  # GUARD: the original read `instances_orig` here but did not load it until
  # ~50 lines further down, so a clean session would have failed.
  ts_hits_small <- setdiff(
    vapply(am_hits_TS, drug2lower, character(1), USE.NAMES = FALSE), am_drugs)
  
  instances_hits <- instances[instances$drug_name_small %in% ts_hits_small,
                              c("cmap_name", "drug_name_small", "moa")]
  instances_hits <- instances_hits[!duplicated(instances_hits), ]
  instances_hits <- left_join(instances_hits, moa_hub, by = "drug_name_small")
  
  write.table(instances_hits,
              file = file.path(RESFOLDER, paste0("AMdrugs_hits_final", tag, ".txt")),
              sep = ";", row.names = FALSE, col.names = TRUE, quote = TRUE)
  
  save_table(per_am, paste0("table_hits_per_antimalarial", tag))
  
  list(space_name  = space_name,
       space       = space,
       tag         = tag,
       genes       = sum(geneinfo$feature_space %in% space),
       threshold   = sim_thr,
       n_pairs     = length(all_vals),
       compounds   = rownames(simil_res),
       am_drugs    = am_drugs,
       hits        = am_hits_vec,
       ts_hits_small = vapply(am_hits_TS, drug2lower, character(1),
                              USE.NAMES = FALSE),
       per_am      = per_am)
}

message("[3/5] selecting hits per gene space")

res <- lapply(names(GENE_SPACES),
              function(nm) select_hits(nm, GENE_SPACES[[nm]]))
names(res) <- names(GENE_SPACES)
res <- res[!vapply(res, is.null, logical(1))]

if (length(res) == 0) stop("no similarity matrices found; run script04 first")

## ---------------------------------------------------------------------------
## 4. Compare the gene spaces
## ---------------------------------------------------------------------------

message("[4/5] comparing gene spaces")

# The gene space changes how many genes enter each signature, not which
# compounds survive the selection, so the matrices should cover the same
# compounds. If they do not, the comparison below is not like for like.
compound_sets <- lapply(res, function(r) sort(r$compounds))
if (length(unique(compound_sets)) > 1)
  warning("the gene spaces cover different compound sets; ",
          "the hit comparison is not like for like", call. = FALSE)

counts <- do.call(rbind, lapply(res, function(r) data.frame(
  gene_space      = r$space_name,
  tag             = ifelse(nzchar(r$tag), r$tag, "(none)"),
  genes           = r$genes,
  pair_values     = r$n_pairs,
  threshold       = round(r$threshold, 4),
  hits            = length(r$hits),
  touchstone_hits = length(r$ts_hits_small),
  row.names = NULL)))

# Overlap with the published gene space.
if (PUBLISHED_SPACE %in% names(res)) {
  ref_hits <- res[[PUBLISHED_SPACE]]$hits
  ref_ts   <- res[[PUBLISHED_SPACE]]$ts_hits_small
  counts$shared_with_published <- vapply(res, function(r)
    length(intersect(r$hits, ref_hits)), integer(1))
  counts$jaccard_with_published <- round(vapply(res, function(r)
    length(intersect(r$hits, ref_hits)) /
      length(union(r$hits, ref_hits)), numeric(1)), 3)
  counts$shared_touchstone <- vapply(res, function(r)
    length(intersect(r$ts_hits_small, ref_ts)), integer(1))
}

print(counts, row.names = FALSE)
save_table(counts, "table_hit_counts_by_gene_space")

# One row per compound that is a hit in at least one gene space.
every_hit <- sort(unique(unlist(lapply(res, function(r) r$hits),
                                use.names = FALSE)))
comparison <- data.frame(drug_name_small = every_hit, row.names = NULL)
for (nm in names(res))
  comparison[[nm]] <- every_hit %in% res[[nm]]$hits
comparison$n_spaces   <- rowSums(comparison[, names(res), drop = FALSE])
comparison$touchstone <- ifelse(every_hit %in% TS$name_lower, "yes", "no")
comparison$cmap_name  <- instances$cmap_name[
  match(every_hit, instances$drug_name_small)]
comparison$moa        <- instances$moa[
  match(every_hit, instances$drug_name_small)]
comparison <- comparison[order(-comparison$n_spaces, comparison$drug_name_small), ]

save_table(comparison, "table_hit_comparison")

message(sprintf("  %d compounds are a hit in at least one gene space; %d in all %d",
                nrow(comparison), sum(comparison$n_spaces == length(res)),
                length(res)))

for (nm in names(res)) {
  if (nm == PUBLISHED_SPACE || !(PUBLISHED_SPACE %in% names(res))) next
  gained <- setdiff(res[[nm]]$hits, res[[PUBLISHED_SPACE]]$hits)
  lost   <- setdiff(res[[PUBLISHED_SPACE]]$hits, res[[nm]]$hits)
  message(sprintf("  %s vs %s: %d gained, %d lost",
                  nm, PUBLISHED_SPACE, length(gained), length(lost)))
  if (length(gained)) message("    gained: ", paste(gained, collapse = ", "))
  if (length(lost))   message("    lost  : ", paste(lost,   collapse = ", "))
}

## ---------------------------------------------------------------------------
## 5. Compare the published gene space with the published hit list
## ---------------------------------------------------------------------------

message("[5/5] comparing with the published hit list")

if (!(PUBLISHED_SPACE %in% names(res))) {
  message("  the published gene space was not computed; skipping")
} else if (!file.exists(REFERENCE_HITS)) {
  message("  no reference list at ", REFERENCE_HITS, "; skipping")
} else {
  ref <- read.table(REFERENCE_HITS, sep = ";", header = TRUE, quote = "\"")
  ref_small <- unique(vapply(ref$cmap_name, drug2lower, character(1),
                             USE.NAMES = FALSE))
  new_small <- res[[PUBLISHED_SPACE]]$ts_hits_small
  
  message(sprintf("  reference: %d compounds, rebuilt: %d",
                  length(ref_small), length(new_small)))
  gained <- setdiff(new_small, ref_small)
  lost   <- setdiff(ref_small, new_small)
  if (length(gained) == 0 && length(lost) == 0) {
    message("  the two lists are identical")
  } else {
    if (length(lost))
      message("  in the reference but not rebuilt: ", paste(lost, collapse = ", "))
    if (length(gained))
      message("  rebuilt but not in the reference: ", paste(gained, collapse = ", "))
  }
}

message("\n  Paper reports: 72 hits, 34 in Touchstone (best inferred)")