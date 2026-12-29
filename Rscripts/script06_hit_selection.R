# ---------------------------------------------------------------------------
# script09_hit_selection.R cf final06 R script
#
# Select the putative antimalarial hits from the aggregated Zhang similarities
# (Materials and Methods 3.5).
#
# A single threshold is taken as the HIT_QUANTILE (0.99) quantile of every
# distinct compound-pair similarity in the cross-cell-line matrix. A compound
# is a hit if its similarity to at least one antimalarial reference reaches
# that threshold. Antimalarials themselves are excluded from their own hits.
#
# Reads  : Data/CLUE_calculated/all_reduced_aggregated_drug_simil<tag>.rds
#          Data/CLUE_calculated/reduced_instances.rds          (script01)
#          Data/CLUE_calculated/AMdrugs_reduced.smiles         (script01)
#          Data/CLUE/touchstone.csv
#          Data/RepurposingHub/repurposing_drugs_20200324.txt
#          data-raw/AMdrugs_hits_final_reference.txt           (optional)
# Writes : Data/CLUE_calculated/am_hits_all<tag>.rds
#          Data/CLUE_calculated/am_hits<tag>.rds
#          Results/table_hit_counts<tag>.csv
#          Results/table_hits_per_antimalarial<tag>.csv
#          Results/am_hits_supplement<tag>.csv
#          Results/AMdrugs_hits_final<tag>.txt
#
# Runs locally in seconds.
# Expected result: 72 hits, 34 of them in the Touchstone set.
# ---------------------------------------------------------------------------

library(tibble)
library(dplyr)

source(here::here("Rscripts", "config.R"))
source(here::here("Rscripts", "utils.R"))

tag <- gene_space_tag()

#' The published hit list, frozen for comparison. Copy the original
#' AMdrugs_hits_final.txt here once; the script only reads it.
REFERENCE_HITS <- here::here("data-raw", "AMdrugs_hits_final_reference.txt")

## ---------------------------------------------------------------------------
## 1. Inputs
## ---------------------------------------------------------------------------

message("[1/6] reading inputs")

sfile <- simil_file("all")
if (!file.exists(sfile))
  stop("missing ", sfile, " -- run script04 first")
simil_res <- readRDS(sfile)

# GUARD: the original indexed this matrix by drug name after building it with
# bind_rows(), which drops row names. Fail loudly rather than silently
# selecting the wrong rows.
if (is.null(rownames(simil_res)) ||
    all(grepl("^[0-9]+$", head(rownames(simil_res)))))
  stop("the similarity matrix has no drug names in its rownames")

instances <- readRDS(file.path(DATA_CALC, "reduced_instances.rds"))

# The antimalarial names are written as drug_name_orig; the similarity matrix
# is keyed on drug_name_small. For these compounds the two coincide, but map
# and check rather than assume.
am_drugs_raw <- read_am_drugs()
am_drugs <- vapply(am_drugs_raw, drug2lower, character(1), USE.NAMES = FALSE)
am_missing <- setdiff(am_drugs, colnames(simil_res))
if (length(am_missing))
  warning("antimalarial(s) absent from the similarity matrix: ",
          paste(am_missing, collapse = ", "), call. = FALSE)
am_drugs <- intersect(am_drugs, colnames(simil_res))

message(sprintf("  similarity matrix: %s compounds x %s query compounds",
                format(nrow(simil_res), big.mark = ","),
                format(ncol(simil_res), big.mark = ",")))
message(sprintf("  %d antimalarial references: %s",
                length(am_drugs), paste(am_drugs, collapse = ", ")))

## ---------------------------------------------------------------------------
## 2. The Touchstone set
## ---------------------------------------------------------------------------
## A few Touchstone names carry more than one BRD id. The duplicates are
## collapsed to one row whose ID field joins the ids with "|".

message("[2/6] reading the Touchstone set")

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
## 3. The similarity threshold
## ---------------------------------------------------------------------------
## Every distinct compound pair contributes exactly one value: the square
## query-by-query block supplies its strict lower triangle, and the remaining
## rows supply all of their values.

message("[3/6] computing the threshold")

query_drugs <- colnames(simil_res)
other_drugs <- setdiff(rownames(simil_res), query_drugs)

square_vals <- convert_dist2vector(as.matrix(simil_res[query_drugs, query_drugs]))
rect_vals   <- if (length(other_drugs) > 0)
  as.vector(as.matrix(simil_res[other_drugs, , drop = FALSE])) else numeric(0)
all_vals <- c(square_vals, rect_vals)

expected_pairs <- choose(length(query_drugs), 2) +
  length(other_drugs) * length(query_drugs)
if (length(all_vals) != expected_pairs)
  warning(sprintf("expected %s pair values, got %s (NAs dropped?)",
                  format(expected_pairs, big.mark = ","),
                  format(length(all_vals), big.mark = ",")), call. = FALSE)

sim_thr <- unname(quantile(all_vals, probs = HIT_QUANTILE))

message(sprintf("  %s pair similarities, range %.3f to %.3f",
                format(length(all_vals), big.mark = ","),
                min(all_vals), max(all_vals)))
message(sprintf("  threshold at the %.0f%% quantile: %.4f",
                100 * HIT_QUANTILE, sim_thr))

## ---------------------------------------------------------------------------
## 4. Hits
## ---------------------------------------------------------------------------

message("[4/6] selecting hits")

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
  antimalarial = am_drugs,
  hits         = vapply(am_hits_all[am_drugs], length, integer(1)),
  touchstone_hits = vapply(am_hits[am_drugs], length, integer(1)),
  row.names = NULL)
print(per_am, row.names = FALSE)

message(sprintf("\n  %d hits in total, %d of them in Touchstone",
                length(am_hits_vec), length(am_hits_TS)))
message("  Paper reports: 72 hits, 34 in Touchstone")

hit_counts <- data.frame(
  quantity = c("similarity threshold", "hits", "touchstone hits"),
  value    = c(round(sim_thr, 4), length(am_hits_vec), length(am_hits_TS)),
  published = c(NA, 72, 34))

## ---------------------------------------------------------------------------
## 5. Compare with the published hit list
## ---------------------------------------------------------------------------

message("[5/6] comparing with the published hit list")

if (file.exists(REFERENCE_HITS)) {
  ref <- read.table(REFERENCE_HITS, sep = ";", header = TRUE, quote = "\"")
  ref_small <- unique(vapply(ref$cmap_name, drug2lower, character(1),
                             USE.NAMES = FALSE))
  new_small <- unique(vapply(am_hits_TS, drug2lower, character(1),
                             USE.NAMES = FALSE))
  message(sprintf("  reference: %d compounds, rebuilt: %d",
                  length(ref_small), length(new_small)))
  gained <- setdiff(new_small, ref_small)
  lost   <- setdiff(ref_small, new_small)
  if (length(gained) == 0 && length(lost) == 0) {
    message("  the two lists are identical")
  } else {
    if (length(lost))
      message("  in the reference but not rebuilt: ",
              paste(lost, collapse = ", "))
    if (length(gained))
      message("  rebuilt but not in the reference: ",
              paste(gained, collapse = ", "))
  }
} else {
  message("  no reference list at ", REFERENCE_HITS, "; skipping")
}

## ---------------------------------------------------------------------------
## 6. Outputs
## ---------------------------------------------------------------------------

message("[6/6] writing outputs")

saveRDS(am_hits_all, file.path(DATA_CALC, paste0("am_hits_all", tag, ".rds")))
saveRDS(am_hits,     file.path(DATA_CALC, paste0("am_hits",     tag, ".rds")))

# Every hit, with its similarity to each antimalarial and its annotation.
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

write.csv(hits_df, file.path(RESFOLDER, paste0("am_hits_supplement", tag, ".csv")),
          row.names = FALSE)

# The Touchstone hits with both mechanism annotations side by side: the CMap
# one carried by the instances, and the Drug Repurposing Hub's.
# GUARD: the original read `instances_orig` here but did not load it until
# ~50 lines further down, so a clean session would have failed.
ts_hits_small <- vapply(am_hits_TS, drug2lower, character(1), USE.NAMES = FALSE)
ts_hits_small <- setdiff(ts_hits_small, am_drugs)

instances_hits <- instances[instances$drug_name_small %in% ts_hits_small,
                            c("cmap_name", "drug_name_small", "moa")]
instances_hits <- instances_hits[!duplicated(instances_hits), ]

moa_hub <- read.table(file.path(DATA_REPURPOSE, "repurposing_drugs_20200324.txt"),
                      header = TRUE, sep = "\t", quote = "", comment.char = "!")
moa_hub <- as_tibble(moa_hub)
moa_hub$drug_name_small <- vapply(moa_hub$pert_iname, drug2lower,
                                  character(1), USE.NAMES = FALSE)

instances_hits <- left_join(instances_hits, moa_hub, by = "drug_name_small")
write.table(instances_hits,
            file = file.path(RESFOLDER, paste0("AMdrugs_hits_final", tag, ".txt")),
            sep = ";", row.names = FALSE, col.names = TRUE, quote = TRUE)

save_table(hit_counts, paste0("table_hit_counts", tag))
save_table(per_am,     paste0("table_hits_per_antimalarial", tag))

message(sprintf("  -> Results/am_hits_supplement%s.csv (%d hits)",
                tag, nrow(hits_df)))
message(sprintf("  -> Results/AMdrugs_hits_final%s.txt (%d Touchstone hits)",
                tag, nrow(instances_hits)))