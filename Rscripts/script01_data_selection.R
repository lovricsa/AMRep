# ---------------------------------------------------------------------------
# script01_data_selection.R
#
# Select the LINCS/CMap Level 5 signatures used throughout the study.
#
# Reads  : Data/CLUE/siginfo_beta.txt, Data/CLUE/compoundinfo_beta.txt
# Writes : Data/CLUE_calculated/merged_instances.rds
#          Data/CLUE_calculated/reduced_instances.rds
#          Data/CLUE_calculated/reduced_canonical_smiles.smiles
#          Data/CLUE_calculated/reduced_canonical_smiles_oeinput.smi
#          Data/CLUE_calculated/AMdrugs_reduced.smiles
#          Results/table_selection_counts.csv
#          Results/table_signatures_per_cell_line.csv
#          Results/table_ambiguous_structures.csv
#
# Needs ~8 GB of RAM (siginfo_beta.txt is 1.2 M rows). Does NOT need the .gctx.
#
# Expected result: 41,150 signatures of 1,808 compounds.
# ---------------------------------------------------------------------------

library(tibble)
library(dplyr)

source(here::here("Rscripts", "config.R"))
source(here::here("Rscripts", "utils.R"))

## ---------------------------------------------------------------------------
## 1. Read the raw annotation
## ---------------------------------------------------------------------------

message("[1/7] reading signature annotation")
siginfo_file   <- file.path(DATA_CLUE, "siginfo_beta.txt")
siginfo_phase2 <- read.table(siginfo_file, sep = "\t", header = TRUE, quote = "")
message(sprintf("  %s signatures x %d columns",
                format(nrow(siginfo_phase2), big.mark = ","),
                ncol(siginfo_phase2)))

message("[2/7] reading compound annotation")
pertinfo_file   <- file.path(DATA_CLUE, "compoundinfo_beta.txt")
pertinfo_phase2 <- read.table(pertinfo_file, sep = "\t", header = TRUE,
                              quote = "", comment.char = "")

# One compound can appear under several BRD ids with different amounts of
# structural annotation. Keep the best-annotated id per compound: the fifth
# character of the BRD id encodes K (known), A (ambiguous), U (unknown),
# M (mixture), and retain_best_BRDIDs() prefers them in that order.
pertinfo_filtered <- retain_best_BRDIDs(
  pertinfo_phase2,
  common_name         = "cmap_name",
  important_columns   = c("pert_id", "cmap_name"),
  dupl_folder         = tempdir(),
  additional_ordering = NULL,
  writeDuplicates     = FALSE)

# A stable name used to join across every later script: the compound alias
# where one exists, otherwise the CMap name, lowercased and stripped of
# punctuation.
has_alias <- nchar(pertinfo_filtered$compound_aliases) > 0 &
             pertinfo_filtered$compound_aliases != "\"\""
pertinfo_filtered$drug_name_orig <- ifelse(has_alias,
                                           pertinfo_filtered$compound_aliases,
                                           pertinfo_filtered$cmap_name)
# NOTE: the original line read `pertinfo_phase2_filtered$drug_name`, which
# worked only through partial matching of `drug_name_orig`. Spelled out here.
pertinfo_filtered$drug_name_small <- vapply(pertinfo_filtered$drug_name_orig,
                                            drug2lower, character(1),
                                            USE.NAMES = FALSE)

# Join on cmap_name only: pert_id differs between batches of one compound.
siginfo_merged <- left_join(siginfo_phase2, pertinfo_filtered, by = "cmap_name")
names(siginfo_merged)[names(siginfo_merged) == "pert_id.x"] <- "pert_id"
names(siginfo_merged)[names(siginfo_merged) == "pert_id.y"] <- "pert_id.structure"

n_sig_all  <- nrow(siginfo_merged)
n_drug_all <- n_distinct(siginfo_merged$drug_name_orig)
message(sprintf("  %s signatures of %s compounds",
                format(n_sig_all,  big.mark = ","),
                format(n_drug_all, big.mark = ",")))

saveRDS(siginfo_merged, file = file.path(DATA_CALC, "merged_instances.rds"))

## ---------------------------------------------------------------------------
## 2. Apply the selection filters (Materials and Methods 3.2)
## ---------------------------------------------------------------------------
## Applied one at a time so that the count after each step is recorded. The
## conditions are combined with AND, so the order does not change the final
## set - only the intermediate counts.

message("[3/7] applying selection filters")

counts <- list(data.frame(step = "all Level 5 signatures",
                          signatures = n_sig_all, compounds = n_drug_all,
                          structures = NA_integer_))

tally <- function(df, label) {
  counts[[length(counts) + 1L]] <<- data.frame(
    step       = label,
    signatures = nrow(df),
    compounds  = n_distinct(df$drug_name_orig),
    structures = n_distinct(df$canonical_smiles))
  message(sprintf("  %-44s %9s sigs %6s cmpds", label,
                  format(nrow(df), big.mark = ","),
                  format(n_distinct(df$drug_name_orig), big.mark = ",")))
  df
}

siginfo_reduced <- siginfo_merged[siginfo_merged$cell_iname %in% CORE_CELLS, ]
siginfo_reduced <- tally(siginfo_reduced, "measured in a core cell line")

siginfo_reduced <- siginfo_reduced[siginfo_reduced$is_hiq >= 1, ]
siginfo_reduced <- tally(siginfo_reduced, "high technical and functional quality")

# NOTE: this is >=, matching the original code and the Introduction. Section
# 3.2 of the manuscript writes "tas>0.2" and should be corrected to tas >= 0.2.
siginfo_reduced <- siginfo_reduced[siginfo_reduced$tas >= TAS_THRESHOLD, ]
siginfo_reduced <- tally(siginfo_reduced,
                         sprintf("transcriptional activity (tas >= %.1f)", TAS_THRESHOLD))

# Compounds with unknown or restricted structures.
# GUARD: in R, df[-integer(0), ] returns NO rows. The original `[-ui, ]` was
# safe only because some SMILES really are "restricted".
ui <- which(siginfo_reduced$canonical_smiles %in% c("restricted", "", "\"\"") |
            is.na(siginfo_reduced$canonical_smiles))
if (length(ui) > 0) siginfo_reduced <- siginfo_reduced[-ui, ]
siginfo_reduced <- tally(siginfo_reduced, "known chemical structure")

# Compounds with fewer than MIN_SIGS_PER_DRUG signatures.
num_occurrences <- table(siginfo_reduced$drug_name_orig)
keep_drugs <- names(num_occurrences)[num_occurrences >= MIN_SIGS_PER_DRUG]
siginfo_reduced <- siginfo_reduced[siginfo_reduced$drug_name_orig %in% keep_drugs, ]
siginfo_reduced <- tally(siginfo_reduced,
                         sprintf("compound has >= %d signatures", MIN_SIGS_PER_DRUG))

selection_counts <- do.call(rbind, counts)

## ---------------------------------------------------------------------------
## 3. Compounds whose name maps to more than one structure
## ---------------------------------------------------------------------------
## Stereoisomers and salt forms: one drug_name_orig, several canonical SMILES.

message("[4/7] checking name-to-structure consistency")

tmp_can <- siginfo_reduced
dup_smiles <- which(duplicated(tmp_can$canonical_smiles))
if (length(dup_smiles) > 0) tmp_can <- tmp_can[-dup_smiles, ]
ambiguous_names <- unique(tmp_can$drug_name_orig[duplicated(tmp_can$drug_name_orig)])

pct_ambiguous <- 100 * length(ambiguous_names) /
                 n_distinct(siginfo_reduced$drug_name_orig)
message(sprintf("  %d compound names map to >1 structure (%.1f%%)",
                length(ambiguous_names), pct_ambiguous))

ambiguous_table <- tmp_can[tmp_can$drug_name_orig %in% ambiguous_names,
                           c("cmap_name", "drug_name_orig", "pert_id.structure",
                             "compound_aliases", "canonical_smiles")]
ambiguous_table <- ambiguous_table[order(ambiguous_table$drug_name_orig), ]

# The reverse case: one structure, several BRD ids.
uniq_struct <- siginfo_reduced[!duplicated(siginfo_reduced$pert_id.structure), ]
shared <- uniq_struct$canonical_smiles[duplicated(uniq_struct$canonical_smiles)]
shared_table <- uniq_struct[uniq_struct$canonical_smiles %in% shared,
                            c("cmap_name", "canonical_smiles",
                              "pert_id.structure", "compound_aliases")]
shared_table <- shared_table[order(shared_table$canonical_smiles), ]
message(sprintf("  %d BRD ids share a structure with another id",
                nrow(shared_table)))

## ---------------------------------------------------------------------------
## 4. Give each compound name a single structure
## ---------------------------------------------------------------------------
## For every name that maps to several structures, adopt the structure of the
## best-annotated BRD id, so that one name means one molecule downstream.
## cmap_name and pert_id are left untouched.

message("[5/7] resolving to one structure per compound name")

dup_cmap <- which(duplicated(siginfo_reduced$cmap_name))
tt <- if (length(dup_cmap) > 0) siginfo_reduced[-dup_cmap, ] else siginfo_reduced
tt_drugs <- unique(tt$drug_name_small[duplicated(tt$drug_name_small)])

for (drug in tt_drugs) {
  tt_tmp <- tt[tt$drug_name_small == drug, ]
  tt_red <- retain_best_BRDIDs(tt_tmp,
                               common_name         = "drug_name_orig",
                               important_columns   = c("pert_id", "drug_name_orig"),
                               dupl_folder         = tempdir(),
                               additional_ordering = NULL,
                               writeDuplicates     = FALSE)
  if (nrow(tt_red) > 1)
    warning("more than one winning BRD id for '", drug,
            "'; using the first", call. = FALSE)
  winner_id     <- tt_red$pert_id[1]
  winner_smiles <- siginfo_reduced$canonical_smiles[
    siginfo_reduced$pert_id == winner_id][1]
  losers <- siginfo_reduced$pert_id %in% setdiff(tt_tmp$pert_id, winner_id)
  siginfo_reduced$canonical_smiles[losers] <- winner_smiles
}

## ---------------------------------------------------------------------------
## 5. Structure files for the similarity calculations
## ---------------------------------------------------------------------------

message("[6/7] writing structure files")

# One row per compound.
smiles_drugs <- siginfo_reduced[!duplicated(siginfo_reduced$drug_name_orig),
                                c("canonical_smiles", "pert_id.structure",
                                  "drug_name_orig", "drug_name_small")]

write.table(smiles_drugs[, c("canonical_smiles", "pert_id.structure", "drug_name_orig")],
            file = file.path(DATA_CALC, "reduced_canonical_smiles.smiles"),
            sep = "\t", row.names = FALSE, col.names = FALSE, quote = FALSE)

# OpenEye OMEGA input.
write.table(smiles_drugs[, c("canonical_smiles", "drug_name_small")],
            file = file.path(DATA_CALC, "reduced_canonical_smiles_oeinput.smi"),
            sep = " ", row.names = FALSE, col.names = FALSE, quote = FALSE)

saveRDS(siginfo_reduced, file = file.path(DATA_CALC, "reduced_instances.rds"))

## ---------------------------------------------------------------------------
## 6. The antimalarial reference set
## ---------------------------------------------------------------------------

message("[7/7] matching antimalarial reference drugs")

antimal_all     <- sort(unique(drug2lower(c(AM_WHO, AM_PAST))))
antimal_present <- antimal_all[antimal_all %in% siginfo_reduced$drug_name_small]
antimal_missing <- setdiff(antimal_all, antimal_present)

message(sprintf("  %d of %d present: %s", length(antimal_present),
                length(antimal_all), paste(antimal_present, collapse = ", ")))
if (length(antimal_missing))
  message("  absent after filtering: ", paste(antimal_missing, collapse = ", "))

ami <- match(antimal_present, smiles_drugs$drug_name_small)
write.table(smiles_drugs[ami, c("canonical_smiles", "pert_id.structure", "drug_name_orig")],
            file = file.path(DATA_CALC, "AMdrugs_reduced.smiles"),
            sep = "\t", row.names = FALSE, col.names = FALSE, quote = FALSE)

## ---------------------------------------------------------------------------
## 7. Summary tables
## ---------------------------------------------------------------------------

cell_counts <- do.call(rbind, lapply(CORE_CELLS, function(ct) {
  s <- siginfo_reduced[siginfo_reduced$cell_iname == ct, ]
  data.frame(cell_line = ct, signatures = nrow(s),
             compounds = n_distinct(s$drug_name_orig))
}))

save_table(selection_counts, "table_selection_counts")
save_table(cell_counts,      "table_signatures_per_cell_line")
save_table(ambiguous_table,  "table_ambiguous_structures")

message("\n", strrep("-", 62))
message(sprintf("Final set: %s signatures of %s compounds",
                format(nrow(siginfo_reduced), big.mark = ","),
                format(n_distinct(siginfo_reduced$drug_name_orig), big.mark = ",")))
message("Paper reports: 41,150 signatures of 1,808 compounds")
message(strrep("-", 62))
print(cell_counts, row.names = FALSE)
