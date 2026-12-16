# ---------------------------------------------------------------------------
# script02_repurposing_hub.R
#
# Build the mechanism-of-action gold standard used to benchmark the similarity
# metrics (Materials and Methods 3.8).
#
# A pair of compounds counts as a positive if they share at least one combined
# "MoA - protein target" annotation, e.g. "Topoisomerase inhibitor_TOP2A".
#
# Reads  : Data/RepurposingHub/repurposing_drugs_20200324.txt
#          Data/CLUE_calculated/reduced_instances.rds        (script01)
# Writes : Data/CLUE_calculated/reduced_overlap_instances.rds
#          Data/CLUE_calculated/reduced_overlap_moa.rds
#          Data/CLUE_calculated/moa_simil.rds
#          Data/CLUE_calculated/moa_overlap_structures_oeinput.smi
#          Results/table_benchmark_counts.csv
#          Results/table_benchmark_per_cell_line.csv
#
# Runs locally in well under a minute.
# Expected result: 795 benchmark compounds.
# ---------------------------------------------------------------------------

library(tibble)
library(dplyr)
library(tidyr)
library(Matrix)   # a base-recommended package; used for the pairwise step

source(here::here("Rscripts", "config.R"))
source(here::here("Rscripts", "utils.R"))

## ---------------------------------------------------------------------------
## 1. Read the Drug Repurposing Hub annotation
## ---------------------------------------------------------------------------

message("[1/5] reading Drug Repurposing Hub annotation")

moa_file <- file.path(DATA_REPURPOSE, "repurposing_drugs_20200324.txt")
moa_raw  <- read.table(moa_file, header = TRUE, sep = "\t",
                       quote = "", comment.char = "!") |> as_tibble()
moa_raw  <- moa_raw[, c("pert_iname", "moa", "target")]

counts <- list(data.frame(step = "Drug Repurposing Hub compounds",
                          compounds = nrow(moa_raw)))
tally <- function(n, label) {
  counts[[length(counts) + 1L]] <<- data.frame(step = label, compounds = n)
  message(sprintf("  %-46s %6s", label, format(n, big.mark = ",")))
}
message(sprintf("  %-46s %6s", "Drug Repurposing Hub compounds",
                format(nrow(moa_raw), big.mark = ",")))

# (i) both a mechanism and a protein target must be annotated
has_both <- moa_raw$moa != "" & moa_raw$target != "" &
            !is.na(moa_raw$moa) & !is.na(moa_raw$target)
moa_annotated <- moa_raw[has_both, ]
tally(nrow(moa_annotated), "with both MoA and target annotated")

## ---------------------------------------------------------------------------
## 2. Expand to one MoA-target combination per row
## ---------------------------------------------------------------------------
## A compound may list several mechanisms and several targets, separated by
## "|". Every mechanism is paired with every target, so a drug annotated with
## 2 mechanisms and 3 targets contributes 6 combined terms.

message("[2/5] expanding MoA x target combinations")

# A compound appearing on more than one row cannot be expanded unambiguously.
dup_names <- unique(moa_annotated$pert_iname[duplicated(moa_annotated$pert_iname)])
if (length(dup_names) > 0) {
  message(sprintf("  skipping %d compound(s) listed on more than one row: %s",
                  length(dup_names), paste(dup_names, collapse = ", ")))
  moa_annotated <- moa_annotated[!moa_annotated$pert_iname %in% dup_names, ]
}

moa_long <- moa_annotated |>
  mutate(moa_list    = strsplit(moa,    "|", fixed = TRUE),
         target_list = strsplit(target, "|", fixed = TRUE)) |>
  rowwise() |>
  # expand.grid varies its first argument fastest, so naming target first
  # reproduces the original row order: moa1-target1, moa1-target2, ...
  mutate(combo = list(expand.grid(target = target_list,
                                  moa    = moa_list,
                                  stringsAsFactors = FALSE))) |>
  ungroup() |>
  select(pert_iname, combo) |>
  unnest(combo) |>
  select(pert_iname, moa, target)

# The combined annotation that defines the gold standard.
moa_long$both <- paste(moa_long$moa, moa_long$target, sep = "_")
message(sprintf("  %s compound-MoA-target rows, %s distinct combined terms",
                format(nrow(moa_long), big.mark = ","),
                format(n_distinct(moa_long$both), big.mark = ",")))

## ---------------------------------------------------------------------------
## 3. Keep only compounds that can form a positive pair
## ---------------------------------------------------------------------------
## A compound whose every combined term is unique to it can never be a
## positive, so it carries no information for the benchmark.

message("[3/5] restricting to compounds that share an annotation")

n_per_term  <- table(moa_long$both)
shared_terms <- names(n_per_term)[n_per_term > 1]
keep_drugs   <- unique(moa_long$pert_iname[moa_long$both %in% shared_terms])

moa_shared <- moa_long[moa_long$pert_iname %in% keep_drugs, ]
moa_shared$drug_name_small <- vapply(moa_shared$pert_iname, drug2lower,
                                     character(1), USE.NAMES = FALSE)
tally(n_distinct(moa_shared$pert_iname), "sharing >= 1 annotation with another")

## ---------------------------------------------------------------------------
## 4. Intersect with the compounds retained in script01
## ---------------------------------------------------------------------------
## NOTE: Materials and Methods 3.8 describes this as "the union of the reduced
## Drug Repurposing Hub dataset and the selected compounds from the CLUE data".
## It is an intersection, not a union; the manuscript wording needs correcting.

message("[4/5] intersecting with the selected CMap compounds")

siginfo_reduced <- readRDS(file.path(DATA_CALC, "reduced_instances.rds"))

drug_overlap <- intersect(moa_shared$drug_name_small,
                          siginfo_reduced$drug_name_small)
instances_overlap <- siginfo_reduced[
  siginfo_reduced$drug_name_small %in% drug_overlap, ]
moa_overlap <- moa_shared[moa_shared$drug_name_small %in% drug_overlap, ]
tally(length(drug_overlap), "also present among the selected CMap compounds")

saveRDS(instances_overlap, file.path(DATA_CALC, "reduced_overlap_instances.rds"))
saveRDS(moa_overlap,       file.path(DATA_CALC, "reduced_overlap_moa.rds"))

# Structures of the benchmark set, as OpenEye OMEGA input.
# GUARD: df[-integer(0), ] returns no rows, so the duplicate removals below
# are conditional.
struct_dup <- which(duplicated(siginfo_reduced$drug_name_orig))
siginfo_structures <- if (length(struct_dup) > 0)
  siginfo_reduced[-struct_dup, ] else siginfo_reduced
siginfo_structures <- siginfo_structures[, c("drug_name_orig", "drug_name_small",
                                             "canonical_smiles")]

moa_structures <- inner_join(moa_overlap, siginfo_structures,
                             by = "drug_name_small")
moa_structures <- moa_structures[, c("drug_name_orig", "drug_name_small",
                                     "canonical_smiles")]
moa_dup <- which(duplicated(moa_structures))
if (length(moa_dup) > 0) moa_structures <- moa_structures[-moa_dup, ]

write.table(moa_structures[, c("canonical_smiles", "drug_name_small")],
            file = file.path(DATA_CALC, "moa_overlap_structures_oeinput.smi"),
            sep = " ", row.names = FALSE, col.names = FALSE, quote = FALSE)

## ---------------------------------------------------------------------------
## 5. The pairwise gold standard
## ---------------------------------------------------------------------------
## Two compounds are positives if they share at least one combined term.
##
## The original computed this with a nested loop that built one tibble per
## pair, then a rowwise() mutate - roughly 315,000 iterations. The same result
## comes from a drug-by-term incidence matrix: the (i,j) entry of its
## tcrossprod counts the terms drugs i and j have in common, so ">0" is
## exactly the shared-annotation test. Identical output, seconds instead of
## many minutes.

message("[5/5] building the pairwise gold standard")

drugs <- unique(moa_overlap$drug_name_small)
n     <- length(drugs)
terms <- unique(moa_overlap$both)

incidence <- sparseMatrix(
  i    = match(moa_overlap$drug_name_small, drugs),
  j    = match(moa_overlap$both, terms),
  x    = 1,
  dims = c(n, length(terms)))
shared_any <- tcrossprod(incidence) > 0

# Pair order matches the original loop: (1,2),(1,3),...,(1,n),(2,3),...
i1 <- rep(seq_len(n - 1L), times = rev(seq_len(n - 1L)))
i2 <- unlist(lapply(seq_len(n - 1L), function(i) seq.int(i + 1L, n)))

moa_simil <- tibble(
  drug1     = drugs[i1],
  drug2     = drugs[i2],
  moa_simil = as.numeric(shared_any[cbind(i1, i2)]))
# Key used to join the similarity tables in later scripts, order-independent.
moa_simil$both_drugs <- paste(pmin(moa_simil$drug1, moa_simil$drug2),
                              pmax(moa_simil$drug1, moa_simil$drug2),
                              sep = "_")

saveRDS(moa_simil, file.path(DATA_CALC, "moa_simil.rds"))

n_pos <- sum(moa_simil$moa_simil == 1)
message(sprintf("  %s pairs, %s positive (%.2f%%)",
                format(nrow(moa_simil), big.mark = ","),
                format(n_pos, big.mark = ","),
                100 * n_pos / nrow(moa_simil)))

## ---------------------------------------------------------------------------
## Summary tables
## ---------------------------------------------------------------------------

benchmark_counts <- do.call(rbind, counts)
benchmark_counts$note <- c("", "", "", "benchmark set used for the ROC curves")

cell_counts <- do.call(rbind, lapply(CORE_CELLS, function(ct) {
  s <- instances_overlap[instances_overlap$cell_iname == ct, ]
  data.frame(cell_line = ct, signatures = nrow(s),
             compounds = n_distinct(s$drug_name_orig))
}))

save_table(benchmark_counts, "table_benchmark_counts")
save_table(cell_counts,      "table_benchmark_per_cell_line")

message("\n", strrep("-", 62))
message(sprintf("Benchmark set: %s compounds, %s pairs",
                format(n, big.mark = ","),
                format(nrow(moa_simil), big.mark = ",")))
message("Paper reports: 795 compounds")
message(strrep("-", 62))
print(cell_counts, row.names = FALSE)
