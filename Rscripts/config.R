# ---------------------------------------------------------------------------
# config.R -- folders, constants and small helpers shared by every script.
#
# Source this at the top of each script, immediately after the libraries:
#     source(here::here("Rscripts", "config.R"))
#
# It replaces the repeated folder block and makes every threshold a named
# constant, so that a value used in two scripts cannot drift apart.
# ---------------------------------------------------------------------------

library(here)

## ---- folders --------------------------------------------------------------
# All paths are absolute, built from the project root that `here` finds via
# Rscripts.Rproj. Scripts can then be run from any working directory.

DATA_CLUE      <- here("Data", "CLUE")
DATA_REPURPOSE <- here("Data", "RepurposingHub")
DATA_CALC      <- here("Data", "CLUE_calculated")
FIGFOLDER      <- here("Figures")
RESFOLDER      <- here("Results")

for (d in c(DATA_CALC, FIGFOLDER, RESFOLDER))
  dir.create(d, recursive = TRUE, showWarnings = FALSE)

## ---- the raw LINCS matrix -------------------------------------------------
# The 33 GB level 5 .gctx is not in Data/CLUE. Set its location in
# Rscripts/config_local.R (git-ignored), e.g.
#     GCTX_FILE <- "/bigdisk/users/alovrics/.../level5_beta_trt_cp_n720216x12328.gctx"
GCTX_FILE <- file.path(DATA_CLUE, "level5_beta_trt_cp_n720216x12328.gctx")

local_cfg <- here("Rscripts", "config_local.R")
if (file.exists(local_cfg)) source(local_cfg)

require_gctx <- function() {
  if (!file.exists(GCTX_FILE))
    stop("The level 5 .gctx file was not found at:\n  ", GCTX_FILE,
         "\nSet GCTX_FILE in Rscripts/config_local.R, or symlink the file into ",
         "Data/CLUE/.\nDownload: https://clue.io/data/CMap2020#LINCS2020",
         call. = FALSE)
  invisible(GCTX_FILE)
}

## ---- constants ------------------------------------------------------------

#' The nine CMap "core" cell lines.
CORE_CELLS <- c("A375", "A549", "HA1E", "HCC515", "HT29",
                "HEPG2", "MCF7", "PC3", "VCAP")

#' Signature selection (Materials and Methods 3.2).
TAS_THRESHOLD     <- 0.2   # retained if tas >= TAS_THRESHOLD
MIN_SIGS_PER_DRUG <- 5

## Gene feature space for the aggregation (Materials and Methods 3.3).
##   "best inferred"                  9,196 genes, reproduces the published
##                                    numbers. This is BING minus the 978
##                                    directly measured landmark genes.
##   c("landmark", "best inferred")  10,174 genes, BING as conventionally
##                                    defined.
## Override for a sensitivity run without editing this file:
##   sbatch --export=ALL,AMREP_GENE_SPACE="landmark,best inferred" ...
GENE_FEATURE_SPACE <- {
  env <- Sys.getenv("AMREP_GENE_SPACE")
  if (nzchar(env)) trimws(strsplit(env, ",")[[1]]) else "best inferred"
}

#' Zhang similarity uses the top and bottom NUM_GENES of each ranked list.
NUM_GENES <- 150

#' Hit threshold: quantile of the background similarity distribution
#' (Materials and Methods 3.10).
HIT_QUANTILE <- 0.99

#' Chunk size for the blockwise similarity calculation in script05.
CHUNK_SIZE <- 50

#' Seed. Rank ties in the aggregation and the random draws in the cellular
#' context analysis both consume random numbers.
SEED <- 20240408
set.seed(SEED)

#' Antimalarial reference drugs: WHO essential medicines list (2023) and
#' past first-line drugs from Tse et al. 2019.
AM_WHO <- c("Amodiaquine", "Artemether", "Lumefantrine", "Artesunate",
            "Mefloquine", "Pyronaridine", "Chloroquine", "Artenimol",
            "Piperaquine", "Doxycycline", "Primaquine", "Quinine",
            "Sulfadoxine", "Pyrimethamine", "Proguanil")
AM_PAST <- c("Artemisinin", "Artemotil", "Atovaquone", "Halofantrine",
             "Hydroxychloroquine", "Mepacrine", "Quinidine", "Tafenoquine",
             "Cinchonidine", "Cinchonine")

## ---- small helpers --------------------------------------------------------

#' Short tag identifying the gene space, appended to every file whose
#' contents depend on it. The published feature space gets an empty tag, so
#' the existing file names are unchanged and nothing has to be recomputed.
gene_space_tag <- function(space = GENE_FEATURE_SPACE) {
  key <- paste(sort(space), collapse = "+")
  switch(key,
         "best inferred"          = "",        #  9,196 genes only
         "best inferred+landmark" = "_bing",   # 10,174 genes, BING proper
         paste0("_", gsub("[^a-z]", "", key)))
}

ranks_file <- function(ct, space = GENE_FEATURE_SPACE)
  file.path(DATA_CALC, sprintf("%s_reduced_aggregated_drug_ranks%s.rds",
                               ct, gene_space_tag(space)))

simil_file <- function(ct, space = GENE_FEATURE_SPACE)
  file.path(DATA_CALC, sprintf("%s_reduced_aggregated_drug_simil%s.rds",
                               ct, gene_space_tag(space)))


#' Read the antimalarial reference drugs written by script01.
read_am_drugs <- function() {
  f <- file.path(DATA_CALC, "AMdrugs_reduced.smiles")
  if (!file.exists(f))
    stop("AMdrugs_reduced.smiles not found - run script01 first.", call. = FALSE)
  utils::read.table(f, header = FALSE, sep = "\t")[[3]]
}

save_table <- function(x, name) {
  path <- file.path(RESFOLDER, paste0(name, ".csv"))
  utils::write.csv(x, path, row.names = FALSE)
  message("  -> ", path)
  invisible(path)
}
