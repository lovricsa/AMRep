# ---------------------------------------------------------------------------
# script06_literature_search.R   (rewrite of wfpaper_final06, second half)
#
# Search PubMed for prior antimalarial evidence on each predicted hit
# (Materials and Methods 3.11), save the abstracts, and maintain the
# per-compound evidence grading.
#
# A literature search is a measurement of the literature on a given date, so
# the date is recorded in every output. Re-running it later and comparing the
# record counts is the point, not a side effect.
#
# Two queries are run per compound. The original used "<name> AND malaria"
# alone; many relevant papers name the parasite and not the disease, so
# "<name> AND Plasmodium" is run as well and the union is kept. Record counts
# are reported separately so the two are never conflated.
#
# Reads  : Results/am_hits_supplement<tag>.csv                 (script05)
#          Results/table_literature_grades<tag>.csv            (optional, kept)
# Writes : Data/CLUE_calculated/pubmed_abstracts<tag>/pubmed_abstracts_<name>.txt
#          Results/table_literature_search<tag>.csv
#          Results/table_literature_grades<tag>.csv
#
# Needs network access, so it runs on the laptop, not the cluster.
# Expect a few minutes: one request per compound per query, rate limited.
# ---------------------------------------------------------------------------

library(tibble)
library(dplyr)

source(here::here("Rscripts", "config.R"))
source(here::here("Rscripts", "utils.R"))

if (!requireNamespace("easyPubMed", quietly = TRUE))
  stop("easyPubMed is not installed")

tag <- gene_space_tag()

#' Which hits to search. "all" covers every predicted hit; "touchstone"
#' reproduces the original, which searched only the Touchstone subset.
SEARCH_SET <- "all"

#' Re-query compounds whose abstract file already exists. FALSE makes the
#' script resumable after an interrupted run; TRUE forces a fresh search,
#' which is what you want when deliberately repeating it after a year.
FORCE_RESEARCH <- FALSE

#' Seconds between requests. NCBI permits 3 requests/second unaided and 10
#' with an API key; this stays well inside the unaided limit.
REQUEST_DELAY <- 0.4

#' Optional NCBI API key, read from the environment and never written into
#' this file or any output. Set it in ~/.Renviron as NCBI_API_KEY=...
NCBI_API_KEY <- Sys.getenv("NCBI_API_KEY")
if (!nzchar(NCBI_API_KEY)) NCBI_API_KEY <- NULL

#' Queries. %s is replaced by the compound name, quoted as a phrase.
QUERY_TEMPLATES <- c(
  malaria    = '"%s" AND malaria',
  plasmodium = '"%s" AND Plasmodium')

SEARCH_DATE <- format(Sys.Date(), "%Y-%m-%d")

ABSTRACT_DIR <- file.path(DATA_CALC, paste0("pubmed_abstracts", tag))
dir.create(ABSTRACT_DIR, recursive = TRUE, showWarnings = FALSE)

## ---------------------------------------------------------------------------
## 1. The compounds to search
## ---------------------------------------------------------------------------

message("[1/4] reading the hit list")

hits_file <- file.path(RESFOLDER, paste0("am_hits_supplement", tag, ".csv"))
if (!file.exists(hits_file))
  stop("missing ", hits_file, " -- run script05 first")
hits <- read.csv(hits_file, stringsAsFactors = FALSE)

if (SEARCH_SET == "touchstone") hits <- hits[hits$TS == "yes", ]

# PubMed is searched on the display name. drug_name_small has punctuation and
# spaces stripped ("cyclosporина" -> "cyclosporina"), which would not match.
hits$search_name <- hits$cmap_name
unnamed <- is.na(hits$search_name) | !nzchar(hits$search_name)
if (any(unnamed)) {
  warning(sum(unnamed), " hit(s) have no cmap_name and cannot be searched: ",
          paste(hits$drug_name_small[unnamed], collapse = ", "), call. = FALSE)
  hits <- hits[!unnamed, ]
}

message(sprintf("  %d compounds to search (%s), gene space tag '%s'",
                nrow(hits), SEARCH_SET, ifelse(nzchar(tag), tag, "(none)")))
message(sprintf("  search date: %s", SEARCH_DATE))

## ---------------------------------------------------------------------------
## 2. Query PubMed
## ---------------------------------------------------------------------------

message("[2/4] querying PubMed")

#' One query. Returns the record count and the PMIDs, or NULL on failure.
pubmed_query <- function(query) {
  Sys.sleep(REQUEST_DELAY)
  tryCatch({
    res <- easyPubMed::get_pubmed_ids(query, api_key = NCBI_API_KEY)
    list(n     = as.numeric(res$Count),
         pmids = unlist(res$IdList, use.names = FALSE),
         handle = res)
  }, error = function(e) {
    warning("query failed: ", query, " (", conditionMessage(e), ")",
            call. = FALSE)
    NULL
  })
}

abstract_path <- function(name)
  file.path(ABSTRACT_DIR, paste0("pubmed_abstracts_", name, ".txt"))

rows <- vector("list", nrow(hits))

for (i in seq_len(nrow(hits))) {
  nm <- hits$search_name[i]
  out_file <- abstract_path(nm)

  if (file.exists(out_file) && !FORCE_RESEARCH) {
    message(sprintf("  %3d/%d  %-28s abstracts already present, skipping",
                    i, nrow(hits), nm))
    rows[[i]] <- data.frame(
      drug_name_small = hits$drug_name_small[i],
      cmap_name = nm, touchstone = hits$TS[i],
      n_malaria = NA_real_, n_plasmodium = NA_real_, n_unique = NA_real_,
      search_date = NA_character_, status = "skipped")
    next
  }

  counts <- setNames(rep(NA_real_, length(QUERY_TEMPLATES)),
                     names(QUERY_TEMPLATES))
  pmids <- character(0)
  handles <- list()
  failed <- FALSE

  for (qn in names(QUERY_TEMPLATES)) {
    q <- sprintf(QUERY_TEMPLATES[[qn]], nm)
    r <- pubmed_query(q)
    if (is.null(r)) { failed <- TRUE; next }
    counts[[qn]] <- r$n
    if (r$n > 0) {
      pmids <- union(pmids, r$pmids)
      handles[[qn]] <- r$handle
    }
  }

  n_unique <- length(pmids)
  message(sprintf("  %3d/%d  %-28s malaria %5s  plasmodium %5s",
                  i, nrow(hits), nm,
                  format(counts[["malaria"]]), format(counts[["plasmodium"]])))

  # Write the abstracts of whichever queries returned records. The two
  # queries overlap heavily, so each is written under its own banner rather
  # than attempting to merge records.
  if (length(handles) > 0) {
    con <- file(out_file, open = "wt")
    writeLines(c(nm,
                 paste("searched:", SEARCH_DATE),
                 strrep("=", 27)), con)
    for (qn in names(handles)) {
      txt <- tryCatch(
        easyPubMed::fetch_pubmed_data(handles[[qn]], format = "abstract"),
        error = function(e) {
          warning("fetch failed for ", nm, " / ", qn, call. = FALSE); NULL
        })
      if (is.null(txt)) next
      txt[txt == ""] <- "\n"
      writeLines(c("", paste("query:", sprintf(QUERY_TEMPLATES[[qn]], nm)),
                   strrep("-", 27), paste(txt, collapse = "")), con)
      Sys.sleep(REQUEST_DELAY)
    }
    writeLines(strrep("=", 27), con)
    close(con)
  }

  rows[[i]] <- data.frame(
    drug_name_small = hits$drug_name_small[i],
    cmap_name = nm, touchstone = hits$TS[i],
    n_malaria = counts[["malaria"]], n_plasmodium = counts[["plasmodium"]],
    n_unique = n_unique, search_date = SEARCH_DATE,
    status = if (failed) "partial" else "searched")
}

search_tbl <- do.call(rbind, rows)

## ---------------------------------------------------------------------------
## 3. Search summary
## ---------------------------------------------------------------------------

message("[3/4] writing the search summary")

searched <- search_tbl[search_tbl$status != "skipped", ]
if (nrow(searched) > 0)
  message(sprintf("  %d of %d compounds returned at least one record",
                  sum(searched$n_unique > 0), nrow(searched)))
if (any(search_tbl$status == "skipped"))
  message(sprintf("  %d skipped (abstracts present; set FORCE_RESEARCH to redo)",
                  sum(search_tbl$status == "skipped")))
if (any(search_tbl$status == "partial"))
  warning(sum(search_tbl$status == "partial"),
          " compound(s) had a query fail; counts are incomplete", call. = FALSE)

save_table(search_tbl, paste0("table_literature_search", tag))

## ---------------------------------------------------------------------------
## 4. Evidence grading
## ---------------------------------------------------------------------------
## Record counts are not evidence: a hit on "quinine AND malaria" says nothing
## about whether the compound was tested against the parasite. The grade is
## assigned by reading the abstracts, so this step only maintains the table.
##
## Grades:
##   A   in vivo or clinical antimalarial activity
##   B   in vitro activity against parasite growth
##   C   activity against a parasite target only, no whole-organism assay
##   D   evidence for an analogue, not this compound
##   E   records retrieved but none showing antimalarial evidence
##   NS  no records retrieved
##
## Existing grades are preserved; new compounds are appended with an empty
## grade for you to fill in. Nothing here overwrites a judgement you have
## already made.

message("[4/4] updating the evidence table")

grades_file <- file.path(RESFOLDER, paste0("table_literature_grades", tag, ".csv"))

grades <- data.frame(
  drug_name_small = search_tbl$drug_name_small,
  cmap_name       = search_tbl$cmap_name,
  touchstone      = search_tbl$touchstone,
  n_unique        = search_tbl$n_unique,
  evidence        = NA_character_,
  evidence_note   = NA_character_,
  reference       = NA_character_,
  graded_on       = NA_character_,
  stringsAsFactors = FALSE)

# Compounds with no records need no reading.
grades$evidence[!is.na(grades$n_unique) & grades$n_unique == 0] <- "NS"

if (file.exists(grades_file)) {
  old <- read.csv(grades_file, stringsAsFactors = FALSE)
  keep <- match(grades$drug_name_small, old$drug_name_small)
  for (col in c("evidence", "evidence_note", "reference", "graded_on")) {
    if (!col %in% names(old)) next
    carried <- old[[col]][keep]
    grades[[col]] <- ifelse(is.na(carried) | !nzchar(carried),
                            grades[[col]], carried)
  }
  n_carried <- sum(!is.na(grades$evidence[!is.na(keep)]))
  n_new <- sum(is.na(keep))
  message(sprintf("  carried %d existing grade(s) forward, %d new compound(s)",
                  n_carried, n_new))

  # Compounds graded before but no longer hits: keep them in a separate file
  # rather than discarding work.
  dropped <- old[!old$drug_name_small %in% grades$drug_name_small, , drop = FALSE]
  if (nrow(dropped) > 0) {
    save_table(dropped, paste0("table_literature_grades_dropped", tag))
    message(sprintf("  %d previously graded compound(s) are no longer hits",
                    nrow(dropped)))
  }
} else {
  message("  no existing grades; starting a new table")
}

ungraded <- sum(is.na(grades$evidence) | !nzchar(grades$evidence))
save_table(grades, paste0("table_literature_grades", tag))

message(sprintf("\n  %d compound(s) still need a grade assigned by reading",
                ungraded))
message(sprintf("  abstracts are in %s", ABSTRACT_DIR))
