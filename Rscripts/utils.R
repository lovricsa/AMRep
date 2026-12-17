# ---------------------------------------------------------------------------
# utils.R
#
# Helper functions shared across the pipeline.
#
# Trimmed from the laptop version of utils.R, which had already dropped
# gseaScores(), distES() and distES2() (superseded by simES + RCSM::ZhangScore).
# Additionally removed here as unused: distmatrix2vector() (equivalent to
# convert_dist2vector), singleconvert()/convert2M(), and the commented-out
# shift_legend(). All of them remain in data-raw/original_scripts/utils.R if
# a later script turns out to need them.
#
# write_gmt() is cmapR's, not defined here; scripts that write GMT files load
# cmapR.
# ---------------------------------------------------------------------------

## ---------------------------------------------------------------------------
## Names
## ---------------------------------------------------------------------------

#' Canonical lowercase compound name: lowercase, punctuation and spaces
#' stripped. The join key used across every script.
drug2lower <- function(drug) {
  lower <- tolower(gsub("[^[:alnum:] ]", "", drug))
  gsub(" ", "", lower, fixed = TRUE)
}

## ---------------------------------------------------------------------------
## Rank matrices and mock log-fold changes
## ---------------------------------------------------------------------------
## RCSM's scoring functions expect a log-fold-change matrix. The aggregated
## signatures are ranks, so they are mapped to a signed pseudo-LFC: genes in
## the top or bottom third keep their distance from the centre rank, the
## middle third is flattened to zero.

#' Vectorised. Identical to the original element-by-element loop.
rankvectorTomockLFC <- function(rankVector, topperc = 0.33, bottomperc = 0.33) {
  n   <- length(rankVector)
  sel <- rankVector <= topperc * (n + 1) |
         rankVector >= (1 - bottomperc) * (n + 1)
  unname(((n + 1) / 2 - rankVector) * sel)
}

#' Vectorised over the whole matrix; dimnames preserved.
rankmatrixTomockLFC <- function(rankMatrix, topperc = 0.33, bottomperc = 0.33) {
  n   <- nrow(rankMatrix)
  sel <- rankMatrix <= topperc * (n + 1) |
         rankMatrix >= (1 - bottomperc) * (n + 1)
  out <- ((n + 1) / 2 - rankMatrix) * sel
  storage.mode(out) <- "double"
  dimnames(out) <- dimnames(rankMatrix)
  out
}

## ---------------------------------------------------------------------------
## Zhang similarity between aggregated signatures
## ---------------------------------------------------------------------------

#' Zhang similarity between the columns of two rank matrices.
#'
#' For each column of `dmx1` the top and bottom `num_genes` genes form an
#' up/down query set, which is scored against every column of `dmx2`. The
#' score is asymmetric, so it is computed both ways and averaged.
#'
#' Identical in result to the original, with two changes:
#'   * `rankmatrixTomockLFC()` is computed once per direction instead of once
#'     per column of `dmx1`. The original recomputed the same matrix on every
#'     iteration, which dominated the runtime.
#'   * `lfc1` / `lfc2` accept a precomputed conversion, so a caller working in
#'     chunks converts the full matrix once rather than once per chunk.
#'
#' @param dmx1,dmx2 rank matrices, genes x compounds, with row and column
#'   names. `dmx2 = NULL` scores `dmx1` against itself.
#' @param num_genes size of the up and down query sets.
#' @param simfunction an RCSM scoring function taking (refMatrix, up, down).
#' @param lfc1,lfc2 optional precomputed `rankmatrixTomockLFC()` of each.
#' @return matrix, rows named for `dmx1`'s columns, columns for `dmx2`'s.
simES <- function(dmx1, dmx2 = NULL, num_genes = 50,
                  simfunction = RCSM::ZhangScore,
                  lfc1 = NULL, lfc2 = NULL) {

  if (is.null(dmx2)) {
    dmx2 <- dmx1
    if (is.null(lfc2)) lfc2 <- lfc1
  }
  if (is.null(colnames(dmx1)) || is.null(colnames(dmx2)))
    stop("the drug matrix needs column names")
  if (is.null(rownames(dmx1)) || is.null(rownames(dmx2)))
    stop("the drug matrix needs row names (gene symbols)")

  if (is.null(lfc1)) lfc1 <- rankmatrixTomockLFC(dmx1)
  if (is.null(lfc2)) lfc2 <- rankmatrixTomockLFC(dmx2)
  stopifnot(identical(dim(lfc1), dim(dmx1)),
            identical(dim(lfc2), dim(dmx2)))

  one_direction <- function(query_ranks, ref_lfc) {
    out <- matrix(0, nrow = ncol(query_ranks), ncol = ncol(ref_lfc),
                  dimnames = list(colnames(query_ranks), colnames(ref_lfc)))
    genes <- rownames(query_ranks)
    for (ri in seq_len(ncol(query_ranks))) {
      v <- query_ranks[, ri]
      # rank 1 is the most over-expressed gene
      top_thr    <- sort(v, decreasing = FALSE)[num_genes]
      bottom_thr <- sort(v, decreasing = TRUE)[num_genes]
      gs_up   <- genes[v <= top_thr]
      gs_down <- genes[v >= bottom_thr]
      cres <- simfunction(ref_lfc, gs_up, gs_down,
                          permuteNum = 1, pAdjMethod = "BH", mcCore = 1)
      out[ri, ] <- cres[, 1]
    }
    out
  }

  orig     <- one_direction(dmx1, lfc2)
  reversed <- one_direction(dmx2, lfc1)

  es.sim <- (orig + t(reversed)) / 2
  rownames(es.sim) <- colnames(dmx1)
  colnames(es.sim) <- colnames(dmx2)
  es.sim
}

## ---------------------------------------------------------------------------
## Compound annotation
## ---------------------------------------------------------------------------

#' Keep the best-annotated BRD id per compound name.
#'
#' The fifth character of a BRD id encodes how well the structure is known:
#' K (known), A (ambiguous), U (unknown), M (mixture), preferred in that order.
#'
#' GUARD: the original indexed `tmp_tbl[2:nrow(tmp_tbl), ]` unconditionally.
#' With a single surviving row that is `2:1`, i.e. rows 2 and 1, which flags
#' the only candidate for removal.
retain_best_BRDIDs <- function(allinfo,
                               common_name = "pert_iname",
                               important_columns = c("pert_id", "pert_iname"),
                               dupl_folder = getwd(),
                               additional_ordering = "pubchem_cid",
                               writeDuplicates = FALSE) {

  allinfo <- as.data.frame(allinfo, stringsAsFactors = FALSE)
  allinfo$str1 <- substr(allinfo$pert_id, 5, 5)

  if (important_columns[1] == "all") important_columns <- colnames(allinfo)
  allinfo$all <- apply(allinfo[, important_columns, drop = FALSE], 1,
                       paste, collapse = "_")

  tdi <- which(duplicated(allinfo$all))
  if (length(tdi) > 0) allinfo <- allinfo[-tdi, ]

  di   <- duplicated(allinfo[[common_name]])
  tmp  <- tibble::tibble(str1 = c("K", "A", "U", "M"))
  omit <- integer(0)

  for (cname in unique(allinfo[[common_name]][di])) {
    ci <- which(allinfo[[common_name]] == cname)

    tmp_tbl <- dplyr::left_join(tmp, tibble::as_tibble(allinfo[ci, ]),
                                by = c("str1" = "str1"))
    ni <- which(is.na(tmp_tbl[[common_name]]))
    if (length(ni) > 0) tmp_tbl <- tmp_tbl[-ni, ]
    if (nrow(tmp_tbl) == 0) next

    if (!is.null(additional_ordering) &&
        additional_ordering %in% names(tmp_tbl)) {
      ri <- which(tmp_tbl[[additional_ordering]] != "-666")
      tmp_tbl <- tmp_tbl[c(ri, setdiff(seq_len(nrow(tmp_tbl)), ri)), ]
    }

    if (nrow(tmp_tbl) > 1) {
      losers <- tmp_tbl$all[-1]
      omit <- c(omit, which(allinfo$all %in% losers))
    }

    si <- which(duplicated(tmp_tbl$canonical_smiles))
    if (length(si) > 0) tmp_tbl <- tmp_tbl[-si, ]
    if (nrow(tmp_tbl) > 1 && writeDuplicates) {
      utils::write.table(
        tmp_tbl[, c("canonical_smiles", "pert_id", common_name)],
        file = file.path(dupl_folder, paste0(cname, ".smiles")),
        row.names = FALSE, col.names = FALSE, quote = FALSE, sep = "\t")
    }
  }

  if (length(omit) == 0) allinfo else allinfo[-unique(omit), ]
}

## ---------------------------------------------------------------------------
## Matrices to vectors
## ---------------------------------------------------------------------------

#' Strict lower triangle of a square matrix, as a vector, in column order.
#'
#' NOTE: this drops every NA, not only the masked triangle, so a matrix with
#' missing values off the diagonal yields a shorter vector than n(n-1)/2.
#' The hit threshold in script09 is a quantile of this output, so a silently
#' shortened vector would move it.
convert_dist2vector <- function(distancemx) {
  distancemx[upper.tri(distancemx, diag = TRUE)] <- NA
  v <- as.vector(distancemx)
  v[!is.na(v)]
}

## ---------------------------------------------------------------------------
## ROCS / ScreenMD output helpers
## ---------------------------------------------------------------------------

#' Strip the trailing conformer and run suffixes from a ROCS target name.
obtain_target <- function(extended_target) {
  tgl <- strsplit(extended_target, split = "_")[[1]]
  paste(tgl[seq_len(length(tgl) - 2)], collapse = "_")
}

obtain_run_num <- function(filename, fsplit = "_", fpattern = "run") {
  prefix <- strsplit(filename, split = fsplit, fixed = TRUE)[[1]][1]
  gsub(fpattern, "", prefix, fixed = TRUE)
}

remove_wart_num <- function(inname) {
  strsplit(inname, split = "_", fixed = TRUE)[[1]][1]
}

#' Read one ROCS report file.
#'
#' GUARD: the original read `file.path(opt$infolder, frfile)` -- two globals
#' that were not its arguments, so it ignored `fpath` entirely and depended on
#' whatever the calling script happened to have in scope. It now reads the
#' path it is given.
readROCSoutput <- function(fpath) {
  tryCatch({
    header <- scan(fpath, what = character(), sep = "\t", nlines = 1,
                   quiet = TRUE)
    tmp <- utils::read.table(fpath, sep = "\t", row.names = NULL,
                             comment.char = "", header = FALSE, skip = 1)
    indata <- tibble::as_tibble(tmp[, c(1, 2, 4)])
    colnames(indata) <- header[c(1, 2, 4)]
    indata
  },
  error = function(cond) {
    message("could not read ", fpath, ": ", conditionMessage(cond)); NULL
  },
  warning = function(cond) {
    message("warning reading ", fpath, ": ", conditionMessage(cond)); NULL
  })
}

select_intersection <- function(intible, inmolecules, colname) {
  intible[intible[[colname]] %in% inmolecules, ]
}

## ---------------------------------------------------------------------------
## Reshaping for the hit heatmaps
## ---------------------------------------------------------------------------

#' Long pairwise similarity table -> antimalarials x hits wide tibble.
#'
#' GUARD: the original pivoted the filtered table as it stood. The tables it
#' is called with (cfp_simil, rocs_simil) also carry a `both_drugs` column,
#' and pivot_wider() treats every column it is not told about as an
#' identifier, so `both_drugs` became one and the result had a row per pair
#' instead of a row per antimalarial, mostly NA. Only the three columns the
#' pivot needs are kept.
obtain_heat_tibble <- function(simil_tibble, am_drugs, hit_drugs,
                               simil_name = "CFP") {
  stopifnot(all(c("drug1", "drug2", simil_name) %in% names(simil_tibble)))
  simil_tibble <- simil_tibble[, c("drug1", "drug2", simil_name)]

  trans <- simil_tibble
  trans$drug1 <- simil_tibble$drug2
  trans$drug2 <- simil_tibble$drug1
  long <- dplyr::bind_rows(simil_tibble, trans)
  long <- long[!duplicated(long[, c("drug1", "drug2")]), ]

  filtered <- long[long$drug1 %in% am_drugs & long$drug2 %in% hit_drugs, ]
  wide <- tidyr::pivot_wider(filtered, names_from = "drug2",
                             values_from = dplyr::all_of(simil_name))
  names(wide)[names(wide) == "drug1"] <- "am_drug"

  list(heat_tibble = wide,
       missing_hit = hit_drugs[!hit_drugs %in% colnames(wide)],
       missing_am  = am_drugs[!am_drugs %in% wide$am_drug])
}
