# Diagnostic: is the cross-product (cid + rid) hyperslab what makes
# script03 slow? Not part of the pipeline; safe to delete afterwards.

GCTX_FILE <- "/bigdisk/users/alovrics/Projects/Malaria/Data/CLUE/level5_beta_trt_cp_n720216x12328.gctx"
GENEINFO  <- "Data/CLUE/geneinfo_beta.txt"

suppressMessages(library(cmapR))
stopifnot(file.exists(GCTX_FILE), file.exists(GENEINFO))

geneinfo <- read.table(GENEINFO, sep = "\t", header = TRUE, quote = "")
row_meta <- read_gctx_meta(GCTX_FILE, dim = "row")
col_meta <- read_gctx_meta(GCTX_FILE, dim = "column")
rows <- match(geneinfo$gene_id[geneinfo$feature_space == "best inferred"],
              row_meta[[1]])
rows <- rows[!is.na(rows)]

set.seed(1)
n <- nrow(col_meta)
c1000 <- sort(sample.int(n, 1000))
c3000 <- sort(sample.int(n, 3000))

timeit <- function(label, expr) {
  message(sprintf("[%s] start: %s", format(Sys.time(), "%H:%M:%S"), label))
  tm <- system.time(x <- force(expr))
  message(sprintf("[%s] done : %s  -- %.1f s elapsed, dim %s",
                  format(Sys.time(), "%H:%M:%S"), label, tm[["elapsed"]],
                  paste(dim(x@mat), collapse = " x ")))
  rm(x); gc(verbose = FALSE)
  invisible(NULL)
}

message(sprintf("rows selected: %d of %d", length(rows), nrow(row_meta)))

timeit("1000 cols, WITH rid (what the job does)",
       suppressMessages(parse_gctx(GCTX_FILE, cid = c1000, rid = rows)))
timeit("1000 cols, no rid",
       suppressMessages(parse_gctx(GCTX_FILE, cid = c1000)))
timeit("3000 cols, no rid (full batch)",
       suppressMessages(parse_gctx(GCTX_FILE, cid = c3000)))

message("benchmark finished")
