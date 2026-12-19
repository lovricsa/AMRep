# ---------------------------------------------------------------------------
# script11_figure1.R
#
# Figure 1: from public expression signatures to confirmed antimalarial
# activity. Four panels:
#   a  signature selection cascade          (Results/table_selection_counts.csv)
#   b  MoA benchmark set                    (Results/table_benchmark_counts.csv)
#   c  repurposing screen                   (Results/table_screen_funnel.csv)
#   d  published evidence for the TS hits   (Results/table_literature_evidence.csv)
#
# EVERY NUMBER IN THE FIGURE COMES FROM SECTION 1 BELOW. Panels a and b read
# tables written by script01 and script02. Panels c and d read tables that are
# created here with current values if they do not yet exist, so that editing
# one CSV - or regenerating it from a later script - updates the figure with
# no change to the plotting code.
#
# Writes: Figures/figure1.png
#         Results/table_screen_funnel.csv        (if absent)
#         Results/table_literature_evidence.csv  (if absent)
# ---------------------------------------------------------------------------

library(ggplot2)
library(dplyr)
library(cowplot)

source(here::here("Rscripts", "config.R"))

## ===========================================================================
## 0. Options
## ===========================================================================

#' Panel c denominator.
#'   TRUE  - include the four compounds from the earlier screens
#'           (doxorubicin, methoxyellipticine, cyclosporin A, ivermectin):
#'           25 tested, 13 active
#'   FALSE - this study's screen only: 21 tested, 10 active
INCLUDE_PRIOR_SCREEN <- TRUE

#' Set TRUE to overwrite the editable tables with the values coded below.
#' Leave FALSE so that a rerun of the literature search is not discarded.
REWRITE_EDITABLE_TABLES <- FALSE

OUT_WIDTH_CM  <- 18.3   # 183 mm, a full journal page width
OUT_HEIGHT_CM <- 15.2

## Colours. BLUE is the neutral series, FOCAL marks the experimental result and
## the strongest evidence class, greys mark absence of evidence.
BLUE  <- "#3C6E9F"; DARK  <- "#1F3B57"; GREY  <- "#8C8C8C"
FOCAL <- "#C4452F"; PALE  <- "#7CA3C4"; PALER <- "#B3C8DA"; LGREY <- "#C9C9C9"

BASE_SIZE <- 9        # title, axis titles
ANN_SIZE  <- 7 / .pt  # annotations, in geom_text units

## ===========================================================================
## 1. Inputs - edit here, not below
## ===========================================================================

read_or_create <- function(file, default) {
  if (file.exists(file) && !REWRITE_EDITABLE_TABLES) return(read.csv(file))
  utils::write.csv(default, file, row.names = FALSE)
  message("  wrote editable table: ", basename(file))
  default
}

## ---- panel a: written by script01 -----------------------------------------
sel <- read.csv(file.path(RESFOLDER, "table_selection_counts.csv"))
# Short labels for the figure, in the order script01 writes the steps.
panel_a_labels <- c("All Level 5 signatures", "Core cell line", "High quality",
                    "TAS ≥ 0.2", "Known structure", "≥ 5 signatures")
stopifnot(nrow(sel) == length(panel_a_labels))

## ---- panel b: written by script02 -----------------------------------------
bench <- read.csv(file.path(RESFOLDER, "table_benchmark_counts.csv"))
panel_b_labels <- c("Drug Repurposing Hub", "MoA + target annotated",
                    "Shares an annotation", "Selected CMap compound")
stopifnot(nrow(bench) == length(panel_b_labels))
# Pair statistics printed in panel b; written by script02 to the console.
BENCH_PAIRS    <- 315615
BENCH_POS_PCT  <- 1.05

## ---- panel c: the screen --------------------------------------------------
## Replaced automatically once the hit-selection script writes this table.
screen_default <- data.frame(
  stage        = c("Screened *in silico*", "Hits (similarity > 0.74)",
                   "Tested *in vitro*", "Active against<br>*P. falciparum* 3D7"),
  n_this_study = c(1808, 72, 21, 10),
  n_with_prior = c(1808, 72, 25, 13),
  stringsAsFactors = FALSE)
screen <- read_or_create(file.path(RESFOLDER, "table_screen_funnel.csv"),
                         screen_default)
screen$n <- if (INCLUDE_PRIOR_SCREEN) screen$n_with_prior else screen$n_this_study

# Annotations under specific bars. Change the text, or set to NA to drop.
SCREEN_NOTE_HITS   <- "34 Touchstone"
SCREEN_NOTE_ACTIVE <- "best IC50 11 nM"

## ---- panel d: literature evidence ----------------------------------------
## Grades, strongest first. Regenerate this table when the PubMed search is
## rerun: the search date below is printed in the panel so that the figure
## always states how current the evidence is.
LITERATURE_SEARCH_DATE <- "December 2025"

evidence_default <- data.frame(
  grade = c("*In vivo* or clinical", "*In vitro* growth", "Parasite target only",
            "Close analogue only", "No evidence found", "No PubMed record"),
  n     = c(6, 6, 3, 1, 5, 13),
  fill  = c(FOCAL, BLUE, PALE, PALER, LGREY, LGREY),
  stringsAsFactors = FALSE)
evidence <- read_or_create(file.path(RESFOLDER, "table_literature_evidence.csv"),
                           evidence_default)

## ===========================================================================
## 2. Plot helpers
## ===========================================================================

# ggtext renders the *italics* in the labels. Without it, the asterisks are
# stripped and the labels are drawn plain.
has_ggtext <- requireNamespace("ggtext", quietly = TRUE)
plain <- function(x) gsub("\\*|<br>", c("", " ")[1], gsub("<br>", " ", x))
axis_text_y <- function()
  if (has_ggtext) ggtext::element_markdown(hjust = 1, size = BASE_SIZE)
  else element_text(hjust = 1, size = BASE_SIZE)

#' A horizontal bar panel. Bars are drawn as rectangles with an explicit left
#' edge, because geom_col() would start them at zero, which does not exist on
#' a log axis.
bar_panel <- function(df, xfloor, fills, title, xlab, log_scale = TRUE,
                      breaks = waiver(), labels = waiver(), limits = NULL) {
  df$y <- rev(seq_len(nrow(df)))
  p <- ggplot(df) +
    geom_rect(aes(xmin = xfloor, xmax = n, ymin = y - 0.3, ymax = y + 0.3),
              fill = fills) +
    scale_y_continuous(breaks = df$y,
                       labels = if (has_ggtext) df$label else plain(df$label),
                       expand = expansion(add = 0.55)) +
    labs(title = title, x = xlab, y = NULL) +
    theme_classic(base_size = BASE_SIZE) +
    theme(plot.title    = element_text(hjust = 0, size = BASE_SIZE),
          axis.text.y   = axis_text_y(),
          axis.ticks.y  = element_blank(),
          axis.line.y   = element_line(colour = "black"),
          axis.text.x   = element_text(size = BASE_SIZE - 2),
          plot.margin   = margin(4, 10, 4, 4))
  if (log_scale)
    p <- p + scale_x_log10(breaks = breaks, labels = labels, limits = limits,
                           expand = expansion(0))
  else
    p <- p + scale_x_continuous(breaks = breaks, limits = limits,
                                expand = expansion(0))
  p
}

## ===========================================================================
## 3. Panels
## ===========================================================================

## ---- a --------------------------------------------------------------------
a_df <- data.frame(label = panel_a_labels, n = sel$compounds,
                   sigs = sel$signatures, stringsAsFactors = FALSE)
a_df$y <- rev(seq_len(nrow(a_df)))
kfmt <- function(v) ifelse(v >= 1e6, sprintf("%.2fM", v / 1e6),
                    ifelse(v >= 1e3, sprintf("%.0fk", v / 1e3),
                           format(v, big.mark = ",")))
a_df$count_lab <- sprintf("%s cmpds · %s sigs",
                          format(a_df$n, big.mark = ",", trim = TRUE),
                          kfmt(a_df$sigs))
# Compounds excluded between consecutive steps.
a_drop <- data.frame(
  x = pmax(a_df$n[-nrow(a_df)], a_df$n[-1]) * 1.3,
  y = (a_df$y[-nrow(a_df)] + a_df$y[-1]) / 2,
  lab = sprintf("−%s", format(a_df$n[-nrow(a_df)] - a_df$n[-1],
                                   big.mark = ",", trim = TRUE)))
a_drop$lab[1] <- paste(a_drop$lab[1], "excluded")

pa <- bar_panel(a_df, xfloor = 1e3, fills = BLUE,
                title = "Signature selection",
                xlab = "Compounds retained (log scale)",
                breaks = c(1e3, 1e4, 1e5), labels = c("1k", "10k", "100k"),
                limits = c(1e3, 1.2e7)) +
  geom_text(aes(x = n * 1.3, y = y, label = count_lab), data = a_df,
            hjust = 0, size = ANN_SIZE, colour = DARK) +
  geom_text(aes(x = x, y = y, label = lab), data = a_drop,
            hjust = 0, size = ANN_SIZE, colour = GREY, fontface = "italic")

## ---- b --------------------------------------------------------------------
b_df <- data.frame(label = panel_b_labels, n = bench$compounds,
                   stringsAsFactors = FALSE)
b_df$y <- rev(seq_len(nrow(b_df)))
pb <- bar_panel(b_df, xfloor = 3e2, fills = BLUE,
                title = "Benchmark set for validation",
                xlab = "Compounds (log scale)",
                breaks = c(1e3, 1e4), labels = c("1k", "10k"),
                limits = c(3e2, 9e4)) +
  geom_text(aes(x = n * 1.35, y = y,
                label = format(n, big.mark = ",", trim = TRUE)), data = b_df,
            hjust = 0, size = ANN_SIZE + 0.3, colour = DARK, fontface = "bold") +
  annotate("text", x = 9e4, y = 0.62, hjust = 1, vjust = 0, size = ANN_SIZE,
           colour = GREY,
           label = sprintf("%s pairs\n%.2f%% share MoA + target",
                           format(BENCH_PAIRS, big.mark = ","), BENCH_POS_PCT))

## ---- c --------------------------------------------------------------------
c_df <- data.frame(label = screen$stage, n = screen$n, stringsAsFactors = FALSE)
c_df$y <- rev(seq_len(nrow(c_df)))
c_fill <- c(rep(BLUE, nrow(c_df) - 1), FOCAL)
pc <- bar_panel(c_df, xfloor = 5, fills = c_fill,
                title = "Repurposing screen",
                xlab = "Compounds (log scale)",
                breaks = c(10, 100, 1000), labels = c("10", "100", "1k"),
                limits = c(5, 3e4)) +
  geom_text(aes(x = n * 1.35, y = y,
                label = format(n, big.mark = ",", trim = TRUE)), data = c_df,
            hjust = 0, size = ANN_SIZE + 0.3, colour = DARK, fontface = "bold")
if (!is.na(SCREEN_NOTE_HITS))
  pc <- pc + annotate("text", x = c_df$n[2] * 1.35, y = c_df$y[2] - 0.34,
                      hjust = 0, size = ANN_SIZE, colour = GREY,
                      label = SCREEN_NOTE_HITS)
if (!is.na(SCREEN_NOTE_ACTIVE))
  pc <- pc + annotate("text", x = c_df$n[4] * 1.35, y = c_df$y[4] - 0.34,
                      hjust = 0, size = ANN_SIZE, colour = FOCAL,
                      label = SCREEN_NOTE_ACTIVE)

## ---- d --------------------------------------------------------------------
## Linear, not log: these six categories partition the 34 Touchstone hits, and
## a log axis would misrepresent a partition.
d_df <- data.frame(label = evidence$grade, n = evidence$n,
                   stringsAsFactors = FALSE)
d_df$y <- rev(seq_len(nrow(d_df)))
d_max <- max(d_df$n) * 1.25
pd <- bar_panel(d_df, xfloor = 0, fills = evidence$fill,
                title = "Published antimalarial evidence",
                xlab = "Touchstone hit compounds", log_scale = FALSE,
                breaks = scales::breaks_pretty(4), limits = c(0, d_max)) +
  geom_text(aes(x = n + d_max * 0.025, y = y, label = n), data = d_df,
            hjust = 0, size = ANN_SIZE + 0.3, colour = DARK, fontface = "bold") +
  annotate("text", x = d_max, y = 0.62, hjust = 1, vjust = 0,
           size = ANN_SIZE, colour = GREY,
           label = paste("PubMed search,", LITERATURE_SEARCH_DATE))

## ===========================================================================
## 4. Assemble and save
## ===========================================================================

fig1 <- plot_grid(pa, pb, pc, pd, ncol = 2, labels = c("a", "b", "c", "d"),
                  label_fontface = "bold", label_size = BASE_SIZE + 1,
                  hjust = 0, label_x = 0.005, rel_widths = c(1.12, 1))

ggsave(file.path(FIGFOLDER, "figure1.png"), fig1,
       width = OUT_WIDTH_CM, height = OUT_HEIGHT_CM, units = "cm", dpi = 400)
message("  -> Figures/figure1.png")

message("\nPanel c denominator: ",
        if (INCLUDE_PRIOR_SCREEN) "this study + earlier screens"
        else "this study only",
        sprintf("  (%d tested, %d active)", c_df$n[3], c_df$n[4]))
message("Panel d: ", sum(d_df$n), " Touchstone hits, literature searched ",
        LITERATURE_SEARCH_DATE)
