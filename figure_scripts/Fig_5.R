## ============================================================================
## Fig_5.R -- Fig. 5: what single parameter sets look like, and how the
## probability of rescue responds to Treg phenotypic stability and to antigen
## specificity once each curve is aligned on its own midpoint.
##   A-D   four single simulations, both marginals against the axis value, with
##         a rule at each curve's own midpoint; ordered by the stability
##         midpoint. This is the spread that E and F remove, so the reader meets
##         the alignment problem before the aligned means.
##   E, F  the two marginals of P(rescue), each parameter set shifted onto the
##         midpoint of its own rise before averaging, drawn where at least TRIM
##         of the curves are defined (the unaligned versions are Extended Data
##         Fig. 6)
## Until 2026-11-23 the aligned row was stacked over the evolutionary timeline as
## panel C; the timeline is now Fig. 6 on its own, a schematic drawn by hand
## in BioRender from literature dates and kept as the image figures/main/Fig_6.png.
## The four examples formed row 2 of Extended Data Fig. 7 until 2026-12-02.
## in : ./data/fig05_switch_prob_cells.rds, ./data/fig05_switch_prob_units.rds,
##      ./data/fig05_units_*.rds, ./data/fig05_units.csv, ./data/rescue_*.rds
## out: ./figures/main/Fig_5.png
## RUN: Rscript figure_scripts/Fig_5.R      (no integration; seconds)
##      EXAMPLES=389,151,203,195 Rscript figure_scripts/Fig_5.R
## ============================================================================
SRC = Sys.getenv("SRC", "."); setwd(SRC)
## Fig. 5 is reproduced larger than the Extended Data figures that share this
## drawing code, so it carries a larger base type size. BASE_SIZE set in the
## environment still wins, and Extended Data Figs. 6 and 7 keep the default 13.
if (!nzchar(Sys.getenv("BASE_SIZE"))) Sys.setenv(BASE_SIZE = "17")
source("./lib/fig_imperfect_treg.R")
IDS = as.integer(strsplit(Sys.getenv("EXAMPLES", "389,151,203,195"), ",")[[1]])
S = imperfect_treg_shape_data("", trim = as.numeric(Sys.getenv("TRIM", "0.6")))
stopifnot(all(IDS %in% S$units))
cat(sprintf("[Fig. 5] %d parameter sets | %s\n", length(S$units),
            paste(S$lims[, sprintf("%s %+.2f to %+.2f", axis, lo, hi)], collapse = " | ")))
## the examples sit above the aligned means: the reader sees the midpoints
## sitting in different places before seeing what alignment does about it
fig = imperfect_treg_examples(S, IDS, LETTERS[1:4]) /
      imperfect_treg_tworow_aligned(S, letters = c("E", "F")) +
      patchwork::plot_layout(heights = c(1, 1.5))
imperfect_treg_write(fig, "./figures/main/Fig_5.png",
                     IMP_FIG_W * 0.84, IMP_FIG_H * 0.81)
