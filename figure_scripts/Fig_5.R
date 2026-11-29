## ============================================================================
## Fig_5.R -- Fig. 5: how the probability of rescue responds to Treg phenotypic
## stability and to antigenic specificity.
##   A, B  the two marginals of P(rescue), each combination shifted onto the
##         midpoint of its own rise before averaging, drawn where at least TRIM
##         of the curves are defined (the unaligned versions are Extended Data
##         Fig. 6)
## Until 2026-11-23 this row was stacked over the evolutionary timeline as
## panel C; the timeline is now Fig. 6 on its own, a schematic drawn by hand
## in BioRender from literature dates and kept as the image figures/main/Fig_6.png.
## in : ./data/fig05_switch_prob_cells.rds, ./data/fig05_switch_prob_units.rds,
##      ./data/fig05_units_*.rds, ./data/fig05_units.csv, ./data/rescue_*.rds
## out: ./figures/main/Fig_5.png
## RUN: Rscript figure_scripts/Fig_5.R      (no integration; seconds)
## ============================================================================
SRC = Sys.getenv("SRC", "."); setwd(SRC)
source("./lib/fig_imperfect_treg.R")
S = imperfect_treg_shape_data("", trim = as.numeric(Sys.getenv("TRIM", "0.6")))
cat(sprintf("[Fig. 5] %d combinations | %s\n", length(S$units),
            paste(S$lims[, sprintf("%s %+.2f to %+.2f", axis, lo, hi)], collapse = " | ")))
imperfect_treg_write(imperfect_treg_tworow_aligned(S, letters = c("A", "B")),
                     "./figures/main/Fig_5.png",
                     IMP_FIG_W * 0.499, IMP_FIG_H * 0.31)

