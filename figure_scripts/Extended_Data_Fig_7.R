## ============================================================================
## Extended_Data_Fig_7.R -- Extended Data Fig. 7: where the probability of
## rescue is gained along each axis, one grid step at a time.
##   A, B     change in P(rescue) over one grid step, along stability and eta
## The four single-parameter-set examples that used to form row 2 (C-F) moved to
## Fig. 5 (panels A-D) on 2026-12-02, so the reader meets the spread in the
## midpoints before the aligned means that remove it.
## The band composition at each grid value (imperfect_treg_composition() in
## lib/fig_imperfect_treg.R) is the one view that shows the mass sitting at
## exactly 0 and exactly 1, which a quantile fan cannot; it is left out because
## the text gives those fractions as numbers.
## in : ./data/fig05_switch_prob_cells.rds, ./data/fig05_switch_prob_units.rds,
##      ./data/fig05_units_*.rds, ./data/rescue_*.rds
## out: ./figures/extended_data/Extended_Data_Fig_7.png
## RUN: Rscript figure_scripts/Extended_Data_Fig_7.R      (no integration; seconds)
## ============================================================================
SRC = Sys.getenv("SRC", "."); setwd(SRC)
source("./lib/fig_imperfect_treg.R")
P = imperfect_treg_panels("")
## the shared grey scale travels with whichever panel carries it, so it is moved
## off A and onto B to keep it at the right-hand edge of the figure
fig = (P$pC + labs(title = imp_ttl("A", IMP_T$C)) + theme(legend.position = "none") |
       P$pB + labs(title = imp_ttl("B", IMP_T$B)) + theme(legend.position = "right"))
imperfect_treg_write(fig, "./figures/extended_data/Extended_Data_Fig_7.png",
                     IMP_FIG_W * 0.84, IMP_FIG_H * 0.59)
