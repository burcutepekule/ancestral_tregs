## ============================================================================
## pipeline/06c_taueff_knockout.R -- the FEEDBACK-ONLY knockout experiment.
##
## WHY THIS EXISTS
## pipeline/06_effero_knockout.R sets eff_ko = 0, which zeroes g(L) and therefore
## ALL THREE terms g appears in: clearance of apoptotic cells g(M0+M1)Ea, clearance
## of necrotic cells g(M0+M1)En, and the efferocytosis-driven M1->M0 reversion
## fb = tau_eff*g*Ea*M1. That experiment removes efferocytosis as a whole and
## cannot separate debris clearance from the suppressive feedback.
##
## THIS SCRIPT isolates the feedback: tau_eff = 0 with g INTACT. Clearance of both
## pools is untouched; only fb vanishes. Unlike the eff_ko = 0 arm, this arm IS
## Kg-dependent (g still varies with Kg), so it is run at every Kg in KG_GRID,
## giving 7 arms per unit rather than one.
##
## PAIRING. It reuses the units of the eff_ko run verbatim
## (./data/effero_knockout_units.rds, 10,500 units, uid-matched to
## ./data/effero_knockout.rds), so intact / eff_ko=0 / tau_eff=0 are comparable
## unit by unit at matched Kg. Tregs are OFF throughout (theta_treg = 0).
##
## Everything else -- initial-condition fan, solver, tolerances, TMAX, the stored
## final state, the composite ruler -- matches 06 exactly.
##
## THE EXTRA UNITS OF PANELS F AND G. The same script, with UNITS_FILE set to the
## additional pathogenic units of pipeline/06b that pass the F/G gate (a low-burden
## basin at one or more Kg) and OUT_STEM set accordingly, produced the shipped
## ./data/taueff_fgx_combined.rds: 813 units x 7 Kg x 21 Eh0 = 119,511 rows. That
## table was run in rounds, so its uid is the id of the round that produced the
## row, not the unit's effero_fg_extra uid; figure_scripts/Fig_2.R matches the two
## tables on (batch, row_ind, beta_ros, r_L_P). See data/README.md.
##
## out: ./data/taueff_knockout.rds           (the assembled table, read by figure_scripts/Fig_2.R)
##      ./data/taueff_knockout_partNNN.rds   (chunk checkpoints; RESUME skips them)
##
## usage: N_CORES=8 Rscript pipeline/06c_taueff_knockout.R    (the production run,
##          10,500 units, 1,543,500 integrations)
##        N_CORES=8 CHUNK_SIZE=100 UNITS_FILE=<the qualifying extra units> \
##          OUT_STEM=./data/taueff_fgx_combined Rscript pipeline/06c_taueff_knockout.R
## ============================================================================
SRC = Sys.getenv("SRC", "."); setwd(SRC)
BRANCH = "sterile"
suppressMessages({library(data.table); library(deSolve); library(parallel)})
source("./lib/skeleton_defs.R")

KG_GRID    = c(15, 20, 25, 30, 35, 40, 45)
TMAX       = as.numeric(Sys.getenv("TMAX", "12000"))
PLP0_HERE  = 10
EH0_FAN    = seq(0, 99, length.out = 21)
N_CORES    = as.integer(Sys.getenv("N_CORES", "8"))
CHUNK_SIZE = as.integer(Sys.getenv("CHUNK_SIZE", "250"))
RESUME     = nzchar(Sys.getenv("RESUME", "1"))
OUT_STEM   = Sys.getenv("OUT_STEM", "./data/taueff_knockout")
UNITS_FILE = Sys.getenv("UNITS_FILE", "./data/effero_knockout_units.rds")

units = as.data.table(readRDS(UNITS_FILE))
stopifnot(nrow(units) > 0, all(c("batch","row_ind","beta_ros","r_L_P","uid") %in% names(units)))
units[, chunk := ((seq_len(.N) - 1L) %/% CHUNK_SIZE) + 1L]
NARM = length(KG_GRID)
cat(sprintf("[taueff-KO] %s units | %d arms (tau_eff=0 at each Kg, g intact) | Eh0 fan %d | Tregs OFF\n",
            format(nrow(units), big.mark=","), NARM, length(EH0_FAN)))
cat(sprintf("            Kg %s | PLP0 %g | TMAX %g | %s integrations on %d core(s)\n",
            paste(KG_GRID, collapse=","), PLP0_HERE, TMAX,
            format(nrow(units)*NARM*length(EH0_FAN), big.mark=","), N_CORES))

build_state = function(Eh0, pathogenic) {
  y = setNames(numeric(length(STATE_ORDER)), STATE_ORDER)
  y["Eh"] = Eh0; y["En"] = K_E - Eh0; y["M0"] = M_TOT; y["T0"] = T_TOT
  if (pathogenic) { y["PL"] = 500; y["PLP"] = PLP0_HERE }
  y }

one_unit = function(i) {
  u = units[i]
  trow = tg[.(u$batch, u$row_ind), nomatch = NULL]
  if (!nrow(trow)) return(NULL)
  trow = trow[1]
  patho = u$r_L_P > 0
  rbindlist(lapply(KG_GRID, function(KG) {
    P = c(STRUCTURAL, EFFERO); for (nm in KIN) P[[nm]] = trow[[nm]]
    P$Kg = KG; P$beta_ros = u$beta_ros; P$r_L_P = u$r_L_P; P$r_LP_P = u$r_L_P
    P$theta_treg = 0L; P$eff_ko = 1L
    P$tau_eff = 0                      ## <-- the feedback knockout, g untouched
    rbindlist(lapply(EH0_FAN, function(e0) {
      o = tryCatch(ode(build_state(e0, patho), c(0, TMAX), rhs_app, P,
                       method = "lsodar", rootfun = rootfun_ext, events = EVENTS_EXT,
                       maxsteps = 1e5, hmax = HMAX, atol = ATOL, rtol = RTOL),
                   error = function(e) NULL)
      ok = !is.null(o) && nrow(o) >= 2 && o[nrow(o), 1] >= TMAX * (1 - 1e-9)
      if (!ok) return(NULL)
      z = setNames(as.numeric(o[nrow(o), STATE_ORDER]), STATE_ORDER)
      data.table(batch = u$batch, row_ind = u$row_ind, beta_ros = u$beta_ros,
                 r_L_P = u$r_L_P, pathogenic = patho, uid = u$uid,
                 Eh0 = e0, arm = sprintf("FBKO_Kg%02d", KG), Kg = KG,
                 eff_ko = 1L, tau_eff_ko = 1L,
                 comp = cmpf(z[["Eh"]], z[["PLP"]]),
                 Eh = z[["Eh"]], PLP = z[["PLP"]], En = z[["En"]],
                 M1 = z[["M1"]], R = z[["R"]], Ea = z[["Ea"]])
    }), fill = TRUE) }), fill = TRUE) }

t0 = Sys.time(); NCH = max(units$chunk); N_DONE = 0L
for (k in seq_len(NCH)) {
  fk = sprintf("%s_part%03d.rds", OUT_STEM, k)
  if (RESUME && file.exists(fk)) { cat(sprintf("[taueff-KO] chunk %d/%d on disk, skipping\n", k, NCH)); next }
  idx = units[chunk == k, which = TRUE]
  res = rbindlist(mclapply(idx, one_unit, mc.cores = N_CORES, mc.preschedule = FALSE), fill = TRUE)
  saveRDS(res, fk)
  N_DONE = N_DONE + length(idx)
  el = as.numeric(difftime(Sys.time(), t0, units = "mins"))
  cat(sprintf("[taueff-KO] chunk %d/%d | %s units done | %.1f min elapsed | eta %.1f min\n",
              k, NCH, format(N_DONE, big.mark=","), el, el/max(N_DONE,1)*(nrow(units)-N_DONE)))
  flush.console()
}
all = rbindlist(lapply(sprintf("%s_part%03d.rds", OUT_STEM, seq_len(NCH)),
                       function(f) if (file.exists(f)) readRDS(f) else NULL), fill = TRUE)
saveRDS(all, sprintf("%s.rds", OUT_STEM))
cat(sprintf("[taueff-KO] wrote %s.rds -- %s rows, %s units, %.1f min total\n",
            OUT_STEM, format(nrow(all), big.mark=","), format(uniqueN(all$uid), big.mark=","),
            as.numeric(difftime(Sys.time(), t0, units="mins"))))
