# SYNTHETIC TEST DATA, NOT SIMULATIONS: fake outputs in the format of run_burn_in.R, to exercise stage 2 (emulator.R,
# curves.R, ratio_panel.R, tornado.R, sensitivity_dual_decay_map.R) end to end before the simulations finish. Reads the
# real design (<HUT_OUT>/sim/design.csv) and writes, for every burn-in and branch, burn_ins/<burn_in>.rds and
# runs/<run>.rds with made-up prevalence and cases: annual mean PfPR2-10 a logistic function of log EIR and k (the
# history's nets lower it more at higher k), and each net's log ratio of cases to branch 0 a smooth function of
# log EIR, k, s_n0, q_kill, the half-life and rnm, plus noise; and no_nets/<run>.rds, as no_nets.R's, with PfPR2-10
# without nets a logistic function of log EIR, above that with the history. No number from them means anything. Refuses to write
# unless HUT_OUT contains "stage2_test", so that it never writes into the real outputs.
#   HUT_OUT=<scratch>/stage2_test Rscript analysis/hut_model/simulation/checks/stage2_synthetic.R
source(file.path(Sys.getenv("HUT_DIR", "analysis/hut_model"), "simulation/settings.R"))
stopifnot(grepl("stage2_test", HUT_OUT))
design <- read.csv(file.path(sim_dir, "design.csv"))
for (d in file.path(sim_dir, c("runs", "burn_ins", "no_nets"))) dir.create(d, recursive = TRUE, showWarnings = FALSE)
set.seed(1)

burn_ins <- design[design$branch == 0, ]
z <- -2.6 + 0.75 * burn_ins$log_eir - 1.0 * burn_ins$k + rnorm(nrow(burn_ins), 0, 0.05)
burn_ins$pfpr_2_10_mean365 <- plogis(z)
burn_ins$cases_none <- 2 * plogis(z + 0.3)
for (i in seq_len(nrow(burn_ins))) {
  b <- burn_ins[i, ]
  saveRDS(data.frame(b[c("stratum", "burn_in", "log_eir", "k", "seed")],
                     pfpr_2_10_point = b$pfpr_2_10_mean365, pfpr_0_5_point = b$pfpr_2_10_mean365,
                     pfpr_2_10_mean30 = b$pfpr_2_10_mean365, pfpr_0_5_mean30 = b$pfpr_2_10_mean365,
                     pfpr_2_10_mean365 = b$pfpr_2_10_mean365, pfpr_0_5_mean365 = b$pfpr_2_10_mean365,
                     use_after_y0 = 0.4, use_after_y3 = 0.4, use_after_y6 = 0.4, use_before_switch = 0.12,
                     burn_seconds = 0),
          file.path(sim_dir, "burn_ins", paste0(b$burn_in, ".rds")))
}

runs <- merge(design, burn_ins[c("burn_in", "cases_none")], by = "burn_in")
life <- runs$half_life_years / (runs$half_life_years + 1.5)
protection <- (1 - runs$s_n0) * (0.3 + 0.7 * runs$q_kill) * life + 0.3 * runs$rnm * (1 - life)
y <- -3.5 * protection * (1 - 0.06 * runs$log_eir) * (1 - 0.3 * runs$k) + 0.2 * runs$stratum / 8 +
  rnorm(nrow(runs), 0, 0.02)
runs$cases <- ifelse(runs$branch == 0, runs$cases_none, runs$cases_none * exp(y))
for (i in seq_len(nrow(runs))) {
  r <- runs[i, ]
  saveRDS(data.frame(r[names(design)], cases = r$cases, cases_year1 = r$cases, cases_year2 = r$cases,
                     cases_year3 = r$cases, use_after_switch = 0.7, use_end = 0.24, use_mean = 0.5,
                     branch_seconds = 0),
          file.path(sim_dir, "runs", paste0(r$run, ".rds")))
}
for (s in c(1, 5)) {
  range <- log_eir_ranges[[strata$seasonality[s]]]
  log_eir <- seq(range[1], range[2], length.out = 40)
  pfpr <- plogis(-2.1 + 0.75 * log_eir + rnorm(40, 0, 0.05))
  for (i in seq_along(log_eir)) {
    run <- sprintf("s%d_e%02d", s, i)
    saveRDS(data.frame(stratum = s, log_eir = log_eir[i], seed = i, seasonality = strata$seasonality[s], run = run,
                       pfpr_2_10_last = pfpr[i], pfpr_2_10_before = pfpr[i], seconds = 0),
            file.path(sim_dir, "no_nets", paste0(run, ".rds")))
  }
}
cat("SYNTHETIC test data written to", sim_dir, ":", nrow(burn_ins), "burn-ins,", nrow(runs), "runs\n")
