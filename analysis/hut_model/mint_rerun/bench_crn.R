# ARCHIVED SNAPSHOT (copied 5 Dec 2026 from the working folder ~/ir_cube_checks/2026-11-30_epi_impact; not rerun since).
# Paths below are the working-folder originals; to rerun, repoint them with analysis/hut_model/paths.R (HUT, HUT_OUT).
# How noisy are cases averted, and differences between nets, per replicate,
# with and without common random numbers? Each replicate runs one burn-in
# (shared by all its branches), then branches to: no nets; pyrethroid-only at
# 100% and 50% bioassay mortality; pyrethroid-pyrrole at 50% (Mosq-Net-
# Efficacy May 2022 medians, MINT v2 era). "crn" branches restore the
# burn-in's random state; "indep" branches draw a fresh random stream.
# Usage: Rscript bench_crn.R <population> <init_EIR> <replicates> <burn_years>
source("/home/nick/ir_cube_checks/2026-11-30_epi_impact/dual_ai/mint_rerun/bench_common.R")
args <- commandArgs(trailingOnly = TRUE)
population <- as.numeric(args[1])
eir <- as.numeric(args[2])
replicates <- as.numeric(args[3])
burn_years <- as.numeric(args[4])

t_dist <- burn_years * year + 1
t_end <- t_dist - 1 + post_years * year
nets <- list(
  pyr_k100 = c(dn0 = 0.3408, rn0 = 0.6371, gamman = 2.64),
  pyr_k50 = c(dn0 = 0.2870, rn0 = 0.6783, gamman = 2.3173),
  dual_k50 = c(dn0 = 0.5139, rn0 = 0.4830, gamman = 2.3173)
)
base <- mint_parameters(population, "seasonal")
branch_params <- c(
  list(none = set_equilibrium(base, init_EIR = eir)),
  lapply(nets, function(n) {
    add_nets(base, day = t_dist, dn0 = n[["dn0"]], rn0 = n[["rn0"]],
             gamman = n[["gamman"]]) |>
      set_equilibrium(init_EIR = eir)
  })
)

rows <- list()
t0 <- Sys.time()
for (r in seq_len(replicates)) {
  set.seed(1000 + r)
  burn <- run_resumable_simulation(t_dist - 1, branch_params$none)
  for (mode in c("crn", "indep")) {
    for (b in names(branch_params)) {
      set.seed(5000 + 100 * r + match(b, names(branch_params)))
      out <- run_resumable_simulation(
        t_end, branch_params[[b]], initial_state = burn$state,
        restore_random_state = mode == "crn")
      rows[[length(rows) + 1]] <- data.frame(
        replicate = r, mode = mode, branch = b,
        cases = cases_per_person_year(out$data, t_dist, t_end))
    }
  }
  cat("replicate", r, "done at", format(Sys.time()), "\n")
}
runs <- do.call(rbind, rows)
runs$population <- population
runs$init_EIR <- eir
write.csv(runs, sprintf("/home/nick/ir_cube_checks/2026-11-30_epi_impact/dual_ai/mint_rerun/bench_crn_runs_%d.csv", population),
          row.names = FALSE)

# per replicate: cases averted by each net, and the two contrasts of interest
wide <- reshape(runs[, c("replicate", "mode", "branch", "cases")],
                idvar = c("replicate", "mode"), timevar = "branch",
                direction = "wide")
wide$averted_pyr_k100 <- wide$cases.none - wide$cases.pyr_k100
wide$averted_pyr_k50 <- wide$cases.none - wide$cases.pyr_k50
wide$averted_dual_k50 <- wide$cases.none - wide$cases.dual_k50
wide$dual_minus_pyr_k50 <- wide$averted_dual_k50 - wide$averted_pyr_k50
wide$rel_pyr_k50 <- wide$averted_pyr_k50 / wide$averted_pyr_k100
wide$rel_dual_k50 <- wide$averted_dual_k50 / wide$averted_pyr_k100
stats <- c("cases.none", "averted_pyr_k100", "averted_pyr_k50",
           "averted_dual_k50", "dual_minus_pyr_k50", "rel_pyr_k50",
           "rel_dual_k50")
summ <- do.call(rbind, lapply(split(wide, wide$mode), function(d) {
  data.frame(mode = d$mode[1], statistic = stats,
             mean = sapply(stats, function(s) mean(d[[s]])),
             sd_per_replicate = sapply(stats, function(s) sd(d[[s]])))
}))
summ$population <- population
print(summ, row.names = FALSE, digits = 3)
cat("total seconds:", as.numeric(difftime(Sys.time(), t0, units = "secs")), "\n")
write.csv(summ, sprintf("/home/nick/ir_cube_checks/2026-11-30_epi_impact/dual_ai/mint_rerun/bench_crn_summary_%d.csv", population),
          row.names = FALSE)
