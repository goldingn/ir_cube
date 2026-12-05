source("analysis/hut_model/paths.R")
suppressMessages({library(tidyverse); library(mgcv)})
source(file.path(HUT, "mint_sim/common.R")); source(file.path(HUT, "mint_sim/load_runs.R"))
sim <- "malariasimulation_v5"
em <- readRDS(file.path(results_dir(sim), "emulator.rds"))
runs <- load_runs(sim, file.path(mint_sim_dir, "results", "design_v5.csv"))
nets <- net_branches(runs) %>% mutate(log_g = log(gamman_days))
set.seed(5); pick <- nets %>% group_by(stratum) %>% slice_sample(n = 3) %>% ungroup()
pick$y_hat <- map_dbl(seq_len(nrow(pick)), \(i) as.vector(predict(em[[pick$stratum[i]]]$effect, pick[i, ])))
pick %>% transmute(stratum, run, log_eir = round(log_eir, 2), s_n0 = round(s_n0, 3), q_kill = round(q_kill, 3), hl = round(half_life_years, 2),
  A_sim = round(1 - exp(y), 4), A_emu = round(1 - exp(y_hat), 4), diff = round(A_emu - A_sim, 4)) %>% print(n = 30, width = 200)
# all runs, in sample
nets$y_hat <- NA_real_
for (s in strata$stratum) nets$y_hat[nets$stratum == s] <- as.vector(predict(em[[s]]$effect, filter(nets, stratum == s)))
cat("in-sample, all", nrow(nets), "runs: RMSE in share averted", sqrt(mean(((1-exp(nets$y_hat)) - (1-exp(nets$y)))^2)), "\n")
print(read_csv(file.path(results_dir(sim), "emulator_validation.csv"), show_col_types = FALSE), width = 200)
