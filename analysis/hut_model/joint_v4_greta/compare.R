# ARCHIVED SNAPSHOT (copied 5 Dec 2026 from the working folder ~/ir_cube_checks/2026-11-30_epi_impact; not rerun since).
# Paths below are the working-folder originals; to rerun, repoint them with analysis/hut_model/paths.R (HUT, HUT_OUT).
# Equivalence of the greta fit (jobs/<job>/fit.rds, from fit.R) and the Stan main fit (outputs/stan_reference.rds,
# the saved fit's draws with their chains kept apart): posterior mean, 2.5% and 97.5% quantiles of the main
# parameters and of the 72 h dual-AI / pyrethroid-only hut mortality ratio against bioassay mortality (as
# ../joint_v4/plot_relative.R: an unused net at a typical trial, background included), each difference divided by
# its Monte Carlo standard error (posterior::mcse_mean, mcse_quantile; both fits' chains). Under equivalence these
# z-scores are about N(0, 1). Several runs on either side are pooled: each run's estimate and Monte Carlo SE, then
# their inverse-variance weighted mean and its SE. Also the efficiency of the first run of each: bulk ESS of the main
# parameters per second.
#   Rscript compare.R [greta fits] [Stan runs]
# greta fits: directories under jobs/, comma-separated (default podA/b0_base); Stan runs: files in outputs/,
# comma-separated (default stan_reference.rds, the saved fit's draws).
# Writes figures/equivalence.png, outputs/equivalence_parameters.csv, outputs/equivalence_ratio.csv and
# outputs/efficiency.csv.
suppressMessages({library(tidyverse); library(patchwork); library(posterior)})
G <- "/home/nick/ir_cube_checks/2026-11-30_epi_impact/dual_ai/joint_v4_greta"
args <- commandArgs(TRUE)
greta_fits <- strsplit(if (length(args) > 0) args[1] else "podA/b0_base", ",")[[1]]
stan_runs <- strsplit(if (length(args) > 1) args[2] else "stan_reference.rds", ",")[[1]]
stans <- lapply(stan_runs, function(f) readRDS(file.path(G, "outputs", f)))
gretas <- lapply(greta_fits, function(f) readRDS(file.path(G, "jobs", f, "fit.rds")))
stan <- stans[[1]]
greta <- gretas[[1]]

# draws as iterations x chains, by Stan's element names (greta names vector elements [i,1]); one matrix per run
stan_run_par <- function(run, name) run$draws[, , name]
greta_run_par <- function(run, name) {
  col <- sub("\\[(\\d+)\\]$", "[\\1,1]", name)
  vapply(run$draws, function(m) m[, col], numeric(nrow(run$draws[[1]])))
}
stan_par <- function(name) lapply(stans, stan_run_par, name = name)
greta_par <- function(name) lapply(gretas, greta_run_par, name = name)
main <- dimnames(stan$draws)[[3]]
main <- main[!grepl("^(z_|lp__)", main)]

# per quantity: estimate, MCSE and z-score of the difference, for the mean and the 2.5% and 97.5% quantiles
# s, g: lists of runs' draws (iterations x chains)
compare_draws <- function(s, g) {
  stat <- function(x) c(mean = mean(x), q025 = unname(quantile(x, 0.025)), q975 = unname(quantile(x, 0.975)))
  se <- function(x) c(mean = mcse_mean(x), q025 = mcse_quantile(x, 0.025), q975 = mcse_quantile(x, 0.975))
  pool <- function(runs) {
    est <- sapply(runs, stat)
    w <- 1 / sapply(runs, se)^2
    list(est = rowSums(est * w) / rowSums(w), se = 1 / sqrt(rowSums(w)))
  }
  ps <- pool(s)
  pg <- pool(g)
  tibble(statistic = c("mean", "q025", "q975"), stan = ps$est, greta = pg$est, stan_se = ps$se,
         greta_se = pg$se, z = (greta - stan) / sqrt(stan_se^2 + greta_se^2), stan_sd = sd(s[[1]]))
}
parameters <- map_dfr(main, function(p) mutate(compare_draws(stan_par(p), greta_par(p)), parameter = p))

# the ratio curve, per draw (iterations x chains)
ratio_draws <- function(get, k) lapply(seq_along(get("alpha")), function(r) ratio_run(function(n) get(n)[[r]], k))
ratio_run <- function(get, k) {
  m72 <- function(ins) 1 - exp(-(1 + get("delta0")) * exp(get("alpha")) - ins)
  pyr <- get("psi0") + get("psi1") * k
  m72(pyr + get("theta[2]") + get("lambda[2]") * get("psi1") * (1 - k)) / m72(pyr)
}
k_grid <- c(0.005, seq(0.025, 1, by = 0.025))
ratio <- map_dfr(k_grid, function(k) mutate(compare_draws(ratio_draws(stan_par, k), ratio_draws(greta_par, k)),
                                            k = k))
write_csv(parameters, file.path(G, "outputs", "equivalence_parameters.csv"))
write_csv(ratio, file.path(G, "outputs", "equivalence_ratio.csv"))

# efficiency: bulk ESS of the main parameters, per second of the whole run (warmup and sampling; Stan's time is that
# of its run, warmup included) and of sampling only (greta)
ess_stan <- map_dbl(main, ~ ess_bulk(stan_par(.x)[[1]]))
ess_greta <- map_dbl(main, ~ ess_bulk(greta_par(.x)[[1]]))
rhat_greta <- map_dbl(main, ~ rhat(greta_par(.x)[[1]]))
rhat_stan <- map_dbl(main, ~ rhat(stan_par(.x)[[1]]))
greta_total <- greta$warmup_seconds + greta$sampling_seconds
efficiency <- tibble(
  fit = c("Stan, saved fit (4 cores)", "Stan, rerun (2 cores)", paste0("greta (", greta$settings$threads, " threads)")),
  seconds = c(stan$saved_minutes * 60, stan$minutes * 60, greta_total),
  sampling_seconds = c(NA, NA, greta$sampling_seconds),
  draws = c(rep(prod(dim(stan$draws)[1:2]), 2), length(greta$draws) * nrow(greta$draws[[1]])),
  max_rhat = c(rep(max(rhat_stan), 2), max(rhat_greta)),
  min_ess = c(rep(min(ess_stan), 2), min(ess_greta)),
  min_ess_par = c(rep(main[which.min(ess_stan)], 2), main[which.min(ess_greta)]),
  median_ess = c(rep(median(ess_stan), 2), median(ess_greta))) %>%
  mutate(min_ess_per_s = min_ess / seconds, median_ess_per_s = median_ess / seconds,
         min_ess_per_sampling_s = min_ess / sampling_seconds)
write_csv(efficiency, file.path(G, "outputs", "efficiency.csv"))

# figure
cols <- c(Stan = "#08519C", greta = "#D94801")
labels <- c(mean = "mean", q025 = "2.5%", q975 = "97.5%")
order_par <- rev(main)
# (a) each parameter's mean and 95% interval, in units of Stan's posterior SD from Stan's mean
standardised <- parameters %>%
  group_by(parameter) %>%
  mutate(centre = stan[statistic == "mean"], scale = stan_sd[statistic == "mean"]) %>%
  ungroup() %>%
  pivot_longer(c(stan, greta), names_to = "fit") %>%
  mutate(value = (value - centre) / scale, fit = factor(if_else(fit == "stan", "Stan", "greta"), names(cols))) %>%
  select(parameter, statistic, fit, value) %>%
  pivot_wider(names_from = statistic, values_from = value) %>%
  mutate(parameter = factor(parameter, order_par))
pa <- ggplot(standardised, aes(y = parameter, colour = fit)) +
  geom_vline(xintercept = 0, colour = grey(0.8), linewidth = 0.3) +
  geom_linerange(aes(xmin = q025, xmax = q975), position = position_dodge(width = 0.6), linewidth = 0.5) +
  geom_point(aes(x = mean), position = position_dodge(width = 0.6), size = 1) +
  scale_colour_manual(values = cols, name = NULL) +
  labs(x = "Posterior SDs from Stan's mean", y = NULL, title = "Main parameters") +
  theme_classic(base_size = 9) + theme(legend.position = "top")
# (b) z-scores of the differences
pb <- ggplot(mutate(parameters, parameter = factor(parameter, order_par)),
             aes(x = z, y = parameter, shape = labels[statistic])) +
  annotate("rect", xmin = -2, xmax = 2, ymin = -Inf, ymax = Inf, fill = grey(0.92)) +
  geom_vline(xintercept = 0, colour = grey(0.6), linewidth = 0.3) +
  geom_point(size = 1.3, colour = grey(0.15)) +
  scale_shape_manual(values = c(mean = 16, "2.5%" = 2, "97.5%" = 6), name = NULL) +
  labs(x = "Difference / Monte Carlo SE", y = NULL, title = "greta minus Stan") +
  theme_classic(base_size = 9) + theme(legend.position = "top", axis.text.y = element_blank())
# (c) the ratio curve
ratio_long <- ratio %>%
  pivot_longer(c(stan, greta), names_to = "fit") %>%
  mutate(fit = factor(if_else(fit == "stan", "Stan", "greta"), names(cols))) %>%
  select(k, statistic, fit, value) %>%
  pivot_wider(names_from = statistic, values_from = value)
pc <- ggplot(ratio_long, aes(k, colour = fit, fill = fit)) +
  geom_hline(yintercept = 1, linetype = "11", colour = grey(0.5), linewidth = 0.4) +
  geom_ribbon(data = filter(ratio_long, fit == "Stan"), aes(ymin = q025, ymax = q975), alpha = 0.2, colour = NA) +
  geom_line(data = filter(ratio_long, fit == "Stan"), aes(y = mean), linewidth = 0.9) +
  geom_line(data = filter(ratio_long, fit == "greta"), aes(y = mean), linewidth = 0.6, linetype = "22") +
  geom_line(data = filter(ratio_long, fit == "greta"), aes(y = q025), linewidth = 0.4, linetype = "22") +
  geom_line(data = filter(ratio_long, fit == "greta"), aes(y = q975), linewidth = 0.4, linetype = "22") +
  scale_colour_manual(values = cols, name = NULL) + scale_fill_manual(values = cols, name = NULL) +
  scale_x_continuous(labels = scales::percent, name = "Bioassay mortality") +
  labs(y = "Hut mortality, dual-AI / pyrethroid-only", title = "72 h mortality ratio") +
  theme_classic(base_size = 9) + theme(legend.position = "top")
# (d) its z-scores
pd <- ggplot(ratio, aes(k, z, shape = labels[statistic])) +
  annotate("rect", xmin = -Inf, xmax = Inf, ymin = -2, ymax = 2, fill = grey(0.92)) +
  geom_hline(yintercept = 0, colour = grey(0.6), linewidth = 0.3) +
  geom_point(size = 1.1, colour = grey(0.15)) +
  scale_shape_manual(values = c(mean = 16, "2.5%" = 2, "97.5%" = 6), name = NULL) +
  scale_x_continuous(labels = scales::percent, name = "Bioassay mortality") +
  labs(y = "Difference / Monte Carlo SE", title = "Ratio, greta minus Stan") +
  theme_classic(base_size = 9) + theme(legend.position = "top")
fig <- (pa | pb) / (pc | pd) + plot_layout(heights = c(1.5, 1))
dir.create(file.path(G, "figures"), showWarnings = FALSE)
ggsave(file.path(G, "figures", "equivalence.png"), fig, width = 9, height = 9, dpi = 200, bg = "white")

options(width = 160)
cat("greta:", paste(greta_fits, collapse = ", "), "| Stan:", paste(stan_runs, collapse = ", "), "\n")
cat("parameters: |z| > 2 in", sum(abs(parameters$z) > 2), "of", nrow(parameters), "; max |z|",
    round(max(abs(parameters$z)), 2), "\n")
cat("ratio curve: |z| > 2 in", sum(abs(ratio$z) > 2), "of", nrow(ratio), "; max |z|", round(max(abs(ratio$z)), 2), "\n")
print(parameters %>% filter(statistic == "mean") %>% select(parameter, stan, greta, z) %>%
        mutate(across(c(stan, greta, z), ~ round(.x, 3))), n = 40)
print(ratio %>% filter(k %in% c(0.1, 0.5, 1)) %>% select(k, statistic, stan, greta, z) %>%
        mutate(across(c(stan, greta, z), ~ round(.x, 3))))
print(efficiency, width = 160)
