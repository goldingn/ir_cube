# ARCHIVED SNAPSHOT (copied 5 Dec 2026 from the working folder ~/ir_cube_checks/2026-11-30_epi_impact; not rerun since).
# Paths below are the working-folder originals; to rerun, repoint them with analysis/hut_model/paths.R (HUT, HUT_OUT).
# Residual noise in the denoised band k*: simulate whole tables (6 no-net
# runs per setting, 9 net-use runs per setting x k) from the denoised values
# with each setting's noise, denoise them the same way, and recompute.
suppressPackageStartupMessages(library(tidyverse))
source("R/net_effectiveness.R")
S <- "/home/nick/ir_cube_checks/2026-11-30_epi_impact/mint_noise"
t <- readRDS(file.path(S, "tables.rds"))
p <- readRDS(file.path(S, "propagate.rds"))
llin <- t %>% filter(intervention == "llin") %>% arrange(setting, susceptibility, netUse)
use <- sort(unique(llin$netUse))
X <- cbind(1, poly(use, 2, raw = TRUE)); x06 <- c(1, 0.6, 0.36)
h <- as.vector(x06 %*% solve(crossprod(X), t(X)))      # fitted log cases at 0.6
# the smooth (fitted log cases at every use) per table, and its noise
Y <- matrix(log(llin$meanCases), nrow = length(use))   # use x tables
fitted <- X %*% solve(crossprod(X), t(X)) %*% Y
tabs <- llin %>% distinct(setting, prevalence, susceptibility)
sigma_nets <- apply(Y - fitted, 2, sd) * sqrt(length(use) / (length(use) - 3))
sigma_nets <- tapply(sigma_nets, tabs$setting, median)[as.character(tabs$setting)]
none <- t %>% filter(intervention == "none") %>% arrange(setting, susceptibility)
none_mean <- tapply(none$meanCases, none$setting, mean)
sigma_none <- tapply(log(none$meanCases), none$setting, sd)
band_k <- function(e, tabs) {
  tibble(tabs, e = e) %>% group_by(prevalence, susceptibility) %>%
    summarise(e = mean(e), .groups = "drop_last") %>%
    summarise(k_star = susceptibility_at(approxfun(susceptibility, e), break_even))
}
denoised_e <- function(none_runs, Y) {
  nm <- tapply(none_runs, none$setting, mean)[as.character(tabs$setting)]
  nets <- exp(as.vector(h %*% Y))
  tibble(tabs, averted = nm - nets) %>% group_by(setting) %>%
    mutate(e = averted / averted[susceptibility == 1]) %>% pull(e)
}
check <- band_k(denoised_e(none$meanCases, Y), tabs)
stopifnot(max(abs(check$k_star - p$k$dn_linear)) < 1e-6)
set.seed(2)
sims <- map_dfr(1:1000, function(i) {
  none_sim <- none_mean[as.character(none$setting)] *
    exp(sigma_none[as.character(none$setting)] * rnorm(nrow(none)))
  Y_sim <- fitted + sweep(matrix(rnorm(length(Y)), nrow(Y)), 2, sigma_nets, "*")
  band_k(denoised_e(none_sim, Y_sim), tabs) %>% mutate(sim = i)
})
out <- sims %>% group_by(prevalence) %>%
  summarise(sd = sd(k_star), lo = quantile(k_star, 0.05), hi = quantile(k_star, 0.95)) %>%
  left_join(select(p$k, prevalence, raw_linear, dn_linear, dn_spline), by = "prevalence")
print(as.data.frame(mutate(out, across(-prevalence, ~ round(100 * .x, 1)), prevalence = 100 * prevalence)))
# is the rise with prevalence beyond noise? slope of k* on prevalence across sims
slopes <- sims %>% group_by(sim) %>% summarise(slope = coef(lm(k_star ~ prevalence))[2])
cat("slope of denoised k* on prevalence (k* points per 10 prevalence points): estimate",
    round(10 * coef(lm(dn_linear ~ prevalence, data = p$k))[2], 2),
    "; noise 90% range", round(10 * quantile(slopes$slope - mean(slopes$slope), c(0.05, 0.95)) +
                                10 * coef(lm(dn_linear ~ prevalence, data = p$k))[2], 2), "\n")
