# The nets of Fig. 5 from the hut-trial model (doc/supp_hut_trial_model.md, "Probabilities that a net kills, repels or
# allows feeding"): for 200 evenly spaced posterior draws of the final fit and bioassay mortality k = 0, 0.01, ..., 1,
# each net type's new-net probabilities that a mosquito attempting to feed is killed (dn0), repelled (rn0) or feeds
# successfully (s = s_n0), q = dn0 / (dn0 + rn0), and the mean lifetime gamman (days) of its insecticidal effect, as
# the simulations take them (settings.R).
#
# East African huts, typical site and trial, feeding success without a net K0 = 0.699, as in Churcher et al. (2024)
# (Lines et al. 1987; Curtis et al. 1996; Mathenge et al. 2001); for a net with pyrethroid-part hazard Hp and
# chlorfenapyr hazard Hc
#   p_enter = exp(-(lam_det Hp^a_d + lam_det_c Hc^b_d)), p_survive = exp(-(Hp + Hc)),
#   p_feed = exp(-(lam_fed Hp^a_f + lam_fed_c Hc^b_f)),   (a_f, b_f) = zeta_fc, (a_d, b_d) = zeta_dc
#   p_succeed_untreated_net = exp(-exp(alpha_f[East])) exp(-exp(alpha)),
#   s_n0 = p_enter p_survive p_feed p_succeed_untreated_net / K0, dn0 = p_enter (1 - p_survive), rn0 = 1 - s_n0 - dn0.
# Each type's probabilities are the survey-weighted averages over its products (data/survey_product_weights.csv),
# each product's whole net hazard times exp(nu_p), nu_p fitted for products in the hut data, else one new draw
# N(0, sigma_nu^2) per posterior draw (seed 11).
#
# Resistance scaling: each outcome o (killing, feeding, entering) and region r has its own pyrethroid term
# g(1) R_o,r(k), R_o,r(k) = exp(psi_o,r Delta(k)), Delta(k) = log g(k) - log g(1), g the spline k form; psi_kill,West = 1
# and the other five psi = exp(lrc) (kill East, feed West, feed East, enter West, enter East), the fit's An. gambiae
# complex cells, so the nets are those of An. gambiae-dominated settings. The pyrethroid part of a net at age t:
#   pyrethroid-only  g(1) R 2^(-t/T_pyr)
#   dual-AI          g(1) R 2^(-t/T_pyr), and Hc = eta_chl 2^(-t/T_chl)
#   PBO              g(1) [ell_B R 2^(-t/T_pyr) + phi_r (1 - R) 2^(-t/T_PBO)]
# p_survive takes the killing term, p_enter the entering term, p_feed the feeding term. Net types: pyr
# (pyrethroid-only) and dual (dual-AI, chlorfenapyr) with the region's psi; pbo_east (PBO, the East's psi and phi_E)
# and pbo_west (PBO, West and Central's psi and phi) in both regions' files. Regions: east (UN M49 Eastern and
# Southern Africa, and Sudan) and west (West and Central Africa: the rest), as Fig. 5's maps.
#
# Decay: the hazards at net age t decay as above, giving the hut model's d_n0(t) and r_n0(t). malariasimulation has one
# exponential per net, dn(t) = dn0 exp(-t/gamman) and rn(t) = (rn0 - rnm) exp(-t/gamman) + rnm, which cannot follow a
# net whose insecticides decay at different rates; so gamman and rnm, the net's own end point, are fitted together, by
# least squares on both killing and repelling,
#   sum_t w(t) [(dn(t) - d_n0(t))^2 + (rn(t) - r_n0(t))^2],   t = 0, 0.01, ..., 3 years,
# dn0 and rn0 fixed at the new net's, w(t) trapezoid weights times the share of nets still held, S(t) of the
# simulations' logistic retention (settings.R). For a given gamman the best rnm is the weighted least-squares value,
# clamped to rnm_range, the design's range of rnm; gamman (searched over 1-1e6 days) is the minimum of that profile,
# from the best of a grid of 61 values refined by optimize(). d_n0(t) is insecticide killing only (no background
# mortality, which malariasimulation has separately), so no floor is subtracted. Checks (printed, and in
# net_draws_<region>_check.csv): the weighted RMS over age of the misfit of dn, rn and s = 1 - rn - dn; fits at a
# bound of gamman or rnm; and s, q against the design's ranges.
#
# Writes <HUT_OUT>/fig5/net_draws_<region>.csv (draw, k, s_<type>, q_<type>, dn0_<type>, rn0_<type>, gamman_<type>,
# days, rnm_<type>), and net_draws_<region>_permanet_dual.csv, the same with the dual-AI net as PermaNet Dual alone (its
# nu), for the tornado; and, for east only, net_decay_curves_east.csv, the hut model's dn, rn and s of the four net
# types at k = 0.2, 0.5, 0.8 every 0.05 years with each draw's dn0, rn0, gamman and rnm, for the decay-fit figure
# (plot_net_decay.R).
#   Rscript analysis/hut_model/simulation/net_draws.R <east | west>
source(file.path(Sys.getenv("HUT_DIR", "analysis/hut_model"), "simulation/settings.R"))
source(file.path(HUT, "R/tables.R")); source(file.path(HUT, "R/spline.R")); source(file.path(HUT, "R/draws.R"))
suppressMessages({library(tidyverse); library(parallel)})
region <- commandArgs(trailingOnly = TRUE)[1]
stopifnot(region %in% c("east", "west"))
K0 <- 0.699                          # feeding success without a net
hut_east <- 2                        # the column of East African huts in alpha_f
n_draws <- 200
age_years <- seq(0, 3, by = 0.01)    # net ages t of the decay fit
cores <- 4
dual_product <- "PermaNet Dual"

# the decay fit's weights over age: trapezoid weights times the share of nets still held (malariasimulation's
# logistic retention)
retention_half_life_years <- net_retention_half_life_days / year
retention_end <- retention_half_life_years / sqrt(log(2) / (net_retention_k + log(2)))
retained <- function(t) {
  u <- pmin(t / retention_end, 1)
  ifelse(u >= 1, 0, exp(net_retention_k * (1 - 1 / (1 - u^2))))
}
n_ages <- length(age_years)
age_weights <- c(0.5, rep(1, n_ages - 2), 0.5) * retained(age_years)
age_weights <- age_weights / sum(age_weights)

# posterior draws, n_draws evenly spaced
all_draws <- read_draws()
draw_index <- round(seq(1, length(all_draws$alpha), length.out = n_draws))
draws <- lapply(all_draws, function(x) if (is.matrix(x)) x[draw_index, , drop = FALSE] else x[draw_index])
rm(all_draws)
n_k <- length(k_grid)
p_succeed_untreated <- exp(-exp(draws$alpha_f[, hut_east])) * exp(-exp(draws$alpha))

# The hazards, probabilities and fits below are on rows of (draw, k), draw fastest, then k; and, where they vary with
# age, on columns of net age
rows <- tibble(draw = rep(draw_index, n_k), k = rep(k_grid, each = n_draws))
per_row <- function(x) rep(x, n_k)   # a per-draw vector on the rows

# the spline k form: the pyrethroid hazard of an unused net, exp(sum_j B_j(k) c_j) (draws x k)
pyrethroid_hazard <- function(k) exp(draws$c_spl %*% t(spline_basis(k, ncol(draws$c_spl))))

# each net type's products: their effects nu (draws x products) and their weights within the type
tables <- hut_tables()
set.seed(11)
type_products <- function(weights) {
  list(nu = product_nu(draws, seq_len(n_draws), weights, tables$index), w = weights$weight / sum(weights$weight))
}
products <- list(pyr = type_products(filter(tables$weights, type == "Pyrethroid-only")),
                 pbo = type_products(filter(tables$weights, type == "PBO")),
                 dual = type_products(filter(tables$weights, type == "Dual-AI")))
stopifnot(dual_product %in% tables$index$product)
products$dual_product <- type_products(tibble(product = dual_product, in_huts = TRUE, weight = 1))

# resistance scaling psi_o,r per draw: exp(lrc) at the fit's An. gambiae complex cell (lrc_column(), R/draws.R),
# except killing in West and Central Africa, the reference, 1
outcomes <- c("kill", "feed", "enter")
psi <- function(outcome, region) {
  if (outcome == "kill" && region == "west") {
    return(rep(1, n_draws))
  }
  exp(draws$lrc[, lrc_column(match(outcome, outcomes), east = region == "east")])
}

# g(k) on the rows, and g(1) per draw
g_k <- matrix(pyrethroid_hazard(k_grid), n_draws, n_k)
g_1 <- as.vector(pyrethroid_hazard(1))
# 2^(-t / T) on rows x ages, T per draw
decay <- function(half_life) 2^(-outer(1 / rep(half_life, n_k), age_years))
decay_pyrethroid <- decay(draws$T_half[, 1])
decay_pbo <- decay(draws$T_half[, 2])
# the pyrethroid part of a net's hazard at age t for one outcome: g(1) R(k), R = exp(psi Delta(k)), times decay
pyrethroid_part <- function(net, psi_or, phi = NULL) {
  g_r <- as.vector(exp(log(g_1) + psi_or * (log(g_k) - log(g_1))))      # g(1) R(k), rows
  switch(net,
         pyr = g_r * decay_pyrethroid,
         dual = g_r * decay_pyrethroid,
         pbo = per_row(draws$ell_B) * g_r * decay_pyrethroid +
           per_row(phi) * (per_row(g_1) - g_r) * decay_pbo)
}
pyrethroid_parts <- function(net, region, phi = NULL) {
  setNames(lapply(outcomes, function(o) pyrethroid_part(net, psi(o, region), phi)), outcomes)
}
chlorfenapyr_part <- per_row(draws$eta_chl) * decay(draws$T_half[, 3])
types <- list(
  pyr = list(products = "pyr", pyrethroid = pyrethroid_parts("pyr", region), chlorfenapyr = 0),
  pbo_east = list(products = "pbo", pyrethroid = pyrethroid_parts("pbo", "east", draws$phi_E), chlorfenapyr = 0),
  pbo_west = list(products = "pbo", pyrethroid = pyrethroid_parts("pbo", "west", draws$phi), chlorfenapyr = 0),
  dual = list(products = "dual", pyrethroid = pyrethroid_parts("dual", region), chlorfenapyr = chlorfenapyr_part),
  dual_product = list(products = "dual_product", pyrethroid = pyrethroid_parts("dual", region),
                      chlorfenapyr = chlorfenapyr_part)
)
rm(decay_pyrethroid, decay_pbo)
lam_det <- per_row(draws$lam_det)
lam_det_c <- per_row(draws$lam_det_c)
lam_fed <- per_row(draws$lam_fed)
lam_fed_c <- per_row(draws$lam_fed_c)
zeta_fed_pyrethroid <- per_row(draws$zeta_fc[, 1])
zeta_fed_chlorfenapyr <- per_row(draws$zeta_fc[, 2])
zeta_det_pyrethroid <- per_row(draws$zeta_dc[, 1])
zeta_det_chlorfenapyr <- per_row(draws$zeta_dc[, 2])
p_succeed_untreated_rows <- per_row(p_succeed_untreated)

# The joint fit of gamman and rnm to the hut model's killing x and repelling y (at the ages): for each log gamman, rnm
# is the weighted least-squares value, clamped to rnm_range; log gamman minimises that profile, from the best of a grid
# refined by optimize()
age_days <- age_years * year
log_gamman_limits <- log(c(1, 1e6))
log_gamman_grid <- seq(log_gamman_limits[1], log_gamman_limits[2], length.out = 61)
decay_grid <- exp(-outer(1 / exp(log_gamman_grid), age_days))             # grid x ages
# the best rnm for each row of e, exp(-t / gamman) (gamman values x ages)
best_rnm <- function(e, rn0, y) {
  num <- as.vector(((1 - e) * (rep(y, each = nrow(e)) - rn0 * e)) %*% age_weights)
  den <- as.vector((1 - e)^2 %*% age_weights)
  pmin(pmax(num / den, rnm_range[1]), rnm_range[2])
}
# gamman and rnm of one net (row)
fit_decay <- function(dn0, rn0, x, y) {
  sse <- function(e, rnm) {
    as.vector(((dn0 * e - rep(x, each = nrow(e)))^2 + ((rn0 - rnm) * e + rnm - rep(y, each = nrow(e)))^2) %*%
                age_weights)
  }
  j <- which.min(sse(decay_grid, best_rnm(decay_grid, rn0, y)))
  profile <- function(log_gamman) {
    e <- matrix(exp(-age_days / exp(log_gamman)), 1)
    sse(e, best_rnm(e, rn0, y))
  }
  log_gamman <- optimize(profile, log_gamman_grid[c(max(j - 1, 1), min(j + 1, length(log_gamman_grid)))],
                         tol = 1e-8)$minimum
  if (profile(log_gamman) > profile(log_gamman_grid[j])) log_gamman <- log_gamman_grid[j]
  c(exp(log_gamman), best_rnm(matrix(exp(-age_days / exp(log_gamman)), 1), rn0, y))
}
weighted_rms <- function(e) sqrt(sum(age_weights * e^2))
# a row's fit and its misfit: the weighted RMS over age in dn, rn and s, and the largest absolute misfit in dn
fit_row <- function(killed, repelled) {
  fit <- fit_decay(killed[1], repelled[1], killed, repelled)
  e <- exp(-age_days / fit[1])
  error_dn <- killed[1] * e - killed
  error_rn <- (repelled[1] - fit[2]) * e + fit[2] - repelled
  c(gamman = fit[1], rnm = fit[2], rms_dn = weighted_rms(error_dn), max_dn = max(abs(error_dn)),
    rms_rn = weighted_rms(error_rn), rms_s = weighted_rms(error_dn + error_rn))
}

out <- list()
check <- list()
curves <- list()
# the hut model's decay curves at three bioassay mortalities, every 0.05 years, for the decay-fit figure
# (plot_net_decay.R: East African settings, the four net types)
curve_rows <- which(round(rows$k, 2) %in% c(0.2, 0.5, 0.8))
curve_ages <- seq(1, n_ages, by = 5)
for (type in names(types)) {
  t0 <- Sys.time()
  net <- types[[type]]
  nu <- products[[net$products]]
  # the probabilities that a mosquito attempting to feed is killed or feeds, the survey-weighted average over the
  # type's products (rows x ages)
  killed <- 0
  fed <- 0
  for (q in seq_along(nu$w)) {
    effect <- per_row(exp(nu$nu[, q]))
    hazard_c <- effect * net$chlorfenapyr
    p_enter <- exp(-(lam_det * (effect * net$pyrethroid$enter)^zeta_det_pyrethroid +
                       lam_det_c * hazard_c^zeta_det_chlorfenapyr))
    p_survive <- exp(-(effect * net$pyrethroid$kill + hazard_c))
    p_feed <- exp(-(lam_fed * (effect * net$pyrethroid$feed)^zeta_fed_pyrethroid +
                      lam_fed_c * hazard_c^zeta_fed_chlorfenapyr))
    killed <- killed + nu$w[q] * p_enter * (1 - p_survive)
    fed <- fed + nu$w[q] * p_enter * p_survive * p_feed * p_succeed_untreated_rows / K0
  }
  repelled <- 1 - fed - killed
  row_ids <- seq_len(nrow(rows))
  res <- do.call(rbind, mclapply(split(row_ids, cut(row_ids, cores, labels = FALSE)), function(rr) {
    t(sapply(rr, function(r) fit_row(killed[r, ], repelled[r, ])))
  }, mc.cores = cores))
  out[[type]] <- tibble(draw = rows$draw, k = rows$k, type = type, s = fed[, 1], dn0 = killed[, 1],
                        rn0 = repelled[, 1], q = killed[, 1] / (killed[, 1] + repelled[, 1]),
                        gamman = res[, "gamman"], rnm = res[, "rnm"])
  if (region == "east" && type != "dual_product") {
    at <- expand_grid(row = curve_rows, age = curve_ages)
    curves[[type]] <- tibble(draw = rows$draw[at$row], k = round(rows$k[at$row], 2), type = type,
                             t = age_years[at$age], dn = killed[cbind(at$row, at$age)],
                             rn = repelled[cbind(at$row, at$age)], s = fed[cbind(at$row, at$age)],
                             dn0 = killed[at$row, 1], rn0 = repelled[at$row, 1], gamman = res[at$row, "gamman"],
                             rnm = res[at$row, "rnm"])
  }
  check[[type]] <- tibble(draw = rows$draw, k = rows$k, type = type, rms_dn = res[, "rms_dn"],
                          max_dn = res[, "max_dn"], rms_rn = res[, "rms_rn"], rms_s = res[, "rms_s"],
                          dn_3y = killed[, n_ages], dn_max = apply(killed, 1, max),
                          g_at_bound = res[, "gamman"] <= 1.001 | res[, "gamman"] >= 0.999e6,
                          rnm_at_bound = res[, "rnm"] <= rnm_range[1] + 1e-9 | res[, "rnm"] >= rnm_range[2] - 1e-9)
  cat(type, "done in", round(as.numeric(Sys.time() - t0, units = "secs")), "s\n")
}
# the draw sets: the dual-AI net survey-weighted, or PermaNet Dual alone
write_draws <- function(dual_type, suffix) {
  draws <- bind_rows(out[c("pyr", "pbo_east", "pbo_west", dual_type)]) %>%
    mutate(k = round(k, 2), type = if_else(type == dual_type, "dual", type)) %>%
    pivot_wider(names_from = type, values_from = c(s, q, dn0, rn0, gamman, rnm)) %>% arrange(draw, k)
  stopifnot(!anyNA(draws), n_distinct(draws$draw) == n_draws, n_distinct(draws$k) == n_k)
  file <- file.path(fig5_dir, paste0("net_draws_", region, suffix, ".csv"))
  write_csv(draws, file)
  cat("wrote", file, ":", nrow(draws), "rows\n")
}
write_draws("dual", "")
write_draws("dual_product", "_permanet_dual")
if (region == "east") write_csv(bind_rows(curves), file.path(fig5_dir, "net_decay_curves_east.csv"))
check <- bind_rows(check)
write_csv(check, file.path(fig5_dir, paste0("net_draws_", region, "_check.csv")))

# report
all_out <- bind_rows(out)
cat("fits with gamman at a search bound:", sum(check$g_at_bound), "; rnm at a bound of rnm_range:",
    sum(check$rnm_at_bound), "(of", nrow(check), "); rows with dn(3 y) >= dn0:", sum(check$dn_3y >= all_out$dn0),
    "; rows with max dn(t) > dn0 + 0.001:", sum(check$dn_max > all_out$dn0 + 0.001), "\n")
print(bind_cols(check, rnm = all_out$rnm) %>% group_by(type) %>%
        summarise(rows = n(), both = sum(g_at_bound & rnm_at_bound), g_at_bound = sum(g_at_bound),
                  rnm_at_low = sum(rnm_at_bound & rnm < 0.5), rnm_at_high = sum(rnm_at_bound & rnm > 0.5)), width = 200)
median_q975 <- function(x) sprintf("%.4f (%.4f)", median(x), quantile(x, 0.975))
cat("Weighted RMS over age of the misfit of the exponential decay in dn, rn and s, median (97.5%) over draws:\n")
print(check %>% mutate(k = round(k, 2)) %>% filter(k %in% c(0.2, 0.5, 0.8)) %>% group_by(type, k) %>%
        summarise(rms_dn = median_q975(rms_dn), max_dn = median_q975(max_dn), rms_rn = median_q975(rms_rn),
                  rms_s = median_q975(rms_s), .groups = "drop"),
      n = 20, width = 200)
median_interval <- function(x, d = 3) {
  sprintf(paste0("%.", d, "f (%.", d, "f-%.", d, "f)"), median(x), quantile(x, 0.025), quantile(x, 0.975))
}
cat("Fitted rnm and gamman (days; H = gamman log 2 / 365 years), median (95% interval) over draws:\n")
print(all_out %>% mutate(k = round(k, 2)) %>% filter(k %in% c(0.2, 0.5, 0.8)) %>% group_by(type, k) %>%
        summarise(rnm = median_interval(rnm), H = median_interval(gamman * log(2) / year, 2),
                  gamman = median_interval(gamman, 0), .groups = "drop"),
      n = 20, width = 200)
untreated_r <- 1 - p_succeed_untreated / K0
cat("untreated-net r (rn at full decay in the hut model), median (95%):",
    sprintf("%.3f (%.3f-%.3f)", median(untreated_r), quantile(untreated_r, 0.025), quantile(untreated_r, 0.975)),
    "\n")
ranges <- all_out %>% group_by(type) %>%
  summarise(s_min = min(s), s_max = max(s), q_min = min(q), q_max = max(q), n_s_out = sum(s > .env$s_max),
            n_q_out = sum(q > .env$q_max), rnm_min = min(rnm), rnm_max = max(rnm),
            half_life_y_median = median(gamman * log(2) / year),
            hl_min = min(gamman * log(2) / year), hl_max = max(gamman * log(2) / year), .groups = "drop")
print(ranges %>% mutate(across(where(is.double), ~ signif(.x, 3))), width = 200)
