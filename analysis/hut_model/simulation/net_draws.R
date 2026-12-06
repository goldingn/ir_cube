# The nets of Fig. 5 from the hut-trial model (doc/supp_hut_trial_model.md, "Probabilities that a net kills, repels or
# allows feeding"): for 200 evenly spaced posterior draws of the final fit and bioassay mortality k = 0, 0.01, ..., 1,
# each net type's new-net probabilities that a mosquito attempting to feed is killed (dn0), repelled (rn0) or feeds
# successfully (s = s_n0), q = dn0 / (dn0 + rn0), and the mean lifetime gamman (days) of its insecticidal effect, as
# the simulations take them (settings.R).
#
# East African huts, typical site and trial, feeding success without a net K0 = 0.699, sequential split; for a net
# with pyrethroid-part hazard Hp and chlorfenapyr hazard Hc
#   p_enter = exp(-(lam_det Hp^a_d + lam_det_c Hc^b_d)), p_survive = exp(-(Hp + Hc)),
#   p_feed = exp(-(lam_fed Hp^a_f + lam_fed_c Hc^b_f)),   (a_f, b_f) = zeta_fc, (a_d, b_d) = zeta_dc
#   p_succeed_untreated_net = exp(-exp(alpha_f[East])) exp(-exp(alpha)),
#   s_n0 = p_enter p_survive p_feed p_succeed_untreated_net / K0, dn0 = p_enter (1 - p_survive), rn0 = 1 - s_n0 - dn0.
# Each type's probabilities are the survey-weighted averages over its products (procurement/survey_product_weights.csv),
# each product's whole net hazard times exp(nu_p), nu_p fitted for products in the hut data, else one new draw
# N(0, sigma_nu^2) per posterior draw (seed 11).
#
# Resistance scaling: each outcome o (killing, feeding, entering) and region r has its own pyrethroid term
# g(1) R_o,r(k), R_o,r(k) = exp(psi_o,r Delta(k)), Delta(k) = log g(k) - log g(1), g the spline k form; psi_kill,West = 1
# and the other five psi = exp(log_rho_or) (kill East, feed West, feed East, enter West, enter East), the fit's An.
# gambiae complex cells, so the nets are those of An. gambiae-dominated settings. The pyrethroid part of a net at age t:
#   pyrethroid-only  g(1) R 2^(-t/T_pyr)
#   dual-AI          ell_D g(1) R 2^(-t/T_pyr), and Hc = eta_chl 2^(-t/T_chl)
#   PBO              g(1) [ell_B R 2^(-t/T_pyr) + phi_r (1 - R) 2^(-t/T_PBO)]
# p_survive takes the killing term, p_enter the entering term, p_feed the feeding term. Net types: pyr
# (pyrethroid-only) and dual (dual-AI, chlorfenapyr) with the region's psi; pbo_east (PBO, the East's psi and phi_E)
# and pbo_west (PBO, West and Central's psi and phi) in both regions' files. Regions: east (UN M49 Eastern and
# Southern Africa, and Sudan) and west (West and Central Africa: the rest), as Fig. 5's maps.
#
# Decay: the hazards at net age t decay as above, giving the hut model's d_n0(t); gamman is the least-squares value of
# sum_t w(t) (dn0 exp(-t/gamman) - d_n0(t))^2 over t = 0, 0.01, ..., 3 years, dn0 fixed, w(t) trapezoid weights times
# the share of nets still held, S(t) of the simulations' logistic retention (settings.R). d_n0(t) is insecticide
# killing only (no background mortality, which malariasimulation has separately), so no floor is subtracted. Checks
# (printed, and in net_draws_<region>_check.csv): the weighted RMS over age of the misfit of dn; that of
# malariasimulation's rn(t) = (rn0 - rnm) exp(-t/gamman) + rnm against the hut model's r_n0(t) (reported, not fitted);
# and s, q against the design's ranges.
#
# Writes <HUT_OUT>/fig5/net_draws_<region>.csv (draw, k, s_<type>, q_<type>, dn0_<type>, rn0_<type>, gamman_<type>,
# days), and net_draws_<region>_permanet_dual.csv, the same with the dual-AI net as PermaNet Dual alone (its nu), for
# the tornado.
#   Rscript analysis/hut_model/simulation/net_draws.R <east | west>
source(file.path(Sys.getenv("HUT_DIR", "analysis/hut_model"), "simulation/settings.R"))
suppressMessages({library(tidyverse); library(parallel)})
region <- commandArgs(trailingOnly = TRUE)[1]
stopifnot(region %in% c("east", "west"))
K0 <- 0.699; hE <- 2; n_draws <- 200; t_y <- seq(0, 3, by = 0.01); cores <- 4
dual_product <- "PermaNet Dual"

# retention weights: malariasimulation's logistic retention
ret_h <- net_retention_half_life_days / year
l_ret <- ret_h / sqrt(log(2) / (net_retention_k + log(2)))
S_ret <- function(t) { u <- pmin(t / l_ret, 1); ifelse(u >= 1, 0, exp(net_retention_k * (1 - 1 / (1 - u^2)))) }
nt <- length(t_y); w <- c(0.5, rep(1, nt - 2), 0.5) * S_ret(t_y); w <- w / sum(w)

# posterior draws, 200 evenly spaced
fd <- readRDS(file.path(HUT_OUT, "fits", paste0(FIT, ".rds")))$draws
i <- round(seq(1, length(fd$alpha), length.out = n_draws))
d <- lapply(fd, function(x) if (length(dim(x)) == 2 && ncol(x) > 1) x[i, , drop = FALSE] else as.vector(x)[i])
rm(fd); nd <- n_draws; nk <- length(k_grid)
p_succ_u <- exp(-exp(d$alpha_f[, hE])) * exp(-exp(d$alpha))

# the spline k form: the pyrethroid hazard of an unused net, exp(sum_j B_j(k) c_j), cubic B-splines on the clamped knots
# of the Stan data (draws x k)
knots <- readRDS(file.path(HUT_OUT, "stan_data", paste0(FIT, ".rds")))$knots_s
pyr_h <- function(k) exp(d$c_spl %*% t(splines::splineDesign(knots, k, ord = 4, outer.ok = TRUE)))

# product nu per draw (draws x products) and weights within each net type
wts <- read_csv(file.path(HUT, "procurement/survey_product_weights.csv"), show_col_types = FALSE)
pidx <- read_csv(file.path(HUT, "products/product_index.csv"), show_col_types = FALSE)
nu_product <- function(product) d$sigma_nu * d$z_nu[, pidx$p[match(product, pidx$product)]]
set.seed(11)
nu_of <- function(type) {
  ww <- filter(wts, type == .env$type)
  nu <- sapply(seq_len(nrow(ww)), \(q) if (ww$in_huts[q]) nu_product(ww$product[q]) else d$sigma_nu * rnorm(nd))
  list(nu = matrix(nu, nrow = nd), w = ww$weight / sum(ww$weight))
}
NU <- list(pyr = nu_of("Pyrethroid-only"), pbo = nu_of("PBO"), dual = nu_of("Dual-AI"))
stopifnot(dual_product %in% pidx$product)
NU$dual_product <- list(nu = matrix(nu_product(dual_product), nrow = nd), w = 1)

# resistance scaling psi_o,r per draw
psi <- function(o, r) {
  j <- c(kill_east = 1, feed_west = 2, feed_east = 3, enter_west = 4, enter_east = 5)[paste(o, r, sep = "_")]
  if (is.na(j)) rep(1, nd) else exp(d$log_rho_or[, j])
}
outcomes <- c("kill", "feed", "enter")

# hazards on rows (draw fastest, then k) x columns (age t)
G <- matrix(pyr_h(k_grid), nd, nk); G1 <- as.vector(pyr_h(1))      # g(k) (draws x k), g(1) (per draw)
dec <- function(Th) 2^(-outer(1 / rep(Th, nk), t_y))               # 2^(-t / T) per row (the row's draw's T)
col_d <- function(x) rep(x, nk)                                      # per-draw vector -> rows
dec_p <- dec(d$T_half[, 1]); dec_b <- dec(d$T_half[, 2])
# the pyrethroid part of a net's hazard at age t for one outcome: g(1) R(k), R = exp(psi Delta(k)), times decay
Hp_of <- function(net, psi_or, phi = NULL) {
  gR <- as.vector(exp(log(G1) + psi_or * (log(G) - log(G1))))      # g(1) R(k), rows
  switch(net,
         pyr = gR * dec_p,
         dual = col_d(d$ell_D) * gR * dec_p,
         pbo = col_d(d$ell_B) * gR * dec_p + col_d(phi) * (col_d(G1) - gR) * dec_b)
}
Hp_net <- function(net, r, phi = NULL) setNames(lapply(outcomes, \(o) Hp_of(net, psi(o, r), phi)), outcomes)
Hc_dual <- col_d(d$eta_chl) * dec(d$T_half[, 3])
types <- list(pyr = list(nu = "pyr", Hp = Hp_net("pyr", region), Hc = 0),
              pbo_east = list(nu = "pbo", Hp = Hp_net("pbo", "east", d$phi_E), Hc = 0),
              pbo_west = list(nu = "pbo", Hp = Hp_net("pbo", "west", d$phi), Hc = 0),
              dual = list(nu = "dual", Hp = Hp_net("dual", region), Hc = Hc_dual),
              dual_product = list(nu = "dual_product", Hp = Hp_net("dual", region), Hc = Hc_dual))
rm(dec_p, dec_b)
lam_det <- col_d(d$lam_det); lam_det_c <- col_d(d$lam_det_c); lam_fed <- col_d(d$lam_fed); lam_fed_c <- col_d(d$lam_fed_c)
zf1 <- col_d(d$zeta_fc[, 1]); zf2 <- col_d(d$zeta_fc[, 2]); zd1 <- col_d(d$zeta_dc[, 1]); zd2 <- col_d(d$zeta_dc[, 2])
psu <- col_d(p_succ_u)
t_d <- t_y * year
fit_g <- function(dn0, x) exp(optimize(function(lg) sum(w * (dn0 * exp(-t_d / exp(lg)) - x)^2), log(c(1, 1e6)), tol = 1e-8)$minimum)
wrms <- function(e) sqrt(sum(w * e^2))

out <- list(); chk <- list()
for (ty in names(types)) {
  t0 <- Sys.time(); x <- types[[ty]]; nu <- NU[[x$nu]]
  Dn <- 0; S <- 0
  for (q in seq_along(nu$w)) {
    f <- col_d(exp(nu$nu[, q])); Hc <- f * x$Hc
    pe <- exp(-(lam_det * (f * x$Hp$enter)^zd1 + lam_det_c * Hc^zd2)); ps <- exp(-(f * x$Hp$kill + Hc))
    pf <- exp(-(lam_fed * (f * x$Hp$feed)^zf1 + lam_fed_c * Hc^zf2))
    Dn <- Dn + nu$w[q] * pe * (1 - ps); S <- S + nu$w[q] * pe * ps * pf * psu / K0
  }
  Rn <- 1 - S - Dn                                                   # rows x ages
  rows <- seq_len(nd * nk)
  res <- do.call(rbind, mclapply(split(rows, cut(rows, cores, labels = FALSE)), function(rr) t(sapply(rr, function(r) {
    gm <- fit_g(Dn[r, 1], Dn[r, ]); e <- exp(-t_d / gm)
    c(gm, wrms(Dn[r, 1] * e - Dn[r, ]), max(abs(Dn[r, 1] * e - Dn[r, ])), wrms((Rn[r, 1] - net_rnm) * e + net_rnm - Rn[r, ]))
  })), mc.cores = cores))
  out[[ty]] <- tibble(draw = rep(i, nk), k = rep(k_grid, each = nd), type = ty, s = S[, 1], dn0 = Dn[, 1], rn0 = Rn[, 1],
                      q = Dn[, 1] / (Dn[, 1] + Rn[, 1]), gamman = res[, 1])
  chk[[ty]] <- tibble(draw = rep(i, nk), k = rep(k_grid, each = nd), type = ty, rms_dn = res[, 2], max_dn = res[, 3],
                      rms_rn = res[, 4], dn_3y = Dn[, nt], dn_max = apply(Dn, 1, max),
                      at_bound = res[, 1] <= 1.001 | res[, 1] >= 0.999e6)
  cat(ty, "done in", round(as.numeric(Sys.time() - t0, units = "secs")), "s\n")
}
# the draw sets: the dual-AI net survey-weighted, or PermaNet Dual alone
write_draws <- function(dual_type, suffix) {
  draws <- bind_rows(out[c("pyr", "pbo_east", "pbo_west", dual_type)]) %>%
    mutate(k = round(k, 2), type = if_else(type == dual_type, "dual", type)) %>%
    pivot_wider(names_from = type, values_from = c(s, q, dn0, rn0, gamman)) %>% arrange(draw, k)
  stopifnot(!anyNA(draws), n_distinct(draws$draw) == n_draws, n_distinct(draws$k) == nk)
  file <- file.path(fig5_dir, paste0("net_draws_", region, suffix, ".csv"))
  write_csv(draws, file); cat("wrote", file, ":", nrow(draws), "rows\n")
}
write_draws("dual", "")
write_draws("dual_product", "_permanet_dual")
ck <- bind_rows(chk); write_csv(ck, file.path(fig5_dir, paste0("net_draws_", region, "_check.csv")))

# report
all_out <- bind_rows(out)
cat("fits at a search bound:", sum(ck$at_bound), "; rows with dn(3 y) >= dn0:", sum(ck$dn_3y >= all_out$dn0),
    "; rows with max dn(t) > dn0 + 0.001:", sum(ck$dn_max > all_out$dn0 + 0.001), "\n")
qs <- function(x) sprintf("%.4f (%.4f)", median(x), quantile(x, 0.975))
cat("Weighted RMS over age of the misfit of the exponential decay in dn and rn, median (97.5%) over draws:\n")
print(ck %>% mutate(k = round(k, 2)) %>% filter(k %in% c(0.1, 0.5, 0.9)) %>% group_by(type, k) %>%
        summarise(rms_dn = qs(rms_dn), max_dn = qs(max_dn), rms_rn = qs(rms_rn), .groups = "drop"), n = 20, width = 200)
cat("untreated-net r (rn at full decay in the hut model), median (95%):",
    sprintf("%.3f (%.3f-%.3f)", median(1 - p_succ_u / K0), quantile(1 - p_succ_u / K0, 0.025),
            quantile(1 - p_succ_u / K0, 0.975)), "; rnm", net_rnm, "\n")
rng <- all_out %>% group_by(type) %>%
  summarise(s_min = min(s), s_max = max(s), q_min = min(q), q_max = max(q), n_s_out = sum(s > .env$s_max),
            n_q_out = sum(q > .env$q_max), half_life_y_median = median(gamman * log(2) / year),
            hl_min = min(gamman * log(2) / year), hl_max = max(gamman * log(2) / year), .groups = "drop")
print(rng %>% mutate(across(where(is.double), ~ signif(.x, 3))), width = 200)
