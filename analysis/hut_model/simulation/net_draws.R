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
K0 <- 0.699; hE <- 2; n_draws <- 200; t_y <- seq(0, 3, by = 0.01); cores <- 4
rnm_range <- c(0.25, 0.95)   # the simulation design's range of rnm
dual_product <- "PermaNet Dual"

# retention weights: malariasimulation's logistic retention
ret_h <- net_retention_half_life_days / year
l_ret <- ret_h / sqrt(log(2) / (net_retention_k + log(2)))
S_ret <- function(t) { u <- pmin(t / l_ret, 1); ifelse(u >= 1, 0, exp(net_retention_k * (1 - 1 / (1 - u^2)))) }
nt <- length(t_y); w <- c(0.5, rep(1, nt - 2), 0.5) * S_ret(t_y); w <- w / sum(w)

# posterior draws, 200 evenly spaced
fd <- read_draws()
i <- round(seq(1, length(fd$alpha), length.out = n_draws))
d <- lapply(fd, function(x) if (is.matrix(x)) x[i, , drop = FALSE] else x[i])
rm(fd); nd <- n_draws; nk <- length(k_grid)
p_succ_u <- exp(-exp(d$alpha_f[, hE])) * exp(-exp(d$alpha))

# the spline k form: the pyrethroid hazard of an unused net, exp(sum_j B_j(k) c_j) (draws x k)
pyr_h <- function(k) exp(d$c_spl %*% t(spline_basis(k, ncol(d$c_spl))))

# product nu per draw (draws x products) and weights within each net type
tb <- hut_tables(); wts <- tb$weights; pidx <- tb$index
set.seed(11)
nu_of <- function(w) list(nu = product_nu(d, seq_len(nd), w, pidx), w = w$weight / sum(w$weight))
NU <- list(pyr = nu_of(filter(wts, type == "Pyrethroid-only")), pbo = nu_of(filter(wts, type == "PBO")),
           dual = nu_of(filter(wts, type == "Dual-AI")))
stopifnot(dual_product %in% pidx$product)
NU$dual_product <- nu_of(tibble(product = dual_product, in_huts = TRUE, weight = 1))

# resistance scaling psi_o,r per draw
psi <- function(o, r) {
  j <- c(kill_east = 3, feed_west = 5, feed_east = 7, enter_west = 9, enter_east = 11)[paste(o, r, sep = "_")]
  if (is.na(j)) rep(1, nd) else exp(d$lrc[, j])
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
         dual = gR * dec_p,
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
# the joint fit of gamman and rnm to the hut model's killing x and repelling y (ages): for each log gamman, rnm is the
# weighted least-squares value, clamped to rnm_range; log gamman minimises the profile, from the best of a grid
lg_lim <- log(c(1, 1e6)); lg_grid <- seq(lg_lim[1], lg_lim[2], length.out = 61)
E_grid <- exp(-outer(1 / exp(lg_grid), t_d))                       # grid x ages
rnm_of <- function(e, rn0, y) {
  num <- as.vector(((1 - e) * (rep(y, each = nrow(e)) - rn0 * e)) %*% w); den <- as.vector((1 - e)^2 %*% w)
  pmin(pmax(num / den, rnm_range[1]), rnm_range[2])
}
fit_gr <- function(dn0, rn0, x, y) {
  sse <- function(e, rm) as.vector(((dn0 * e - rep(x, each = nrow(e)))^2 +
                                     ((rn0 - rm) * e + rm - rep(y, each = nrow(e)))^2) %*% w)
  j <- which.min(sse(E_grid, rnm_of(E_grid, rn0, y)))
  prof <- function(lg) { e <- matrix(exp(-t_d / exp(lg)), 1); sse(e, rnm_of(e, rn0, y)) }
  lg <- optimize(prof, lg_grid[c(max(j - 1, 1), min(j + 1, length(lg_grid)))], tol = 1e-8)$minimum
  if (prof(lg) > prof(lg_grid[j])) lg <- lg_grid[j]
  c(exp(lg), rnm_of(matrix(exp(-t_d / exp(lg)), 1), rn0, y))
}
wrms <- function(e) sqrt(sum(w * e^2))

out <- list(); chk <- list(); curves <- list()
# the hut model's decay curves at three bioassay mortalities, every 0.05 years, for the decay-fit figure (plot_net_decay.R:
# East African settings, the four net types)
k_cv <- match(c(0.2, 0.5, 0.8), round(k_grid, 2)); a_cv <- seq(1, nt, by = 5)
r_cv <- as.vector(outer(seq_len(nd), (k_cv - 1) * nd, "+"))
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
    f <- fit_gr(Dn[r, 1], Rn[r, 1], Dn[r, ], Rn[r, ]); e <- exp(-t_d / f[1])
    ed <- Dn[r, 1] * e - Dn[r, ]; er <- (Rn[r, 1] - f[2]) * e + f[2] - Rn[r, ]
    c(f, wrms(ed), max(abs(ed)), wrms(er), wrms(ed + er))
  })), mc.cores = cores))
  out[[ty]] <- tibble(draw = rep(i, nk), k = rep(k_grid, each = nd), type = ty, s = S[, 1], dn0 = Dn[, 1], rn0 = Rn[, 1],
                      q = Dn[, 1] / (Dn[, 1] + Rn[, 1]), gamman = res[, 1], rnm = res[, 2])
  if (region == "east" && ty != "dual_product") {
    cv <- expand_grid(r = r_cv, a = a_cv); di <- (cv$r - 1) %% nd + 1
    curves[[ty]] <- tibble(draw = i[di], k = round(k_grid[(cv$r - 1) %/% nd + 1], 2), type = ty, t = t_y[cv$a],
                           dn = Dn[cbind(cv$r, cv$a)], rn = Rn[cbind(cv$r, cv$a)], s = S[cbind(cv$r, cv$a)],
                           dn0 = Dn[cv$r, 1], rn0 = Rn[cv$r, 1], gamman = res[cv$r, 1], rnm = res[cv$r, 2])
  }
  chk[[ty]] <- tibble(draw = rep(i, nk), k = rep(k_grid, each = nd), type = ty, rms_dn = res[, 3], max_dn = res[, 4],
                      rms_rn = res[, 5], rms_s = res[, 6], dn_3y = Dn[, nt], dn_max = apply(Dn, 1, max),
                      g_at_bound = res[, 1] <= 1.001 | res[, 1] >= 0.999e6,
                      rnm_at_bound = res[, 2] <= rnm_range[1] + 1e-9 | res[, 2] >= rnm_range[2] - 1e-9)
  cat(ty, "done in", round(as.numeric(Sys.time() - t0, units = "secs")), "s\n")
}
# the draw sets: the dual-AI net survey-weighted, or PermaNet Dual alone
write_draws <- function(dual_type, suffix) {
  draws <- bind_rows(out[c("pyr", "pbo_east", "pbo_west", dual_type)]) %>%
    mutate(k = round(k, 2), type = if_else(type == dual_type, "dual", type)) %>%
    pivot_wider(names_from = type, values_from = c(s, q, dn0, rn0, gamman, rnm)) %>% arrange(draw, k)
  stopifnot(!anyNA(draws), n_distinct(draws$draw) == n_draws, n_distinct(draws$k) == nk)
  file <- file.path(fig5_dir, paste0("net_draws_", region, suffix, ".csv"))
  write_csv(draws, file); cat("wrote", file, ":", nrow(draws), "rows\n")
}
write_draws("dual", "")
write_draws("dual_product", "_permanet_dual")
if (region == "east") write_csv(bind_rows(curves), file.path(fig5_dir, "net_decay_curves_east.csv"))
ck <- bind_rows(chk); write_csv(ck, file.path(fig5_dir, paste0("net_draws_", region, "_check.csv")))

# report
all_out <- bind_rows(out)
cat("fits with gamman at a search bound:", sum(ck$g_at_bound), "; rnm at a bound of rnm_range:", sum(ck$rnm_at_bound),
    "(of", nrow(ck), "); rows with dn(3 y) >= dn0:", sum(ck$dn_3y >= all_out$dn0),
    "; rows with max dn(t) > dn0 + 0.001:", sum(ck$dn_max > all_out$dn0 + 0.001), "\n")
print(bind_cols(ck, rnm = all_out$rnm) %>% group_by(type) %>%
        summarise(rows = n(), both = sum(g_at_bound & rnm_at_bound), g_at_bound = sum(g_at_bound),
                  rnm_at_low = sum(rnm_at_bound & rnm < 0.5), rnm_at_high = sum(rnm_at_bound & rnm > 0.5)), width = 200)
qs <- function(x) sprintf("%.4f (%.4f)", median(x), quantile(x, 0.975))
cat("Weighted RMS over age of the misfit of the exponential decay in dn, rn and s, median (97.5%) over draws:\n")
print(ck %>% mutate(k = round(k, 2)) %>% filter(k %in% c(0.2, 0.5, 0.8)) %>% group_by(type, k) %>%
        summarise(rms_dn = qs(rms_dn), max_dn = qs(max_dn), rms_rn = qs(rms_rn), rms_s = qs(rms_s), .groups = "drop"),
      n = 20, width = 200)
qi <- function(x, d = 3) sprintf(paste0("%.", d, "f (%.", d, "f-%.", d, "f)"), median(x), quantile(x, 0.025), quantile(x, 0.975))
cat("Fitted rnm and gamman (days; H = gamman log 2 / 365 years), median (95% interval) over draws:\n")
print(all_out %>% mutate(k = round(k, 2)) %>% filter(k %in% c(0.2, 0.5, 0.8)) %>% group_by(type, k) %>%
        summarise(rnm = qi(rnm), H = qi(gamman * log(2) / year, 2), gamman = qi(gamman, 0), .groups = "drop"),
      n = 20, width = 200)
cat("untreated-net r (rn at full decay in the hut model), median (95%):",
    sprintf("%.3f (%.3f-%.3f)", median(1 - p_succ_u / K0), quantile(1 - p_succ_u / K0, 0.025),
            quantile(1 - p_succ_u / K0, 0.975)), "\n")
rng <- all_out %>% group_by(type) %>%
  summarise(s_min = min(s), s_max = max(s), q_min = min(q), q_max = max(q), n_s_out = sum(s > .env$s_max),
            n_q_out = sum(q > .env$q_max), rnm_min = min(rnm), rnm_max = max(rnm),
            half_life_y_median = median(gamman * log(2) / year),
            hl_min = min(gamman * log(2) / year), hl_max = max(gamman * log(2) / year), .groups = "drop")
print(rng %>% mutate(across(where(is.double), ~ signif(.x, 3))), width = 200)
