# The hut-model draws for the fifth simulation design (design_v5.R): per posterior draw and bioassay mortality k, each
# net type's new-net probabilities that a mosquito attempting to feed is killed (dn0), repelled (rn0) or feeds
# successfully (s = s_n0), q = dn0 / (dn0 + rn0), and the insecticidal decay gamman (days), from the final hut model
# share_v1 fit f3a_splPDENL_v7_feedpw3 (killing, feeding and entry). Definitions as doc/supp_hut_trial_model.md
# ("Probabilities that a net kills, repels or allows feeding"): East African huts, typical site and trial, feeding
# success without a net 0.699, sequential split; for a net with pyrethroid-part hazard Hp and chlorfenapyr hazard Hc
#   p_enter = exp(-(lam_det Hp^a_d + lam_det_c Hc^b_d)), p_survive = exp(-(Hp + Hc)), p_feed = exp(-(lam_fed Hp^a_f + lam_fed_c Hc^b_f)),
#   (powers: zeta_fc = (a_f, b_f), zeta_dc = (a_d, b_d) in fits with them; a_f = b_f = gam_fed in fed_pow 1 fits; else 1)
#   p_succeed_untreated_net = exp(-exp(alpha_f[East])) exp(-exp(alpha)),
#   s_n0 = p_enter p_survive p_feed p_succeed_untreated_net / 0.699, dn0 = p_enter (1 - p_survive), rn0 = 1 - s_n0 - dn0.
# Each type's probabilities are the survey-weighted averages over its products, each product's whole net hazard times
# exp(nu_p) (prod_net), nu_p fitted for products in the hut data, else one new draw N(0, sigma_nu^2) per posterior draw
# (seed 11, as dual_ai/net_age/decay/decay.R). Net types: pyr (pyrethroid-only), pbo_east (PBO, the East's phi_E),
# pbo_west (PBO, West and Central's phi), dual (dual-AI, chlorfenapyr; ell_D = 1).
# Decay (as decay.R's DECAY_FIT=net convention, fit to our own killing): the hazards at net age t decay as the hut model
# (Hp: pyrethroid 2^(-t/T_pyr), PBO-restored 2^(-t/T_PBO); Hc 2^(-t/T_chl)), giving the hut model's d_n0(t); gamman is
# the least-squares value of sum_t w(t) (dn0 exp(-t/gamman) - d_n0(t))^2 over t = 0, 0.01, ..., 3 years, dn0 fixed,
# w(t) trapezoid weights times the share of nets still held, S(t) of malariasimulation's logistic retention with
# half-life 2.5 y and k 20 (design_v5's retention; decay.R's S_ret). d_n0(t) is insecticide killing only (no background),
# so no floor is subtracted. Checks (printed and in net_draws_<name>_check.csv): weighted RMS over age of the dn misfit;
# of malariasimulation's rn(t) = (rn0 - rnm) exp(-t/gamman) + rnm, rnm = 0.619, against the hut model's r_n0(t)
# (reported, not fitted); and s, q against the design ranges (s <= 0.5, q <= 0.8).
# Fits with the resistance scaling by outcome and region (reg_res 2, e.g. f3a_splPDENL_v7_feedpw3ro; draws log_rho_or):
# each outcome o (killing, feeding, entering) uses its own pyrethroid term g(1) R_o,r(k), R_o,r(k) = exp(psi_o,r Delta(k)),
# Delta(k) = log g(k) - log g(1), psi_kill,WC = 1, the other five psi = exp(log_rho_or) (kill East, feed WC, feed East,
# enter WC, enter East): Hp = g(1) R 2^(-t/T_pyr) (pyrethroid-only), ell_D g(1) R 2^(-t/T_pyr) (dual-AI),
# g(1) [ell_B R 2^(-t/T_pyr) + phi_r (1 - R) 2^(-t/T_PBO)] (PBO); p_survive uses the killing term, p_enter the entering
# term, p_feed the feeding term; Hc unchanged. reg_res 3 fits (by species too): log_rho_or holds their An. gambiae
# complex cells (fit_feed.R), so the draws are for An. gambiae-dominated settings. pbo_east takes the East's psi and phi_E, pbo_west West and Central's psi
# and phi; pyr and dual the psi of the region PSI_REGION (E or WC), written as net_draws_<fit>_<E|WC>.csv. Without
# log_rho_or every psi is 1 (R = g(k) / g(1)): the hazards above are then the single-g ones.
#   cd <repo> && systemd-run --user --scope -p MemoryMax=8G -p CPUQuota=400% Rscript analysis/hut_model/mint_sim/make_net_draws_v5.R
#   (env FIT: the fit, default f3a_splPDENL_v7_feedpw3; PSI_REGION: E or WC, reg_res 2 fits only; NET_DRAWS_DIR: the
#   output folder, default MINT_OUT/results; DUAL_PRODUCT: a dual-AI product of the hut data whose nu alone the dual-AI
#   net takes, in place of the survey weights, written with the suffix _dual_<product, letters and digits only>)
# Writes results/net_draws_<fit>[_<PSI_REGION>].csv (MINT_OUT): draw, k, s_<type>, q_<type>, dn0_<type>, rn0_<type>,
# gamman_<type> (days).
source(file.path(Sys.getenv("HUT_DIR", "analysis/hut_model"), "paths.R"))
suppressMessages({library(tidyverse); library(parallel)})
fit_name <- Sys.getenv("FIT", "f3a_splPDENL_v7_feedpw3"); K0 <- 0.699; hE <- 2; rnm <- 0.619; s_max <- 0.5; q_max <- 0.8
n_draws <- 200; k_grid <- seq(0, 1, by = 0.01); t_y <- seq(0, 3, by = 0.01); year <- 365; cores <- 4
ret_h <- 2.5; ret_kappa <- 20
source(file.path(HUT, "share_v1", "pyr_hazard.R")); source(file.path(HUT, "share_v1", "fit_data.R"))

# retention weights (decay.R's S_ret: malariasimulation's logistic retention)
l_ret <- ret_h / sqrt(log(2) / (ret_kappa + log(2)))
S_ret <- function(t) { u <- pmin(t / l_ret, 1); ifelse(u >= 1, 0, exp(ret_kappa * (1 - 1 / (1 - u^2)))) }
nt <- length(t_y); w <- c(0.5, rep(1, nt - 2), 0.5) * S_ret(t_y); w <- w / sum(w)

# posterior draws (as decay.R: 200 evenly spaced)
fd <- readRDS(file.path(SV_OUT, "fits", paste0(fit_name, ".rds")))$draws
i <- round(seq(1, length(fd$alpha), length.out = n_draws))
d <- lapply(fd, function(x) if (length(dim(x)) == 2 && ncol(x) > 1) x[i, , drop = FALSE] else as.vector(x)[i])
rm(fd); nd <- n_draws; nk <- length(k_grid)
ell_D <- if (length(d$ell_D)) d$ell_D else rep(1, nd)
p_succ_u <- exp(-exp(d$alpha_f[, hE])) * exp(-exp(d$alpha))
wts <- read_csv(file.path(HUT_OUT, "procurement/survey_product_weights.csv"), show_col_types = FALSE)
pidx <- read_csv(fit_data(fit_name)$index, show_col_types = FALSE)
set.seed(11)
nu_of <- function(type) {
  ww <- filter(wts, type == .env$type)
  nu <- sapply(seq_len(nrow(ww)), \(q) if (ww$in_huts[q]) d$sigma_nu * d$z_nu[, pidx$p[match(ww$product[q], pidx$product)]]
               else d$sigma_nu * rnorm(nd))
  list(nu = matrix(nu, nrow = nd), w = ww$weight / sum(ww$weight))
}
NU <- list(pyr = nu_of("Pyrethroid-only"), pbo = nu_of("PBO"), dual = nu_of("Dual-AI"))
# DUAL_PRODUCT (a product in the hut data, e.g. "PermaNet Dual"): the dual-AI net takes that product's nu alone
dual_product <- Sys.getenv("DUAL_PRODUCT")
if (nzchar(dual_product)) {
  stopifnot(dual_product %in% pidx$product)
  NU$dual <- list(nu = matrix(d$sigma_nu * d$z_nu[, pidx$p[match(dual_product, pidx$product)]], nrow = nd), w = 1)
}

# resistance scaling psi_o,r per draw (1 without log_rho_or), and the region of the pyr and dual nets' psi
psi_fit <- length(d$log_rho_or) > 0
region <- if (psi_fit) Sys.getenv("PSI_REGION", "E") else ""
stopifnot(region %in% (if (psi_fit) c("E", "WC") else ""))
psi <- function(o, r) {
  j <- c(kill_E = 1, feed_WC = 2, feed_E = 3, enter_WC = 4, enter_E = 5)[paste(o, r, sep = "_")]
  if (!psi_fit || is.na(j)) rep(1, nd) else exp(d$log_rho_or[, j])
}
outcomes <- c("kill", "feed", "enter")

# hazards on rows (draw fastest, then k) x columns (age t)
G <- matrix(pyr_h(d, k_grid), nd, nk); G1 <- pyr_h(d, 1)            # g(k) (draws x k), g(1) (per draw)
dec <- function(Th) 2^(-outer(1 / rep(Th, nk), t_y))               # 2^(-t / T) per row (the row's draw's T)
col_d <- function(x) rep(x, nk)                                      # per-draw vector -> rows
dec_p <- dec(d$T_half[, 1]); dec_b <- dec(d$T_half[, 2])
# the pyrethroid part of a net's hazard at age t for one outcome: g(1) R(k), R = exp(psi Delta(k)), times decay
Hp_of <- function(net, psi_or, phi = NULL) {
  gR <- as.vector(exp(log(G1) + psi_or * (log(G) - log(G1))))      # g(1) R(k), rows
  switch(net,
         pyr = gR * dec_p,
         dual = col_d(ell_D) * gR * dec_p,
         pbo = col_d(d$ell_B) * gR * dec_p + col_d(phi) * (col_d(G1) - gR) * dec_b)
}
Hp_net <- function(net, r, phi = NULL) setNames(lapply(outcomes, \(o) Hp_of(net, psi(o, r), phi)), outcomes)
types <- list(pyr = list(nu = "pyr", Hp = Hp_net("pyr", region), Hc = 0),
              pbo_east = list(nu = "pbo", Hp = Hp_net("pbo", "E", d$phi_E), Hc = 0),
              pbo_west = list(nu = "pbo", Hp = Hp_net("pbo", "WC", d$phi), Hc = 0),
              dual = list(nu = "dual", Hp = Hp_net("dual", region), Hc = col_d(d$eta_chl) * dec(d$T_half[, 3])))
rm(dec_p, dec_b)
lam_det <- col_d(d$lam_det); lam_det_c <- col_d(d$lam_det_c); lam_fed <- col_d(d$lam_fed); lam_fed_c <- col_d(d$lam_fed_c)
# powers on the pyrethroid and chlorfenapyr terms of feeding and entering: zeta_fc / zeta_dc (fed_pow 3, det_pow 2),
# else one feeding power gam_fed on both terms (fed_pow 1), else 1
pw2 <- function(x) if (is.null(x)) matrix(1, nd, 2) else if (is.null(dim(x)) || ncol(x) == 1) cbind(as.vector(x), as.vector(x)) else x
zf <- pw2(if (!is.null(d$zeta_fc)) d$zeta_fc else d$gam_fed); zd <- pw2(d$zeta_dc)
zf1 <- col_d(zf[, 1]); zf2 <- col_d(zf[, 2]); zd1 <- col_d(zd[, 1]); zd2 <- col_d(zd[, 2]); psu <- col_d(p_succ_u)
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
    c(gm, wrms(Dn[r, 1] * e - Dn[r, ]), max(abs(Dn[r, 1] * e - Dn[r, ])), wrms((Rn[r, 1] - rnm) * e + rnm - Rn[r, ]))
  })), mc.cores = cores))
  out[[ty]] <- tibble(draw = rep(i, nk), k = rep(k_grid, each = nd), type = ty, s = S[, 1], dn0 = Dn[, 1], rn0 = Rn[, 1],
                      q = Dn[, 1] / (Dn[, 1] + Rn[, 1]), gamman = res[, 1])
  chk[[ty]] <- tibble(draw = rep(i, nk), k = rep(k_grid, each = nd), type = ty, rms_dn = res[, 2], max_dn = res[, 3],
                      rms_rn = res[, 4], dn_3y = Dn[, nt], dn_max = apply(Dn, 1, max), rn_untreated = 1 - rep(p_succ_u, nk) / K0, at_bound = res[, 1] <= 1.001 | res[, 1] >= 0.999e6)
  cat(ty, "done in", round(as.numeric(Sys.time() - t0, units = "secs")), "s\n")
}
draws <- bind_rows(out) %>% mutate(k = round(k, 2)) %>%
  pivot_wider(names_from = type, values_from = c(s, q, dn0, rn0, gamman)) %>% arrange(draw, k)
stopifnot(!anyNA(draws), n_distinct(draws$draw) == n_draws, n_distinct(draws$k) == nk)
file <- file.path(Sys.getenv("NET_DRAWS_DIR", file.path(MINT_OUT, "results")),
                  paste0("net_draws_", fit_name, if (psi_fit) paste0("_", region),
                         if (nzchar(dual_product)) paste0("_dual_", gsub("[^A-Za-z0-9]", "", dual_product)), ".csv"))
write_csv(draws, file); cat("wrote", file, ":", nrow(draws), "rows\n")
ck <- bind_rows(chk); write_csv(ck, sub("\\.csv$", "_check.csv", file))

# report
cat("fits at a search bound:", sum(ck$at_bound), "; rows with dn(3 y) >= dn0:", sum(ck$dn_3y >= bind_rows(out)$dn0),
    "; rows with max dn(t) > dn0 + 0.001:", sum(ck$dn_max > bind_rows(out)$dn0 + 0.001), "\n")
print(ck %>% filter(at_bound) %>% count(type, k = round(k, 2)) %>% pivot_wider(names_from = type, values_from = n, values_fill = 0), n = 20)
qs <- function(x) sprintf("%.4f (%.4f)", median(x), quantile(x, 0.975))
print(ck %>% mutate(k = round(k, 2)) %>% filter(k %in% c(0.1, 0.5, 0.9)) %>% group_by(type, k) %>%
        summarise(rms_dn = qs(rms_dn), max_dn = qs(max_dn), rms_rn = qs(rms_rn), .groups = "drop"), n = 20, width = 200)
print(ck %>% group_by(type) %>% summarise(rms_dn = qs(rms_dn), rms_rn = qs(rms_rn), .groups = "drop"))
cat("untreated-net r (rn at full decay in the hut model), median (95%):",
    sprintf("%.3f (%.3f-%.3f)", median(1 - p_succ_u / K0), quantile(1 - p_succ_u / K0, 0.025), quantile(1 - p_succ_u / K0, 0.975)), "; rnm", rnm, "\n")
rng <- bind_rows(out) %>% group_by(type) %>%
  summarise(s_min = min(s), s_max = max(s), q_min = min(q), q_max = max(q), n_s_out = sum(s > .env$s_max), n_q_out = sum(q > .env$q_max),
            half_life_y_median = median(gamman * log(2) / year), hl_min = min(gamman * log(2) / year), hl_max = max(gamman * log(2) / year),
            .groups = "drop")
print(rng %>% mutate(across(where(is.double), ~ signif(.x, 3))), width = 200)
