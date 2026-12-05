# One exponential insecticidal decay per posterior draw, net type and bioassay mortality k, for the malariasimulation
# runs behind Fig 5 (4 Dec 2026). malariasimulation 3.0.1 decays a net's killing as dn(t) = dn0 exp(-t / gamman) and its
# repelling as rn(t) = (rn0 - rnm) exp(-t / gamman) + rnm, rnm = 0.24, t net age in days (SIM_ALIGNMENT.md, section 2).
# Our hut model (share_v1 fit f3a_splPDENL_v7) gives hut mortality m(t) at net age t; net_params() of mint_sim/common.R
# (Churcher's chain) maps m to dn and rn. For each draw, net type and k this finds the gamman whose exponential, started
# at the new net's dn0 = dn(m(0)), best matches dn(m(t)) over 0-3 years, weighted by the share S(t) of nets still held.
#
# Hut mortality m(t): 72 h, background included (exp(alpha)), typical trial (site, trial and arm effects 0, exposure 1),
# current trials (era 0), as share_v1/plot_ratio.R. Each net type's m(t) is the survey-weighted average over its
# products (procurement/survey_product_weights.csv) of 1 - exp(-B - H(t) exp(nu_p)) (prod_net = 1: nu scales the whole
# net hazard); products not in the hut data draw nu ~ N(0, sigma_nu^2), one draw per posterior draw (seed 11). Hazards
# (doc/supp_hut_trial_model.md), unused-net pyrethroid hazard g(k) = pyr_h(), PBO hazard per unit phi g(1) - g(k) = pbo_h()
# (share_v1/pyr_hazard.R):
#   pyrethroid-only  g(k) 2^(-t/T_pyr)
#   PBO              ell_B g(k) 2^(-t/T_pyr) + phi_r (g(1) - g(k)) 2^(-t/T_PBO), phi_r = phi (West and Central) or phi_E (East)
#   dual-AI          ell_D g(k) 2^(-t/T_pyr) + eta_chl 2^(-t/T_chl)   (ell_D = 1 in this fit)
# No deltamethrin term (the fit has none). Dual-AI products: Interceptor G2 only (Royal Guard is the pyriproxyfen type).
#
# Fits, per draw x net type x k, on t = 0, 0.01, ..., 3 years (trapezoid weights times S(t)):
#   wls   gamman minimising sum_t w(t) (dn0 exp(-t/gamman) - dn(t))^2, dn0 fixed at the new-net value
#   mean  gamman with the w-weighted mean of dn0 exp(-t/gamman) equal to that of dn(t) (dn0 fixed)
# gamman searched on [1, 1e6] days; a fit at a bound is flagged (at_bound).
# Errors over 0-3 y: max |fit - model| and w-weighted RMS, in dn, in implied hut mortality m (dn inverted through
# net_params, which is increasing in m) and in rn (the sim's rn decay against net_params' rn(m(t))).
# Retention S(t): MITN compact sigmoid (Tan et al. 2026; Bhatt et al.), half-life h years and kappa:
#   S(t) = exp(kappa (1 - 1 / (1 - (t/l)^2))) for t < l, 0 after, l = h / sqrt(log 2 / (kappa + log 2))
# h = 1.58, kappa = 20 by default (pending Nick's decision); or an exponential of mean h years with kappa = "exp".
#
# DECAY_FIT=net (Nick, 4 Dec 2026): fit the net's own contribution, not through the background floor. In malariasimulation
# background mortality is a separate daily hazard (mum), not part of dn. dn0 = net_params(m0)$dn0 is kept (MINT
# convention: raw 72 h hut mortality, control not subtracted), but gamman is fitted to dn_net(t) = dn(t) - dn_bg, with
# dn_bg = net_params(1 - exp(-B))$dn0 the dn of a net with zero insecticidal hazard at the same draw:
#   wls   gamman minimising sum_t w(t) ((dn0 - dn_bg) exp(-t/gamman) - (dn(t) - dn_bg))^2
#   mean  weighted mean of (dn0 - dn_bg) exp(-t/gamman) equal to that of dn(t) - dn_bg
# Errors are then of dn_bg + (dn0 - dn_bg) exp(-t/gamman) against dn(t) (identical to the error in the net part), and
# in m implied by that; rn is not assessed (rn columns dropped). Outputs carry the suffix _net.
#   systemd-run --user --scope -p MemoryMax=6G -p CPUQuota=400% [DECAY_FIT=net] Rscript decay.R [h = 1.58] [kappa = 20] [out tag]
# Writes (in this folder) decay_draws<tag>.csv, decay_summary<tag>.csv, half_life_by_k<tag>.png, dn_fit_examples<tag>.png.
suppressMessages({ library(tidyverse); library(parallel) })
args <- commandArgs(TRUE)
ret_h <- if (length(args) >= 1) as.numeric(args[1]) else 1.58
ret_kappa <- if (length(args) >= 2) args[2] else "20"
fit_net <- Sys.getenv("DECAY_FIT", "raw") == "net"
tag <- if (length(args) >= 3) args[3] else if (fit_net) "_net" else ""
n_draws <- 200; k_grid <- seq(0, 1, by = 0.01); t_y <- seq(0, 3, by = 0.01); fit_name <- "f3a_splPDENL_v7"
cores <- 4

source(file.path(Sys.getenv("HUT_DIR", "analysis/hut_model"), "paths.R"))
D <- HUT; SV <- file.path(D, "share_v1")
OUT <- file.path(HUT_OUT, "net_age/decay")
source(file.path(HUT, "mint_sim/common.R"))   # net_params(), net_rnm, year
source(file.path(SV, "pyr_hazard.R"))                            # pyr_h(), pbo_h()
source(file.path(SV, "fit_data.R"))                              # fit_data(): product index

# --- retention weights -------------------------------------------------------
S_ret <- if (ret_kappa == "exp") function(t) exp(-t / ret_h) else {
  kap <- as.numeric(ret_kappa); l <- ret_h / sqrt(log(2) / (kap + log(2)))
  function(t) { u <- pmin(t / l, 1); ifelse(u >= 1, 0, exp(kap * (1 - 1 / (1 - u^2)))) }
}
nt <- length(t_y); trap <- c(0.5, rep(1, nt - 2), 0.5)
w <- trap * S_ret(t_y); w <- w / sum(w)
cat("retention: h =", ret_h, "y, kappa =", ret_kappa, "; S(3) =", round(S_ret(3), 3),
    "; mean age of held nets over 0-3 y =", round(sum(w * t_y), 3), "y\n")

# --- posterior draws ---------------------------------------------------------
fd <- readRDS(file.path(SV_OUT, "fits", paste0(fit_name, ".rds")))$draws
sdf <- readRDS(file.path(SV_OUT, "runpod/data", paste0(fit_name, ".rds")))
stopifnot(sdf$product_eff == 1, sdf$prod_net == 1, sdf$pyr_form == 5)
i <- round(seq(1, length(fd$alpha), length.out = n_draws))
d <- lapply(fd, function(x) if (length(dim(x)) == 2 && ncol(x) > 1) x[i, , drop = FALSE] else as.vector(x)[i])
rm(fd); nd <- n_draws; nk <- length(k_grid)
B <- exp(d$alpha)
ell_D <- if (length(d$ell_D)) d$ell_D else rep(1, nd)

wts <- read_csv(file.path(D, "procurement/survey_product_weights.csv"), show_col_types = FALSE)
pidx <- read_csv(fit_data(fit_name)$index, show_col_types = FALSE)
set.seed(11)
nu_of <- function(type) {   # draws x products of the type's survey products, and their weights (as plot_ratio.R)
  ww <- filter(wts, type == .env$type)
  nu <- sapply(seq_len(nrow(ww)), \(q) if (ww$in_huts[q]) d$sigma_nu * d$z_nu[, pidx$p[match(ww$product[q], pidx$product)]]
               else d$sigma_nu * rnorm(nd))
  list(nu = matrix(nu, nrow = nd), w = ww$weight / sum(ww$weight), product = ww$product)
}
NU <- list(pyr = nu_of("Pyrethroid-only"), pbo = nu_of("PBO"), dual = nu_of("Dual-AI"))

# --- hut mortality m[draw, k, t] by net type ---------------------------------
# arrays with draw fastest, then k, then t
G <- matrix(pyr_h(d, k_grid), nd, nk); Pb <- matrix(pbo_h(d, k_grid), nd, nk)
dk <- function(x) rep(as.vector(x), nt)                                  # [draw, k] -> [draw, k, t]
dt <- function(Th) as.vector(outer(Th, t_y, \(a, b) 2^(-b / a))[, rep(seq_len(nt), each = nk)])  # [draw, t] -> [draw, k, t]
Hp <- dk(G) * dt(d$T_half[, 1])
H <- list(pyrethroid = Hp,
          pbo_east = d$ell_B * Hp + d$phi_E * dk(Pb) * dt(d$T_half[, 2]),
          pbo_west = d$ell_B * Hp + d$phi * dk(Pb) * dt(d$T_half[, 2]),
          dual = ell_D * Hp + d$eta_chl * dt(d$T_half[, 3]))
rm(Hp)
nu_type <- c(pyrethroid = "pyr", pbo_east = "pbo", pbo_west = "pbo", dual = "dual")
hut_m <- function(h, x) { out <- 0; for (q in seq_along(x$w)) out <- out + x$w[q] * -expm1(-B - h * exp(x$nu[, q])); out }

# --- fits --------------------------------------------------------------------
t_d <- t_y * year
mg <- seq(0, 1, length.out = 100001); dng <- net_params(mg)$dn0; stopifnot(all(diff(dng) > 0))
m_of_dn <- function(x) approx(dng, mg, x, rule = 2)$y
wrms <- function(e) sqrt(sum(w * e^2))
fit_row <- function(x) {   # x: dn(t) on t_y
  dn0 <- x[1]
  o <- optimize(function(lg) sum(w * (dn0 * exp(-t_d / exp(lg)) - x)^2), log(c(1, 1e6)), tol = 1e-8)
  gw <- exp(o$minimum)
  target <- sum(w * x); f <- function(g) dn0 * sum(w * exp(-t_d / g)) - target
  gm <- if (f(1) >= 0) 1 else if (f(1e6) <= 0) 1e6 else uniroot(f, c(1, 1e6), tol = 1e-6)$root
  c(gw, gm)
}
errs <- function(dn_fit, decay, dn, m, rn, rn0) {   # decay = exp(-t / gamman)
  m_fit <- m_of_dn(dn_fit); e <- c(max(abs(dn_fit - dn)), wrms(dn_fit - dn), max(abs(m_fit - m)), wrms(m_fit - m))
  if (fit_net) return(e)
  rn_fit <- (rn0 - net_rnm) * decay + net_rnm
  c(e, max(abs(rn_fit - rn)), wrms(rn_fit - rn))
}
err_cols <- c("err_max_dn", "err_rms_dn", "err_max_m", "err_rms_m", if (!fit_net) c("err_max_rn", "err_rms_rn"))
dn_bg <- net_params(-expm1(-B))$dn0[rep(seq_len(nd), nk)]   # per row of the [draw x k, t] matrices

res <- list(); curves <- list()
for (ty in names(H)) {
  t0 <- Sys.time()
  m <- hut_m(H[[ty]], NU[[nu_type[ty]]]); np <- net_params(m)
  M <- matrix(m, nd * nk, nt); DN <- matrix(np$dn0, nd * nk, nt); RN <- matrix(np$rn0, nd * nk, nt)
  rows <- seq_len(nd * nk)
  out <- do.call(rbind, mclapply(split(rows, cut(rows, cores, labels = FALSE)), function(rr) t(sapply(rr, function(r) {
    fb <- if (fit_net) dn_bg[r] else 0
    g <- fit_row(DN[r, ] - fb); e_w <- exp(-t_d / g[1]); e_m <- exp(-t_d / g[2])
    dn_w <- fb + (DN[r, 1] - fb) * e_w; dn_m <- fb + (DN[r, 1] - fb) * e_m
    c(g, errs(dn_w, e_w, DN[r, ], M[r, ], RN[r, ], RN[r, 1]), errs(dn_m, e_m, DN[r, ], M[r, ], RN[r, ], RN[r, 1]))
  })), mc.cores = cores))
  colnames(out) <- c("gamman_days", "gamman_mean_days", err_cols, paste0(err_cols, "_mean"))
  res[[ty]] <- tibble(draw = rep(i, nk), net_type = ty, k = rep(k_grid, each = nd), m0 = M[, 1], m3 = M[, nt],
                      dn0 = DN[, 1], rn0 = RN[, 1], dn_floor = dn_bg,
                      w_mean_dn = as.vector(DN %*% w), as_tibble(out))
  # curves for the example figure: k = 0.1, 0.5, 0.9, every draw (the median-gamman draw is picked below)
  ex <- which(round(rep(k_grid, each = nd), 2) %in% c(0.1, 0.5, 0.9))
  curves[[ty]] <- tibble(row = rep(ex, nt), draw = rep(i, nk)[rep(ex, nt)], net_type = ty,
                         k = rep(k_grid, each = nd)[rep(ex, nt)], t = rep(t_y, each = length(ex)),
                         m = as.vector(M[ex, ]), dn = as.vector(DN[ex, ]), rn = as.vector(RN[ex, ]))
  cat(ty, "done in", round(as.numeric(Sys.time() - t0, units = "secs")), "s\n")
}
rm(H)
# chain curves m(t), dn(t), rn(t) on t_y at k = 0.1, 0.5, 0.9, every draw (with the age weights w), for checks of the
# simulated trajectories
write_csv(bind_rows(curves) %>% mutate(w = w[match(t, t_y)]), file.path(OUT, paste0("chain_curves", tag, ".csv")))
dr <- bind_rows(res) %>%
  mutate(half_life_years = gamman_days * log(2) / year, half_life_mean_years = gamman_mean_days * log(2) / year,
         at_bound = gamman_days <= 1.001 | gamman_days >= 0.999e6) %>%
  relocate(draw, net_type, k, m0, dn0, rn0, gamman_days, half_life_years, err_max_dn, err_rms_dn)
write_csv(dr, file.path(OUT, paste0("decay_draws", tag, ".csv")))
cat("fits at a search bound:", sum(dr$at_bound), "of", nrow(dr), "\n")

q <- function(x, p) unname(quantile(x, p, na.rm = TRUE))
sm <- dr %>% group_by(net_type, k) %>%
  summarise(m0_median = median(m0), dn0_median = median(dn0),
            half_life_median = median(half_life_years), half_life_lo = q(half_life_years, 0.025),
            half_life_hi = q(half_life_years, 0.975),
            half_life_mean_median = median(half_life_mean_years), half_life_mean_lo = q(half_life_mean_years, 0.025),
            half_life_mean_hi = q(half_life_mean_years, 0.975),
            across(all_of(c(err_cols, paste0(err_cols, "_mean"))), list(median = median, q975 = \(x) q(x, 0.975))),
            .groups = "drop")
write_csv(sm, file.path(OUT, paste0("decay_summary", tag, ".csv")))

# --- figures -----------------------------------------------------------------
type_lab <- c(pyrethroid = "Pyrethroid-only", pbo_east = "Pyrethroid-PBO, East", pbo_west = "Pyrethroid-PBO, West",
              dual = "Dual-AI")
type_col <- c(pyrethroid = "#56B1F7", pbo_east = "#8279BE", pbo_west = "#8279BE", dual = "#AE017E")
smf <- sm %>% mutate(net = factor(type_lab[net_type], type_lab))
g1 <- ggplot(smf, aes(k)) +
  geom_ribbon(aes(ymin = half_life_lo, ymax = half_life_hi, fill = net_type), alpha = 0.25) +
  geom_line(aes(y = half_life_median, colour = net_type), linewidth = 0.8) +
  facet_wrap(~ net, nrow = 1) +
  scale_colour_manual(values = type_col, guide = "none") + scale_fill_manual(values = type_col, guide = "none") +
  scale_x_continuous(labels = scales::percent, name = "Bioassay mortality", expand = c(0, 0)) +
  scale_y_log10(name = "Half-life of killing (years)") +
  theme_classic(base_size = 10) +
  theme(strip.background = element_blank(), strip.text = element_text(face = "bold"), panel.spacing = unit(1.2, "lines"),
        plot.margin = margin(5.5, 12, 5.5, 5.5))
ggsave(file.path(OUT, paste0("half_life_by_k", tag, ".png")), g1, width = 10, height = 3.2, dpi = 250, bg = "white")

# examples: per net type and k, the draw with the median WLS gamman (rank 100 of 200); with DECAY_FIT=net the
# net-attributable dn(t) - dn_bg and the fitted (dn0 - dn_bg) exp(-t / gamman)
pick <- dr %>% filter(round(k, 2) %in% c(0.1, 0.5, 0.9)) %>% group_by(net_type, k) %>%
  arrange(gamman_days, .by_group = TRUE) %>% slice(ceiling(n() / 2)) %>% ungroup() %>%
  select(net_type, k, draw, dn0, dn_floor, gamman_days, gamman_mean_days) %>% mutate(k = round(k, 2))
cv <- bind_rows(curves) %>% mutate(k = round(k, 2)) %>% semi_join(pick, by = c("net_type", "k", "draw")) %>%
  left_join(pick, by = c("net_type", "k", "draw")) %>%
  mutate(fb = if (fit_net) dn_floor else 0, dn = dn - fb,
         fit_wls = (dn0 - fb) * exp(-t * year / gamman_days), fit_mean = (dn0 - fb) * exp(-t * year / gamman_mean_days),
         net = factor(type_lab[net_type], type_lab), kl = factor(paste0("k = ", scales::percent(k))))
cl <- cv %>% select(net, kl, net_type, t, `Hut model` = dn, `Exponential, least squares` = fit_wls,
                    `Exponential, mean matched` = fit_mean) %>%
  pivot_longer(-c(net, kl, net_type, t), names_to = "curve") %>%
  mutate(curve = factor(curve, c("Hut model", "Exponential, least squares", "Exponential, mean matched")))
g2 <- ggplot(cl, aes(t, value, colour = net_type, linetype = curve)) +
  geom_line(linewidth = 0.7) + facet_grid(kl ~ net) +
  scale_colour_manual(values = type_col, guide = "none") +
  scale_linetype_manual(values = c("solid", "22", "11"), name = NULL) +
  scale_x_continuous(name = "Net age (years)", breaks = 0:3, expand = c(0, 0)) +
  scale_y_continuous(name = if (fit_net) "Probability killed by the net, dn - dn_bg" else "Probability killed, dn",
                     limits = c(0, NA)) +
  theme_classic(base_size = 10) +
  theme(strip.background = element_blank(), strip.text = element_text(face = "bold"), panel.spacing = unit(1, "lines"),
        legend.position = "bottom", plot.margin = margin(5.5, 12, 5.5, 5.5))
ggsave(file.path(OUT, paste0("dn_fit_examples", tag, ".png")), g2, width = 10, height = 7, dpi = 250, bg = "white")

print(sm %>% filter(round(k, 2) %in% c(0, 0.1, 0.5, 0.9, 1)) %>%
        select(net_type, k, m0_median, half_life_median, half_life_lo, half_life_hi, half_life_mean_median,
               err_max_dn_median, err_max_dn_q975, err_rms_dn_median, err_max_m_median, err_max_m_q975, any_of("err_max_rn_median")) %>%
        mutate(across(where(is.numeric), ~ signif(.x, 3))), n = 40, width = 250)
cat("hazard half-lives T_half (years) over the", nd, "draws, median (2.5%, 97.5%):\n")
for (j in 1:3) cat(" ", c("T_pyr", "T_PBO", "T_chl")[j], paste(signif(quantile(d$T_half[, j], c(0.5, 0.025, 0.975)), 3), collapse = ", "), "\n")
