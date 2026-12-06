# Prior against posterior for every parameter of a hut-model fit, in groups, to judge which sets of parameters the data
# inform (#75, Nick 6 Dec 2026). Per parameter: prior 95% interval (light grey line) and mean (mid grey point), posterior
# 95% interval (dark grey thick line) and mean (black point), each parameter on its own axis (prior drawn just above). Priors as joint_cond.stan
# states them, simulated (derived parameters through their definitions: sigma = sqrt(V s) etc.; spline coefficients
# c_spl = c1 + tau cumsum(dz); product effects nu_p = sigma_nu z_p). Posteriors from the fit's summary (nu_p from its
# draws). Left out: standardised random effects (z), and parameters the model does not use in this configuration (they
# keep their prior): eta0, eta1 (other k forms), sigma_xi (no dual-AI arm effects), rho_f (Dirichlet-multinomial
# mortality). For reg_res 3 fits (resistance scaling by outcome, region and species), with or without the
# interactions (lr_int), the East PBO share free or as a deviation (phi_dev); priors of T_half and sigma_g from the data.
#   Rscript analysis/hut_model/feeding/R/plot_prior_post.R <fit>   writes FEED_OUT/figures/prior_post_<group>_<fit>.png
suppressMessages(library(tidyverse))
source(file.path(Sys.getenv("HUT_DIR", "analysis/hut_model"), "paths.R")); source(file.path(HUT, "share_v1", "fit_data.R")); source(file.path(HUT, "feeding/R/beh_defaults.R"))
fit <- commandArgs(TRUE)[1]; tag <- str_remove(fit, "f3a_splPDENL_v7_")
F <- readRDS(file.path(SV_OUT, "fits", paste0(fit, ".rds"))); s <- F$summary; D <- F$draws
sd <- beh_defaults(readRDS(file.path(SV_OUT, "runpod/data", paste0(fit, ".rds")))); stopifnot(sd$reg_res == 3, sd$pyr_form == 5, sd$fed_pow == 3, sd$det_pow == 2)
set.seed(1); N <- 40000
hn <- function(sc) abs(rnorm(N, 0, sc)); lgn <- function(m, s) plogis(rnorm(N, m, s)); ln <- function(m, s) rlnorm(N, m, s)
V0 <- rexp(N, 0.5); s0 <- rbeta(N, 0.5, 0.5); Vx <- rexp(N, 0.5); sx <- rbeta(N, 0.5, 0.5)
c1 <- rnorm(N, sd$c1_mean, 1.5); tau <- hn(1)
dz <- matrix(abs(rnorm(N * (sd$NBS - 1))), N); csp <- c1 + cbind(0, t(apply(tau * dz, 1, cumsum)))
pyr <- c("permethrin", "deltamethrin", "alpha-cypermethrin", "lambda-cyhalothrin")   # bioassay order (forest_effects.R)
prod <- read_csv(fit_data(fit)$index, show_col_types = FALSE) %>% arrange(p)
# group, label, summary row (or NA: from draws), prior draws
P <- list()
add <- function(group, label, row, prior, post = NULL) P[[length(P) + 1]] <<- list(group = group, label = label, row = row, prior = prior, post = post)
for (r in seq_len(sd$R)) add("Bioassay model", sprintf("mu[%d] (region level)", r), sprintf("mu[%d]", r), rnorm(N, 0, 2))
for (r in seq_len(sd$R)) add("Bioassay model", sprintf("beta[%d] (region trend)", r), sprintf("beta[%d]", r), rnorm(N, 0, 2))
for (i in setdiff(seq_len(sd$I), sd$ref_i)) add("Bioassay model", sprintf("m, %s vs deltamethrin", pyr[i]), sprintf("m[%d]", i), rnorm(N, 0, 1))
for (v in c("sigma_a", "sigma_g", "sigma_d", "sigma_c")) add("Bioassay model", v, v, hn(if (v == "sigma_g") sd$sg_sd else 1))
add("Mortality baseline and error", "alpha (log background hazard)", "alpha", rnorm(N, -2.8, 1.5))
add("Mortality baseline and error", "sigma_0 (site)", "sigma_0", sqrt(V0 * s0)); add("Mortality baseline and error", "sigma_eps0 (trial)", "sigma_eps0", sqrt(V0 * (1 - s0)))
add("Mortality baseline and error", "rho_h (beta-binomial ICC)", "rho_h", lgn(qlogis(0.15), 1))
for (t in 1:4) add("Mortality baseline and error", sprintf("beta_f[%s] (24 h share)", c("untreated", "pyrethroid-only", "PBO", "dual-AI")[t]), sprintf("beta_f[%d]", t), rnorm(N, 1.5, 1))
for (t in 1:3) add("Mortality baseline and error", sprintf("gamma_f[%s] (aged, 24 h share)", c("pyrethroid-only", "PBO", "dual-AI")[t]), sprintf("gamma_f[%d]", t), rnorm(N, 0, 1))
add("Mortality baseline and error", "sigma_f (trial, 24 h share)", "sigma_f[1]", hn(1)); add("Mortality baseline and error", "mu_f (early era, 24 h share)", "mu_f[1]", rnorm(N))
add("Exposure and products", "sigma_x (site)", "sigma_x", sqrt(Vx * sx)); add("Exposure and products", "sigma_epsx (trial)", "sigma_epsx", sqrt(Vx * (1 - sx)))
add("Exposure and products", "mu_x (early era)", "mu_x[1]", rnorm(N)); add("Exposure and products", "sigma_nu (products)", "sigma_nu[1]", hn(0.5))
signu <- hn(0.5)
for (q in seq_len(sd$NP)) add("Exposure and products", sprintf("nu: %s", str_trunc(prod$product[q], 40)), NA, signu * rnorm(N), as.vector(D$sigma_nu) * D$z_nu[, q])
for (j in seq_len(sd$NBS)) add("Pyrethroid curve and decay", sprintf("c_spl[%d] (log hazard, spline)", j), sprintf("c_spl[%d]", j), csp[, j])
for (t in 1:3) add("Pyrethroid curve and decay", sprintf("T_half, %s (years)", c("pyrethroid", "PBO", "chlorfenapyr")[t]), sprintf("T_half[%d]", t), ln(sd$T_half_mu, sd$T_half_sd[t]))
add("Net types", "eta_chl (chlorfenapyr hazard)", "eta_chl", hn(1.5)); add("Net types", "ell_B (PBO net pyrethroid level)", "ell_B", ln(0, 0.5))
phi_pr <- runif(N); dE <- rnorm(N, 0, 0.5)
add("Net types", if (sd$phi_dev) "phi (PBO share, shared)" else "phi (PBO share, West and Central)", "phi", phi_pr)
if (sd$phi_dev) add("Net types", "delta_E (East deviation, logit PBO share)", "delta_E[1]", dE)
add("Net types", "phi_E (PBO share, East)", "phi_E[1]", if (sd$phi_dev) plogis(qlogis(phi_pr) + dE) else runif(N))
for (j in 1:4) add("Resistance scaling", sprintf("lr_main: %s", c("feeding", "entering", "East", "An. funestus")[j]), sprintf("lr_main[%d]", j), rnorm(N, 0, 0.5))
if (sd$lr_int) add("Resistance scaling", "tau_lr (interaction SD)", "tau_lr[1]", hn(0.5))
if (sd$lr_int) for (j in 1:5) add("Resistance scaling", sprintf("z_lr: %s", c("feeding x East", "entering x East", "feeding x funestus", "entering x funestus", "East x funestus")[j]), sprintf("z_lr[%d]", j), rnorm(N))
add("Feeding", "lam_fed (pyrethroid)", "lam_fed[1]", ln(0, 1)); add("Feeding", "lam_fed_c (chlorfenapyr)", "lam_fed_c[1]", ln(0, 1))
add("Feeding", "zeta_fc, pyrethroid power", "zeta_fc[1]", ln(0, 0.5)); add("Feeding", "zeta_fc, chlorfenapyr power", "zeta_fc[2]", ln(0, 0.5))
for (h in seq_len(sd$NH)) add("Feeding", sprintf("alpha_f[%d] (log baseline, hut design)", h), sprintf("alpha_f[%d]", h), rnorm(N, log(0.7), 1))
add("Feeding", "sigma_0f (site)", "sigma_0f[1]", hn(1)); add("Feeding", "sigma_eps0f (trial)", "sigma_eps0f[1]", hn(1))
for (h in seq_len(sd$NH)) add("Feeding", sprintf("rho_fed[%d] (beta-binomial ICC)", h), sprintf("rho_fed[%d]", h), lgn(qlogis(0.15), 1))
add("Entering", "lam_det (pyrethroid)", "lam_det[1]", ln(0, 1)); add("Entering", "lam_det_c (chlorfenapyr)", "lam_det_c[1]", ln(0, 1))
add("Entering", "zeta_dc, pyrethroid power", "zeta_dc[1]", ln(0, 0.5)); add("Entering", "zeta_dc, chlorfenapyr power", "zeta_dc[2]", ln(0, 0.5))
add("Entering", "mu_c0 (log baseline)", "mu_c0[1]", rnorm(N, 1.5, 2)); add("Entering", "sigma_c0 (block)", "sigma_c0[1]", hn(2))
add("Entering", "sigma_cs (site)", "sigma_cs[1]", hn(2)); add("Entering", "sigma_ct (trial)", "sigma_ct[1]", hn(2))
add("Entering", "isp_det (1 / sqrt(NB size))", "isp_det[1]", hn(1))
tab <- map_dfr(P, function(p) {
  post <- if (!is.na(p$row)) { stopifnot(p$row %in% rownames(s)); s[p$row, c("mean", "2.5%", "97.5%")] } else c(mean(p$post), quantile(p$post, c(0.025, 0.975)))
  tibble(group = p$group, label = p$label, pr_m = mean(p$prior), pr_lo = quantile(p$prior, 0.025), pr_hi = quantile(p$prior, 0.975),
         po_m = post[[1]], po_lo = post[[2]], po_hi = post[[3]])
}) %>% mutate(shrink = (po_hi - po_lo) / (pr_hi - pr_lo))   # posterior / prior 95% width
write_csv(tab, file.path(FEED_OUT, "results", paste0("prior_post_", tag, ".csv")))
for (g in unique(tab$group)) {
  x <- tab %>% filter(group == g) %>% mutate(label = factor(label, rev(unique(label))))
  pl <- ggplot(x, aes(y = 1)) +
    geom_segment(aes(x = pr_lo, xend = pr_hi, y = 1.6, yend = 1.6), colour = grey(0.8), linewidth = 0.8) + geom_point(aes(x = pr_m, y = 1.6), colour = grey(0.55), size = 1.8) +
    geom_segment(aes(x = po_lo, xend = po_hi, yend = 1), colour = grey(0.3), linewidth = 2.2) + geom_point(aes(x = po_m), colour = "black", size = 2) +
    scale_y_continuous(limits = c(0.6, 2)) +
    facet_wrap(~ label, ncol = 1, scales = "free_x", strip.position = "left") +
    labs(x = NULL, y = NULL, title = sprintf("%s: %s", tag, g)) +
    theme_minimal(base_size = 8) + theme(axis.text.y = element_blank(), panel.grid.minor = element_blank(), panel.grid.major.y = element_blank(),
                                         strip.text.y.left = element_text(angle = 0, hjust = 1), strip.placement = "outside", panel.spacing.y = unit(0.15, "lines"))
  ggsave(file.path(FEED_OUT, "figures", paste0("prior_post_", str_replace_all(tolower(g), "[^a-z]+", "_"), "_", tag, ".png")), pl,
         width = 7, height = 0.9 + 0.42 * nrow(x), dpi = 200, bg = "white", limitsize = FALSE)
}
options(width = 200); print(tab %>% mutate(across(where(is.numeric), ~ signif(.x, 2))) %>% as.data.frame())
