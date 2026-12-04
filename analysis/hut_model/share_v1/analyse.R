# share_v1 analysis (box, light). Reads the fits of joint_share.stan (fits/<model>.rds; S0 = nearby_v2 stage 2's
# nb25w3 / nb25w3_form3) and the stepping stones (ml/<model>.csv), and writes:
#   results/evidence.csv          log marginal likelihood of all hut arms given the bioassays, SE
#   results/diagnostics.csv       divergences, Rhat, ESS, minutes
#   results/parameters.csv        share parameters and main hut parameters
#   figures/net_24_72_<model>.png 2 x 2: new pyrethroid-only and dual-AI nets, 24 h and 72 h, against k
#   figures/share_24h.png         share of insecticide kills dead by 24 h: arms (Abbott-corrected) vs each model
#   results/pit_within_trial.csv  within-trial randomised PITs (k, background, exposure, delta0_t fitted; dual-AI arm
#                                 effects new), summaries printed
#   results/hut_mortality_at_k.csv new nets at k = 0.5, 0.9, 0.99, typical exposure and background
#   Rscript analyse.R <best model>   (the k table compares it with S0 of the same k form)
source(file.path(Sys.getenv("HUT_DIR", "analysis/hut_model"), "paths.R"))
suppressMessages({library(tidyverse); library(patchwork)})
D <- HUT
SV <- file.path(D, "share_v1"); S2 <- file.path(HUT_OUT, "nearby_v2/stage2")
DATA <- file.path(D, "joint_v4/data_v6")
best <- c(commandArgs(TRUE), "s3_log")[1]
arms <- read_csv(file.path(DATA, "arms.csv"), show_col_types = FALSE)
sd0 <- readRDS(file.path(SV_OUT, "runpod/data/s0_lin.rds"))
stopifnot(all(sd0$n_a == arms$n), nrow(arms) == sd0$A)
models <- c(outer(c("s0", "s1", "s2", "s3", "s4a", "s4b", "s2u", "s2p"), c("lin", "log"), paste, sep = "_"))
fit_file <- function(m) if (m == "s0_lin") file.path(S2, "fits/nb25w3.rds") else if (m == "s0_log")
  file.path(S2, "fits/nb25w3_form3.rds") else file.path(SV_OUT, "fits", paste0(m, ".rds"))
models <- models[file.exists(map_chr(models, fit_file))]
label <- function(m) paste0(c(s0 = "S0 H/(H+κ)", s1 = "S1 one share", s2 = "S2 share by type", s3 = "S3 type + aged",
                              s4a = "S4a S2 + δ0 by trial", s4b = "S4b S3 + δ0 by trial",
                              s2u = "S2u S2 + treated δ0_T", s2p = "S2p S2, δ0 ~ N+(0, 2)")[sub("_.*", "", m)],
                            ", ", if_else(grepl("lin", m), "linear", "log hazard"))
read_draws <- function(m) {
  f <- readRDS(fit_file(m))
  d <- map(f$draws, ~ if (length(dim(.x)) == 1) as.vector(.x) else .x)
  for (v in c("phi_E", "ell_D", "a_probit", "b_probit", "kappa", "gamma_aged", "sigma_d0", "delta0_T")) if (!is.null(d[[v]])) d[[v]] <- as.vector(d[[v]])
  if (!is.null(d$logit_pi) && is.null(dim(d$logit_pi))) d$logit_pi <- matrix(d$logit_pi, ncol = 1)
  d$diag <- f$diag
  d$d0T <- if (is.null(d$delta0_T)) d$delta0 else d$delta0_T   # holding factor of treated arms' background
  d
}
fits <- set_names(map(models, read_draws), models)
qs <- function(x) c(mean = mean(x), lo = unname(quantile(x, 0.025)), hi = unname(quantile(x, 0.975)))
fmt <- function(x) sprintf("%.2f (%.2f–%.2f)", mean(x), quantile(x, 0.025), quantile(x, 0.975))
# pyrethroid hazard of an unused net; share of insecticide kills dead by 24 h for net type t (1-3), aged flag, pulse H
pyr_h <- function(d, k) if (is.null(d$a_probit)) d$eta0 + d$eta1 * k else exp(d$a_probit + d$b_probit * qnorm(k))
share <- function(d, t, aged, H) {
  if (!is.null(d$kappa)) return(H / (H + d$kappa))
  lp <- d$logit_pi[, if (ncol(d$logit_pi) == 1) 1 else t]
  if (!is.null(d$gamma_aged)) lp <- lp + aged * d$gamma_aged
  plogis(lp)
}

# (1) evidence and diagnostics
ml <- map_dfr(models, function(m) {
  f <- file.path(SV_OUT, "ml", paste0(m, ".csv"))
  if (file.exists(f)) read_csv(f, show_col_types = FALSE) else NULL
})
if (nrow(ml) > 0) {
  ml <- ml %>% mutate(form = sub("_.*", "", model), k_form = sub(".*_", "", model)) %>%
    group_by(k_form) %>% mutate(delta_vs_s0 = log_ml - log_ml[form == "s0"][1]) %>% ungroup()
  write_csv(ml %>% mutate(across(where(is.double), ~ round(., 2))), file.path(SV_OUT, "results", "evidence.csv"))
  print(ml %>% select(model, log_ml, se, delta_vs_s0, min_ess, divergent, max_rhat_ll, minutes), width = 200)
}
diag <- imap_dfr(fits, ~ as_tibble(.x$diag) %>% mutate(model = .y))
write_csv(diag, file.path(SV_OUT, "results", "diagnostics.csv")); print(diag)
pars <- imap_dfr(fits, function(d, m) {
  v <- list(kappa = d$kappa, gamma_aged = d$gamma_aged, sigma_d0 = d$sigma_d0, delta0 = d$delta0, delta0_T = d$delta0_T,
            `1/(1+delta0)` = 1 / (1 + d$delta0), eta0 = d$eta0, eta1 = d$eta1, a = d$a_probit, b = d$b_probit,
            eta_chl = d$eta_chl, sigma_x = d$sigma_x, sigma_epsx = d$sigma_epsx, sigma_xi = d$sigma_xi, rho_h = d$rho_h)
  if (!is.null(d$logit_pi)) for (j in seq_len(ncol(d$logit_pi)))
    v[[paste0("pi_", if (ncol(d$logit_pi) == 1) "all" else c("pyr", "pbo", "dual")[j])]] <- plogis(d$logit_pi[, j])
  v <- v[!map_lgl(v, is.null)]
  tibble(model = m, par = names(v), s = map_chr(v, fmt))
}) %>% pivot_wider(names_from = model, values_from = s)
write_csv(pars, file.path(SV_OUT, "results", "parameters.csv")); print(pars, n = 40, width = 250)

# (2a) 2 x 2 figures
new_arms <- arms %>% mutate(lat = sd0$lat_a, has_bio = lat %in% sd0$lat_b) %>% filter(type %in% c("pyrethroid", "dual"), age_years == 0)
net_lab <- c(pyrethroid = "Pyrethroid-only", dual = "Dual-AI")
cols <- c(`Pyrethroid-only` = "#56B1F7", `Dual-AI` = "#AE017E")
plot_2x2 <- function(m) {
  d <- fits[[m]]; i <- round(seq(1, length(d$alpha), length.out = 1000))
  kd <- d$k[i, ]
  pts <- bind_rows(lapply(c(24, 72), function(h) new_arms %>% filter(!is.na(.data[[paste0("d", h)]])) %>%
    mutate(time = paste(h, "h"), m = .data[[paste0("d", h)]] / n, x = colMeans(kd)[lat],
           xmin = apply(kd, 2, quantile, 0.025)[lat], xmax = apply(kd, 2, quantile, 0.975)[lat]))) %>%
    mutate(net = factor(net_lab[type], net_lab))
  dd <- map(d[c("alpha", "d0T", "eta0", "eta1", "eta_chl", "ell_D", "kappa", "a_probit", "b_probit", "gamma_aged")],
            ~ if (is.null(.x)) NULL else .x[i]); dd$logit_pi <- if (is.null(d$logit_pi)) NULL else d$logit_pi[i, , drop = FALSE]
  kg <- if (is.null(d$a_probit)) seq(0, 1, by = 0.01) else seq(0.005, 0.99, by = 0.005)
  cur <- map_dfr(c(pyrethroid = 1, dual = 3), function(t) map_dfr(kg, function(k) {
    H <- pyr_h(dd, k); if (t == 3) H <- dd$ell_D * H + dd$eta_chl
    bg <- exp(dd$alpha)
    tibble(k = k, time = c("24 h", "72 h"),
           v = list(1 - exp(-bg) * (1 - share(dd, t, 0, H) * -expm1(-H)), 1 - exp(-(1 + dd$d0T) * bg - H)))
  }) %>% mutate(net = net_lab[c("pyrethroid", "dual")[(t == 3) + 1]])) %>%
    mutate(mean = map_dbl(v, mean), lo = map_dbl(v, quantile, 0.025), hi = map_dbl(v, quantile, 0.975), v = NULL,
           net = factor(net, net_lab))
  g <- ggplot(cur, aes(k)) +
    geom_linerange(data = pts, aes(x = x, y = m, xmin = xmin, xmax = xmax), colour = grey(0.8), linewidth = 0.25) +
    geom_point(data = pts, aes(x = x, y = m, size = n, shape = has_bio), colour = grey(0.6), fill = "white", stroke = 0.4) +
    geom_ribbon(aes(ymin = lo, ymax = hi, fill = net), alpha = 0.25) + geom_line(aes(y = mean, colour = net), linewidth = 0.7) +
    facet_grid(net ~ time) + scale_fill_manual(values = cols, guide = "none") + scale_colour_manual(values = cols, guide = "none") +
    scale_shape_manual(values = c(`TRUE` = 16, `FALSE` = 21), guide = "none") + scale_size_area(max_size = 2.5, guide = "none") +
    scale_x_continuous(labels = scales::percent, limits = c(0, 1), expand = c(0, 0), name = "Bioassay mortality") +
    scale_y_continuous(labels = scales::percent, limits = c(0, 1), expand = c(0, 0), name = "Hut mortality") +
    ggtitle(label(m)) + theme_classic(base_size = 9) +
    theme(strip.background = element_blank(), strip.text = element_text(face = "bold", size = 9),
          panel.spacing = unit(1.5, "lines"), plot.title = element_text(size = 9))
  ggsave(file.path(SV_OUT, "figures", paste0("net_24_72_", m, ".png")), g, width = 6.4, height = 5.6, dpi = 250, bg = "white")
}
walk(models, plot_2x2)

# (2b) share dead by 24 h: data (Abbott-corrected against the trial's untreated arms, late_deaths/share_24_72.R;
# arms with corrected 72 h mortality >= 10%) vs each model; untreated arms: d24 / d72 vs the model's 1 / (1 + delta0)
sh <- read_csv(file.path(HUT_OUT, "late_deaths/share_24_72.csv"), show_col_types = FALSE) %>% filter(c72 >= 0.1) %>%
  mutate(type = factor(type, c("Untreated", "Pyrethroid-only", "PBO", "Dual-AI")))
un <- arms %>% filter(type == "untreated", !is.na(d24), !is.na(d72), d72 > 0) %>%
  transmute(type = factor("Untreated", levels(sh$type)), age = "New", c72 = d72 / n, f = d24 / d72, n)
shd <- bind_rows(sh %>% select(type, age, c72, f, n), un) %>% mutate(age = factor(age, c("New", "Field-aged or washed")))
mods_fig <- models[grepl("_log$", models) | models == best]
c72g <- seq(0.1, 0.99, by = 0.01)
lines <- map_dfr(mods_fig, function(m) {
  d <- fits[[m]]; i <- round(seq(1, length(d$alpha), length.out = 1000))
  dd <- list(kappa = d$kappa[i], gamma_aged = d$gamma_aged[i], logit_pi = if (is.null(d$logit_pi)) NULL else d$logit_pi[i, , drop = FALSE])
  dd <- dd[!map_lgl(dd, is.null)]
  bind_rows(
    crossing(type = 1:3, aged = 0:1, c72 = c72g) %>% pmap_dfr(function(type, aged, c72) {
      s <- share(dd, type, aged, -log(1 - c72))
      tibble(type = c("Pyrethroid-only", "PBO", "Dual-AI")[type], aged, c72, mean = mean(s), lo = quantile(s, 0.025), hi = quantile(s, 0.975))
    }),
    { s <- 1 / (1 + d$delta0[i]); crossing(aged = 0:1, c72 = c(seq(0, 0.3, by = 0.01), 0.5)) %>%
        mutate(type = "Untreated", mean = mean(s), lo = quantile(s, 0.025), hi = quantile(s, 0.975)) }) %>%
    mutate(model = label(m))
}) %>% mutate(type = factor(type, levels(shd$type)), age = factor(c("New", "Field-aged or washed")[aged + 1], levels(shd$age)),
              lo = unname(lo), hi = unname(hi))
mcols <- set_names(c("#252525", "#E6550D", "#3182BD", "#31A354", "#756BB1", "#D6616B", "#8C6D31")[seq_along(mods_fig)], map_chr(mods_fig, label))
gs <- ggplot(shd, aes(c72, f)) + geom_hline(yintercept = 1, colour = grey(0.85)) +
  geom_point(aes(size = n), colour = grey(0.45), alpha = 0.6) +
  geom_ribbon(data = lines, aes(y = mean, ymin = lo, ymax = hi, fill = model), alpha = 0.10) +
  geom_line(data = lines, aes(y = mean, colour = model), linewidth = 0.5) +
  facet_grid(age ~ type) + scale_colour_manual(values = mcols, name = NULL) + scale_fill_manual(values = mcols, guide = "none") +
  scale_size_area(max_size = 3, name = "Mosquitoes") + coord_cartesian(ylim = c(0.15, 1.15)) +
  scale_x_continuous(labels = scales::percent, breaks = c(0.25, 0.5, 0.75), name = "Corrected 72 h mortality (untreated: 72 h mortality)") +
  ylab("Share of 72 h deaths dead by 24 h") + theme_classic(base_size = 9) +
  theme(strip.background = element_blank(), strip.text = element_text(face = "bold"), legend.position = "bottom",
        legend.box = "vertical") + guides(colour = guide_legend(nrow = 2))
ggsave(file.path(SV_OUT, "figures", "share_24h.png"), gs, width = 9, height = 5.4, dpi = 250, bg = "white")
# pooled observed vs fitted shares per type x age (observed pooled over arms, weights c72 n)
obs_pool <- shd %>% group_by(type, age) %>% summarise(arms = n(), observed = sum(f * c72 * n) / sum(c72 * n), .groups = "drop")
# fitted: each model's share at each arm's own corrected 72 h mortality (H = -log(1 - c72)), pooled with the same weights
fit_pool <- map_dfr(mods_fig, function(m) {
  d <- fits[[m]]
  shd %>% mutate(tt = match(as.character(type), c("Pyrethroid-only", "PBO", "Dual-AI")), aged = as.integer(age != "New")) %>%
    rowwise() %>% mutate(fs = if (is.na(tt)) mean(1 / (1 + d$delta0)) else mean(share(d, tt, aged, -log(1 - min(c72, 0.999))))) %>%
    ungroup() %>% group_by(type, age) %>% summarise(s = sprintf("%.2f", sum(fs * c72 * n) / sum(c72 * n)), .groups = "drop") %>%
    mutate(model = label(m))
}) %>% pivot_wider(names_from = model, values_from = s)
pool_tbl <- left_join(obs_pool, fit_pool, by = c("type", "age"))
write_csv(pool_tbl, file.path(SV_OUT, "results", "share_by_type_age.csv")); print(pool_tbl, width = 300)

# (3) within-trial PITs
rbb <- function(n, p, rho) { phi <- (1 - rho) / rho; p <- pmin(pmax(p, 1e-12), 1 - 1e-12); rbinom(length(p), n, rbeta(length(p), p * phi, (1 - p) * phi)) }
pit <- function(xs, v) (sum(xs > v) + runif(1) * sum(xs == v)) / length(xs)
x_last <- arms$n - coalesce(arms$d72, arms$d24); x24o <- arms$n - arms$d24
tp <- case_when(!is.na(arms$d24) & !is.na(arms$d72) ~ "Both", is.na(arms$d24) ~ "72 h only", TRUE ~ "24 h only")
types <- c("untreated", "pyrethroid", "pbo", "dual")
pit_all <- imap_dfr(fits, function(d, m) {
  set.seed(2026); i <- sample(length(d$alpha), 2000)
  map_dfr(seq_len(nrow(arms)), function(a) {
    j <- sd0$trial_a[a]; s <- sd0$site_t[j]; t <- sd0$type_a[a]
    bg <- exp(d$alpha[i] + d$sigma_0[i] * d$z_r0[i, s] + d$sigma_eps0[i] * d$z_eps0[i, j])
    d0 <- if (!is.null(d$z_d0)) d$delta0[i] * exp(d$sigma_d0[i] * d$z_d0[i, j]) else d$delta0[i]
    if (t > 0) d0 <- d0 / d$delta0[i] * d$d0T[i]   # treated arms: delta0_T (S2u)
    L24 <- bg; L72 <- (1 + d0) * bg
    xi_new <- rnorm(2000, 0, d$sigma_xi[i])
    if (t > 0) {
      k <- d$k[i, sd0$lat_a[a]]; A <- sd0$age_a[a]
      pyr <- pyr_h(map(d[c("eta0", "eta1", "a_probit", "b_probit")], ~ if (is.null(.x)) NULL else .x[i]), k) * 2^(-A / d$T_half[i, 1])
      phi_a <- if (sd0$east_s[s] == 1) d$phi_E[i] else d$phi[i]
      ins <- switch(t, pyr, d$ell_B[i] * pyr + phi_a * d$eta1[i] * (1 - k) * 2^(-A / d$T_half[i, 2]),
                    d$ell_D[i] * pyr + d$eta_chl[i] * 2^(-A / d$T_half[i, 3]))
      H <- exp(d$sigma_x[i] * d$z_rx[i, s] + d$sigma_epsx[i] * d$z_epsx[i, j] + (t == 3) * xi_new) * ins
      dd <- list(kappa = d$kappa[i], gamma_aged = d$gamma_aged[i], logit_pi = if (is.null(d$logit_pi)) NULL else d$logit_pi[i, , drop = FALSE])
      dd <- dd[!map_lgl(dd, is.null)]
      L24 <- L24 - log1p(-share(dd, t, A > 0, H) * -expm1(-H)); L72 <- L72 + H
    }
    rho <- d$rho_h[i]
    if (sd0$has24[a] == 1) {
      x24 <- rbb(arms$n[a], exp(-L24), rho)
      xl <- if (sd0$has72[a] == 1) rbb(x24, exp(-(L72 - L24)), rho) else x24
      p24 <- pit(x24, x24o[a])
    } else { xl <- rbb(arms$n[a], exp(-L72), rho); p24 <- NA }
    tibble(model = m, arm_id = arms$arm_id[a], type = types[t + 1], aged = arms$age_years[a] > 0, timepoints = tp[a],
           pit_last = pit(xl, x_last[a]), pit_24 = p24)
  })
})
write_csv(pit_all, file.path(SV_OUT, "results", "pit_within_trial.csv"))
ps <- function(x) sprintf("%.2f (%.2f)", mean(x), mean(x < 0.025 | x > 0.975))
pit_tbl <- bind_rows(
  pit_all %>% filter(type != "untreated") %>% group_by(model, group = paste("Last printed:", type)) %>% summarise(n = n(), s = ps(pit_last), .groups = "drop"),
  pit_all %>% filter(type != "untreated") %>% group_by(model, group = paste("Treated, last printed:", timepoints)) %>% summarise(n = n(), s = ps(pit_last), .groups = "drop"),
  pit_all %>% filter(type != "untreated", timepoints == "Both") %>% group_by(model, group = "Treated both: 24 h") %>% summarise(n = n(), s = ps(pit_24), .groups = "drop"),
  pit_all %>% filter(type != "untreated", timepoints == "Both") %>% group_by(model, group = paste("Treated both, 72 h:", if_else(aged, "aged", "new"))) %>% summarise(n = n(), s = ps(pit_last), .groups = "drop"),
  pit_all %>% filter(type == "untreated", timepoints == "Both") %>% group_by(model, group = "Untreated both: 72 h | 24 h") %>% summarise(n = n(), s = ps(pit_last), .groups = "drop"),
  pit_all %>% filter(type == "untreated", timepoints == "Both") %>% group_by(model, group = "Untreated both: 24 h") %>% summarise(n = n(), s = ps(pit_24), .groups = "drop")) %>%
  pivot_wider(names_from = model, values_from = s)
write_csv(pit_tbl, file.path(SV_OUT, "results", "pit_summary.csv")); print(pit_tbl, n = 40, width = 300)

# (4) hut mortality of new nets at fixed k: best vs S0 of the same k form
cmp <- unique(c(best, paste0("s0_", sub(".*_", "", best))))
cur <- map_dfr(cmp, function(m) {
  d <- fits[[m]]; bg <- exp(d$alpha)
  map_dfr(c(0.5, 0.9, 0.99), function(k) {
    pyr <- pyr_h(d, k)
    H <- list(`Pyrethroid-only` = pyr, `PBO, West` = d$ell_B * pyr + d$phi * d$eta1 * (1 - k),
              `PBO, East` = d$ell_B * pyr + d$phi_E * d$eta1 * (1 - k), `Dual-AI` = d$ell_D * pyr + d$eta_chl)
    tt <- c(1, 2, 2, 3)
    m24 <- imap(H, ~ 1 - exp(-bg) * (1 - share(d, tt[match(.y, names(H))], 0, .x) * -expm1(-.x)))
    m72 <- map(H, ~ 1 - exp(-(1 + d$d0T) * bg - .x))
    m24$`Dual-AI minus pyrethroid-only` <- m24$`Dual-AI` - m24$`Pyrethroid-only`
    m72$`Dual-AI minus pyrethroid-only` <- m72$`Dual-AI` - m72$`Pyrethroid-only`
    bind_rows(imap_dfr(m24, ~ tibble(net = .y, time = "24 h", s = fmt(.x))), imap_dfr(m72, ~ tibble(net = .y, time = "72 h", s = fmt(.x)))) %>%
      mutate(k = k, model = m)
  })
}) %>% pivot_wider(names_from = model, values_from = s) %>% arrange(time, factor(net, unique(net)), k)
write_csv(cur, file.path(SV_OUT, "results", "hut_mortality_at_k.csv")); print(cur, n = 40, width = 250)
