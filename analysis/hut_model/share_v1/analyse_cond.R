# share_v1, conditional-share models F1-F3, F2a, F3a (joint_cond.stan, log-hazard k form) against S0 (nb25w3_form3). Box, light.
#   Rscript analyse_cond.R <best model, e.g. f3_log>
# Writes results/cond_*.csv and figures/net_24_72_<model>.png:
#   cond_evidence.csv     stepping-stone log ML of all hut arms given the bioassays, vs S0 (share_v1/ml/s0_log.csv)
#   cond_parameters.csv   shares by type (plogis beta_f), gamma_f, sigma_f, rho_f, rho_h, alpha
#   cond_share.csv        arms with both counts (d72 > 0): observed d24/d72 vs fitted f, by type x age, median arm and pooled
#   cond_pit.csv          within-trial randomised PITs (fitted k, background, exposure, dual-AI arm and trial share effects):
#                         d24 | d72 and the last printed count, by type x age; untreated 72 h given 24 h (exact)
#   cond_exposure.csv     fitted trial log exposure by time points reported
#   cond_hut_mortality_at_k.csv   new nets at k = 0.5, 0.9, 0.99, typical trial (all effects 0)
source(file.path(Sys.getenv("HUT_DIR", "analysis/hut_model"), "paths.R"))
suppressMessages(library(tidyverse))
D <- HUT
SV <- file.path(D, "share_v1"); S2 <- file.path(HUT_OUT, "nearby_v2/stage2")
best <- c(commandArgs(TRUE), "f3_log")[1]
arms <- read_csv(file.path(D, "joint_v4/data_v6/arms.csv"), show_col_types = FALSE)
sd <- readRDS(file.path(SV_OUT, "runpod/data/f1_log.rds"))
stopifnot(all(sd$n_a == arms$n))
models <- c("f1_log", "f2_log", "f3_log", "f2a_log", "f3a_log")
models <- models[file.exists(file.path(SV_OUT, "fits", paste0(models, ".rds")))]
lab <- c(f1_log = "F1 common aged shift", f2_log = "F2 aged shift by type", f3_log = "F3 F2 + trial effect on share",
         f2a_log = "F2a share linear in net age, by type", f3a_log = "F3a F2a + trial effect on share",
         s0_log = "S0 H/(H+κ)")
rd <- function(f) {
  d <- map(readRDS(f)$draws, ~ if (length(dim(.x)) == 1) as.vector(.x) else .x)
  for (v in c("phi_E", "ell_D", "a_probit", "b_probit", "sigma_f", "kappa")) if (!is.null(d[[v]])) d[[v]] <- as.vector(d[[v]])
  if (!is.null(d$gamma_f) && is.null(dim(d$gamma_f))) d$gamma_f <- matrix(d$gamma_f, ncol = 1)
  d
}
fits <- set_names(map(file.path(SV_OUT, "fits", paste0(models, ".rds")), rd), models)
s0 <- rd(file.path(S2, "fits/nb25w3_form3.rds"))
fmt <- function(x) sprintf("%.2f (%.2f–%.2f)", mean(x), quantile(x, 0.025), quantile(x, 0.975))
types <- c("untreated", "pyrethroid", "pbo", "dual")
tlab <- c(untreated = "Untreated", pyrethroid = "Pyrethroid-only", pbo = "PBO", dual = "Dual-AI")
aged <- arms$age_years > 0

# evidence
ml <- map_dfr(c("s0_log", models), function(m) { f <- file.path(SV_OUT, "ml", paste0(m, ".csv")); if (file.exists(f)) read_csv(f, show_col_types = FALSE) })
ml <- ml %>% mutate(delta_vs_s0 = log_ml - log_ml[model == "s0_log"]) %>% select(model, log_ml, se, delta_vs_s0, min_ess, divergent, max_rhat_ll, minutes)
write_csv(ml %>% mutate(across(where(is.double), ~ round(., 2))), file.path(SV_OUT, "results", "cond_evidence.csv")); print(ml)
print(map_dfr(models, ~ as_tibble(readRDS(file.path(SV_OUT, "fits", paste0(.x, ".rds")))$diag)))

# parameters
pars <- imap_dfr(fits, function(d, m) {
  v <- list(alpha = d$alpha, rho_h = d$rho_h, rho_f = d$rho_f, sigma_f = d$sigma_f, sigma_epsx = d$sigma_epsx, sigma_x = d$sigma_x,
            a = d$a_probit, b = d$b_probit)
  for (t in 1:4) v[[paste0("share new, ", tlab[t])]] <- plogis(d$beta_f[, t])
  for (j in seq_len(ncol(d$gamma_f))) v[[paste0("gamma", if (ncol(d$gamma_f) > 1) paste0(", ", tlab[j + 1]))]] <- d$gamma_f[, j]
  v <- v[!map_lgl(v, is.null)]
  tibble(par = names(v), model = m, s = map_chr(v, fmt))
}) %>% pivot_wider(names_from = model, values_from = s)
write_csv(pars, file.path(SV_OUT, "results", "cond_parameters.csv")); print(pars, n = 30, width = 250)

# observed vs fitted share, arms with both counts
both <- which(sd$has24 == 1 & sd$has72 == 1 & arms$d72 > 0)
grp <- tibble(a = both, type = factor(tlab[arms$type[both]], tlab), age = if_else(aged[both], "aged", "new"),
              d24 = arms$d24[both], d72 = arms$d72[both])
obs <- grp %>% group_by(type, age) %>% summarise(arms = n(), obs_median = median(d24 / d72), obs_pooled = sum(d24) / sum(d72), .groups = "drop")
fitted <- imap_dfr(fits, function(d, m) {
  fa <- colMeans(plogis(d$lf[, both]))
  grp %>% mutate(f = fa) %>% group_by(type, age) %>%
    summarise(fit_median = median(f), fit_pooled = sum(f * d72) / sum(d72), .groups = "drop") %>% mutate(model = m)
})
share_tbl <- obs %>% left_join(fitted %>% pivot_wider(names_from = model, values_from = c(fit_median, fit_pooled)), by = c("type", "age"))
write_csv(share_tbl %>% mutate(across(where(is.double), ~ round(., 3))), file.path(SV_OUT, "results", "cond_share.csv"))
print(share_tbl %>% mutate(across(where(is.double), ~ round(., 2))), width = 250)

# within-trial PITs
rbb <- function(n, p, rho) { phi <- (1 - rho) / rho; p <- pmin(pmax(p, 1e-12), 1 - 1e-12); rbinom(length(p), n, rbeta(length(p), p * phi, (1 - p) * phi)) }
lbb <- function(x, n, p, rho) { phi <- (1 - rho) / rho; p <- pmin(pmax(p, 1e-12), 1 - 1e-12)
  lchoose(n, x) + lbeta(x + p * phi, n - x + (1 - p) * phi) - lbeta(p * phi, (1 - p) * phi) }
pit <- function(xs, v) (sum(xs < v) + runif(1) * sum(xs == v)) / length(xs)   # on deaths
tp <- case_when(sd$has24 == 1 & sd$has72 == 1 ~ "both", sd$has24 == 1 ~ "24 h only", TRUE ~ "72 h only")
pits <- imap_dfr(fits, function(d, m) {
  set.seed(2026); i <- sample(nrow(d$L72), 2000)
  map_dfr(seq_len(nrow(arms)), function(a) {
    m72 <- -expm1(-d$L72[i, a]); f <- plogis(d$lf[i, a])
    if (tp[a] == "both") {
      d72s <- rbb(arms$n[a], m72, d$rho_h[i])
      p_last <- pit(d72s, arms$d72[a])
      p_cond <- if (arms$d72[a] > 0) pit(rbb(arms$d72[a], f, d$rho_f[i]), arms$d24[a]) else NA
      p_untr <- NA
      if (sd$type_a[a] == 0) {   # exact: d72 given d24, mixed over 300 draws
        y <- arms$d24[a]:arms$n[a]; j <- i[1:300]
        w <- sapply(seq_along(j), function(r) { lw <- lbb(y, arms$n[a], -expm1(-d$L72[j[r], a]), d$rho_h[j[r]]) +
          lbb(arms$d24[a], y, plogis(d$lf[j[r], a]), d$rho_f[j[r]]); exp(lw - max(lw)) / sum(exp(lw - max(lw))) })
        pr <- rowMeans(w); o <- match(arms$d72[a], y)
        p_untr <- sum(pr[seq_len(o - 1)]) + runif(1) * pr[o]
      }
    } else if (tp[a] == "24 h only") {
      p_last <- pit(rbb(arms$n[a], f * m72, d$rho_h[i]), arms$d24[a]); p_cond <- NA; p_untr <- NA
    } else {
      p_last <- pit(rbb(arms$n[a], m72, d$rho_h[i]), arms$d72[a]); p_cond <- NA; p_untr <- NA
    }
    tibble(model = m, arm = arms$arm_id[a], type = tlab[arms$type[a]], age = if_else(aged[a], "aged", "new"),
           timepoints = tp[a], pit_last = p_last, pit_24_given_72 = p_cond, pit_72_given_24_untr = p_untr)
  })
})
write_csv(pits, file.path(SV_OUT, "results", "cond_pit_arms.csv"))
ps <- function(x) { x <- x[!is.na(x)]; sprintf("%.2f (%.2f; n %d)", mean(x), mean(x < 0.025 | x > 0.975), length(x)) }
pit_tbl <- bind_rows(
  pits %>% group_by(model, group = paste0("d24 | d72: ", type, ", ", age)) %>% filter(any(!is.na(pit_24_given_72))) %>% summarise(s = ps(pit_24_given_72), .groups = "drop"),
  pits %>% group_by(model, group = paste0("last count: ", type, ", ", age)) %>% summarise(s = ps(pit_last), .groups = "drop"),
  pits %>% group_by(model, group = paste0("last count, ", timepoints)) %>% filter(type != "Untreated") %>% summarise(s = ps(pit_last), .groups = "drop"),
  pits %>% filter(!is.na(pit_72_given_24_untr)) %>% group_by(model, group = "untreated, d72 | d24") %>% summarise(s = ps(pit_72_given_24_untr), .groups = "drop")) %>%
  pivot_wider(names_from = model, values_from = s)
write_csv(pit_tbl, file.path(SV_OUT, "results", "cond_pit.csv")); print(pit_tbl, n = 40, width = 250)

# exposure by time points reported (trials with treated arms)
tr <- tibble(j = sd$trial_a, tp, treated = sd$type_a > 0) %>% filter(treated) %>% group_by(j) %>%
  summarise(rep = if (n_distinct(tp) == 1) first(tp) else "mixed", .groups = "drop")
expo <- imap_dfr(c(list(s0_log = s0), fits), function(d, m) {
  LE <- as.vector(d$sigma_x) * d$z_rx[, sd$site_t] + as.vector(d$sigma_epsx) * d$z_epsx
  tr %>% mutate(logE = colMeans(LE)[j]) %>% group_by(rep) %>% summarise(trials = n(), mean_logE = round(mean(logE), 2), .groups = "drop") %>% mutate(model = m)
}) %>% pivot_wider(names_from = model, values_from = mean_logE)
write_csv(expo, file.path(SV_OUT, "results", "cond_exposure.csv")); print(expo)

# hut mortality of new nets at fixed k, typical trial; S0 for reference
pyr_h <- function(d, k) exp(d$a_probit + d$b_probit * qnorm(k))
cur <- map_dfr(c(best, "s0_log"), function(m) {
  d <- if (m == "s0_log") s0 else fits[[m]]; bg <- exp(d$alpha)
  map_dfr(c(0.5, 0.9, 0.99), function(k) {
    pyr <- pyr_h(d, k)
    H <- list(`Pyrethroid-only` = pyr, `PBO, West` = d$ell_B * pyr + d$phi * d$eta1 * (1 - k),
              `PBO, East` = d$ell_B * pyr + d$phi_E * d$eta1 * (1 - k), `Dual-AI` = d$ell_D * pyr + d$eta_chl)
    tt <- c(2, 3, 3, 4)
    if (m == "s0_log") {
      m24 <- map(H, ~ 1 - exp(-bg) * (1 - .x / (.x + d$kappa) * -expm1(-.x))); m72 <- map(H, ~ 1 - exp(-(1 + d$delta0) * bg - .x))
    } else {
      m72 <- map(H, ~ -expm1(-(bg + .x))); m24 <- imap(m72, ~ plogis(d$beta_f[, tt[match(.y, names(H))]]) * .x)
    }
    m24$`Dual-AI minus pyrethroid-only` <- m24$`Dual-AI` - m24$`Pyrethroid-only`
    m72$`Dual-AI minus pyrethroid-only` <- m72$`Dual-AI` - m72$`Pyrethroid-only`
    bind_rows(imap_dfr(m24, ~ tibble(net = .y, time = "24 h", s = fmt(.x))), imap_dfr(m72, ~ tibble(net = .y, time = "72 h", s = fmt(.x)))) %>%
      mutate(k = k, model = m)
  })
}) %>% pivot_wider(names_from = model, values_from = s) %>% arrange(time, factor(net, unique(net)), k)
write_csv(cur, file.path(SV_OUT, "results", "cond_hut_mortality_at_k.csv")); print(cur, n = 40, width = 250)

# 2 x 2 figures
new_arms <- arms %>% mutate(lat = sd$lat_a, has_bio = lat %in% sd$lat_b) %>% filter(type %in% c("pyrethroid", "dual"), age_years == 0)
net_lab <- c(pyrethroid = "Pyrethroid-only", dual = "Dual-AI"); cols <- c(`Pyrethroid-only` = "#56B1F7", `Dual-AI` = "#AE017E")
iwalk(fits, function(d, m) {
  i <- round(seq(1, length(d$alpha), length.out = 1000)); kd <- d$k[i, ]
  pts <- bind_rows(lapply(c(24, 72), function(h) new_arms %>% filter(!is.na(.data[[paste0("d", h)]])) %>%
    mutate(time = paste(h, "h"), y = .data[[paste0("d", h)]] / n, x = colMeans(kd)[lat],
           xmin = apply(kd, 2, quantile, 0.025)[lat], xmax = apply(kd, 2, quantile, 0.975)[lat]))) %>% mutate(net = factor(net_lab[type], net_lab))
  kg <- seq(0.005, 0.99, by = 0.005)
  cur <- map_dfr(c(pyrethroid = 2, dual = 4), function(t) map_dfr(kg, function(k) {
    H <- exp(d$a_probit[i] + d$b_probit[i] * qnorm(k)); if (t == 4) H <- d$ell_D[i] * H + d$eta_chl[i]
    m72 <- -expm1(-(exp(d$alpha[i]) + H))
    tibble(k = k, time = c("24 h", "72 h"), v = list(plogis(d$beta_f[i, t]) * m72, m72))
  }) %>% mutate(net = net_lab[(t == 4) + 1])) %>%
    mutate(mean = map_dbl(v, mean), lo = map_dbl(v, quantile, 0.025), hi = map_dbl(v, quantile, 0.975), v = NULL, net = factor(net, net_lab))
  g <- ggplot(cur, aes(k)) +
    geom_linerange(data = pts, aes(x = x, y = y, xmin = xmin, xmax = xmax), colour = grey(0.8), linewidth = 0.25) +
    geom_point(data = pts, aes(x = x, y = y, size = n, shape = has_bio), colour = grey(0.6), fill = "white", stroke = 0.4) +
    geom_ribbon(aes(ymin = lo, ymax = hi, fill = net), alpha = 0.25) + geom_line(aes(y = mean, colour = net), linewidth = 0.7) +
    facet_grid(net ~ time) + scale_fill_manual(values = cols, guide = "none") + scale_colour_manual(values = cols, guide = "none") +
    scale_shape_manual(values = c(`TRUE` = 16, `FALSE` = 21), guide = "none") + scale_size_area(max_size = 2.5, guide = "none") +
    scale_x_continuous(labels = scales::percent, limits = c(0, 1), expand = c(0, 0), name = "Bioassay mortality") +
    scale_y_continuous(labels = scales::percent, limits = c(0, 1), expand = c(0, 0), name = "Hut mortality") +
    ggtitle(lab[m]) + theme_classic(base_size = 9) +
    theme(strip.background = element_blank(), strip.text = element_text(face = "bold", size = 9), panel.spacing = unit(1.5, "lines"),
          plot.title = element_text(size = 9))
  ggsave(file.path(SV_OUT, "figures", paste0("net_24_72_", m, ".png")), g, width = 6.4, height = 5.6, dpi = 250, bg = "white")
})
