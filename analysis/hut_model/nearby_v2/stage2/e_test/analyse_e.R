# ARCHIVED SNAPSHOT (copied 5 Dec 2026 from the working folder ~/ir_cube_checks/2026-11-30_epi_impact; not rerun since).
# Paths below are the working-folder originals; to rerun, repoint them with analysis/hut_model/paths.R (HUT, HUT_OUT).
# e-test analysis (box): leave-one-site-out held-out prediction of the own bioassays with the (population,
# pyrethroid) deviation e (fits/<range>__<fold>.rds from nearby_v2e.stan), against stage 1's fits without e
# (../../fits/). Held-out bioassays: per posterior draw, a new c_p ~ N(0, sigma_c^2) per population and a new
# e ~ N(0, sigma_e^2) per (population, pyrethroid) pair (0 without e), then beta-binomial noise; 4 replicates per draw,
# as stage 1's analyse.R. Writes results/elpd_e.csv, results/loso_e.csv, results/k_e.csv.
source("/home/nick/ir_cube_checks/2026-11-30_epi_impact/dual_ai/nearby_v2/common.R")
E <- file.path(OUT, "stage2", "e_test")
sites <- sites_tbl(); own <- own_bioassays(sites)
pops_own <- own %>% distinct(population, site, year) %>% arrange(population)
M <- 4
dbb_log <- function(X, N, q, phi) lchoose(N, X) + lbeta(X + q * phi, N - X + (1 - q) * phi) - lbeta(q * phi, (1 - q) * phi)
lme <- function(v) max(v) + log(mean(exp(v - max(v))))
eta_site <- function(dr, pop_idx, pyr_idx) {
  s_idx <- match(pops_own$site[pop_idx], sites$site); r_idx <- sites$r[s_idx]
  t <- (pops_own$year[pop_idx] - 2015) / 10; n <- nrow(dr$mu)
  dr$mu[, r_idx, drop = FALSE] + dr$m[, pyr_idx, drop = FALSE] +
    (dr$beta[, r_idx, drop = FALSE] + dr$b[, s_idx, drop = FALSE]) * matrix(t, n, length(t), byrow = TRUE) +
    dr$a[, s_idx, drop = FALSE]
}
folds <- list(); kk <- list(); hyp <- list()
for (id in c("base", "r25w3")) for (model in c("no e", "e")) {
  ff <- function(fold) if (model == "e") file.path(E, "fits", paste0(id, "__", fold, ".rds")) else
    file.path(OUT, "fits", paste0(id, "__", fold, ".rds"))
  # all-data fit: k per (population, pyrethroid) with its own e
  fit <- readRDS(ff("full")); dr <- fit$draws
  pop_i <- match(own$population, pops_own$population); pyr_i <- match(own$insecticide, pyrethroids)
  key <- paste(pop_i, pyr_i); ukey <- unique(key)
  lat <- own %>% distinct(population, insecticide, pooled_mort, high) %>%
    mutate(pi = match(population, pops_own$population), yi = match(insecticide, pyrethroids), q = match(paste(pi, yi), ukey))
  eta <- eta_site(dr, lat$pi, lat$yi) + dr$c[, lat$pi, drop = FALSE] + (if (model == "e") dr$e[, lat$q, drop = FALSE] else 0)
  k <- 1 - plogis(eta)
  kk[[paste(id, model)]] <- lat %>% transmute(range = id, model, population, insecticide, pooled_mort, high,
    k_med = apply(k, 2, median), k_lo = apply(k, 2, quantile, 0.05), k_hi = apply(k, 2, quantile, 0.95))
  use_e <- model == "e"
  hyp[[paste(id, model)]] <- tibble(range = id, model = model, par = c("sigma_c", "sigma_e", "sigma_g", "sigma_a"),
    med = c(median(dr$sigma_c), if (use_e) median(dr$sigma_e) else NA, median(dr$sigma_g), median(dr$sigma_a)),
    lo = c(quantile(dr$sigma_c, 0.05), if (use_e) quantile(dr$sigma_e, 0.05) else NA, quantile(dr$sigma_g, 0.05), quantile(dr$sigma_a, 0.05)),
    hi = c(quantile(dr$sigma_c, 0.95), if (use_e) quantile(dr$sigma_e, 0.95) else NA, quantile(dr$sigma_g, 0.95), quantile(dr$sigma_a, 0.95)),
    divergent_full = fit$diag$divergences)
  for (s0 in unique(own$site)) {
    fj <- readRDS(ff(s0)); dj <- fj$draws; nd <- nrow(dj$mu)
    ho <- filter(own, site == s0); X <- ho$N - ho$D; phi <- (1 - ho$rho) / ho$rho
    hp <- match(ho$population, pops_own$population); hy <- match(ho$insecticide, pyrethroids)
    up <- unique(hp); uq <- unique(paste(hp, hy))
    base_eta <- eta_site(dj, hp, hy)
    res <- map(1:M, function(rep) {
      set.seed(1000 * match(id, c("base", "r25w3")) + 10 * match(s0, sites$site) + rep)
      c_new <- matrix(rnorm(nd * length(up)), nd) * as.vector(dj$sigma_c)
      e_new <- matrix(rnorm(nd * length(uq)), nd) * (if (model == "e") as.vector(dj$sigma_e) else 0)
      q <- plogis(base_eta + c_new[, match(hp, up), drop = FALSE] + e_new[, match(paste(hp, hy), uq), drop = FALSE])
      ld <- sapply(seq_len(nrow(ho)), function(o) dbb_log(X[o], ho$N[o], q[, o], phi[o]))
      xs <- sapply(seq_len(nrow(ho)), function(o) rbinom(nd, ho$N[o], rbeta(nd, q[, o] * phi[o], (1 - q[, o]) * phi[o])))
      list(ld = matrix(ld, nd), xs = matrix(xs, nd))
    })
    ld <- do.call(rbind, map(res, "ld")); xs <- do.call(rbind, map(res, "xs"))
    lo <- apply(xs, 2, quantile, 0.05, type = 1); hi <- apply(xs, 2, quantile, 0.95, type = 1)
    folds[[paste(id, model, s0)]] <- ho %>% transmute(range = id, model, site, population, insecticide, N, D, pooled_mort,
      high, lpd = apply(ld, 2, lme), covered = X >= lo & X <= hi, pred_mort_lo = 1 - hi / N, pred_mort_hi = 1 - lo / N,
      divergent = fj$diag$divergences, rhat = fj$diag$max_rhat, ess = min(fj$diag$min_bulk_ess, fj$diag$min_tail_ess)) %>%
      mutate(site_joint_lpd = lme(rowSums(ld)))
  }
  message(id, " ", model, " done")
}
folds <- bind_rows(folds); kk <- bind_rows(kk)
se <- function(x) sqrt(length(x) * var(x))
st <- folds %>% group_by(range, model, site) %>% summarise(joint = first(site_joint_lpd), pw = sum(lpd), .groups = "drop")
ref <- st %>% filter(range == "base", model == "no e") %>% select(site, b = joint)
ref_m <- st %>% filter(model == "no e") %>% select(range, site, bm = joint)
elpd <- st %>% left_join(ref, by = "site") %>% left_join(ref_m, by = c("range", "site")) %>% group_by(range, model) %>%
  summarise(elpd_joint = sum(joint), se = se(joint), d_vs_baseline_no_e = sum(joint - b), se_d_baseline = se(joint - b),
            d_vs_same_range_no_e = sum(joint - bm), se_d_same = se(joint - bm), elpd_pw = sum(pw), .groups = "drop") %>%
  left_join(folds %>% group_by(range, model) %>% summarise(coverage = mean(covered), coverage_high = mean(covered[high]),
    max_div = max(divergent), max_rhat = max(rhat), min_ess = min(ess), .groups = "drop"), by = c("range", "model"))
write_csv(elpd %>% mutate(across(where(is.double), ~ round(., 3))), file.path(E, "results", "elpd_e.csv"))
write_csv(folds, file.path(E, "results", "loso_e.csv"))
write_csv(kk %>% mutate(across(where(is.double), ~ round(., 4))), file.path(E, "results", "k_e.csv"))
write_csv(bind_rows(hyp) %>% mutate(across(where(is.double), ~ round(., 3))), file.path(E, "results", "hyper_e.csv"))
print(elpd, width = 200)
print(folds %>% filter(population == "dual_w10") %>% select(range, model, insecticide, N, D, lpd, covered, pred_mort_lo, pred_mort_hi), n = 50)
print(kk %>% filter(population == "dual_w10") %>% arrange(insecticide, range, model), n = 50)
print(bind_rows(hyp), n = 50)
