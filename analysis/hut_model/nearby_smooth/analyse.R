# ARCHIVED SNAPSHOT (copied 5 Dec 2026 from the working folder ~/ir_cube_checks/2026-11-30_epi_impact; not rerun since).
# Paths below are the working-folder originals; to rerun, repoint them with analysis/hut_model/paths.R (HUT, HUT_OUT).
# nearby_smooth: analysis of the monotone smooth fits (fits/<option id>__<fold>.rds), with nearby_v2's procedure:
#   leave-one-site-out predictions of the held-out own bioassays (new c_p ~ N(0, sigma_c^2), 4 per draw, beta-binomial
#   noise), joint and pointwise elpd, 90% coverage; differences paired by site against nearby_v2's baseline (reused
#   from nearby_v2/results: it has no nearby data) and the linear model refitted on the cleaned nearby set (linear/fits:
#   25 km +-3 y, 25 km all years, 10 km all years); k per (population, pyrethroid) from the all-data fits;
#   hyperparameters; reversals in the raw nearby data and the residuals / d_l there; figure of the site trajectories.
#   Writes results/*.csv, figures/*.png.
source("/home/nick/ir_cube_checks/2026-11-30_epi_impact/dual_ai/nearby_smooth/common.R")
sites <- sites_tbl()
own <- own_bioassays(sites)
pops_own <- own %>% distinct(population, site, year) %>% arrange(population)
lat <- own %>% distinct(population, insecticide, site, year, pooled_mort, high)
specs <- bind_rows(
  tibble(id = c("r10wall", "r25w3", "r25wall"), range = c("linear, 10 km, all years", "linear, 25 km, ±3 y",
                                                          "linear, 25 km, all years"), type = "linear"),
  opts %>% transmute(id, range = sub("smooth", "monotone", range), type = "monotone"))
fit_file <- function(id, fold) file.path(OUT, if (grepl("^r", id)) "linear/fits" else "fits", paste0(id, "__", fold, ".rds"))
M <- 4
dir.create(file.path(OUT, "figures"), showWarnings = FALSE)

eta_own <- function(dr, pop_idx, pyr_idx, c_mat) {
  if (!is.null(dr$u_p)) return(dr$u_p[, pop_idx, drop = FALSE] + dr$m[, pyr_idx, drop = FALSE] + c_mat[, pop_idx, drop = FALSE])
  s_idx <- match(pops_own$site[pop_idx], sites$site); r_idx <- sites$r[s_idx]   # linear (nearby_v2's analyse.R)
  t <- (pops_own$year[pop_idx] - 2015) / 10; n <- nrow(dr$mu)
  dr$mu[, r_idx, drop = FALSE] + dr$m[, pyr_idx, drop = FALSE] +
    (dr$beta[, r_idx, drop = FALSE] + dr$b[, s_idx, drop = FALSE]) * matrix(t, n, length(t), byrow = TRUE) +
    dr$a[, s_idx, drop = FALSE] + c_mat[, pop_idx, drop = FALSE]
}
dbb_log <- function(X, N, q, phi) lchoose(N, X) + lbeta(X + q * phi, N - X + (1 - q) * phi) - lbeta(q * phi, (1 - q) * phi)
lme <- function(v) max(v) + log(mean(exp(v - max(v))))
qs <- function(x) c(med = median(x), lo = unname(quantile(x, 0.05)), hi = unname(quantile(x, 0.95)))

diag_all <- list(); folds_all <- list(); k_all <- list(); hyp_all <- list()
for (j in seq_len(nrow(specs))) {
  id <- specs$id[j]; rg <- specs$range[j]
  ff <- readRDS(fit_file(id, "full")); dr <- ff$draws
  diag_all[[paste(id, "full")]] <- mutate(ff$diag, range = rg, fold = "full",
                                          first_pass_flagged = !is.null(ff$first_pass))
  k <- 1 - plogis(eta_own(dr, match(lat$population, pops_own$population), match(lat$insecticide, pyrethroids), dr$c))
  k_all[[id]] <- lat %>% mutate(range = rg, k_med = apply(k, 2, median), k_lo = apply(k, 2, quantile, 0.05),
                                k_hi = apply(k, 2, quantile, 0.95))
  if (specs$type[j] == "monotone") {
    h <- list(sigma_a = dr$sigma_a, sigma_w = dr$sigma_w, sigma_e = dr$sigma_e, sigma_c = dr$sigma_c, sigma_d = dr$sigma_d)
    for (r in seq_along(regions)) h[[paste0("rate[", regions[r], "]")]] <- exp(dr$lambda[, r])
  } else {
    h <- list(sigma_a = dr$sigma_a, sigma_g = dr$sigma_g, sigma_c = dr$sigma_c, sigma_d = dr$sigma_d)
    for (r in seq_along(regions)) h[[paste0("beta[", regions[r], "]")]] <- dr$beta[, r]
  }
  for (r in seq_along(regions)) h[[paste0("mu[", regions[r], "]")]] <- dr$mu[, r]
  for (i in 2:length(pyrethroids)) h[[paste0("m[", pyrethroids[i], "]")]] <- dr$m[, i]
  hyp_all[[id]] <- imap_dfr(h, function(x, p) as_tibble_row(c(par = p, round(qs(x), 3)))) %>%
    mutate(range = rg, across(c(med, lo, hi), as.numeric))
  for (s0 in unique(own$site)) {
    fj <- readRDS(fit_file(id, s0)); dj <- fj$draws
    diag_all[[paste(id, s0)]] <- mutate(fj$diag, range = rg, fold = s0, first_pass_flagged = !is.null(fj$first_pass))
    ho <- filter(own, site == s0)
    X <- ho$N - ho$D; phi <- (1 - ho$rho) / ho$rho
    nd <- nrow(dj$mu)
    res <- map(1:M, function(rep) {
      set.seed(1000 * (20 + j) + 10 * match(s0, sites$site) + rep)
      c_new <- matrix(rnorm(nd * nrow(pops_own)), nd) * as.vector(dj$sigma_c)
      q <- plogis(eta_own(dj, match(ho$population, pops_own$population), match(ho$insecticide, pyrethroids), c_new))
      ld <- sapply(seq_len(nrow(ho)), function(o) dbb_log(X[o], ho$N[o], q[, o], phi[o]))
      xs <- sapply(seq_len(nrow(ho)), function(o) rbinom(nd, ho$N[o], rbeta(nd, q[, o] * phi[o], (1 - q[, o]) * phi[o])))
      list(ld = matrix(ld, nd), xs = matrix(xs, nd))
    })
    ld <- do.call(rbind, map(res, "ld")); xs <- do.call(rbind, map(res, "xs"))
    lo <- apply(xs, 2, quantile, 0.05, type = 1); hi <- apply(xs, 2, quantile, 0.95, type = 1)
    folds_all[[paste(id, s0)]] <- ho %>%
      transmute(range = rg, site, population, insecticide, N, D, pooled_mort, high,
                lpd = apply(ld, 2, lme), covered = X >= lo & X <= hi,
                pred_mort_lo = 1 - hi / N, pred_mort_hi = 1 - lo / N) %>%
      mutate(site_joint_lpd = lme(rowSums(ld)))
  }
  message(format(Sys.time()), " ", id, " done")
}

# nearby_v2's baseline (no nearby data, so unaffected by the cleaning; reused, not refitted)
v2 <- read_csv(file.path(OUT_V2, "results", "loso_predictions.csv"), show_col_types = FALSE) %>% filter(range == "baseline")
rl <- c("baseline", specs$range)
folds_new <- bind_rows(folds_all)
folds <- bind_rows(v2, folds_new) %>% mutate(range = factor(range, rl))
diag <- bind_rows(diag_all)
kt <- bind_rows(k_all)
hyp <- bind_rows(hyp_all)

se <- function(x) sqrt(length(x) * var(x))
site_tot <- folds %>% group_by(range, site) %>%
  summarise(joint = first(site_joint_lpd), pw = sum(lpd), pw_high = sum(lpd[high]), n_high = sum(high), .groups = "drop")
paired <- function(ref, lab) {
  b <- filter(site_tot, range == ref) %>% select(site, b_joint = joint, b_pw_high = pw_high)
  site_tot %>% left_join(b, by = "site") %>% group_by(range) %>%
    summarise(!!paste0("d_joint_", lab) := sum(joint - b_joint), !!paste0("se_d_joint_", lab) := se(joint - b_joint),
              .groups = "drop")
}
elpd <- site_tot %>% left_join(filter(site_tot, range == "baseline") %>% select(site, b_pw_high = pw_high), by = "site") %>%
  group_by(range) %>%
  summarise(elpd_joint = sum(joint), se_joint = se(joint), elpd_pw = sum(pw), se_pw = se(pw),
            elpd_high = sum(pw_high[n_high > 0]), se_high = se(pw_high[n_high > 0]),
            d_high = sum((pw_high - b_pw_high)[n_high > 0]), se_d_high = se((pw_high - b_pw_high)[n_high > 0]),
            .groups = "drop") %>%
  left_join(paired("baseline", "base"), by = "range") %>%
  left_join(paired("linear, 25 km, ±3 y", "lin25w3"), by = "range") %>%
  left_join(paired("linear, 25 km, all years", "lin25wall"), by = "range") %>%
  left_join(folds %>% group_by(range) %>%
              summarise(n = n(), coverage = mean(covered), n_high = sum(high), coverage_high = mean(covered[high]),
                        .groups = "drop"), by = "range") %>%
  mutate(nearby = map_int(as.character(range), function(rg) {
    if (rg == "baseline") return(0L)
    km <- as.numeric(str_extract(rg, "[0-9]+(?= km)")); w <- if (grepl("all years", rg)) Inf else 3
    nrow(nearby_for(km, w, sites)) })) %>%
  mutate(across(where(is.double), ~ round(., 3)))
site_wide <- site_tot %>% select(range, site, joint) %>% pivot_wider(names_from = range, values_from = joint) %>%
  mutate(across(where(is.double), ~ round(., 2)))

# k: interval width relative to baseline and to linear 25 km +-3 y (nearby_v2's k)
k_v2 <- read_csv(file.path(OUT_V2, "results", "k_populations.csv"), show_col_types = FALSE) %>%
  filter(range == "baseline") %>% select(population, insecticide, site, year, pooled_mort, high, range, k_med, k_lo, k_hi)
kw <- bind_rows(k_v2, kt) %>%
  left_join(k_v2 %>% filter(range == "baseline") %>% transmute(population, insecticide, base_width = k_hi - k_lo),
            by = c("population", "insecticide")) %>%
  mutate(width = k_hi - k_lo, width_ratio = width / base_width) %>%
  arrange(desc(high), desc(pooled_mort), population, insecticide, range)

write_csv(elpd, file.path(OUT, "results", "elpd_coverage.csv"))
write_csv(site_wide, file.path(OUT, "results", "elpd_joint_by_site.csv"))
write_csv(folds_new, file.path(OUT, "results", "loso_predictions.csv"))
write_csv(kw %>% mutate(across(where(is.double), ~ round(., 4))), file.path(OUT, "results", "k_populations.csv"))
write_csv(kw %>% group_by(range) %>% summarise(median_width_ratio_all = median(width_ratio),
                                               median_width_ratio_high = median(width_ratio[high]), .groups = "drop") %>%
            mutate(across(where(is.double), ~ round(., 3))), file.path(OUT, "results", "k_width_ratio.csv"))
write_csv(hyp, file.path(OUT, "results", "hyperparameters.csv"))
write_csv(diag %>% mutate(across(where(is.double), ~ round(., 3))), file.path(OUT, "results", "diagnostics.csv"))

# reversals in the raw nearby data (25 km, all years): survival falling over time (mortality rising), which the
# monotone trajectory cannot follow. Per site, quasi-binomial regression of nearby survivors on year (pyrethroid as a
# factor), over all years and over 2014 onwards (recent reversals); "reversal" = slope < 0 with p < 0.05 in either.
# Then, in the all-data monotone fit, each record's raw residual (empirical logit survival, +0.5 correction, minus the
# trajectory and m_i; posterior medians), its cell's d_l, and what is left after d_l (absorbed by the beta-binomial
# noise): their trend per decade and RMS per site.
nb <- nearby_for(25, Inf, sites)
ff <- readRDS(fit_file("s25wall", "full")); dr <- ff$draws; years <- ff$years
locs <- unique(nb$cell)
Umed <- apply(dr$U, c(2, 3), median)               # S x Y
nb_long <- nb %>% mutate(oid = row_number()) %>% separate_rows(site_group, sep = ";") %>% rename(site = site_group)
traj <- map2_dbl(nb$sites, nb$year, function(s, y) mean(Umed[match(s, sites$site), match(y, years)]))
nb_fit <- nb %>% mutate(X = N - D, elogit = log((X + 0.5) / (D + 0.5)),
                        traj = traj, m = apply(dr$m, 2, median)[match(insecticide, pyrethroids)],
                        d_l = apply(dr$d, 2, median)[match(cell, locs)], resid = elogit - traj - m,
                        resid_net = resid - d_l)
slope <- function(dd, y) if (n_distinct(dd$year) < 3) NA_real_ else unname(coef(lm(y ~ year, dd))[2]) * 10
qb <- function(dd) {
  if (n_distinct(dd$year) < 3) return(c(NA_real_, NA_real_))
  f <- if (n_distinct(dd$insecticide) > 1) cbind(X, D) ~ year + insecticide else cbind(X, D) ~ year
  ct <- summary(glm(f, family = quasibinomial, data = dd))$coefficients["year", ]
  c(unname(ct[1]) * 10, unname(ct[4]))
}
rms <- function(x) sqrt(mean(x^2))
rev_tbl <- nb_fit %>% mutate(oid = row_number()) %>% left_join(nb_long %>% select(oid, site), by = "oid") %>%
  group_by(site) %>% group_modify(function(dd, key) {
    a <- qb(dd); r <- qb(filter(dd, year >= 2014))
    tibble(n = nrow(dd), years = n_distinct(dd$year), first = min(dd$year), last = max(dd$year),
           slope_all = a[1], p_all = a[2], n_2014 = sum(dd$year >= 2014), slope_2014 = r[1], p_2014 = r[2],
           resid_slope = slope(dd, dd$resid), d_l_slope = slope(dd, dd$d_l), resid_net_slope = slope(dd, dd$resid_net),
           rms_resid = rms(dd$resid), rms_d_l = rms(dd$d_l), rms_resid_net = rms(dd$resid_net))
  }) %>% ungroup() %>%
  mutate(reversal = coalesce(slope_all < 0 & p_all < 0.05, FALSE) | coalesce(slope_2014 < 0 & p_2014 < 0.05, FALSE),
         across(where(is.double), ~ round(., 3)))
# visible reversal: pooled mortality (sum D / sum N over the site's nearby records of a year; years with >= 2 records)
# rises by >= 25 percentage points from an earlier year to a later one. Largest such rise per site, with the mean raw
# residual and d_l of the later year's records (logit survival).
yr <- nb_fit %>% mutate(oid = row_number()) %>% left_join(nb_long %>% select(oid, site), by = "oid") %>%
  group_by(site, year) %>% summarise(n_y = n(), mort = sum(D) / sum(N), resid_y = mean(resid), d_l_y = mean(d_l),
                                     resid_net_y = mean(resid_net), .groups = "drop") %>% filter(n_y >= 2)
rise <- yr %>% inner_join(yr, by = "site", suffix = c("_1", "_2"), relationship = "many-to-many") %>%
  filter(year_2 > year_1) %>% mutate(rise = mort_2 - mort_1) %>% group_by(site) %>% slice_max(rise, n = 1, with_ties = FALSE) %>%
  ungroup() %>% transmute(site, rise_from = year_1, mort_from = mort_1, rise_to = year_2, mort_to = mort_2, n_to = n_y_2,
                          rise, visible_reversal = rise >= 0.25, resid_to = resid_y_2, d_l_to = d_l_y_2,
                          resid_net_to = resid_net_y_2)
rev_tbl <- rev_tbl %>% left_join(rise, by = "site") %>%
  mutate(visible_reversal = coalesce(visible_reversal, FALSE), across(where(is.double), ~ round(., 3)))
write_csv(rev_tbl, file.path(OUT, "results", "reversals.csv"))
write_csv(nb_fit %>% select(rid, study, site_group, cell, year, insecticide, N, D, elogit, traj, m, d_l, resid, resid_net) %>%
            mutate(across(c(elogit, traj, m, d_l, resid, resid_net), ~ round(., 3))),
          file.path(OUT, "results", "nearby_residuals_s25wall.csv"))

# site trajectories (all-data fit, 25 km all years) with own and nearby bioassays: mortality scale, deltamethrin curve
tr <- expand_grid(s = seq_len(nrow(sites)), y = seq_along(years)) %>%
  mutate(site = sites$site[s], year = years[y],
         k_med = 1 - plogis(map2_dbl(s, y, ~ median(dr$U[, .x, .y]))),
         k_lo = 1 - plogis(map2_dbl(s, y, ~ quantile(dr$U[, .x, .y], 0.95))),
         k_hi = 1 - plogis(map2_dbl(s, y, ~ quantile(dr$U[, .x, .y], 0.05))))
pts <- bind_rows(nb_long %>% transmute(site, year, mort = D / N, N, source = "nearby"),
                 own %>% transmute(site, year, mort = D / N, N, source = "own"))
p <- ggplot() +
  geom_ribbon(data = tr, aes(year, ymin = k_lo, ymax = k_hi), fill = "#9ecae1", alpha = 0.6) +
  geom_line(data = tr, aes(year, k_med), colour = "#08519c") +
  geom_point(data = pts, aes(year, mort, colour = source, size = N), alpha = 0.6) +
  scale_colour_manual(values = c(nearby = "grey40", own = "#b2182b"), name = NULL) +
  scale_size_area(max_size = 2.5, guide = "none") +
  facet_wrap(~site, ncol = 4) + scale_y_continuous(limits = c(0, 1)) + scale_x_continuous(breaks = seq(2000, 2020, 10)) +
  labs(x = "Year", y = "Bioassay mortality", title = "Monotone site trajectories, 25 km, all years") +
  theme_bw(base_size = 8)
ggsave(file.path(OUT, "figures", "trajectories_s25wall.png"), p, width = 9, height = 10, dpi = 150)
message(format(Sys.time()), " all done")
