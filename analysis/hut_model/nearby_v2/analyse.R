# nearby_v2: box-side analysis of the pod fits (fits/<range id>__<fold>.rds, from jobs/f*/fits).
#   leave-one-site-out predictions of the held-out own bioassays (new c_p ~ N(0, sigma_c^2), beta-binomial noise),
#   elpd and 90% coverage per range, k per (population, pyrethroid) from the all-data fits, hyperparameters,
#   nearby counts per site, sampler diagnostics, and the k-interval figure. Writes results/*.csv, figures/*.png.
source(file.path(Sys.getenv("HUT_DIR", "analysis/hut_model"), "paths.R"))
source(file.path(HUT, "nearby_v2/common.R"))
sites <- sites_tbl()
own <- own_bioassays(sites)
pops_own <- own %>% distinct(population, site, year) %>% arrange(population)
lat <- own %>% distinct(population, insecticide, site, year, pooled_mort, high)
fit_file <- function(id, fold) file.path(OUT, "fits", paste0(id, "__", fold, ".rds"))
M <- 4  # new c_p draws per posterior draw

# linear predictor (logit survival) for populations pop_idx, pyrethroids pyr_idx; c_mat: draws x P
eta_own <- function(dr, pop_idx, pyr_idx, c_mat) {
  s_idx <- match(pops_own$site[pop_idx], sites$site)
  r_idx <- sites$r[s_idx]
  t <- (pops_own$year[pop_idx] - 2015) / 10
  n <- nrow(dr$mu)
  dr$mu[, r_idx, drop = FALSE] + dr$m[, pyr_idx, drop = FALSE] +
    (dr$beta[, r_idx, drop = FALSE] + dr$b[, s_idx, drop = FALSE]) * matrix(t, n, length(t), byrow = TRUE) +
    dr$a[, s_idx, drop = FALSE] + c_mat[, pop_idx, drop = FALSE]
}
dbb_log <- function(X, N, q, phi) lchoose(N, X) + lbeta(X + q * phi, N - X + (1 - q) * phi) - lbeta(q * phi, (1 - q) * phi)
lme <- function(v) max(v) + log(mean(exp(v - max(v))))
qs <- function(x) c(med = median(x), lo = unname(quantile(x, 0.05)), hi = unname(quantile(x, 0.95)))

diag_all <- list(); folds_all <- list(); k_all <- list(); hyp_all <- list(); counts_all <- list()
for (j in seq_len(nrow(ranges))) {
  id <- ranges$id[j]; rg <- ranges$range[j]
  nb <- nearby_for(ranges$km[j], ranges$window[j], sites)
  counts_all[[id]] <- sites %>% select(site) %>%
    left_join(if (is.null(nb)) tibble(site = character(0), n = integer(0)) else
      nb %>% separate_rows(site_group, sep = ";") %>% count(site = site_group), by = "site") %>%
    mutate(n = coalesce(n, 0L), range = rg)
  # all-data fit
  ff <- readRDS(fit_file(id, "full")); dr <- ff$draws
  diag_all[[paste(id, "full")]] <- mutate(ff$diag, range = rg, fold = "full")
  k <- 1 - plogis(eta_own(dr, match(lat$population, pops_own$population), match(lat$insecticide, pyrethroids), dr$c))
  k_all[[id]] <- lat %>% mutate(range = rg, k_med = apply(k, 2, median), k_lo = apply(k, 2, quantile, 0.05),
                                k_hi = apply(k, 2, quantile, 0.95))
  h <- list(sigma_a = dr$sigma_a, sigma_g = dr$sigma_g, sigma_c = dr$sigma_c, sigma_d = dr$sigma_d)
  for (r in seq_along(regions)) h[[paste0("beta[", regions[r], "]")]] <- dr$beta[, r]
  for (r in seq_along(regions)) h[[paste0("mu[", regions[r], "]")]] <- dr$mu[, r]
  for (i in 2:length(pyrethroids)) h[[paste0("m[", pyrethroids[i], "]")]] <- dr$m[, i]
  hyp_all[[id]] <- imap_dfr(h, function(x, p) as_tibble_row(c(par = p, round(qs(x), 3)))) %>%
    mutate(range = rg, across(c(med, lo, hi), as.numeric))
  # folds
  for (s0 in unique(own$site)) {
    fj <- readRDS(fit_file(id, s0)); dj <- fj$draws
    diag_all[[paste(id, s0)]] <- mutate(fj$diag, range = rg, fold = s0)
    ho <- filter(own, site == s0)
    X <- ho$N - ho$D; phi <- (1 - ho$rho) / ho$rho
    nd <- nrow(dj$mu)
    res <- map(1:M, function(rep) {
      set.seed(1000 * j + 10 * match(s0, sites$site) + rep)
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
rl <- ranges$range
diag <- bind_rows(diag_all) %>% mutate(range = factor(range, rl))
folds <- bind_rows(folds_all) %>% mutate(range = factor(range, rl))
kt <- bind_rows(k_all) %>% mutate(range = factor(range, rl))
hyp <- bind_rows(hyp_all) %>% mutate(range = factor(range, rl))
counts <- bind_rows(counts_all) %>% mutate(range = factor(range, rl))

# elpd and coverage per range; SE across sites (site sums); differences vs baseline paired by site
site_tot <- folds %>% group_by(range, site) %>%
  summarise(joint = first(site_joint_lpd), pw = sum(lpd), pw_high = sum(lpd[high]), n_high = sum(high), .groups = "drop")
base_site <- filter(site_tot, range == "baseline") %>% select(site, b_joint = joint, b_pw = pw, b_pw_high = pw_high)
se <- function(x) sqrt(length(x) * var(x))
elpd <- site_tot %>% left_join(base_site, by = "site") %>% group_by(range) %>%
  summarise(elpd_joint = sum(joint), se_joint = se(joint),
            d_joint = sum(joint - b_joint), se_d_joint = se(joint - b_joint),
            elpd_pw = sum(pw), se_pw = se(pw),
            elpd_high = sum(pw_high[n_high > 0]), se_high = se(pw_high[n_high > 0]),
            d_high = sum((pw_high - b_pw_high)[n_high > 0]), se_d_high = se((pw_high - b_pw_high)[n_high > 0]),
            .groups = "drop") %>%
  left_join(folds %>% group_by(range) %>%
              summarise(n = n(), coverage = mean(covered), n_high = sum(high), coverage_high = mean(covered[high]),
                        .groups = "drop"), by = "range") %>%
  left_join(counts %>% group_by(range) %>% summarise(nearby = sum(n), .groups = "drop"), by = "range") %>%
  mutate(across(where(is.double), ~ round(., 3)))
# nearby: tied Muheza/Zeneti records are counted at both sites in `counts`; the true total per range:
elpd$nearby <- map_int(match(elpd$range, rl), function(j) {
  nb <- nearby_for(ranges$km[j], ranges$window[j], sites); if (is.null(nb)) 0L else nrow(nb) })

# k: wide table, high first; interval width (k_hi - k_lo) relative to baseline
kw <- kt %>% left_join(kt %>% filter(range == "baseline") %>% transmute(population, insecticide, base_width = k_hi - k_lo),
                       by = c("population", "insecticide")) %>%
  mutate(width = k_hi - k_lo, width_ratio = width / base_width) %>%
  arrange(desc(high), desc(pooled_mort), population, insecticide, range)

write_csv(elpd, file.path(OUT, "results", "elpd_coverage.csv"))
write_csv(folds, file.path(OUT, "results", "loso_predictions.csv"))
write_csv(kw %>% mutate(across(where(is.double), ~ round(., 4))), file.path(OUT, "results", "k_populations.csv"))
write_csv(hyp, file.path(OUT, "results", "hyperparameters.csv"))
write_csv(counts %>% pivot_wider(names_from = range, values_from = n), file.path(OUT, "results", "nearby_counts.csv"))
write_csv(diag %>% mutate(across(where(is.double), ~ round(., 3))), file.path(OUT, "results", "diagnostics.csv"))
write_csv(kw %>% group_by(range) %>% summarise(median_width_ratio_all = median(width_ratio),
                                               median_width_ratio_high = median(width_ratio[high]), .groups = "drop") %>%
            mutate(across(where(is.double), ~ round(., 3))), file.path(OUT, "results", "k_width_ratio.csv"))

# figure: k intervals per (population, pyrethroid), baseline vs each radius, +-3 y and all years
fig_ranges <- c("baseline", "10 km, ±3 y", "25 km, ±3 y", "50 km, ±3 y", "10 km, all years", "25 km, all years",
                "50 km, all years")
lab_tbl <- kw %>% filter(range == "baseline") %>% arrange(k_med) %>%
  mutate(lab = paste0(population, " (", sub("-.*", "", insecticide), ", ", year, ")"))
fd <- kw %>% filter(range %in% fig_ranges) %>%
  left_join(lab_tbl %>% select(population, insecticide, lab), by = c("population", "insecticide")) %>%
  mutate(lab = factor(lab, lab_tbl$lab),
         window = if_else(grepl("all", range), "All years", "±3 years"),
         radius = factor(if_else(range == "baseline", "None", sub(",.*", "", range)),
                         c("None", "10 km", "25 km", "50 km")))
fd <- bind_rows(fd %>% filter(range != "baseline"),
                fd %>% filter(range == "baseline") %>% mutate(window = "±3 years"),
                fd %>% filter(range == "baseline") %>% mutate(window = "All years")) %>%
  mutate(window = factor(window, c("±3 years", "All years")))
cols <- c("None" = "grey60", "10 km" = "#9ecae1", "25 km" = "#4292c6", "50 km" = "#08306b")
p <- ggplot(fd, aes(y = lab, x = k_med, xmin = k_lo, xmax = k_hi, colour = radius)) +
  geom_pointrange(position = position_dodge(width = 0.7), size = 0.15, linewidth = 0.5) +
  facet_wrap(~window) + scale_colour_manual(values = cols, name = "Radius") +
  scale_x_continuous(limits = c(0, 1)) +
  labs(x = "Bioassay mortality k (median, 90% interval)", y = NULL, title = "Population k by pooling radius") +
  theme_bw(base_size = 9) +
  theme(axis.text.y = element_text(colour = if_else(lab_tbl$high, "#b2182b", "black"),
                                   face = if_else(lab_tbl$high, "bold", "plain")))
ggsave(file.path(OUT, "figures", "k_intervals.png"), p, width = 9, height = 11, dpi = 150)
message(format(Sys.time()), " all done")
