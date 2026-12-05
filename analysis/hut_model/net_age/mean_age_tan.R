# Mean age and age density of nets under a 3-year campaign cycle, using the MITN (Tan et al. 2026) LLIN
# attrition half-lives digitised from SI Fig. 4. The SI gives the loss function
#   f(t) = exp(kappa * (1 - 1 / (1 - (t / tau)^2))), 0 < t < tau (t, tau in years), else 0,
# but not kappa or tau; only the half-life h (f(h) = 0.5) is shown. So tau is solved from h for a given kappa:
#   tau = h / sqrt(log 2 / (kappa + log 2)).
source(file.path(Sys.getenv("HUT_DIR", "analysis/hut_model"), "paths.R"))
OUT <- file.path(HUT_OUT, "net_age")   # outputs (code and the digitised half-lives: HUT/net_age)
h <- read.csv(file.path(HUT, "net_age/tan2026_si_fig4_halflives_digitised.csv"))
h$prior_only <- (h$mitn_hi_y - h$mitn_lo_y) > 1.5   # SI: wide intervals = no household data, prior only
S <- function(t, h, kappa) { tau <- h / sqrt(log(2) / (kappa + log(2))); u <- pmin(t / tau, 1)
  ifelse(u >= 1, 0, exp(kappa * (1 - 1 / (1 - u^2)))) }
mean_age <- function(h, kappa, upper = 3) { a <- seq(0, upper, length.out = 3001); s <- S(a, h, kappa); sum(a * s) / sum(s) }
kappas <- c(1, 5, 20, 1e4)   # 20 = Bhatt-BV fixed shape; 1e4 ~ half-Gaussian limit
out <- do.call(rbind, lapply(seq_len(nrow(h)), function(i) data.frame(iso3 = h$iso3[i], prior_only = h$prior_only[i],
  halflife_y = h$mitn_halflife_median_y[i], kappa = kappas,
  mean_age_0_3 = sapply(kappas, function(k) mean_age(h$mitn_halflife_median_y[i], k)),
  mean_age_0_3_lo = sapply(kappas, function(k) mean_age(h$mitn_lo_y[i], k)),
  mean_age_0_3_hi = sapply(kappas, function(k) mean_age(h$mitn_hi_y[i], k)),
  mean_age_untrunc = sapply(kappas, function(k) mean_age(h$mitn_halflife_median_y[i], k, upper = 15)),
  S3 = sapply(kappas, function(k) S(3, h$mitn_halflife_median_y[i], k)))))
write.csv(out, file.path(OUT, "mean_age_tan_by_country.csv"), row.names = FALSE)
d <- out[!out$prior_only, ]
cat("countries with data:", length(unique(d$iso3)), " median half-life:", median(h$mitn_halflife_median_y[!h$prior_only]),
    " range:", range(h$mitn_halflife_median_y[!h$prior_only]), "\n")
summ <- do.call(rbind, lapply(split(d, d$kappa), function(x) data.frame(kappa = x$kappa[1],
  median_mean_age_0_3 = median(x$mean_age_0_3), min = min(x$mean_age_0_3), max = max(x$mean_age_0_3),
  q10 = quantile(x$mean_age_0_3, 0.1), q90 = quantile(x$mean_age_0_3, 0.9),
  median_mean_age_untrunc = median(x$mean_age_untrunc),
  at_median_halflife = mean_age(median(h$mitn_halflife_median_y[!h$prior_only]), x$kappa[1]))))
print(summ, digits = 3); write.csv(summ, file.path(OUT, "mean_age_tan_summary.csv"), row.names = FALSE)
# age density g(a) = S(a) / integral_0^3 S on 0-3 years, at the median data-country half-life, by kappa
hm <- median(h$mitn_halflife_median_y[!h$prior_only]); a <- seq(0, 3, by = 0.05)
g <- do.call(rbind, lapply(kappas, function(k) { s <- S(a, hm, k); data.frame(kappa = k, age_y = a, S = s,
  g_per_year = s / (sum(S(seq(0, 3, length.out = 3001), hm, k)) * 3 / 3000)) }))
write.csv(g, file.path(OUT, "age_density_0_3_tan_median.csv"), row.names = FALSE)
print(g[g$age_y %in% c(0, 0.5, 1, 1.5, 2, 2.5, 3), ], digits = 3)
