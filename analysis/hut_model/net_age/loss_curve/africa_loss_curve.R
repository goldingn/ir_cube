# One Africa-wide net loss (retention) curve for the malariasimulation re-runs (Nick, 4 Dec 2026), from Tan et al.'s
# (2026) MITN run 08 posteriors (data/raw/itn/net_use_20261130/net_attrition_posteriors.csv: mean_tau (years),
# mean_kappa per country and net type). MITN's curve, t in years: S(t) = exp(kappa - kappa / (1 - (t / tau)^2)), t < tau.
# The Africa-wide curve takes the crop-weighted medians of the country half-lives and kappas (weights: each country's
# mean LLIN crop over 2017-2024, netcrop_multitype_timeseries.csv). Averaging the curves themselves was tried and
# dropped: the average is not of MITN's form (Ethiopia's curve, half-life 0.12 y, adds an early drop) and the
# least-squares fit ran to kappa -> infinity; that average is still drawn for comparison.
# Half-life h = tau sqrt(log 2 / (kappa + log 2)). malariasimulation: logistic_half_life = 365 h (days), logistic_k = kappa.
#   Rscript africa_loss_curve.R    writes africa_loss_curve.csv, country_loss_curves.csv, africa_loss_curve.png
source(file.path(Sys.getenv("HUT_DIR", "analysis/hut_model"), "paths.R"))
suppressMessages(library(tidyverse))
R <- "data/raw/itn/net_use_20261130"   # the IR cube raw data (repository root; not in git)
OUT <- file.path(HUT_OUT, "net_age/loss_curve")
S <- function(t, tau, kappa) ifelse(t < tau, exp(kappa - kappa / (1 - (t / tau)^2)), 0)
hl <- function(tau, kappa) tau * sqrt(log(2) / (kappa + log(2)))
post <- read_csv(file.path(R, "net_attrition_posteriors.csv"), show_col_types = FALSE) %>% filter(NET_TYPE == "LLIN")
crop <- read_csv(file.path(R, "netcrop_multitype_timeseries.csv"), show_col_types = FALSE) %>%
  filter(year >= 2017, year <= 2024) %>% group_by(iso, year, month) %>% summarise(llin = sum(LLIN), .groups = "drop") %>%
  group_by(ISO = iso) %>% summarise(w = mean(llin), .groups = "drop")
cc <- inner_join(post, crop, by = "ISO") %>% mutate(w = w / sum(w), half_life = hl(mean_tau, mean_kappa))
cat("countries:", nrow(cc), "of", nrow(post), "with LLIN posteriors; unmatched:", setdiff(post$ISO, crop$ISO), "\n")
tg <- seq(0, 4, by = 0.01)
avg <- sapply(tg, \(t) sum(cc$w * S(t, cc$mean_tau, cc$mean_kappa)))
wmed <- function(x, w) { o <- order(x); x[o][which(cumsum(w[o]) >= 0.5)[1]] }
h <- wmed(cc$half_life, cc$w); kappa <- wmed(cc$mean_kappa, cc$w); tau <- h / sqrt(log(2) / (kappa + log(2)))
res <- tibble(tau_years = tau, kappa = kappa, half_life_years = h, logistic_half_life_days = 365 * h,
              max_abs_error_vs_average = max(abs(S(tg, tau, kappa) - avg)),
              mean_age_0_3 = sum(tg[tg <= 3] * S(tg[tg <= 3], tau, kappa)) / sum(S(tg[tg <= 3], tau, kappa)),
              weighted_median_country_half_life = with(cc[order(cc$half_life), ], half_life[which(cumsum(w) >= 0.5)[1]]))
print(res)
write_csv(res, file.path(OUT, "africa_loss_curve.csv")); write_csv(cc %>% select(ISO, mean_tau, mean_kappa, half_life, weight = w), "country_loss_curves.csv")
g <- ggplot() + geom_line(data = expand_grid(cc %>% select(ISO, mean_tau, mean_kappa, w), t = tg) %>% mutate(s = S(t, mean_tau, mean_kappa)),
                          aes(t, s, group = ISO, alpha = w), colour = "#56B1F7", linewidth = 0.3) +
  geom_line(aes(tg, avg), linewidth = 1.1) + geom_line(aes(tg, S(tg, tau, kappa)), linetype = "22", colour = "red") +
  scale_alpha(range = c(0.15, 0.8), guide = "none") +
  labs(x = "Years since distribution", y = "Nets still held", title = "Net loss curve",
       caption = sprintf("Blue: country LLIN curves (MITN run 08). Black: crop-weighted average. Red dashed: Africa-wide curve (weighted medians), half-life %.2f y, kappa %.1f.", h, kappa)) +
  theme_classic(base_size = 10)
ggsave(file.path(OUT, "africa_loss_curve.png"), g, width = 7, height = 4.5, dpi = 200, bg = "white")
