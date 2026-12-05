# Retention curves compared (4 Dec 2026): share of a campaign's nets still held at 1, 2, 3 years, mean share held over 0-3 y,
# and mean retention time (integral of S). Compact sigmoid (Bhatt 2015; malariasimulation logistic_half_life / logistic_k):
# S(t) = exp(k - k / (1 - (t / l)^2)), t < l, l = h (log 2 / (k + log 2))^(-1/2), h = half-life (years). Exponential: S = exp(-t / m).
source(file.path(Sys.getenv("HUT_DIR", "analysis/hut_model"), "paths.R"))
S_c <- function(t, h, k) { l <- h / sqrt(log(2) / (k + log(2))); u <- pmin(t / l, 1); ifelse(u >= 1, 0, exp(k - k / (1 - u^2))) }
S_e <- function(t, m) exp(-t / m)
curves <- list(
  "malariasimulation default: exponential, mean 5 y" = function(t) S_e(t, 5),
  "Tan 2026 MITN Africa (crop-weighted median), h 1.78 y, k 18.6" = function(t) S_c(t, 1.78, 18.6),
  "Bertozzi-Villa 2021 overall median 1.64 y, k 20" = function(t) S_c(t, 1.64, 20),
  "Bhatt 2015 eLife median 23 months, k 20" = function(t) S_c(t, 23 / 12, 20),
  "PMI DM all-cause, pooled 13 sites, h 2.50 y, k 20" = function(t) S_c(t, 2.50, 20),
  "PMI DM all-cause, lowest country (DRC) h 1.81 y, k 20" = function(t) S_c(t, 1.81, 20),
  "PMI DM all-cause, highest country (Rwanda) h 3.48 y, k 20" = function(t) S_c(t, 3.48, 20),
  "PMI DM wear and tear only, pooled, h 4.07 y, k 20" = function(t) S_c(t, 4.07, 20),
  "exponential with median 2.5 y (mean 3.61 y)" = function(t) S_e(t, 2.5 / log(2)),
  "Glover 2026 eLife: exponential, mean duration of use 21.0 months" = function(t) S_e(t, 21.0 / 12),
  "Glover 2026 eLife: exponential, mean duration of access 26.8 months" = function(t) S_e(t, 26.8 / 12)
)
tg <- seq(0, 30, by = 0.001)
out <- do.call(rbind, lapply(names(curves), function(n) { s <- curves[[n]]
  data.frame(curve = n, S1 = s(1), S2 = s(2), S3 = s(3), mean_S_0_3 = mean(s(tg[tg <= 3])),
             mean_retention_y = sum(s(tg)) * 0.001) }))
out[, -1] <- round(out[, -1], 3)
print(out, right = FALSE)
write.csv(out, file.path(HUT_OUT, "net_retention/curves.csv"), row.names = FALSE)
