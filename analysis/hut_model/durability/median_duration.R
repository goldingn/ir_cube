# ARCHIVED SNAPSHOT (copied 5 Dec 2026 from the working folder ~/ir_cube_checks/2026-11-30_epi_impact; not rerun since).
# Paths below are the working-folder originals; to rerun, repoint them with analysis/hut_model/paths.R (HUT, HUT_OUT).
# Relative durability of PBO and dual-AI nets vs a pyrethroid-only LLIN in the same study, defined as for the
# IR cube's cITN weight (R/net_type_weight.R): the ratio of the two net types' median durations of meeting a
# bioefficacy criterion, from a binomial GLM of the share of sampled household nets meeting it against years of
# use (median = -a / b); and, as the sensitivity there, the ratio of exponential half-lives of insecticide
# content (log-link quasi-Poisson GLM of mean content on years).
# Uncertainty: 4,000 draws from each GLM's estimated coefficient distribution (normal, independent between net
# types); medians beyond 10 years or with a non-negative slope are reported as such (the ratio is then bounded).
#   Rscript durability/median_duration.R   ->  durability/median_duration.csv, durability/content_half_life.csv
suppressMessages(library(tidyverse))
Dd <- "/home/nick/ir_cube_checks/2026-11-30_epi_impact/dual_ai/durability"
num <- function(x) suppressWarnings(as.numeric(x))
rd <- function(f) read_csv(f, col_types = cols(.default = col_character()), show_col_types = FALSE)
set.seed(1)
nd <- 4000

# share meeting the criterion: which rows of data/<key>_bioefficacy.csv to use (one series per net type), set
# per study below in `series`
bio <- map_dfr(list.files(file.path(Dd, "data"), "_bioefficacy\\.csv$", full.names = TRUE), rd) %>%
  mutate(months = num(months), n = num(n_nets), meet = num(n_meet), pct = num(pct_meet),
         meet = coalesce(meet, round(pct * n / 100)), years = months / 12)

glm_draws <- function(d) {
  fit <- suppressWarnings(glm(cbind(meet, n - meet) ~ years, family = binomial, data = d))
  b <- coef(fit); V <- vcov(fit)
  z <- matrix(rnorm(2 * nd), nd) %*% chol(V)
  a <- b[1] + z[, 1]; s <- b[2] + z[, 2]
  list(est = unname(-b[1] / b[2]), slope = unname(b[2]),
       draws = if_else(s < 0, -a / s, Inf))  # non-negative slope: never drops below half
}
cap <- 10  # years; medians beyond this are reported as "> 10"
summ <- function(x) { x <- pmin(x, cap); c(med = median(x), lo = unname(quantile(x, 0.025)), hi = unname(quantile(x, 0.975))) }

median_durations <- function(series) {
  # series: one row per study x net product: key, net_product, net_class, component, criterion_pattern, strain_pattern, comparator
  out <- list()
  for (i in seq_len(nrow(series))) {
    s <- series[i, ]
    pick <- function(prod, crit, strain) bio %>% filter(key == s$key, net_product == prod,
                                          str_detect(criterion, regex(crit, ignore_case = TRUE)),
                                          str_detect(coalesce(test_strain, ""), regex(strain, ignore_case = TRUE)),
                                          !is.na(n), !is.na(meet)) %>% distinct(months, .keep_all = TRUE)
    d1 <- pick(s$net_product, s$criterion_pattern, s$strain_pattern)
    d0 <- pick(s$comparator, coalesce(s$comparator_criterion_pattern, s$criterion_pattern), coalesce(s$comparator_strain_pattern, s$strain_pattern))
    if (s$assume_t0) {
      add0 <- function(d) if (!any(d$months == 0) && nrow(d)) bind_rows(tibble(months = 0, years = 0, n = d$n[1], meet = d$n[1]), d) else d
      d1 <- add0(d1); d0 <- add0(d0)
    }
    g1 <- glm_draws(d1); g0 <- glm_draws(d0)
    r <- pmin(g1$draws, cap) / pmin(g0$draws, cap)
    out[[i]] <- tibble(key = s$key, net_product = s$net_product, component = s$component, comparator = s$comparator,
                       criterion = s$criterion_label, months = paste(sort(unique(d1$months)), collapse = "/"),
                       pct_meet = paste(round(100 * d1$meet[order(d1$months)] / d1$n[order(d1$months)]), collapse = "/"),
                       pct_meet_comparator = paste(round(100 * d0$meet[order(d0$months)] / d0$n[order(d0$months)]), collapse = "/"),
                       median_years = g1$est, median_years_comparator = g0$est,
                       ratio = g1$est / g0$est,
                       ratio_med = median(r), ratio_lo = unname(quantile(r, 0.025)), ratio_hi = unname(quantile(r, 0.975)),
                       note = s$note)
  }
  bind_rows(out)
}

content <- map_dfr(list.files(file.path(Dd, "data"), "_content\\.csv$", full.names = TRUE), rd) %>%
  mutate(months = num(months), value = num(value), years = months / 12)
half_life <- function(d) {
  if (nrow(d) < 2) return(list(est = NA_real_, draws = rep(NA_real_, nd)))
  fit <- suppressWarnings(glm(value ~ years, family = quasipoisson(link = "log"), data = d))
  s <- coef(fit)[2]
  # two time points: no residual degrees of freedom, so no interval (the draws are the point estimate)
  se <- if (fit$df.residual > 0) sqrt(vcov(fit)[2, 2]) else 0
  sd <- s + rnorm(nd) * se
  list(est = unname(log(2) / -s), draws = if_else(sd < 0, log(2) / -sd, Inf))
}
content_half_lives <- function(cs) {
  out <- list()
  for (i in seq_len(nrow(cs))) {
    s <- cs[i, ]
    pick <- function(prod, comp, part) content %>% filter(key == s$key, net_product == prod, component == comp,
                                                    str_detect(coalesce(statistic, ""), regex(s$statistic_pattern, ignore_case = TRUE)),
                                                    is.na(part) | str_detect(coalesce(notes, ""), regex(part, ignore_case = TRUE)),
                                                    !is.na(value)) %>%
      { if (!is.na(s$unit_pattern)) filter(., str_detect(coalesce(unit, ""), regex(s$unit_pattern, ignore_case = TRUE))) else . } %>%
      group_by(months, years) %>% summarise(value = mean(value), .groups = "drop")
    d1 <- pick(s$net_product, s$component, s$part_pattern); d0 <- pick(s$comparator, s$comparator_component, s$comparator_part_pattern)
    h1 <- half_life(d1); h0 <- half_life(d0)
    r <- pmin(h1$draws, cap) / pmin(h0$draws, cap)
    out[[i]] <- tibble(key = s$key, net_product = s$net_product, component = s$component, part = s$part_pattern, comparator = s$comparator,
                       comparator_component = s$comparator_component, months = paste(d1$months, collapse = "/"),
                       pct_retained = paste(round(100 * d1$value / d1$value[d1$months == min(d1$months)]), collapse = "/"),
                       pct_retained_comparator = paste(round(100 * d0$value / d0$value[d0$months == min(d0$months)]), collapse = "/"),
                       half_life_years = h1$est, half_life_years_comparator = h0$est, ratio = h1$est / h0$est,
                       ratio_lo = unname(quantile(r, 0.025, na.rm = TRUE)), ratio_hi = unname(quantile(r, 0.975, na.rm = TRUE)),
                       n_times = nrow(d1), n_times_comparator = nrow(d0), note = s$note)
  }
  bind_rows(out)
}

# ---- reference: the cITN weight (R/net_type_weight.R, Tungu et al. 2016) reproduced with this code ----
bio <- bind_rows(bio, tibble(key = "tungu2016", net_product = rep(c("Interceptor", "CTN"), each = 4), criterion = "WHO",
                             test_strain = "Kisumu", months = rep(c(0, 12, 24, 36), 2),
                             n = c(30, 30, 30, 30, 30, 27, 30, 30), meet = c(30, 29, 27, 26, 30, 16, 4, 0)) %>% mutate(years = months / 12))
content <- bind_rows(content, tibble(key = "tungu2016", net_product = rep(c("Interceptor", "CTN"), each = 3), component = "pyrethroid",
                                     statistic = "mean", unit = "mg/m2", months = rep(c(0, 12, 36), 2),
                                     value = c(204, 117, 42, 32, 9.6, 1.3)) %>% mutate(years = months / 12))

# Mosha 2022 (Lancet) and Mosha 2024 (Lancet Infect Dis) report the same Misungwi cohort (0-24 and 36 months);
# Fagbohoun 2026 prints content as % of baseline only (baseline 100% added)
content <- content %>% mutate(key = if_else(key == "mosha2024", "mosha2022", key)) %>%
  bind_rows(content %>% filter(key == "fagbohoun2026") %>% distinct(key, net_product, component, statistic, unit) %>%
              mutate(months = 0, years = 0, value = 100))
content <- content %>% mutate(value = if_else(key == "fagbohoun2026" & months > 0, num(pct_of_baseline), value))

series <- tribble(
  ~key, ~net_product, ~comparator, ~component, ~criterion_pattern, ~comparator_criterion_pattern, ~criterion_label, ~strain_pattern, ~comparator_strain_pattern, ~assume_t0, ~note,
  "tungu2016", "CTN", "Interceptor", "pyrethroid", "WHO", NA, "cone or tunnel, WHO criteria", "Kisumu", NA, FALSE, "reference: the IR cube's cITN weight w = 0.25",
  # dual-AI
  "ngufor2024", "Interceptor G2", "Interceptor", "chlorfenapyr", "^WHO tunnel \\(overnight, 1 piece", "cone then tunnel", "IG2: tunnel 72 h mortality >= 80% or BFI >= 90% (Akron, resistant); Interceptor: cone, then tunnel for cone failures (Kisumu)", "Akron", "Kisumu", FALSE, "Benin cRCT durability cohort; different test and strain per net type",
  "martin2024b", "Interceptor G2", "Interceptor", "pyrethroid", "cone only|WHO cone \\(3 min\\), pooled per net: KD60 >= 95% or 24 h mortality >= 80%$", NA, "cone only, KD60 >= 95% or 24 h mortality >= 80% (Kisumu)", "Kisumu", NA, FALSE, "Tanzania cRCT cohort; IG2 (half the alpha-cypermethrin dose) met the cone criterion on 11/30 nets when new",
  "fagbohoun2026", "Interceptor G2 (Guro)", "pyrethroid-only pooled (MAGNet, DuraNet, Olyset Net)", "chlorfenapyr", "WHO tunnel \\(1 piece", "cone KD60", "IG2: tunnel 72 h mortality >= 80% or BFI >= 90% (VKPER, kdr only); pyrethroid-only: cone then tunnel (Kisumu)", "VKPER", "KISUMU", FALSE, "Mozambique New Nets Project, to 24 months only; pyrethroid-only nets of three brands pooled",
  # PBO
  "gichuki2021", "Olyset Plus", "Olyset Net", "pyrethroid (+PBO)", "WHO LLIN criterion", NA, "cone, then tunnel for cone failures (Kisumu)", "Kisumu", NA, FALSE, "Kenya household trial; a susceptible strain measures the pyrethroid (PBO may add knockdown)",
  "martin2024b", "Olyset Plus", "Interceptor", "pyrethroid (+PBO)", "cone only|WHO cone \\(3 min\\), pooled per net: KD60 >= 95% or 24 h mortality >= 80%$", NA, "cone only (Kisumu)", "Kisumu", NA, FALSE, "Tanzania cRCT cohort; comparator carries another pyrethroid",
  "fagbohoun2026", "Olyset Plus", "pyrethroid-only pooled (MAGNet, DuraNet, Olyset Net)", "PBO (+pyrethroid)", "^tunnel \\(all nets", "cone KD60", "Olyset Plus: tunnel 24 h mortality >= 80% or BFI >= 90% (Akron, P450 + kdr); pyrethroid-only: cone then tunnel (Kisumu)", "AKRON", "KISUMU", FALSE, "Mozambique, to 24 months only",
  "chalageri2025", "Veeralin", "MAGNet", "pyrethroid (+PBO)", "24 h cone mortality", NA, "cone 24 h mortality >= 80% (An. stephensi, susceptible)", "stephensi", NA, FALSE, "India; same pyrethroid and maker as the comparator",
  "chalageri2025", "Olyset Plus", "MAGNet", "pyrethroid (+PBO)", "24 h cone mortality", NA, "cone 24 h mortality >= 80% (An. stephensi, susceptible)", "stephensi", NA, FALSE, "India; comparator carries another pyrethroid"
)
content_series <- tribble(
  ~key, ~net_product, ~component, ~part_pattern, ~comparator, ~comparator_component, ~comparator_part_pattern, ~statistic_pattern, ~unit_pattern, ~note,
  "tungu2016", "CTN", "pyrethroid", NA, "Interceptor", "pyrethroid", NA, "mean", NA, "reference: the IR cube's sensitivity w = 0.47",
  # dual-AI (Interceptor G2: alpha-cypermethrin 100 mg/m2 + chlorfenapyr 200 mg/m2; Interceptor: alpha-cypermethrin 200 mg/m2)
  "mosha2022", "Interceptor G2", "pyrethroid", NA, "Interceptor", "pyrethroid", NA, "mean", NA, "Tanzania (Misungwi) cRCT, 0/12/24/36 months",
  "mosha2022", "Interceptor G2", "chlorfenapyr", NA, "Interceptor", "pyrethroid", NA, "mean", NA, "Tanzania (Misungwi) cRCT",
  "ngufor2024", "Interceptor G2", "pyrethroid", NA, "Interceptor", "pyrethroid", NA, "mean", NA, "Benin cRCT durability cohort",
  "ngufor2024", "Interceptor G2", "chlorfenapyr", NA, "Interceptor", "pyrethroid", NA, "mean", NA, "Benin cRCT durability cohort",
  # PBO
  "gichuki2021", "Olyset Plus", "pyrethroid", NA, "Olyset Net", "pyrethroid", NA, "mean", NA, "Kenya",
  "gichuki2021", "Olyset Plus", "PBO", NA, "Olyset Net", "pyrethroid", NA, "mean", NA, "Kenya",
  "protopopoff2018", "Olyset Plus", "pyrethroid", NA, "Olyset Net", "pyrethroid", NA, "mean", NA, "Tanzania (Muleba) cRCT, 0/12/21 months",
  "protopopoff2018", "Olyset Plus", "PBO", NA, "Olyset Net", "pyrethroid", NA, "mean", NA, "Tanzania (Muleba) cRCT",
  "mechan2022", "Olyset Plus", "pyrethroid", NA, "Olyset Net", "pyrethroid", NA, "mean", NA, "Uganda LLINEUP, 0/12/25 months",
  "mechan2022", "Olyset Plus", "PBO", NA, "Olyset Net", "pyrethroid", NA, "mean", NA, "Uganda LLINEUP",
  "mechan2022", "PermaNet 3.0", "pyrethroid", "roof", "PermaNet 2.0", "pyrethroid", NA, "mean", NA, "Uganda LLINEUP; roof pieces only",
  "mechan2022", "PermaNet 3.0", "PBO", "roof", "PermaNet 2.0", "pyrethroid", NA, "mean", NA, "Uganda LLINEUP",
  "mosha2022", "Olyset Plus", "pyrethroid", NA, "Interceptor", "pyrethroid", NA, "mean", NA, "Tanzania (Misungwi); comparator carries another pyrethroid",
  "mosha2022", "Olyset Plus", "PBO", NA, "Interceptor", "pyrethroid", NA, "mean", NA, "Tanzania (Misungwi)",
  "agbevo2024", "PermaNet 3.0", "pyrethroid", "sides", "Interceptor", "pyrethroid", NA, "mean", NA, "Benin, 0 and 36 months only; PermaNet 3.0 and Interceptor from different villages",
  "agbevo2024", "PermaNet 3.0", "pyrethroid", "roof", "Interceptor", "pyrethroid", NA, "mean", NA, "Benin, 0 and 36 months only",
  "agbevo2024", "PermaNet 3.0", "PBO", NA, "Interceptor", "pyrethroid", NA, "mean", NA, "Benin, 0 and 36 months only",
  "raharinjatovo2024", "PermaNet 3.0", "pyrethroid", "side", "Interceptor", "pyrethroid", NA, "^mean", NA, "Burkina Faso; one brand per district; first round (5.5 or 4.3 months) as baseline",
  "raharinjatovo2024", "PermaNet 3.0", "pyrethroid", "roof", "Interceptor", "pyrethroid", NA, "^mean", NA, "Burkina Faso",
  "raharinjatovo2024", "PermaNet 3.0", "PBO", NA, "Interceptor", "pyrethroid", NA, "^mean", NA, "Burkina Faso",
  "cyubahiro2026", "PermaNet 3.0", "pyrethroid", "side", "Yahe LN", "pyrethroid", NA, "mean", NA, "Rwanda; one brand per district; first round (about 7 months) as baseline",
  "cyubahiro2026", "PermaNet 3.0", "pyrethroid", "roof", "Yahe LN", "pyrethroid", NA, "mean", NA, "Rwanda",
  "cyubahiro2026", "PermaNet 3.0", "PBO", NA, "Yahe LN", "pyrethroid", NA, "mean", NA, "Rwanda",
  "fagbohoun2026", "Olyset Plus", "pyrethroid", NA, "MAGNet", "pyrethroid", NA, "% of baseline", NA, "Mozambique, % of baseline only, to 24 months",
  "fagbohoun2026", "Olyset Plus", "PBO", NA, "MAGNet", "pyrethroid", NA, "% of baseline", NA, "Mozambique",
  # the non-pyrethroid against the pyrethroid on the SAME net (PermaNet 3.0: both on the roof)
  "mosha2022", "Interceptor G2", "chlorfenapyr", NA, "Interceptor G2", "pyrethroid", NA, "mean", NA, "same net: chlorfenapyr vs its alpha-cypermethrin",
  "ngufor2024", "Interceptor G2", "chlorfenapyr", NA, "Interceptor G2", "pyrethroid", NA, "mean", NA, "same net",
  "gichuki2021", "Olyset Plus", "PBO", NA, "Olyset Plus", "pyrethroid", NA, "mean", NA, "same net: PBO vs its permethrin",
  "protopopoff2018", "Olyset Plus", "PBO", NA, "Olyset Plus", "pyrethroid", NA, "mean", NA, "same net",
  "mechan2022", "Olyset Plus", "PBO", NA, "Olyset Plus", "pyrethroid", NA, "mean", NA, "same net",
  "mechan2022", "PermaNet 3.0", "PBO", "roof", "PermaNet 3.0", "pyrethroid", "roof", "mean", NA, "same net, roof",
  "mosha2022", "Olyset Plus", "PBO", NA, "Olyset Plus", "pyrethroid", NA, "mean", NA, "same net",
  "agbevo2024", "PermaNet 3.0", "PBO", NA, "PermaNet 3.0", "pyrethroid", "roof", "mean", NA, "same net, roof; 0 and 36 months only",
  "raharinjatovo2024", "PermaNet 3.0", "PBO", NA, "PermaNet 3.0", "pyrethroid", "roof", "^mean", NA, "same net, roof",
  "cyubahiro2026", "PermaNet 3.0", "PBO", NA, "PermaNet 3.0", "pyrethroid", "roof", "mean", NA, "same net, roof",
  "fagbohoun2026", "Olyset Plus", "PBO", NA, "Olyset Plus", "pyrethroid", NA, "% of baseline", NA, "same net"
)

md <- median_durations(series)
hl <- content_half_lives(content_series)
write_csv(md %>% mutate(across(where(is.numeric), ~ round(.x, 3))), file.path(Dd, "median_duration.csv"))
write_csv(hl %>% mutate(across(where(is.numeric), ~ round(.x, 3))), file.path(Dd, "content_half_life.csv"))
options(width = 250)
print(as.data.frame(md %>% select(-note) %>% mutate(across(where(is.numeric), ~ round(.x, 2)))))
print(as.data.frame(hl %>% select(-note) %>% mutate(across(where(is.numeric), ~ round(.x, 2)))))
