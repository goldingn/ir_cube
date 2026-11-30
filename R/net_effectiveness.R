# The effectiveness of pyrethroid-only nets against resistance, and the
# break-even effectiveness and susceptibility at which they and dual-AI nets
# give the same effective coverage for the same budget (#75). Used by
# R/fig_ento_epi_impact.R and R/fig_effectiveness_curves.R; needs the
# tidyverse (R/packages.R)

# The break-even effectiveness of a pyrethroid-only net (#75). For a fixed
# budget, a net of price P with delivery cost D (the cost of delivering a net,
# without the net itself) buys budget / (P + D) nets. A pyrethroid-only net of
# relative effectiveness e then gives more effective coverage than a dual-AI
# net where e / (P_pyr + D) > 1 / (P_dual + D), that is where
#   e > e*(D) = (P_pyr + D) / (P_dual + D).
# This assumes a fixed budget, the same delivery cost for every net type,
# dual-AI nets fully effective, and effective coverage as the outcome
break_even_effectiveness <- function(delivery, price_pyrethroid, price_dual_ai) {
  (price_pyrethroid + delivery) / (price_dual_ai + delivery)
}

# net prices, campaign costs and CPI, with their sources
net_costs <- read_csv("data/raw/costs/net_costs.csv", show_col_types = FALSE)
cost_value <- function(quantity, item) {
  value <- net_costs$value[net_costs$quantity == quantity &
                             net_costs$item == item]
  stopifnot(length(value) == 1)
  value
}

# The delivery cost per net in the mass campaigns of Scates et al. 2020, in
# Segou and Bamako, Mali. They report the total economic cost in USD and in
# international dollars (Int$), not the nets' part of it. Nets are tradable
# goods, so cost the same in both; all other costs are converted at purchasing
# power parity, k times higher in Int$. With the same net cost N per net at
# both sites, a site's cost per net is N + D in USD and N + k D in Int$, so k
# is the ratio of the sites' differences in Int$ and in USD, and
# D = (Int$ - USD) / (k - 1). Inflated from 2016 to 2026 USD with US CPI-U;
# the break-even is at the mean of the two sites
campaigns <- tibble(site = c("segou", "bamako")) %>%
  mutate(
    usd = map_dbl(site, ~ cost_value("campaign_cost_usd", .x)),
    int = map_dbl(site, ~ cost_value("campaign_cost_int", .x)),
    nets = map_dbl(site, ~ cost_value("nets_distributed", .x)),
    usd = usd / nets,
    int = int / nets
  )
ppp_ratio <- diff(campaigns$int) / diff(campaigns$usd)
inflation <- cost_value("cpi", "2026") / cost_value("cpi", "2016")
campaigns <- campaigns %>%
  mutate(
    delivery_2016 = (int - usd) / (ppp_ratio - 1),
    net_2016 = usd - delivery_2016,
    delivery = delivery_2016 * inflation
  )
delivery <- mean(campaigns$delivery)
break_even <- break_even_effectiveness(
  delivery = delivery,
  price_pyrethroid = cost_value("net_price", "pyrethroid_only"),
  price_dual_ai = cost_value("net_price", "dual_ai")
)

# The relative effectiveness e(k) of pyrethroid-only nets against
# susceptibility k (bioassay mortality), in the simulations of the MINT
# transmission model behind Churcher et al. 2024 (Lancet Global Health
# 12:e1973-e1983; MINT-data-v20230208, https://doi.org/10.5281/zenodo.8344312):
# a mass distribution of pyrethroid-only nets ("llin") against none, with no
# nets or IRS before, in each of 56 settings (prevalence in children under 5
# of 5-60%, human and indoor biting high or low, seasonal or perennial), at
# bioassay survival 0, 20, ..., 100%. The nets' effect is the clinical cases
# they avert at 60% net use (mean cases per person per year, over the three
# years after distribution), relative to that in the same setting at k = 1
# (mint_settings); linear between the simulated k. Not MINT's casesAverted,
# clipped at zero in each simulation before averaging
mint_dir <- "data/raw/mint_zenodo_8344312"
mint_index <- readRDS(file.path(mint_dir, "index.rds")) %>%
  filter(itnUsage == "0%", sprayInput == "0%")
stopifnot(nrow(mint_index) == 56 * 6)
mint_files <- paste0("table/", mint_index$index, ".rds")
unzip(file.path(mint_dir, "table.zip"), files = mint_files,
      exdir = tempdir())
mint_keys <- c("currentPrevalence", "bitingPeople", "bitingIndoors",
               "seasonalityOfTransmission")

# MINT's cases (meanCases) without nets, and with them at each net use (0.2,
# 0.3, ..., 1), for each setting and k
mint_runs <- mint_index %>%
  mutate(
    susceptibility = 1 - parse_number(levelOfResistance) / 100,
    runs = map(file.path(tempdir(), mint_files), function(file) {
      readRDS(file) %>%
        filter(intervention %in% c("none", "llin")) %>%
        select(intervention, netUse, meanCases)
    })
  ) %>%
  unnest(runs)

# Each row of MINT's tables is the mean of only three stochastic simulations,
# with about 2% noise in their cases, and the effect of nets is a difference
# of cases, relative to another: one unlucky simulation shifts a setting's
# whole curve, above 1 at some k. So the cases are smoothed before the
# effect is taken: without nets, the mean of the setting's simulations at its
# six k (k can't change them); with nets, from a quadratic in log cases over
# net use, fitted to the nine uses of each setting and k (mint_use_fit())
mint_use_fit <- function(runs) {
  lm(log(meanCases) ~ netUse + I(netUse^2),
     data = filter(runs, intervention == "llin"))
}
mint_settings <- mint_runs %>%
  group_by(across(all_of(mint_keys)), susceptibility) %>%
  summarise(
    none_cases = meanCases[intervention == "none"],
    nets_cases = meanCases[intervention == "llin" & near(netUse, 0.6)],
    nets_cases_smoothed = exp(predict(mint_use_fit(pick(everything())),
                                      tibble(netUse = 0.6))),
    .groups = "drop_last"
  ) %>%
  mutate(
    none_cases_smoothed = mean(none_cases),
    effect_cases = none_cases - nets_cases,
    effect_cases_smoothed = none_cases_smoothed - nets_cases_smoothed,
    effectiveness_unsmoothed = effect_cases /
      effect_cases[susceptibility == 1],
    effectiveness_cases = effect_cases_smoothed /
      effect_cases_smoothed[susceptibility == 1],
    setting = cur_group_id()
  ) %>%
  ungroup()
stopifnot(nrow(mint_settings) == 56 * 6)

# The simulations' noise: the SD of one simulation's log cases (one row of
# MINT's tables), with nets the residual SD of the quadratics, pooled over
# the setting's six fits; without nets the SD of the setting's six
# simulations
mint_noise <- mint_runs %>%
  group_by(across(all_of(mint_keys)), susceptibility) %>%
  summarise(
    residual_var = summary(mint_use_fit(pick(everything())))$sigma^2,
    none_log = log(meanCases[intervention == "none"]),
    .groups = "drop_last"
  ) %>%
  summarise(
    nets_sd = sqrt(mean(residual_var)),
    none_sd = sd(none_log),
    .groups = "drop"
  )

# n_draws draws of each setting's effectiveness at each k (rows of
# `settings`, mint_settings by setting then k), from draws of its cases on
# the log scale, normal around them. Smoothed: around the smoothed cases,
# with their standard errors, the quadratic's fitted value at 60% use (the
# same design, the nine uses, in every fit) and the mean of six simulations;
# otherwise around each simulation's cases, with its noise (mint_noise)
mint_effectiveness_draws <- function(smoothed = TRUE, n_draws = 2000,
                                     seed = 2026) {
  use_levels <- sort(unique(mint_runs$netUse[mint_runs$intervention == "llin"]))
  design <- cbind(1, use_levels, use_levels^2)
  at_06 <- c(1, 0.6, 0.6^2)
  fit_se_factor <- sqrt(drop(at_06 %*% solve(crossprod(design), at_06)))
  settings <- mint_settings %>%
    left_join(mint_noise, by = mint_keys) %>%
    arrange(setting, susceptibility)
  n_settings <- max(settings$setting)
  set.seed(seed)
  if (smoothed) {
    # one draw of a setting's no-net mean, shared by its k
    none_z <- matrix(rnorm(n_settings * n_draws), n_settings)[settings$setting, ]
    none_draws <- exp(log(settings$none_cases_smoothed) +
                        settings$none_sd / sqrt(6) * none_z)
    nets_draws <- exp(log(settings$nets_cases_smoothed) +
                        settings$nets_sd * fit_se_factor *
                        matrix(rnorm(nrow(settings) * n_draws),
                               nrow(settings)))
  } else {
    # each k's no-net simulation its own
    none_draws <- exp(log(settings$none_cases) +
                        settings$none_sd *
                        matrix(rnorm(nrow(settings) * n_draws),
                               nrow(settings)))
    nets_draws <- exp(log(settings$nets_cases) +
                        settings$nets_sd *
                        matrix(rnorm(nrow(settings) * n_draws),
                               nrow(settings)))
  }
  effect_draws <- none_draws - nets_draws
  at_k1 <- which(settings$susceptibility == 1)[settings$setting]
  list(settings = settings,
       effectiveness = effect_draws / effect_draws[at_k1, ])
}

# the settings' prevalences (in children under 5)
mint_prevalences <- sort(unique(parse_number(mint_settings$currentPrevalence))) /
  100

# the susceptibility at which an effectiveness curve (a function of k) is e:
# 0 where it is above e at any susceptibility
susceptibility_at <- function(model, e) {
  if (model(0) >= e) {
    return(0)
  }
  uniroot(function(k) model(k) - e, c(0, 1), tol = 1e-8)$root
}

# The mean of the settings of each prevalence, as the epi impact figure
# averages them for a place of known prevalence but unknown biting and
# seasonality, and where each crosses the break-even (its break-even
# susceptibility k*)
mint_prevalence_curves <- mint_settings %>%
  mutate(prevalence = parse_number(currentPrevalence) / 100) %>%
  group_by(prevalence, susceptibility) %>%
  summarise(effectiveness = mean(effectiveness_cases), .groups = "drop")
prevalence_break_even <- mint_prevalence_curves %>%
  group_by(prevalence) %>%
  summarise(k_star = susceptibility_at(
    approxfun(susceptibility, effectiveness), break_even
  ))
