# The effectiveness of pyrethroid-only nets against resistance, and the
# break-even effectiveness and susceptibility at which they and dual-AI nets
# give the same effective coverage for the same budget (#75). Used by
# R/fig_ento_epi_impact.R, R/fig_effectiveness_curves.R and
# R/fig_mint_smoothing.R; needs the tidyverse (R/packages.R)

# The break-even effectiveness of a pyrethroid-only net (#75). For a fixed
# budget, a net of price P with delivery cost D (the cost of delivering a net,
# without the net itself) buys budget / (P + D) nets. A pyrethroid-only net of
# relative effectiveness e then gives more effective coverage than a dual-AI
# net of relative effectiveness e_d where e / (P_pyr + D) > e_d / (P_dual + D),
# that is where
#   e > e*(D) e_d,  e*(D) = (P_pyr + D) / (P_dual + D),
# both relative to a pyrethroid-only net against susceptible mosquitoes; e_d
# varies with susceptibility k (MINT's, below), so the break-even does too.
# This assumes a fixed budget, the same delivery cost for every net type, and
# effective coverage as the outcome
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
# clipped at zero in each simulation before averaging. Likewise the dual-AI
# net's relative effectiveness e_d(k): the cases averted by MINT's
# pyrethroid-pyrrole net ("pyrrole-pbo", MINT's name for it, parameterised
# from hut trials of Interceptor G2; mrc-ide/mintr scripts/import) relative to
# those averted by pyrethroid-only nets at k = 1
mint_dir <- "data/raw/mint_zenodo_8344312"
mint_index <- readRDS(file.path(mint_dir, "index.rds")) %>%
  filter(itnUsage == "0%", sprayInput == "0%")
stopifnot(nrow(mint_index) == 56 * 6)
mint_files <- paste0("table/", mint_index$index, ".rds")
unzip(file.path(mint_dir, "table.zip"), files = mint_files,
      exdir = tempdir())
mint_keys <- c("currentPrevalence", "bitingPeople", "bitingIndoors",
               "seasonalityOfTransmission")

# MINT's cases (meanCases) without nets, and with each net type at each net
# use (0.2, 0.3, ..., 1), for each setting and k
mint_runs <- mint_index %>%
  mutate(
    susceptibility = 1 - parse_number(levelOfResistance) / 100,
    runs = map(file.path(tempdir(), mint_files), function(file) {
      readRDS(file) %>%
        filter(intervention %in% c("none", "llin", "pyrrole-pbo")) %>%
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
# net use, fitted to the nine uses of each setting, k and net type
# (mint_use_fit(), kept as use_fit and dual_use_fit). The simulations' noise
# is the SD of one row's log cases: with nets the residual SD of the
# quadratics, pooled over the setting's six fits (nets_sd, dual_sd); without
# nets the SD of the setting's six rows (none_sd)
mint_use_fit <- function(runs, net = "llin") {
  lm(log(meanCases) ~ netUse + I(netUse^2),
     data = filter(runs, intervention == net))
}
# a quadratic's cases at 60% net use
mint_fitted_cases <- function(fit) {
  exp(predict(fit, tibble(netUse = 0.6)))
}
# the residual SD of quadratics, pooled
mint_pooled_sd <- function(fits) {
  sqrt(mean(map_dbl(fits, function(fit) summary(fit)$sigma^2)))
}
mint_settings <- mint_runs %>%
  group_by(across(all_of(mint_keys)), susceptibility) %>%
  summarise(
    none_cases = meanCases[intervention == "none"],
    nets_cases = meanCases[intervention == "llin" & near(netUse, 0.6)],
    dual_cases = meanCases[intervention == "pyrrole-pbo" & near(netUse, 0.6)],
    use_fit = list(mint_use_fit(pick(everything()))),
    dual_use_fit = list(mint_use_fit(pick(everything()), "pyrrole-pbo")),
    .groups = "drop_last"
  ) %>%
  mutate(
    nets_cases_smoothed = map_dbl(use_fit, mint_fitted_cases),
    dual_cases_smoothed = map_dbl(dual_use_fit, mint_fitted_cases),
    none_cases_smoothed = mean(none_cases),
    nets_sd = mint_pooled_sd(use_fit),
    dual_sd = mint_pooled_sd(dual_use_fit),
    none_sd = sd(log(none_cases)),
    effect_cases = none_cases - nets_cases,
    effect_cases_smoothed = none_cases_smoothed - nets_cases_smoothed,
    effectiveness_unsmoothed = effect_cases /
      effect_cases[susceptibility == 1],
    effectiveness_cases = effect_cases_smoothed /
      effect_cases_smoothed[susceptibility == 1],
    effectiveness_dual = (none_cases_smoothed - dual_cases_smoothed) /
      effect_cases_smoothed[susceptibility == 1],
    setting = cur_group_id()
  ) %>%
  ungroup() %>%
  mutate(prevalence = parse_number(currentPrevalence) / 100)
stopifnot(nrow(mint_settings) == 56 * 6)

# n_draws draws of each setting's effectiveness at each k (rows of
# `settings`, mint_settings by setting then k), of pyrethroid-only and of
# dual-AI nets, from draws of its cases on the log scale, normal around
# them, the no-net cases shared by both. Smoothed: around the smoothed cases,
# with their standard errors, the quadratic's fitted value at 60% use and the
# mean of the setting's no-net rows; otherwise around each row's cases, with
# its noise (nets_sd, none_sd)
mint_effectiveness_draws <- function(smoothed = TRUE, n_draws = 2000,
                                     seed = 2026) {
  # the standard error of the quadratic's fitted value at 60% use, as a
  # multiple of its residual SD: the same in every fit, as all have the same
  # design, the nine uses
  use_levels <- sort(unique(mint_runs$netUse[mint_runs$intervention == "llin"]))
  design <- cbind(1, use_levels, use_levels^2)
  at_06 <- c(1, 0.6, 0.6^2)
  fit_se_factor <- sqrt(drop(at_06 %*% solve(crossprod(design), at_06)))
  settings <- arrange(mint_settings, setting, susceptibility)
  n_settings <- max(settings$setting)
  n_k <- n_distinct(settings$susceptibility)
  set.seed(seed)
  if (smoothed) {
    # one draw of a setting's no-net mean, shared by its k
    none_z <- matrix(rnorm(n_settings * n_draws), n_settings)[settings$setting, ]
    none_draws <- exp(log(settings$none_cases_smoothed) +
                        settings$none_sd / sqrt(n_k) * none_z)
    nets_draws <- exp(log(settings$nets_cases_smoothed) +
                        settings$nets_sd * fit_se_factor *
                        matrix(rnorm(nrow(settings) * n_draws),
                               nrow(settings)))
    dual_draws <- exp(log(settings$dual_cases_smoothed) +
                        settings$dual_sd * fit_se_factor *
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
    dual_draws <- exp(log(settings$dual_cases) +
                        settings$dual_sd *
                        matrix(rnorm(nrow(settings) * n_draws),
                               nrow(settings)))
  }
  effect_draws <- none_draws - nets_draws
  at_k1 <- which(settings$susceptibility == 1)[settings$setting]
  list(settings = settings,
       effectiveness = effect_draws / effect_draws[at_k1, ],
       effectiveness_dual = (none_draws - dual_draws) / effect_draws[at_k1, ])
}

# the settings' prevalences (in children under 5)
mint_prevalences <- sort(unique(mint_settings$prevalence))

# The break-even susceptibility k*: the bioassay mortality above which
# pyrethroid-only nets are the better buy, where the difference between their
# effectiveness and the break-even (both linear between the points at
# `susceptibility`) last turns non-negative: 0 where they are the better buy
# at any k, 1 where dual-AI nets are at every k below 1
break_even_susceptibility <- function(susceptibility, difference) {
  below <- which(difference < 0)
  if (length(below) == 0) {
    return(0)
  }
  i <- max(below)
  if (i == length(difference)) {
    return(1)
  }
  susceptibility[i] + diff(susceptibility[i + 0:1]) *
    -difference[i] / diff(difference[i + 0:1])
}

# The mean of the settings of each prevalence, as the epi impact figure
# averages them for a place of known prevalence but unknown biting and
# seasonality: the effectiveness of pyrethroid-only nets, and the break-even
# e*(D) e_d(k) (threshold); and where they cross (k*)
mint_prevalence_curves <- mint_settings %>%
  group_by(prevalence, susceptibility) %>%
  summarise(effectiveness = mean(effectiveness_cases),
            threshold = break_even * mean(effectiveness_dual),
            .groups = "drop")
prevalence_break_even <- mint_prevalence_curves %>%
  group_by(prevalence) %>%
  summarise(k_star = break_even_susceptibility(susceptibility,
                                               effectiveness - threshold))
