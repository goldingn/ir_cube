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
# a mass distribution of pyrethroid-only nets ("llin") at 60% use against
# none, with no nets or IRS before, in each of 56 settings (prevalence in
# children under 5 of 5-60%, human and indoor biting high or low, seasonal or
# perennial), at bioassay survival 0, 20, ..., 100%. The nets' effect is the
# clinical cases they avert (mean cases per person per year, over the three
# years after distribution), relative to that in the same setting at k = 1
# (mint_settings); linear between the simulated k
mint_dir <- "data/raw/mint_zenodo_8344312"
mint_index <- readRDS(file.path(mint_dir, "index.rds")) %>%
  filter(itnUsage == "0%", sprayInput == "0%")
stopifnot(nrow(mint_index) == 56 * 6)
mint_files <- paste0("table/", mint_index$index, ".rds")
unzip(file.path(mint_dir, "table.zip"), files = mint_files,
      exdir = tempdir())
mint_settings <- mint_index %>%
  mutate(
    susceptibility = 1 - parse_number(levelOfResistance) / 100,
    effect_cases = map_dbl(file.path(tempdir(), mint_files), function(file) {
      table <- readRDS(file)
      none <- filter(table, intervention == "none")
      nets <- filter(table, intervention == "llin", near(netUse, 0.6))
      stopifnot(nrow(none) == 1, nrow(nets) == 1)
      none$meanCases - nets$meanCases
    })
  ) %>%
  group_by(currentPrevalence, bitingPeople, bitingIndoors,
           seasonalityOfTransmission) %>%
  mutate(effectiveness_cases = effect_cases /
           effect_cases[susceptibility == 1],
         setting = cur_group_id()) %>%
  ungroup()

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
