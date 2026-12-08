# The break-even effectiveness and susceptibility at which pyrethroid-only and
# dual-AI nets give the same effective coverage for the same budget, and the
# maps' classes of the more cost-effective net (#75). Used by
# R/fig_ento_epi_impact.R, R/cost_effective_maps.R, R/net_sim_emulator.R curves,
# R/net_sim_emulator.R ratio_panel, R/fig_epi_impact_supplement.R tornado and
# R/fig_epi_impact_supplement.R sensitivity_maps; needs the tidyverse (R/packages.R)

# The break-even effectiveness of a pyrethroid-only net (#75). For a fixed
# budget, a net of price P with delivery cost D (the cost of delivering a net,
# without the net itself) buys budget / (P + D) nets. A pyrethroid-only net of
# relative effectiveness e then gives more effective coverage than a dual-AI
# net of relative effectiveness e_d where e / (P_pyr + D) > e_d / (P_dual + D),
# that is where
#   e > e*(D) e_d,  e*(D) = (P_pyr + D) / (P_dual + D),
# both relative to a pyrethroid-only net against susceptible mosquitoes; e_d
# varies with susceptibility k, so the break-even does too. This assumes a
# fixed budget, the same delivery cost for every net type, and effective
# coverage as the outcome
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

# The break-even susceptibility k*: the bioassay mortality above which
# pyrethroid-only nets are more cost-effective, where the difference between
# their effectiveness and the break-even (both linear between the points at
# `susceptibility`) last turns non-negative: 0 where pyrethroid-only nets are
# more cost-effective at any k, 1 where dual-AI nets are at every k below 1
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

# The maps' classes of the more cost-effective net in a cell, from the
# posterior probability p that pyrethroid-only nets are: pyrethroid-only where
# p is at least `confidence`, or else at least `probable`; dual-AI likewise
# where 1 - p is; uncertain between (1 to 5, in the order of class_names)
confidence <- 0.9
probable <- 0.75
class_names <- c("pyrethroid", "pyrethroid_probable", "uncertain",
                 "dual_ai_probable", "dual_ai")
cost_effective_class <- function(p) {
  case_when(p >= confidence ~ 1,
            p >= probable ~ 2,
            1 - p >= confidence ~ 5,
            1 - p >= probable ~ 4,
            .default = 3)
}

# the classes' colours: those of Fig. 5's pyrethroid-only (blue) and dual-AI
# (maroon) nets where they are more cost-effective at probability 0.9; lighter
# at 0.75: the maroon halfway to white, the blue (already light) less, at L* 78
# rather than 70, so that both stand out alike from the uncertain class, a
# colour halfway between them lightened three quarters of the way to white
pyrethroid_colour <- "#56B1F7"
dual_ai_colour <- "#AE017E"
class_colours <- c(
  pyrethroid = pyrethroid_colour,
  pyrethroid_probable = "#98C5F4",
  uncertain = colorRampPalette(
    c(colorRampPalette(c(pyrethroid_colour, dual_ai_colour))(3)[2], "white")
  )(5)[4],
  dual_ai_probable = colorRampPalette(c(dual_ai_colour, "white"))(3)[2],
  dual_ai = dual_ai_colour
)

# the share of each interval between two points of k where a difference
# between effectiveness and break-even, linear across it from e0 to e1, is
# above e_star
above_share <- function(e0, e1, e_star) {
  share <- (pmax(e0, e1) - e_star) / abs(e1 - e0)
  share[e0 == e1] <- (e0 > e_star)[e0 == e1]
  pmin(pmax(share, 0), 1)
}
