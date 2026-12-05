# Is cases averted linear in net use? MINT's tables (quadratic in log cases over use, per setting, k, net type, as
# R/net_effectiveness.R): the gain from 1/e* times the nets (0.6 -> 0.6/e*) against the linear rule's 1/e*
suppressMessages(library(tidyverse)); source("R/net_effectiveness.R")
u1 <- 0.6 / break_even
r <- mint_settings %>% mutate(
  none = none_cases_smoothed,
  a_llin_06 = none - map_dbl(use_fit, ~ exp(predict(.x, tibble(netUse = 0.6)))),
  a_llin_hi = none - map_dbl(use_fit, ~ exp(predict(.x, tibble(netUse = u1)))),
  a_dual_06 = none - map_dbl(dual_use_fit, ~ exp(predict(.x, tibble(netUse = 0.6)))),
  a_dual_lo = none - map_dbl(dual_use_fit, ~ exp(predict(.x, tibble(netUse = 0.6 * break_even)))))
s <- r %>% group_by(susceptibility) %>% summarise(gain_llin = mean(a_llin_hi / a_llin_06), keep_dual = mean(a_dual_lo / a_dual_06))
cat("1/e* =", 1 / break_even, "; e* =", break_even, "; use", u1, "\n"); print(s)
# break-even k* at 60% prevalence-averaged, linear rule vs budget-matched use (pyr at 0.6/e*, dual at 0.6)
k <- r %>% group_by(prevalence, susceptibility) %>% summarise(lin = mean(a_llin_06 / break_even - a_dual_06), use = mean(a_llin_hi - a_dual_06), .groups = "drop") %>%
  group_by(prevalence) %>% summarise(k_lin = break_even_susceptibility(susceptibility, lin), k_use = break_even_susceptibility(susceptibility, use))
print(k)
