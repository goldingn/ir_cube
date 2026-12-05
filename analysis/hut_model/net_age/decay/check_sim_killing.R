# Killing in the simulation against the hut model, in hut-mortality units: m_sim(t) = net_params^-1(dn0 exp(-t/gamman)),
# against our hut model's m(t), for the decay fit to our hut killing (_net_tan; Fig. 5).
suppressMessages(library(tidyverse)); year <- 365
source(file.path(Sys.getenv("HUT_DIR", "analysis/hut_model"), "paths.R"))
source(file.path(HUT, "mint_sim/common.R"))
mg <- seq(0, 1, length.out = 100001); dng <- net_params(mg)$dn0; m_of_dn <- function(x) approx(dng, mg, x, rule = 2)$y
cv <- read_csv(file.path(HUT_OUT, "net_age/decay/chain_curves_net_tan.csv"), show_col_types = FALSE) %>% mutate(k = round(k, 2))
g <- map_dfr(c(killing = "_net_tan"), function(tg) read_csv(file.path(HUT_OUT, "net_age/decay", paste0("decay_draws", tg, ".csv")),
  show_col_types = FALSE) %>% mutate(k = round(k, 2)) %>% filter(k %in% c(0.1, 0.5, 0.9)) %>% select(draw, net_type, k, gamman_days), .id = "fit")
x <- cv %>% group_by(draw, net_type, k) %>% mutate(dn0 = dn[t == 0]) %>% ungroup() %>%
  inner_join(g, by = c("draw", "net_type", "k"), relationship = "many-to-many") %>%
  mutate(m_sim = m_of_dn(dn0 * exp(-t * year / gamman_days)))
tab <- x %>% filter(abs(t - round(t)) < 1e-9) %>% group_by(net_type, k, t, fit) %>%
  summarise(m_hut = median(m), m_sim = median(m_sim), .groups = "drop") %>%
  pivot_wider(names_from = fit, values_from = m_sim)
options(width = 200); print(as.data.frame(tab %>% filter(net_type %in% c("dual", "pyrethroid"))), digits = 2)
err <- x %>% group_by(fit, net_type, k, draw) %>% summarise(rms = sqrt(sum(w * (m_sim - m)^2) / sum(w)), mx = max(abs(m_sim - m)), .groups = "drop") %>%
  group_by(fit, net_type, k) %>% summarise(rms = median(rms), max = median(mx), .groups = "drop")
print(as.data.frame(err), digits = 2)
