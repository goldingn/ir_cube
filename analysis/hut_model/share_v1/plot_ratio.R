# share_v1: ratio of the nets' own killing, dual-AI over pyrethroid-only, new nets, typical trial (all effects 0), no
# background, against bioassay mortality k, for conditional-share fits (one column per fit, same axes).
# 72 h only: (1 - exp(-H_dual)) / (1 - exp(-H_pyr)). H_pyr: pyrethroid hazard of the fit's
# k form (log hazard exp(a + b Phi^-1(k)), to k = 99%; power eta0 + eta1 k^gamma_k; spline exp(s(k))), H_dual =
# ell_D H_pyr + eta_chl. Posterior mean and pointwise 95% interval. Dashed: Churcher et al.'s (2024) chain at their
# medians, as joint_v4/plot_scenarios.R. Dotted: ratio 1.
#   Rscript plot_ratio.R out_name fit1 [fit2 ...]   writes figures/<out_name>.png
source(file.path(Sys.getenv("HUT_DIR", "analysis/hut_model"), "paths.R"))
suppressMessages(library(tidyverse))
D <- HUT; SV <- file.path(D, "share_v1")
args <- commandArgs(TRUE); out <- args[1]; fits <- args[-1]
source(file.path(SV, "pyr_hazard.R"))   # pyr_h(d, k): pyrethroid hazard draws at k for any k form
ch <- read_csv(file.path(D, "joint_v4/churcher_scenario.csv"), show_col_types = FALSE)
lab <- c(f3a_log = "Log hazard", f3a_pow = "Power", f3a_spl = "Spline")
vec <- function(d) { for (v in names(d)) if (length(dim(d[[v]])) == 1) d[[v]] <- as.vector(d[[v]]); d }
cur <- map_dfr(fits, function(f) {
  d <- vec(readRDS(file.path(SV_OUT, "fits", paste0(f, ".rds")))$draws)
  ell_D <- if (length(d$ell_D)) d$ell_D else 1
  kg <- if (is.null(d$a_probit)) seq(0.005, 1, by = 0.005) else seq(0.005, 0.99, by = 0.005)
  map_dfr(kg, function(k) {
    hp <- pyr_h(d, k); hd <- ell_D * hp + d$eta_chl
    r72 <- -expm1(-hd) / -expm1(-hp)
    tibble(k = k, mean = mean(r72), lo = quantile(r72, 0.025), hi = quantile(r72, 0.975))
  }) %>% mutate(fit = lab[[f]])
}) %>% mutate(fit = factor(fit, lab[fits]))
k_grid <- seq(0.005, 1, by = 0.005)
churcher <- tibble(k = k_grid, m_P = 1 / (1 + (k_grid / ch$churcher_b)^(-ch$churcher_a))) %>%
  mutate(m_D = plogis(ch$alpha_1 + ch$alpha_2 * m_P), r = m_D / m_P)
g <- ggplot(cur, aes(k)) +
  geom_hline(yintercept = 1, linetype = "11", colour = grey(0.5)) +
  geom_ribbon(aes(ymin = lo, ymax = hi), fill = "#AE017E", alpha = 0.2) +
  geom_line(aes(y = mean), colour = "#AE017E", linewidth = 0.8) +
  geom_line(data = churcher, aes(k, r), linetype = "22", colour = grey(0.2)) +
  facet_grid(. ~ fit) + coord_cartesian(ylim = c(0, 8)) +
  scale_x_continuous(labels = scales::percent, limits = c(0, 1), expand = c(0, 0), name = "Bioassay mortality") +
  ylab("Dual-AI / pyrethroid-only killing, 72 h") +
  theme_classic(base_size = 10) + theme(strip.background = element_blank(), strip.text = element_text(face = "bold"),
                                        panel.spacing = unit(1.5, "lines"))
ggsave(file.path(SV_OUT, "figures", paste0(out, ".png")), g, width = 2.2 + 2.8 * length(fits), height = 3.4, dpi = 250, bg = "white")
print(cur %>% filter(k %in% c(0.1, 0.5, 0.9, 0.99, 1)) %>% mutate(across(c(mean, lo, hi), ~ round(.x, 2))), n = 40)
print(churcher %>% filter(k %in% c(0.1, 0.5, 0.9, 0.99, 1)) %>% select(k, r) %>% mutate(r = round(r, 2)))
