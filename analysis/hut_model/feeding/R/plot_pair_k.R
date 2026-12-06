# Between-net mortality contrasts against bioassay mortality k (#75, Nick 6 Dec 2026): the check panel's between-net
# statistic (log ratio of two unused arms' insecticide hazards, each arm's hazard minus its experiment's untreated arm,
# floored at 0.02) for each pair in a trial, against the posterior mean k of the second net's population; columns the
# pair, rows region x mortality timepoint. Curve and ribbon: the model's log ratio for a typical trial of the region
# (posterior mean and pointwise 95%; parameter uncertainty only; exposure cancels in the ratio; background and 24 h
# share as fitted; both nets at the same k). Grey bars: each pair's new-trial predictive 95% interval (check panel).
# Circled red: An. funestus-dominated sites; orange: species not known.
#   Rscript analysis/hut_model/feeding/R/plot_pair_k.R <fit>   writes FEED_OUT/figures/pair_k_<fit>.png
suppressMessages(library(tidyverse))
source(file.path(Sys.getenv("HUT_DIR", "analysis/hut_model"), "paths.R"))
source(file.path(HUT, "share_v1", "pyr_hazard.R")); source(file.path(HUT, "share_v1", "fit_data.R"))
fit <- commandArgs(TRUE)[1]; tag <- str_remove(fit, "f3a_splPDENL_v7_"); FL <- 0.02
sd <- readRDS(file.path(SV_OUT, "runpod/data", paste0(fit, ".rds"))); D <- readRDS(file.path(SV_OUT, "fits", paste0(fit, ".rds")))$draws
set.seed(1); i <- sample(length(D$alpha), 2000)
kg <- seq(0.005, 0.995, by = 0.01); cs <- D$c_spl[i, ]; lg <- cs %*% t(spline_basis(kg, ncol(cs))); cN <- cs[, ncol(cs)]; g1 <- exp(cN)
bg <- exp(as.vector(D$alpha[i])); fsh <- plogis(D$beta_f[i, ])   # 24 h share by type: untreated, pyrethroid-only, PBO, dual-AI
pairs <- list(`PBO / Pyrethroid-only` = c(3, 2), `Dual-AI / Pyrethroid-only` = c(4, 2), `Dual-AI / PBO` = c(4, 3))
curves <- map_dfr(c("East", "West and Central"), function(rg) {
  R <- exp((if (rg == "East") exp(D$log_rho_or[i, 1]) else 1) * (lg - cN)); ph <- as.vector(if (rg == "East") D$phi_E[i] else D$phi[i])
  H <- list(0 * R, g1 * R, as.vector(D$ell_B[i]) * g1 * R + ph * g1 * (1 - R), g1 * R + as.vector(D$eta_chl[i]))
  ins24 <- lapply(1:4, function(ty) -log(1 - fsh[, ty] * (1 - exp(-(bg + H[[ty]])))) + log(1 - fsh[, 1] * (1 - exp(-bg))))
  imap_dfr(pairs, function(pp, nm) {
    r72 <- log(pmax(H[[pp[1]]], FL)) - log(pmax(H[[pp[2]]], FL)); r24 <- log(pmax(ins24[[pp[1]]], FL)) - log(pmax(ins24[[pp[2]]], FL))
    bind_rows(tibble(time = "72 h", k = kg, m = colMeans(r72), lo = apply(r72, 2, quantile, 0.025), hi = apply(r72, 2, quantile, 0.975)),
              tibble(time = "24 h", k = kg, m = colMeans(r24), lo = apply(r24, 2, quantile, 0.025), hi = apply(r24, 2, quantile, 0.975))) %>% mutate(pair = nm)
  }) %>% mutate(region = rg)
})
kbar <- colMeans(D$k[i, , drop = FALSE])
u <- read_csv(file.path(FEED_OUT, "results", paste0("check_panel_units_", fit, ".csv")), show_col_types = FALSE) %>%
  filter(family == "Between nets", outcome == "Mortality", age == "New") %>%
  mutate(pair = type, time = paste(tp, "h"), k = kbar[sd$lat_a[a2]], n = pmin(sd$n_a[a1], sd$n_a[a2]),
         sp = case_when(species == "funestus_group" ~ "funestus", species %in% c("unknown", "Not known") | is.na(species) ~ "unknown", TRUE ~ "other"))
lv <- function(d) d %>% mutate(pair = factor(pair, names(pairs)), panel = factor(paste(region, time, sep = ", "),
                                 c("East, 72 h", "East, 24 h", "West and Central, 72 h", "West and Central, 24 h")))
curves <- lv(curves); u <- lv(u)
g <- ggplot() + geom_hline(yintercept = 0, colour = grey(0.6), linewidth = 0.3) +
  geom_ribbon(data = curves, aes(k * 100, ymin = lo, ymax = hi), fill = "#5B8DB8", alpha = 0.25) +
  geom_line(data = curves, aes(k * 100, m), colour = "#3E6E9E", linewidth = 0.6) +
  geom_linerange(data = u, aes(k * 100, ymin = pred_lo, ymax = pred_hi), colour = grey(0.6), linewidth = 0.3, alpha = 0.6) +
  geom_point(data = u, aes(k * 100, y, size = n), colour = grey(0.15), alpha = 0.8) +
  geom_point(data = filter(u, sp == "funestus"), aes(k * 100, y), shape = 21, size = 4, stroke = 0.8, colour = "#C03A2B", fill = NA) +
  geom_point(data = filter(u, sp == "unknown"), aes(k * 100, y), shape = 21, size = 4, stroke = 0.8, colour = "#E8952F", fill = NA) +
  facet_grid(panel ~ pair) + scale_size_area(max_size = 3, name = "smaller arm (mosquitoes)") +
  coord_cartesian(xlim = c(0, 100), ylim = c(-4, 5)) +
  labs(x = "Bioassay mortality k of the second net's population (%)", y = "Log ratio of insecticide killing hazards (first / second net)",
       title = sprintf("%s: unused nets, pairs in the same trial; red circles: An. funestus sites; orange: species not known", tag)) +
  theme_minimal(base_size = 9) + theme(panel.grid.minor = element_blank(), legend.position = "top")
ggsave(file.path(FEED_OUT, "figures", paste0("pair_k_", tag, ".png")), g, width = 10, height = 10, dpi = 200, bg = "white")
print(count(u, panel, pair, sp) %>% pivot_wider(names_from = sp, values_from = n, values_fill = 0) %>% as.data.frame())
