# Resistance levels by outcome and region (reg_res 2) against bioassay mortality k, for fits compared on a common y
# axis: R_og(k) = exp(psi_og Delta(k)), Delta(k) = log g(k) - log g(1) from the fit's spline, psi_kill,WC = 1, the other
# five psi = exp(log_rho_or) (kill East, feed WC, feed East, enter WC, enter East). R = 1 at k = 1. Posterior median and
# pointwise 95% interval over draws. Feeding panels of a fit with the feeding power zeta also show, dashed, R^zeta: the
# factor the resistance term actually applies to the feeding hazard, (E X)^zeta.
#   Rscript analysis/hut_model/feeding/R/plot_resistance_or.R <fit> [<fit> ...]   writes FEED_OUT/figures/resistance_or.png
suppressMessages(library(tidyverse))
source(file.path(Sys.getenv("HUT_DIR", "analysis/hut_model"), "paths.R"))
source(file.path(HUT, "share_v1", "pyr_hazard.R"))
fits <- commandArgs(TRUE)
kg <- seq(0, 1, by = 0.01)
`%|%` <- function(a, b) ifelse(is.na(a), b, a)
lab <- c(f3a_splPDENL_v7_feedpw3ro = "With feeding power (feedpw3ro)", f3a_splPDENL_v7_feedro = "Without (feedro)")
q <- map_dfr(fits, function(fit) {
  d <- readRDS(file.path(SV_OUT, "fits", paste0(fit, ".rds")))$draws
  cs <- d$c_spl; Dl <- cs %*% t(spline_basis(kg, ncol(cs))) - cs[, ncol(cs)]   # draws x k: Delta(k)
  psi <- cbind(1, exp(d$log_rho_or))
  cells <- tibble(col = 1:6, outcome = rep(c("Killing", "Feeding", "Entering"), each = 2), region = rep(c("West and Central", "East"), 3))
  zeta <- if (is.null(d$gam_fed)) NULL else as.vector(d$gam_fed)
  map_dfr(1:6, function(c) {
    R <- exp(psi[, c] * Dl)
    out <- list(tibble(form = "R", R = list(R)))
    if (!is.null(zeta) && cells$outcome[c] == "Feeding") out <- c(out, list(tibble(form = "R^zeta", R = list(R^zeta))))
    bind_rows(out) %>% mutate(outcome = cells$outcome[c], region = cells$region[c])
  }) %>% mutate(s = map(R, ~ tibble(k = kg, med = apply(.x, 2, median), lo = apply(.x, 2, quantile, 0.025),
                                     hi = apply(.x, 2, quantile, 0.975)))) %>%
    select(-R) %>% unnest(s) %>% mutate(fit = lab[fit] %|% fit)
})
q <- q %>% mutate(outcome = factor(outcome, c("Killing", "Feeding", "Entering")), region = factor(region, c("West and Central", "East")),
                  fit = factor(fit, unique(fit)))
cols <- setNames(c("#C0703A", "#5B8DB8")[seq_along(levels(q$fit))], levels(q$fit))
g <- ggplot(q, aes(100 * k, med, colour = fit, fill = fit)) +
  geom_ribbon(data = filter(q, form == "R"), aes(ymin = lo, ymax = hi), alpha = 0.18, colour = NA) +
  geom_line(aes(linetype = form), linewidth = 0.6) +
  facet_grid(region ~ outcome) + scale_colour_manual(values = cols, name = NULL) + scale_fill_manual(values = cols, name = NULL) +
  scale_linetype_manual(values = c(R = "solid", `R^zeta` = "dashed"), labels = c(R = "R(k)", `R^zeta` = expression(R(k)^zeta)), name = NULL) +
  coord_cartesian(ylim = c(0, 1)) +
  labs(x = "Bioassay mortality k (%)", y = "Resistance level R(k), relative to k = 100%") +
  theme_minimal(base_size = 10) + theme(legend.position = "top", panel.grid.minor = element_blank())
ggsave(file.path(FEED_OUT, "figures", "resistance_or.png"), g, width = 8, height = 5.5, dpi = 200, bg = "white")
print(q %>% filter(k %in% c(0, 0.5)) %>% mutate(across(c(med, lo, hi), ~ round(.x, 3))) %>% arrange(outcome, region, k, fit) %>% as.data.frame())
