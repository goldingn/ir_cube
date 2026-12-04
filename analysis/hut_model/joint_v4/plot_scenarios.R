# The dual-AI scenarios side by side (2 Dec 2026): 72 h hut mortality of unused pyrethroid-only and dual-AI nets, and
# their ratio, against the population's bioassay mortality, at a typical trial (site, trial and arm effects zero;
# background included), for the fits of each scenario: posterior mean and pointwise 95% credible interval. Churcher
# et al.'s (2024) chain at their medians, with our background, dashed. Argument: data set (drop_pbo1 for the fits
# without PBO arms; default with). Writes figures/scenarios<_drop_pbo1>.png.
source(file.path(Sys.getenv("HUT_DIR", "analysis/hut_model"), "paths.R"))
source(file.path(HUT, "joint_v4/common.R"))
suppressMessages(library(patchwork))
suffix <- if (length(commandArgs(TRUE))) paste0("_", commandArgs(TRUE)[1]) else ""
ch <- read_csv(file.path(V4, "churcher_scenario.csv"), show_col_types = FALSE)
labels <- c(free = "Both (free)", `reversion-only` = "No advantage when susceptible",
            `superiority-only` = "Advantage irrespective of resistance", churcher = "Churcher et al.'s chain (fitted)")
k_grid <- seq(0.005, 1, by = 0.005)
curves <- imap_dfr(labels, function(label, dual) {
  file <- file.path(V4, "fits", paste0("pbo_free_dual_", dual, "_psi0_free", suffix, ".rds"))
  if (!file.exists(file)) return(NULL)
  d <- readRDS(file)$draws
  bg <- (1 + d$delta0) * exp(d$alpha)
  gam <- if (is.null(d[["gamma"]])) 1 else as.vector(d$gamma)
  map_dfr(k_grid, function(k) {
    g <- k^gam
    hp <- d$psi0 + d$psi1 * g
    hd <- if (dual == "churcher") ch$a_C + (ch$b_C - 1) * hp else d$theta[, 2] + d$lambda[, 2] * d$psi1 * (1 - g)
    mp <- 1 - exp(-bg - hp); md <- 1 - exp(-bg - hp - hd)
    tibble(quantity = c("Pyrethroid-only", "Dual-AI", "Dual-AI / pyrethroid-only"),
           mean = c(mean(mp), mean(md), mean(md / mp)),
           lo = c(quantile(mp, 0.025), quantile(md, 0.025), quantile(md / mp, 0.025)),
           hi = c(quantile(mp, 0.975), quantile(md, 0.975), quantile(md / mp, 0.975)))
  }) %>% mutate(k = rep(k_grid, each = 3), scenario = label)
}) %>% mutate(scenario = factor(scenario, levels = labels),
              quantity = factor(quantity, levels = c("Pyrethroid-only", "Dual-AI", "Dual-AI / pyrethroid-only")))
# Churcher et al.'s published chain at their medians (no background: his curves are the nets' own killing)
churcher <- tibble(k = k_grid, m_P = 1 / (1 + (k_grid / ch$churcher_b)^(-ch$churcher_a))) %>%
  mutate(m_D = plogis(ch$alpha_1 + ch$alpha_2 * m_P)) %>%
  transmute(k, `Pyrethroid-only` = m_P, `Dual-AI` = m_D, `Dual-AI / pyrethroid-only` = m_D / m_P) %>%
  pivot_longer(-k, names_to = "quantity", values_to = "m") %>%
  mutate(quantity = factor(quantity, levels = levels(curves$quantity)))
cols <- setNames(c("#08519C", "#6BAED6", "#E6550D", grey(0.45))[seq_along(labels)], labels)
panel <- function(q, ylab, ylim) {
  ggplot(filter(curves, quantity == q), aes(k)) +
    geom_ribbon(aes(ymin = lo, ymax = hi, fill = scenario), alpha = 0.15) +
    geom_line(aes(y = mean, colour = scenario), linewidth = 0.8) +
    geom_line(data = filter(churcher, quantity == q), aes(k, m), linetype = "22", colour = grey(0.2)) +
    scale_colour_manual(values = cols, name = NULL) + scale_fill_manual(values = cols, name = NULL) +
    scale_x_continuous(labels = scales::percent, name = "Bioassay mortality") +
    coord_cartesian(ylim = ylim) + ylab(ylab) + theme_classic(base_size = 11)
}
fig <- (panel("Pyrethroid-only", "Pyrethroid-only hut mortality, 72 h", c(0, 1)) +
          scale_y_continuous(labels = scales::percent)) +
  (panel("Dual-AI", "Dual-AI hut mortality, 72 h", c(0, 1)) + scale_y_continuous(labels = scales::percent)) +
  (panel("Dual-AI / pyrethroid-only", "Dual-AI / pyrethroid-only", c(0, 6)) +
     geom_hline(yintercept = 1, linetype = "11", colour = grey(0.5))) +
  plot_layout(guides = "collect") & theme(legend.position = "bottom")
ggsave(file.path(V4, "figures", paste0("scenarios", suffix, ".png")), fig, width = 12, height = 4.6, dpi = 220,
       bg = "white")
print(curves %>% filter(quantity == "Dual-AI / pyrethroid-only", k %in% c(0.1, 0.5, 1)) %>%
        mutate(across(c(mean, lo, hi), ~ round(.x, 2))) %>% select(scenario, k, mean, lo, hi))
