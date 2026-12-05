# ARCHIVED SNAPSHOT (copied 5 Dec 2026 from the working folder ~/ir_cube_checks/2026-11-30_epi_impact; not rerun since).
# Paths below are the working-folder originals; to rerun, repoint them with analysis/hut_model/paths.R (HUT, HUT_OUT).
# Shape of the pyrethroid-only curve: our model with the pyrethroid hazard linear in bioassay mortality k (working fit),
# and with a power k^gamma constrained to gamma <= 1 (the concave direction of Churcher et al.'s (2024) log-logistic,
# drawn for reference) (1 Dec 2026). 24 h hut mortality of an unused pyrethroid-only net at a typical trial (site, trial and
# arm effects zero): background exp(alpha) and the pulse H = psi0 + psi1 g(k), share H / (H + kappa) of its deaths
# by 24 h. Posterior medians and 95% intervals; right panel on a log scale of k.
suppressMessages({library(tidyverse); library(rstan); library(patchwork)})
V4 <- "/home/nick/ir_cube_checks/2026-11-30_epi_impact/dual_ai/joint_v4"
S <- "/tmp/claude-1000/-home-nick-Dropbox-github-ir-cube/3758563e-5d26-42fd-a78a-181608595268/scratchpad/shape"
fits <- c(Linear = file.path(V4, "fits", "pbo_free_dual_free_psi0_free.rds"),
          `Power, γ ≤ 1` = file.path(S, "power_concave.rds"))
k <- c(10^seq(-4, -2, length.out = 40), seq(0.011, 1, length.out = 160))
m24 <- function(d, g) {
  H <- d$psi0 + d$psi1 * g
  1 - exp(-exp(d$alpha)) * (1 + H / (H + d$kappa) * expm1(-H))
}
curves <- imap_dfr(fits, function(f, nm) {
  d <- readRDS(f)$draws
  g_of <- if (nm == "Linear") function(kk) kk else function(kk) kk^d$gamma
  map_dfr(k, function(kk) { m <- m24(d, g_of(kk)); tibble(model = nm, k = kk, med = median(m), lo = quantile(m, 0.025), hi = quantile(m, 0.975)) })
})
e <- rstan::extract(readRDS("/home/nick/ir_cube_checks/2026-11-30_epi_impact/nash_replicate/Mosq-Net-Efficacy/stan model outputs/log_logistic_fit.RDS"), pars = c("a", "b"))
churcher <- tibble(k = k, med = map_dbl(k, ~ median(1 / (1 + (.x / e$b)^(-e$a)))))
curves$model <- factor(curves$model, levels = names(fits))
cols <- c(Linear = "#08519C", `Power, γ ≤ 1` = "#E6550D")
panel <- function(xscale) {
  ggplot(curves, aes(k)) +
    geom_ribbon(aes(ymin = lo, ymax = hi, fill = model), alpha = 0.18) +
    geom_line(aes(y = med, colour = model), linewidth = 0.9) +
    geom_line(data = churcher, aes(k, med), linetype = "22", colour = grey(0.3), linewidth = 0.7) +
    scale_colour_manual(values = cols, name = NULL) + scale_fill_manual(values = cols, guide = "none") +
    scale_y_continuous(labels = scales::percent, limits = c(0, 1), name = "Hut mortality, 24 h") +
    xscale + theme_classic(base_size = 11)
}
p1 <- panel(scale_x_continuous(labels = scales::percent, name = "Bioassay mortality"))
p2 <- panel(scale_x_log10(labels = function(x) paste0(signif(100 * x, 2), "%"), breaks = c(1e-4, 1e-3, 1e-2, 0.1, 1),
                          name = "Bioassay mortality (log scale)"))
ggsave("/home/nick/ir_cube_checks/2026-11-30_epi_impact/dual_ai/form_choice/shape_curves.png",
       (p1 + p2 + plot_layout(guides = "collect")) & theme(legend.position = "bottom"), width = 10, height = 4.4, dpi = 220,
       bg = "white")
