# Fixed values for the Churcher scenario (1 Dec 2026): our pyrethroid hazard psi0 + psi1 k^gamma and dual-AI hazard
# a_C + (b_C - 1) Lambda^P, chosen so that the net's own 72 h kill 1 - exp(-H) matches Churcher et al.'s (2024)
# chain at their posterior medians (as MINT uses it): pyrethroid-only m_P(k) = 1 / (1 + (k / b)^-a) (saved
# log-logistic fit), dual-AI m_D = logit^-1(alpha_1 + alpha_2 m_P) (published dual-AI fit). His curves are treated
# as the net's own killing (m_P = 0 at k = 0, so no background); our background is added on top in the scenario.
# Least squares on the mortality scale over bioassay mortality k = 0.5%, 1%, ..., 100%. Writes
# churcher_scenario.csv (psi0, psi1, gamma, a_C, b_C) and figures/churcher_scenario.png.
source(file.path(Sys.getenv("HUT_DIR", "analysis/hut_model"), "paths.R"))
source(file.path(HUT, "joint_v4/common.R"))
suppressMessages(library(patchwork))
repo <- file.path(HUT_CHECKS, "nash_replicate/Mosq-Net-Efficacy/stan model outputs")
ll <- rstan::extract(readRDS(file.path(repo, "log_logistic_fit.RDS")), pars = c("a", "b"))
g2 <- rstan::extract(readRDS(file.path(repo, "ento_g2_beta_binomial_benefit_inv_link_LancetGH2024.RDS")),
                     pars = c("alpha_1", "alpha_2"))
a <- median(ll$a); b <- median(ll$b); alpha_1 <- median(g2$alpha_1); alpha_2 <- median(g2$alpha_2)
k <- seq(0.005, 1, by = 0.005)
m_P <- 1 / (1 + (k / b)^(-a))
m_D <- plogis(alpha_1 + alpha_2 * m_P)
# pyrethroid-only: psi0 = 0 (his curve is 0 at k = 0); psi1 and gamma on the log scale
fit_P <- optim(c(log(1), log(0.5)), function(p) sum((1 - exp(-exp(p[1]) * k^exp(p[2])) - m_P)^2))
psi1 <- exp(fit_P$par[1]); gamma <- exp(fit_P$par[2])
H_P <- psi1 * k^gamma
# dual-AI: total pulse a_C + b_C H_P; a_C >= 0 keeps the dual-AI hazard non-negative at k = 0
fit_D <- optim(c(log(0.3), log(2)), function(p) sum((1 - exp(-(exp(p[1]) + exp(p[2]) * H_P)) - m_D)^2))
a_C <- exp(fit_D$par[1]); b_C <- exp(fit_D$par[2])
vals <- tibble(psi0 = 0, psi1 = psi1, gamma = gamma, a_C = a_C, b_C = b_C,
               churcher_a = a, churcher_b = b, alpha_1 = alpha_1, alpha_2 = alpha_2)
print(vals %>% mutate(across(everything(), ~ signif(.x, 3))))
write_csv(vals, file.path(V4, "churcher_scenario.csv"))
cat("max abs error, pyrethroid-only:", round(max(abs(1 - exp(-H_P) - m_P)), 3),
    " dual-AI:", round(max(abs(1 - exp(-(a_C + b_C * H_P)) - m_D)), 3), "\n")
curves <- bind_rows(tibble(k = k, net = "Pyrethroid-only", Churcher = m_P, Ours = 1 - exp(-H_P)),
                    tibble(k = k, net = "Dual-AI", Churcher = m_D, Ours = 1 - exp(-(a_C + b_C * H_P)))) %>%
  pivot_longer(c(Churcher, Ours), names_to = "curve", values_to = "m") %>%
  mutate(net = factor(net, levels = c("Pyrethroid-only", "Dual-AI")),
         curve = recode(curve, Churcher = "Churcher et al. (medians)", Ours = "Our form, fixed values"))
panel <- function(xscale) {
  ggplot(curves, aes(k, m, colour = net, linetype = curve)) +
    geom_line(linewidth = 0.8) +
    scale_colour_manual(values = c("Pyrethroid-only" = "#6BAED6", "Dual-AI" = "#08519C"), name = NULL) +
    scale_linetype_manual(values = c("Churcher et al. (medians)" = "22", "Our form, fixed values" = "solid"),
                          name = NULL) +
    scale_y_continuous(labels = scales::percent, limits = c(0, 1), name = "Net's own kill, 72 h") +
    xscale + theme_classic(base_size = 11)
}
p1 <- panel(scale_x_continuous(labels = scales::percent, name = "Bioassay mortality"))
p2 <- panel(scale_x_log10(labels = function(x) paste0(signif(100 * x, 2), "%"), breaks = c(0.005, 0.01, 0.1, 1),
                          name = "Bioassay mortality (log scale)"))
dir.create(file.path(V4, "figures"), showWarnings = FALSE)
ggsave(file.path(V4, "figures", "churcher_scenario.png"),
       (p1 + p2 + plot_layout(guides = "collect")) & theme(legend.position = "bottom"),
       width = 10, height = 4.4, dpi = 220, bg = "white")
