# Prior draws of the log-linear relationship between an insecticide's hazard against killing H and its hazard against a
# behaviour (feeding or entering), lam H^zeta, with the priors of joint_cond.stan (fed_pow 3, det_pow 2): lam ~
# LogNormal(0, 1), zeta ~ LogNormal(0, 0.5). Left: hazards (log axes, where the relationship is a straight line of slope
# zeta). Right: probability scale, killing 1 - exp(-H) against the behaviour effect 1 - exp(-lam H^zeta). 60 draws,
# coloured by zeta; dashed: lam = zeta = 1.
#   Rscript analysis/hut_model/feeding/R/plot_power_prior.R   writes FEED_OUT/figures/power_prior.png
suppressMessages({library(tidyverse); library(patchwork)})
source(file.path(Sys.getenv("HUT_DIR", "analysis/hut_model"), "paths.R"))
set.seed(6)
nd <- 60
pr <- tibble(draw = 1:nd, lam = rlnorm(nd, 0, 1), zeta = rlnorm(nd, 0, 0.5))
H <- 10^seq(-2, 1, length.out = 200)
d <- crossing(pr, H = H) %>% mutate(Hb = lam * H^zeta, pk = 1 - exp(-H), pb = 1 - exp(-Hb))
ref <- tibble(H = H, Hb = H, pk = 1 - exp(-H), pb = 1 - exp(-H))
col <- scale_colour_gradient2(low = "#5B8DB8", mid = grey(0.75), high = "#C0703A", midpoint = 0, trans = "identity",
                              breaks = log(c(0.4, 0.6, 1, 1.6, 2.5)), labels = c(0.4, 0.6, 1, 1.6, 2.5), name = "Power")
th <- theme_minimal(base_size = 10) + theme(panel.grid.minor = element_blank())
g1 <- ggplot(d, aes(H, Hb, group = draw, colour = log(zeta))) + geom_line(linewidth = 0.4, alpha = 0.8) +
  geom_line(data = ref, aes(group = NULL), colour = "black", linetype = "dashed", linewidth = 0.5) +
  scale_x_log10(breaks = c(0.01, 0.1, 1, 10), labels = c("0.01", "0.1", "1", "10")) +
  scale_y_log10(breaks = 10^(-4:2), labels = c("0.0001", "0.001", "0.01", "0.1", "1", "10", "100")) +
  coord_cartesian(ylim = c(1e-4, 1e2)) + col + labs(x = "Hazard against killing", y = "Hazard against the behaviour") + th
g2 <- ggplot(d, aes(100 * pk, 100 * pb, group = draw, colour = log(zeta))) + geom_line(linewidth = 0.4, alpha = 0.8) +
  geom_line(data = ref, aes(group = NULL), colour = "black", linetype = "dashed", linewidth = 0.5) +
  col + labs(x = "Probability of killing (%)", y = "Probability the behaviour is stopped (%)") + th
g <- (g1 | g2) + plot_layout(guides = "collect") & theme(legend.position = "right")
ggsave(file.path(FEED_OUT, "figures", "power_prior.png"), g, width = 9, height = 4, dpi = 200, bg = "white")
