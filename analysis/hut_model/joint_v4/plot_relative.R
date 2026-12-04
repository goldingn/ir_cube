# Relative effectiveness of dual-AI nets on hut killing (1 Dec 2026): 72 h hut mortality of an unused dual-AI net
# divided by that of an unused pyrethroid-only net, against the population's bioassay mortality, at a typical trial
# (site, trial and arm effects zero; background mortality included, as in Churcher et al.'s data). Our model:
# posterior mean and pointwise 95% credible interval. Churcher et al. (2024): pyrethroid-only hut mortality from
# their saved log-logistic fit, dual-AI mortality logit^-1(alpha_1 + alpha_2 m_pyr) from their published dual-AI fit
# (as MINT chains them); dashed line the pointwise median over draws, the two fits' draws paired at random.
# Argument: fit name in fits/, or label=path.
source(file.path(Sys.getenv("HUT_DIR", "analysis/hut_model"), "paths.R"))
source(file.path(HUT, "joint_v4/common.R"))
arg <- commandArgs(TRUE)[1]
name <- str_remove(arg, "=.*$")
d <- readRDS(if (str_detect(arg, "=")) str_remove(arg, "^[^=]*=") else file.path(V4, "fits", paste0(arg, ".rds")))$draws
repo <- file.path(HUT_CHECKS, "nash_replicate/Mosq-Net-Efficacy/stan model outputs")
k_grid <- seq(0.005, 1, by = 0.005)
# 72 h mortality of an unused net at a typical trial, pulse model
m72 <- function(ins) 1 - exp(-(1 + d$delta0) * exp(d$alpha) - ins)
ours <- map_dfr(k_grid, function(k) {
  pyr <- d$psi0 + d$psi1 * k
  r <- m72(pyr + d$theta[, 2] + d$lambda[, 2] * d$psi1 * (1 - k)) / m72(pyr)
  tibble(k = k, mean = mean(r), lo = quantile(r, 0.025), hi = quantile(r, 0.975))
})
ll <- rstan::extract(readRDS(file.path(repo, "log_logistic_fit.RDS")), pars = c("a", "b"))
g2 <- rstan::extract(readRDS(file.path(repo, "ento_g2_beta_binomial_benefit_inv_link_LancetGH2024.RDS")),
                     pars = c("alpha_1", "alpha_2"))
set.seed(1)
n <- min(length(ll$a), length(g2$alpha_1))
i <- sample(length(ll$a), n); j <- sample(length(g2$alpha_1), n)
churcher <- map_dfr(k_grid, function(k) {
  m_pyr <- 1 / (1 + (k / ll$b[i])^(-ll$a[i]))
  tibble(k = k, median = median(plogis(g2$alpha_1[j] + g2$alpha_2[j] * m_pyr) / m_pyr))
})
fig <- ggplot(ours, aes(k)) +
  geom_hline(yintercept = 1, linetype = "11", colour = grey(0.5), linewidth = 0.4) +
  geom_ribbon(aes(ymin = lo, ymax = hi), fill = "#08519C", alpha = 0.2) +
  geom_line(aes(y = mean), colour = "#08519C", linewidth = 0.9) +
  geom_line(data = churcher, aes(k, median), linetype = "22", colour = grey(0.25), linewidth = 0.7) +
  scale_x_continuous(labels = scales::percent, name = "Bioassay mortality") +
  scale_y_continuous(name = "Hut mortality, dual-AI / pyrethroid-only") +
  coord_cartesian(ylim = c(0, max(ours$hi, 4))) +
  theme_classic(base_size = 11)
dir.create(file.path(V4, "figures"), showWarnings = FALSE)
ggsave(file.path(V4, "figures", paste0("relative_dual_", name, ".png")), fig, width = 6, height = 4.2, dpi = 220,
       bg = "white")
options(width = 150)
print(left_join(ours, churcher, by = "k") %>% filter(k %in% c(0.005, 0.05, 0.1, 0.2, 0.3, 0.5, 0.7, 0.9, 1)) %>%
        mutate(across(-k, ~ round(.x, 2))))
