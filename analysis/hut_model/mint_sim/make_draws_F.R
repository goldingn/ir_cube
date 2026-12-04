# Posterior draws of hut mortality against bioassay mortality k, from the
# joint model's fit with Nash's logistic form, general scenario F
# (dual_ai/joint/fit_logistic_F.rds; joint.stan), for a site with no site
# effect (the typical site): n_curve_draws draws, evenly spaced through the
# 6000, on k = 0, 0.01, ..., 1:
#   l1(k)    = b (a - k)                  logit hut survival, pyrethroid-only
#   l0       = b (a - 1)                  the same at susceptibility
#   m_pyr(k) = 1 - inv_logit(l1(k))
#   m_dual(k) = 1 - inv_logit(l1(k) - (theta_0 + lambda (l1(k) - l0)))
# (joint.stan's generated quantities m1_grid, m2_grid; checked against them
# below). Writes results/draws_logistic_F.csv (draw, k, m_pyr, m_dual), the
# format curves.R reads, so another draw set (a model average) can replace it.
source(file.path(Sys.getenv("HUT_DIR", "analysis/hut_model"), "paths.R"))
suppressMessages(library(tidyverse))
source(file.path(HUT, "mint_sim/common.R"))
fit <- readRDS(joint_fit_file)
s <- rstan::extract(fit, pars = c("a", "b", "theta_0", "lambda", "m1_grid",
                                  "m2_grid"))
keep <- round(seq(1, length(s$a), length.out = n_curve_draws))
post <- tibble(draw = seq_along(keep), a = as.vector(s$a[keep]),
               b = as.vector(s$b[keep]),
               theta_0 = as.vector(s$theta_0[keep]),
               lambda = as.vector(s$lambda[keep]))
draws <- expand_grid(post, k = k_grid) %>%
  mutate(l1 = b * (a - k), l0 = b * (a - 1),
         m_pyr = 1 - plogis(l1),
         m_dual = 1 - plogis(l1 - (theta_0 + lambda * (l1 - l0))))
# check against Stan's own m1_grid, m2_grid at k = 0.2, 0.4, ..., 1
for (g in 2:6) {
  k_g <- c(0.01, 0.2, 0.4, 0.6, 0.8, 1)[g]
  d <- filter(draws, abs(k - k_g) < 1e-9)
  stopifnot(max(abs(d$m_pyr - s$m1_grid[keep, g])) < 1e-8,
            max(abs(d$m_dual - s$m2_grid[keep, g])) < 1e-8)
}
write_csv(select(draws, draw, k, m_pyr, m_dual),
          file.path(mint_sim_dir, "results", "draws_logistic_F.csv"))
cat("wrote", n_distinct(draws$draw), "draws x", length(k_grid), "k\n")
