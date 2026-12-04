# Hut-mortality draws for the transmission simulations (mint_sim/curves.R), 3 Dec 2026, from a conditional-share fit
# (as joint_v4/make_draws.R): 72 h hut mortality of unused pyrethroid-only (m_pyr) and dual-AI (m_dual) nets at a
# typical trial (site, trial and arm effects zero), background included: m = 1 - exp(-(exp(alpha) + H)), with
# H_pyr = g(k) (the fit's k form, pyr_h) and H_dual = ell_D g(k) + eta_chl; k = 0, 0.01, ..., 1 (k = 0 takes k = 0.005).
# 1000 draws evenly thinned. Writes draws_<fit>.csv.     Rscript make_draws_share.R f3a_spl
source(file.path(Sys.getenv("HUT_DIR", "analysis/hut_model"), "paths.R"))
suppressMessages(library(tidyverse))
SV <- file.path(HUT, "share_v1")
source(file.path(SV, "pyr_hazard.R"))
fit <- commandArgs(TRUE)[1]
d <- readRDS(file.path(SV_OUT, "fits", paste0(fit, ".rds")))$draws
for (v in names(d)) if (length(dim(d[[v]])) == 1) d[[v]] <- as.vector(d[[v]])
i <- round(seq(1, length(d$alpha), length.out = 1000))
d <- map(d, ~ if (is.null(dim(.x))) .x[i] else .x[i, , drop = FALSE])
ell_D <- if (length(d$ell_D)) d$ell_D else 1
bg <- exp(d$alpha)
draws <- map_dfr(seq(0, 1, by = 0.01), function(k) {
  hp <- pyr_h(d, max(k, 0.005))
  tibble(draw = seq_along(i), k = k, m_pyr = 1 - exp(-bg - hp), m_dual = 1 - exp(-bg - ell_D * hp - d$eta_chl))
}) %>% arrange(draw, k)
write_csv(draws, file.path(SV_OUT, paste0("draws_", fit, ".csv")))
print(draws %>% filter(k %in% c(0, 0.1, 0.5, 0.9, 1)) %>% group_by(k) %>%
        summarise(across(c(m_pyr, m_dual), list(mean = mean, lo = ~ quantile(.x, 0.025), hi = ~ quantile(.x, 0.975))),
                  ratio = mean(m_dual / m_pyr)), width = 200)
