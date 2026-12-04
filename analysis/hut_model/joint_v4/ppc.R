# Posterior predictive check of every hut arm under one or more joint_v4 fits (randomised PIT), 1 Dec 2026.
# Predictions from predict.R: each population (trials sharing a bioassay test) a new population at a new site, given
# its bioassays; background and exposure effects new, shared as the model shares them; dual-AI arms a new arm effect.
# Hut counts are beta-binomial (rho_h) of the arm's size: 24 h survivors where printed, then 72 h survivors of those.
# The PIT is of mortality at the arm's last printed timepoint. Writes ppc/pit.csv (k_bio: the population's pooled
# bioassay mortality). Arguments: fits, each a name in fits/ or label=path to an .rds.
source(file.path(Sys.getenv("HUT_DIR", "analysis/hut_model"), "paths.R"))
source(file.path(HUT, "joint_v4/predict.R"))
fits <- commandArgs(TRUE)
set.seed(2026)
k_bio <- bio %>% group_by(population) %>% summarise(k_bio = sum(D) / sum(N), .groups = "drop")
res <- map_dfr(fits, function(arg) {
  X <- predict_arms(read_fit(arg))
  tibble(fit = fit_label(arg), arm_id = arms$arm_id, trial = arms$trial, population = arms$population,
         type = arms$type, aged = arms$age_years > 0, timepoint = if_else(is.na(arms$d72), 24, 72),
         m_obs = 1 - x_obs / arms$n, pit = pits(X, x_obs))
}) %>% left_join(k_bio, by = "population")
dir.create(file.path(V4, "ppc"), showWarnings = FALSE)
write_csv(res, file.path(V4, "ppc", "pit.csv"))
print(res %>% mutate(panel = .env$panel[match(arm_id, arms$arm_id)]) %>% group_by(fit, panel) %>%
        summarise(n = n(), ks_p = ks.test(pit, "punif")$p.value, mean_pit = mean(pit), .groups = "drop"))
