# Which part of the model makes the out-of-sample PITs lump? (1 Dec 2026)
# As ppc.R (predict.R: each population a new population at a new site, given its bioassays), but recomputing every arm's PIT
# with one component at a time set to its fitted value for that trial, on the same posterior draws:
#   resistance   the latent bioassay mortality k of the arm's (population, pyrethroid) pair
#   background   the trial's background hazard (site and trial effects)
#   exposure     the trial's exposure (site and trial effects; the arm effect still new)
#   exposure+arm also the arm's own effect
#   trial        resistance, background and exposure (everything about the trial; the arm effect new): tests the arm
#                against its own trial, e.g. a field-aged net against the decay the model expects
#   all          all of these (in-sample)
# Writes ppc/pit_decomp.csv and ppc/pit_decomp.png; prints mean PIT and KS p by panel and component, and the fitted
# effects of the trials holding field-aged arms. Argument: fit name in fits/ (default the free model).
source(file.path(Sys.getenv("HUT_DIR", "analysis/hut_model"), "paths.R"))
source(file.path(HUT, "joint_v4/predict.R"))
name <- c(commandArgs(TRUE), "pbo_free_dual_free_psi0_free")[1]
d <- read_fit(name)
settings <- c("none", "resistance", "background", "exposure", "exposure+arm", "trial", "all")
fixes <- list(none = character(0), resistance = "k", background = "bg", exposure = "ex", `exposure+arm` = c("ex", "xi"),
              trial = c("k", "bg", "ex"), all = c("k", "bg", "ex", "xi"))
# same seed for every setting: the same posterior draws and the same new draws, only the fixed components differ
res <- map_dfr(settings, function(set) {
  set.seed(2026)
  X <- predict_arms(d, fixed = fixes[[set]])
  tibble(setting = set, arm_id = arms$arm_id, trial = arms$trial, type = arms$type, aged = arms$age_years > 0,
         pit = pits(X, x_obs))
}) %>% mutate(panel = factor(if_else(aged, "Field-aged", c(untreated = "Untreated", pyrethroid = "Pyrethroid-only",
                                                           pbo = "PBO", dual = "Dual-AI")[type]),
                             levels = c("Untreated", "Pyrethroid-only", "PBO", "Dual-AI", "Field-aged")),
              setting = factor(setting, levels = settings))
write_csv(res, file.path(V4, "ppc", "pit_decomp.csv"))
options(width = 200)
print(res %>% group_by(panel, setting) %>%
        summarise(mean = round(mean(pit), 2), ks_p = signif(suppressWarnings(ks.test(pit, "punif"))$p.value, 2),
                  .groups = "drop") %>%
        pivot_wider(names_from = setting, values_from = c(mean, ks_p)))
# trials holding field-aged arms: PIT of their arms, fitted effects as population z-scores, resistance
aged_trials <- unique(arms$trial[arms$age_years > 0])
k_bio <- bio %>% group_by(population) %>% summarise(bioassay = round(sum(D) / sum(N), 2), .groups = "drop") %>%
  right_join(distinct(trials, trial, population), by = "population") %>% select(trial, bioassay)
p <- d
eff <- map_dfr(aged_trials, function(tr) {
  j <- match(tr, trials$trial); s <- sdat$site_t[j]
  lat <- unique(sdat$lat_a[arms$trial == tr & sdat$lat_a > 0])
  tibble(trial = tr, site = trials$site[j], year = trials$year[j],
         exposure_z = round(mean((p$sigma_x * p$z_rx[, s] + p$sigma_epsx * p$z_epsx[, j]) /
                                   sqrt(p$sigma_x^2 + p$sigma_epsx^2)), 2),
         background_z = round(mean((p$sigma_0 * p$z_r0[, s] + p$sigma_eps0 * p$z_eps0[, j]) /
                                     sqrt(p$sigma_0^2 + p$sigma_eps0^2)), 2),
         k_fitted = round(mean(p$k[, lat]), 2))
})
print(res %>% filter(setting %in% c("none", "trial"), trial %in% aged_trials) %>% group_by(trial, setting) %>%
        summarise(arms = n(), n_aged = sum(aged), pit_unused = round(mean(pit[!aged]), 2), pit_aged = round(mean(pit[aged]), 2),
                  .groups = "drop") %>%
        pivot_wider(names_from = setting, values_from = c(pit_unused, pit_aged)) %>%
        left_join(eff, by = "trial") %>% left_join(k_bio, by = "trial"))
n_per <- res %>% count(setting, panel)
fig <- ggplot(res, aes(pit)) +
  geom_histogram(breaks = seq(0, 1, by = 0.1), fill = "#6BAED6", colour = "white", linewidth = 0.3) +
  geom_hline(data = n_per, aes(yintercept = n / 10), linetype = "22", colour = grey(0.3)) +
  facet_grid(setting ~ panel, scales = "free_y") +
  scale_x_continuous(breaks = c(0, 0.5, 1), name = "PIT") + ylab("Hut arms") +
  theme_classic(base_size = 10.5) +
  theme(strip.background = element_blank(), strip.text = element_text(face = "bold", size = 10))
ggsave(file.path(V4, "ppc", "pit_decomp.png"), fig, width = 10.5, height = 9, dpi = 200, bg = "white")
