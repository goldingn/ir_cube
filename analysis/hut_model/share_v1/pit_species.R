# share_v1: new-trial PIT residuals (pit_hist.R), all quantities, by the mosquito species of the hut counts
# (bioassay_audit/trial_species.csv: dominant_species per trial; in the two mixed trials, Nash 10 and 11, each arm counts
# one species, taken from species_counted), within each arm group. Tests (resid_tests.R) per group and species: tint
# orange p < 0.05, red below the min-p threshold (familywise 0.05 over the figure). Red circles: outside the central 95%.
#   Rscript pit_species.R <fit>      writes figures/pit_species_<fit>.png, results/arm_species.csv
suppressMessages({library(tidyverse)})
source(file.path(Sys.getenv("HUT_DIR", "analysis/hut_model"), "paths.R"))
D <- HUT; SV <- file.path(D, "share_v1")
source(file.path(SV, "resid_tests.R"))
fit <- commandArgs(TRUE)[1]
source(file.path(HUT, "share_v1/fit_data.R")); fd <- fit_data(fit)
arms <- read_csv(file.path(fd$dir, "arms.csv"), show_col_types = FALSE)
sp <- read_csv(fd$species, show_col_types = FALSE)
lab <- c(gambiae_complex = "An. gambiae complex", funestus_group = "An. funestus group", unknown = "Not reported")
# arm-level species in the mixed trials: "An. gambiae (arms P12, U8: ...) and An. funestus (arms P13, U9: ...)"
mixed <- sp %>% filter(dominant_species == "mixed") %>%
  mutate(parts = str_match_all(species_counted, "An\\. (gambiae|funestus) \\(arms ([A-Z0-9, ]+?)[:)]")) %>%
  select(trial, parts) %>% mutate(parts = map(parts, \(m) tibble(sp = m[, 2], arm_id = str_split(m[, 3], ",\\s*")))) %>%
  unnest(parts) %>% unnest(arm_id) %>% mutate(species = if_else(sp == "gambiae", "gambiae_complex", "funestus_group"))
stopifnot(nrow(mixed) == 8, all(mixed$arm_id %in% arms$arm_id))
arm_sp <- arms %>% select(arm_id, trial) %>% left_join(sp %>% select(trial, dominant_species), by = "trial") %>%
  mutate(species = coalesce(mixed$species[match(arm_id, mixed$arm_id)], dominant_species))
stopifnot(!anyNA(arm_sp$species), !any(arm_sp$species == "mixed"))
write_csv(arm_sp %>% select(arm_id, trial, species), file.path(SV_OUT, "results", paste0("arm_species", if (fd$v7) "_v7" else "", ".csv")))
grps <- c("Untreated", "Pyrethroid-only", "PBO", "Dual-AI")
x <- read_csv(file.path(SV_OUT, "results", paste0("pit_", fit, ".csv")), show_col_types = FALSE) %>% filter(level == "New trial") %>%
  mutate(species = factor(lab[arm_sp$species[match(arm, arm_sp$arm_id)]], lab), type = factor(type, grps),
         z = qnorm(pmin(pmax(pit, 0.0005), 0.9995)), out = pit < 0.025 | pit > 0.975, r = row_number())
tests <- x %>% group_by(type, species) %>% summarise(idx = list(r), .groups = "drop") %>% test_groups(x$pit)
thr <- attr(tests, "threshold")
s <- x %>% group_by(type, species) %>% summarise(m = mean(z), se = sd(z) / sqrt(n()), .groups = "drop")
jit <- position_jitter(width = 0.15, height = 0, seed = 1)
p <- ggplot(x, aes(species, z)) +
  geom_tile(data = filter(tests, fail != "Passes") %>% mutate(tint = I(fail_fill[as.character(fail)])), aes(species, 0, fill = tint),
            width = 0.9, height = 6.8, alpha = 0.6, inherit.aes = FALSE) +
  geom_text(data = tests, aes(species, 3.25, label = sprintf("%d\n%s", n, fmt_p(p))), size = 2.2, lineheight = 0.85, inherit.aes = FALSE) +
  geom_hline(yintercept = 0, colour = grey(0.5)) + geom_hline(yintercept = c(-1.96, 1.96), colour = grey(0.75), linetype = "22") +
  geom_point(aes(colour = quantity), position = jit, size = 0.8, alpha = 0.7) +
  geom_point(aes(alpha = out), position = jit, shape = 21, size = 2.6, colour = "red", fill = NA, stroke = 0.5) +
  geom_pointrange(data = s, aes(species, m, ymin = m - 1.96 * se, ymax = m + 1.96 * se), colour = "black", size = 0.2,
                  linewidth = 0.4, inherit.aes = FALSE) +
  facet_wrap(~ type, nrow = 1) + scale_alpha_manual(values = c(`FALSE` = 0, `TRUE` = 1), guide = "none") +
  scale_colour_manual(values = c(`72 h deaths` = "#41AB5D", `24 h deaths given 72 h` = "#E6550D", `24 h deaths (24 h-only arms)` = "#3182BD"), name = NULL) +
  coord_cartesian(ylim = c(-3.4, 3.4)) + labs(x = NULL, y = "PIT residual (z), new trial", title = "Residuals by mosquito species",
    caption = sprintf("Above each column: residuals, KS p. Tint: orange p < 0.05, red p < %s (min-p, familywise 0.05 over %d tests). Red circles: outside the central 95%%.",
                      fmt_p(thr), nrow(tests))) +
  theme_classic(base_size = 9) + theme(strip.background = element_blank(), strip.text = element_text(face = "bold"),
                                       axis.text.x = element_text(angle = 30, hjust = 1), legend.position = "bottom",
                                       plot.title = element_text(face = "bold"))
ggsave(file.path(SV_OUT, "figures", paste0("pit_species_", fit, ".png")), p, width = 9, height = 4.8, dpi = 220, bg = "white")
cnt <- arms %>% left_join(arm_sp %>% select(arm_id, species), by = "arm_id") %>% group_by(species) %>%
  summarise(trials = n_distinct(trial), arms = n(), mosquitoes = sum(n), .groups = "drop")
print(cnt); print(tests %>% select(type, species, n, p, fail) %>% mutate(p = signif(p, 2)), n = 20)
print(s %>% mutate(across(c(m, se), ~ round(., 2))), n = 20); cat("threshold", signif(thr, 3), "\n")
