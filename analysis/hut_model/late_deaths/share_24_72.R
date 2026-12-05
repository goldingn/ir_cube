# ARCHIVED SNAPSHOT (copied 5 Dec 2026 from the working folder ~/ir_cube_checks/2026-11-30_epi_impact; not rerun since).
# Paths below are the working-folder originals; to rerun, repoint them with analysis/hut_model/paths.R (HUT, HUT_OUT).
# Data look at the 24 h vs 72 h split (2 Dec 2026, data_v6). Per hut arm with both time points: Abbott-corrected
# mortality at 24 h and 72 h against the trial's untreated arms, and the insecticide-killed share dead by 24 h,
# f = c24 / c72. Plotted against the corrected 72 h mortality (the model's 1 - exp(-H)) and against the population's
# pooled bioassay mortality, by net type. Lines: the v5 model's share H / (H + kappa) (kappa from the data_v6 main
# fit) and a constant share per net type (pooled ratio). Writes figures/share_24_72*.png and share_24_72.csv.
suppressMessages({library(tidyverse); library(patchwork)})
D <- "/home/nick/ir_cube_checks/2026-11-30_epi_impact/dual_ai"
DATA <- file.path(D, "joint_v4/data_v6"); OUT <- file.path(D, "late_deaths")
arms <- read_csv(file.path(DATA, "arms.csv"), show_col_types = FALSE)
trials <- read_csv(file.path(DATA, "trials.csv"), show_col_types = FALSE)
bio <- read_csv(file.path(DATA, "bioassays.csv"), show_col_types = FALSE)
untr <- arms %>% filter(type == "untreated", !is.na(d24), !is.na(d72)) %>% group_by(trial) %>%
  summarise(b24 = sum(d24) / sum(n), b72 = sum(d72) / sum(n), nu = sum(n), .groups = "drop")
k_pop <- bio %>% group_by(population = trial) %>% summarise(k = sum(D) / sum(N), .groups = "drop")
x <- arms %>% filter(type != "untreated", !is.na(d24), !is.na(d72)) %>% inner_join(untr, by = "trial") %>%
  left_join(trials %>% select(trial, population), by = "trial") %>% left_join(k_pop, by = "population") %>%
  mutate(c24 = pmax((d24 / n - b24) / (1 - b24), 0), c72 = pmax((d72 / n - b72) / (1 - b72), 0),
         f = c24 / c72, age = if_else(age_years > 0, "Field-aged or washed", "New"),
         type = factor(c(pyrethroid = "Pyrethroid-only", pbo = "PBO", dual = "Dual-AI")[type],
                       levels = c("Pyrethroid-only", "PBO", "Dual-AI")))
write_csv(x, file.path(OUT, "share_24_72.csv"))
kappa <- median(readRDS(file.path(D, "joint_v5/fits/v5_ell_dual0_phi_region_d6.rds"))$draws$kappa)
cat("arms with both time points (non-untreated, trial has untreated with both):", nrow(x), "; kappa", round(kappa, 3), "\n")
xs <- filter(x, c72 >= 0.1)
pooled <- xs %>% group_by(type, age) %>% summarise(n_arms = n(), f_pooled = sum(c24 * n) / sum(c72 * n),
                                                  f_median = median(f), f_q10 = quantile(f, 0.1), f_q90 = quantile(f, 0.9),
                                                  .groups = "drop")
print(pooled)
print(xs %>% mutate(kbin = cut(k, c(0, 0.3, 0.6, 0.9, 1.01))) %>% group_by(type, kbin) %>%
        summarise(n = n(), f_median = round(median(f), 2), .groups = "drop") %>% pivot_wider(names_from = type, values_from = c(n, f_median)))
model_curve <- tibble(c72 = seq(0.1, 0.995, length.out = 200)) %>% mutate(f = -log(1 - c72) / (-log(1 - c72) + kappa))
cols <- c(`Pyrethroid-only` = "#3182BD", PBO = "#31A354", `Dual-AI` = "#AE017E")
th <- theme_classic(base_size = 9) + theme(strip.background = element_blank(), strip.text = element_text(face = "bold"))
p1 <- ggplot(xs, aes(c72, f, colour = type)) + geom_hline(yintercept = 1, colour = grey(0.8)) +
  geom_point(aes(size = n, shape = age), alpha = 0.7) +
  geom_line(data = model_curve, colour = "black", linewidth = 0.6) +
  geom_hline(data = filter(pooled, age == "New"), aes(yintercept = f_pooled, colour = type), linetype = "22") +
  facet_wrap(~ type) + scale_colour_manual(values = cols, guide = "none") + scale_shape_manual(values = c(1, 16), name = NULL) +
  scale_size_area(max_size = 3, name = "Mosquitoes") + coord_cartesian(ylim = c(0, 1.25)) +
  scale_x_continuous(labels = scales::percent, name = "Corrected 72 h mortality") +
  ylab("Share of 72 h kills dead by 24 h") + th
p2 <- ggplot(filter(xs, !is.na(k)), aes(k, f, colour = type)) + geom_hline(yintercept = 1, colour = grey(0.8)) +
  geom_point(aes(size = n, shape = age), alpha = 0.7) + facet_wrap(~ type) +
  scale_colour_manual(values = cols, guide = "none") + scale_shape_manual(values = c(1, 16), name = NULL) +
  scale_size_area(max_size = 3, name = "Mosquitoes") + coord_cartesian(ylim = c(0, 1.25)) +
  scale_x_continuous(labels = scales::percent, name = "Bioassay mortality (pooled, population)") +
  ylab("Share of 72 h kills dead by 24 h") + th
ggsave(file.path(OUT, "share_24_72.png"), p1 / p2 + plot_layout(guides = "collect"), width = 8, height = 6, dpi = 200, bg = "white")
