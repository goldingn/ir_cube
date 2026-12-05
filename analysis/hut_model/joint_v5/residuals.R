# ARCHIVED SNAPSHOT (copied 5 Dec 2026 from the working folder ~/ir_cube_checks/2026-11-30_epi_impact; not rerun since).
# Paths below are the working-folder originals; to rerun, repoint them with analysis/hut_model/paths.R (HUT, HUT_OUT).
# Residual checks of the hut arms by net type under a joint_v5 fit (2 Dec 2026): randomised PIT of each arm's
# mortality at its last printed timepoint against posterior predictive draws (predict.R), two ways:
#   new population  each population predicted as a new population at a new site, given its bioassays
#   within trial    the trial's resistance, background and exposure at their fitted values; dual-AI arm effects new
# PIT near 1: the arm killed more mosquitoes than predicted. Writes ppc/pit.csv, figures/pit_hist.png (histograms by
# net type, field-aged arms of all types together) and figures/pit_vs_k.png (within-trial PIT against the
# population's pooled bioassay mortality, by net type; dual-AI products marked). Prints, by panel, the number of arms,
# the mean PIT and the p-value of a Kolmogorov-Smirnov test of uniformity. Argument: fit name in fits/.
source("/home/nick/ir_cube_checks/2026-11-30_epi_impact/dual_ai/joint_v5/predict.R")
name <- c(commandArgs(TRUE), "v5_ell_dual0")[1]
d <- read_fit(name)
stopifnot(ncol(d$k) == sdat$L)   # the fit was made on the data read (predict.R: use_data_of_fit)
set.seed(2026)
X_new <- predict_arms(d)
set.seed(2026)
X_trial <- predict_arms(d, fixed = c("k", "bg", "ex"))
k_bio <- bio %>% group_by(population) %>% summarise(k_bio = sum(D) / sum(N), .groups = "drop")
product_group <- case_when(str_detect(arms$product, "PermaNet Dual") ~ "PermaNet Dual",
                           str_detect(arms$product, "Interceptor G2") ~ "Interceptor G2",
                           TRUE ~ "Other")
res <- bind_rows(
  tibble(check = "New population", arm_id = arms$arm_id, pit = pits(X_new, x_obs)),
  tibble(check = "Within trial", arm_id = arms$arm_id, pit = pits(X_trial, x_obs))) %>%
  left_join(tibble(arm_id = arms$arm_id, population = arms$population, type = arms$type, age = arms$age_years,
                   product = product_group, panel = panel,
                   region = if_else(east_s[sdat$site_t[match(arms$trial, trials$trial)]] == 1, "East", "West and Central")),
            by = "arm_id") %>%
  left_join(k_bio, by = "population") %>%
  mutate(check = factor(check, levels = c("New population", "Within trial")),
         panel = factor(if_else(panel == "PBO", if_else(region == "East", "PBO, East", "PBO, West\nand Central"),
                                as.character(panel)),
                        levels = c("Untreated", "Pyrethroid-only", "PBO, West\nand Central", "PBO, East", "Dual-AI",
                                   "Field-aged")))
dir.create(file.path(V5, "ppc"), showWarnings = FALSE)
write_csv(res, file.path(V5, "ppc", paste0("pit_", name, ".csv")))
print(res %>% group_by(check, panel) %>%
        summarise(n = n(), mean_pit = round(mean(pit), 2), ks_p = signif(ks.test(pit, "punif")$p.value, 2),
                  .groups = "drop"), n = 20)
print(res %>% filter(type %in% c("pbo", "pyrethroid"), check == "Within trial") %>% group_by(type, region) %>%
        summarise(n = n(), mean_pit = round(mean(pit), 2), .groups = "drop"))
print(res %>% filter(type == "dual", check == "Within trial") %>% group_by(product) %>%
        summarise(n = n(), mean_pit = round(mean(pit), 2), .groups = "drop"))

theme_fig <- theme_classic(base_size = 9) +
  theme(strip.background = element_blank(), strip.text = element_text(face = "bold", size = 9))
n_per <- res %>% count(check, panel)
hist_fig <- ggplot(res, aes(pit)) +
  geom_histogram(breaks = seq(0, 1, by = 0.1), fill = grey(0.6), colour = "white", linewidth = 0.3) +
  geom_hline(data = n_per, aes(yintercept = n / 10), linetype = "22", colour = grey(0.3)) +
  facet_grid(check ~ panel, scales = "free_y") +
  scale_x_continuous(breaks = c(0, 0.5, 1), name = "PIT") + ylab("Hut arms") + theme_fig
ggsave(file.path(V5, "figures", paste0("pit_hist_", name, ".png")), hist_fig, width = 8.5, height = 3.6, dpi = 300, bg = "white")
k_fig <- ggplot(filter(res, check == "Within trial", type != "untreated", !is.na(k_bio)),
                aes(k_bio, pit, colour = region, shape = product == "PermaNet Dual")) +
  geom_hline(yintercept = c(0.025, 0.975), linetype = "22", colour = grey(0.7)) +
  geom_hline(yintercept = 0.5, colour = grey(0.7)) +
  geom_point(size = 1.2) + facet_wrap(~ factor(c(pyrethroid = "Pyrethroid-only", pbo = "PBO", dual = "Dual-AI")[type],
                                               levels = c("Pyrethroid-only", "PBO", "Dual-AI"))) +
  scale_colour_manual(values = c(`West and Central` = grey(0.45), East = "#E6550D"), name = NULL) +
  scale_shape_manual(values = c(`FALSE` = 16, `TRUE` = 4), labels = c("Other products", "PermaNet Dual"), name = NULL) +
  scale_x_continuous(labels = scales::percent, name = "Bioassay mortality") + ylab("PIT, within trial") +
  theme_fig + theme(legend.position = "bottom")
ggsave(file.path(V5, "figures", paste0("pit_vs_k_", name, ".png")), k_fig, width = 7.2, height = 3.2, dpi = 300, bg = "white")
