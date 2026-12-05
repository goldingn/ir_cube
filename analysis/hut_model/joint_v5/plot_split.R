# ARCHIVED SNAPSHOT (copied 5 Dec 2026 from the working folder ~/ir_cube_checks/2026-11-30_epi_impact; not rerun since).
# Paths below are the working-folder originals; to rerun, repoint them with analysis/hut_model/paths.R (HUT, HUT_OUT).
# The 24 h / 72 h split in the hut data (2 Dec 2026). Arms that report both time points: 72 h against 24 h mortality by
# net type, with the relation the main fit implies at the typical background (posterior means of alpha, delta0, kappa;
# the pulse H varied from 0 to 6: 24 h mortality 1 - e^-bg (1 - H / (H + kappa) (1 - e^-H)), 72 h 1 - e^-((1 + delta0)
# bg + H)); and the share of 24 h survivors dead by 72 h against the population's pooled bioassay mortality. Then which
# trials report which time points, by trial year. Writes figures/split/*.png.
source("/home/nick/ir_cube_checks/2026-11-30_epi_impact/dual_ai/joint_v5/common.R")
arms <- read_csv(file.path(DATA, "arms.csv"), show_col_types = FALSE)
trials <- read_csv(file.path(DATA, "trials.csv"), show_col_types = FALSE)
bio <- read_csv(file.path(DATA, "bioassays.csv"), show_col_types = FALSE) %>%
  mutate(population = trials$population[match(trial, trials$trial)])
k_pop <- bio %>% group_by(population) %>% summarise(k = sum(D) / sum(N), .groups = "drop")
types <- c(untreated = "Untreated", pyrethroid = "Pyrethroid-only", pbo = "PBO", dual = "Dual-AI")
type_cols <- c(Untreated = grey(0.55), `Pyrethroid-only` = "#56B1F7", PBO = "#8279BE", `Dual-AI` = "#AE017E")
a <- arms %>% mutate(population = trials$population[match(trial, trials$trial)],
                     year = trials$year[match(trial, trials$trial)],
                     net = factor(types[type], levels = types), m24 = d24 / n, m72 = d72 / n,
                     reports = case_when(!is.na(d24) & !is.na(d72) ~ "24 and 72 h", !is.na(d24) ~ "24 h only",
                                         TRUE ~ "72 h only")) %>%
  left_join(k_pop, by = "population")
both <- filter(a, reports == "24 and 72 h")

d <- readRDS(file.path(V5, "fits", "v5_ell_dual0_phi_region.rds"))$draws
bg <- exp(mean(d$alpha)); delta0 <- mean(d$delta0); kappa <- mean(d$kappa)
H <- seq(0, 6, by = 0.01)
implied <- tibble(m24 = 1 - exp(-bg) * (1 - H / (H + kappa) * -expm1(-H)), m72 = 1 - exp(-(1 + delta0) * bg - H))
cat(sprintf("posterior means: background to 24 h %.3f, delta0 %.2f, kappa %.3f\n", bg, delta0, kappa))

theme_fig <- theme_classic(base_size = 9) +
  theme(strip.background = element_blank(), strip.text = element_text(face = "bold", size = 9))
pct <- scales::percent
p1 <- ggplot(both, aes(m24, m72)) +
  geom_abline(slope = 1, intercept = 0, colour = grey(0.8), linetype = "22") +
  geom_line(data = implied, colour = grey(0.2), linewidth = 0.5) +
  geom_point(aes(colour = net, size = n), alpha = 0.7, stroke = 0) +
  facet_wrap(~ net, nrow = 1) + scale_colour_manual(values = type_cols, guide = "none") +
  scale_size_area(max_size = 2.5, guide = "none") +
  scale_x_continuous(labels = pct, limits = c(0, 1), name = "Hut mortality, 24 h") +
  scale_y_continuous(labels = pct, limits = c(0, 1), name = "Hut mortality, 72 h") + coord_equal() + theme_fig
ggsave(file.path(V5, "figures", "split", "m72_vs_m24.png"), p1, width = 8, height = 2.8, dpi = 300, bg = "white")

delayed <- both %>% mutate(late = (d72 - d24) / (n - d24))
implied_late <- implied %>% mutate(late = (m72 - m24) / (1 - m24))
p2 <- ggplot(filter(delayed, !is.na(k)), aes(k, late)) +
  geom_hline(yintercept = 1 - exp(-delta0 * bg), colour = grey(0.5), linetype = "22") +
  geom_point(aes(colour = net, size = n), alpha = 0.7, stroke = 0) +
  facet_wrap(~ net, nrow = 1) + scale_colour_manual(values = type_cols, guide = "none") +
  scale_size_area(max_size = 2.5, guide = "none") +
  scale_x_continuous(labels = pct, name = "Bioassay mortality (pooled)") +
  scale_y_continuous(labels = pct, name = "24 h survivors dead by 72 h") + theme_fig
ggsave(file.path(V5, "figures", "split", "late_vs_k.png"), p2, width = 8, height = 2.6, dpi = 300, bg = "white")
cat("implied share of 24 h survivors dead by 72 h: background only", round(1 - exp(-delta0 * bg), 3),
    "; range over H", round(range(implied_late$late), 3), "\n")
print(delayed %>% group_by(net) %>% summarise(arms = n(), median_late = round(median(late), 3),
                                              pooled_late = round(sum(d72 - d24) / sum(n - d24), 3)))

trial_reports <- a %>% filter(type != "untreated") %>% distinct(trial, year, reports) %>%
  group_by(trial, year) %>% summarise(reports = if (any(reports == "24 and 72 h")) "24 and 72 h" else
                                        paste(sort(unique(reports)), collapse = " + "), .groups = "drop")
p3 <- ggplot(trial_reports, aes(year, fill = reports)) + geom_bar(width = 0.8) +
  scale_fill_manual(values = c(`24 h only` = "#9ECAE1", `72 h only` = "#3182BD", `24 and 72 h` = grey(0.35), `24 h only + 72 h only` = grey(0.7)),
                    name = NULL) +
  scale_y_continuous(expand = c(0, 0), name = "Trials") + xlab("Trial year") + theme_fig +
  theme(legend.position = "bottom")
ggsave(file.path(V5, "figures", "split", "reports_by_year.png"), p3, width = 5, height = 3, dpi = 300, bg = "white")
print(count(trial_reports, reports))
print(a %>% filter(type != "untreated") %>% count(net, reports) %>% pivot_wider(names_from = reports, values_from = n,
                                                                                 values_fill = 0))
