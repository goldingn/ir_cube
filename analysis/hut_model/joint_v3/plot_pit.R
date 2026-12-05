# ARCHIVED SNAPSHOT (copied 5 Dec 2026 from the working folder ~/ir_cube_checks/2026-11-30_epi_impact; not rerun since).
# Paths below are the working-folder originals; to rerun, repoint them with analysis/hut_model/paths.R (HUT, HUT_OUT).
# PIT histograms of the pyrethroid-only hut arms (ppc/pit.csv), one panel per fit, stacked by the trial's
# pooled bioassay mortality; dashed line: the uniform expectation
suppressMessages(library(tidyverse))
V3 <- "/home/nick/ir_cube_checks/2026-11-30_epi_impact/dual_ai/joint_v3"
pit <- read_csv(file.path(V3, "ppc/pit.csv"), show_col_types = FALSE) %>%
  mutate(form = factor(if_else(str_starts(fit, "logistic"), "Logistic", "Log-logistic"), levels = c("Log-logistic", "Logistic")),
         band = factor(case_when(is.na(k_bio) ~ "No bioassay", k_bio < 0.2 ~ "Below 20%", k_bio < 0.9 ~ "20-90%",
                                 TRUE ~ "90% and above"),
                       levels = c("No bioassay", "Below 20%", "20-90%", "90% and above")))
n_per <- pit %>% count(form)
fig <- ggplot(pit, aes(pit, fill = band)) +
  geom_histogram(breaks = seq(0, 1, by = 0.1), colour = "white", linewidth = 0.3) +
  geom_hline(data = n_per, aes(yintercept = n / 10), linetype = "22", colour = grey(0.3)) +
  facet_wrap(~ form) +
  scale_fill_manual(values = c("No bioassay" = grey(0.85), "Below 20%" = "#C6DBEF", "20-90%" = "#6BAED6",
                               "90% and above" = "#08519C"), name = "Bioassay mortality") +
  scale_x_continuous(breaks = c(0, 0.5, 1), name = "PIT") + ylab("Pyrethroid-only arms") +
  theme_classic(base_size = 11) +
  theme(strip.background = element_blank(), strip.text = element_text(face = "bold", size = 11), legend.position = "bottom")
ggsave(file.path(V3, "ppc/pit_free.png"), fig, width = 8, height = 4.2, dpi = 220, bg = "white")
