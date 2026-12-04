# PIT histograms of the hut arms (ppc/pit.csv): one panel per net type (field-aged arms of all types together),
# one row per fit, stacked by the trial's pooled bioassay mortality; dashed line: the uniform expectation.
# PIT is of mortality, so values near 1 mean the arm killed more mosquitoes than predicted.
source(file.path(Sys.getenv("HUT_DIR", "analysis/hut_model"), "paths.R"))
suppressMessages(library(tidyverse))
V4 <- file.path(HUT, "joint_v4")
panels <- c("Untreated", "Pyrethroid-only", "PBO", "Dual-AI", "Field-aged")
pit <- read_csv(file.path(V4, "ppc/pit.csv"), show_col_types = FALSE) %>%
  mutate(panel = factor(if_else(aged, "Field-aged", c(untreated = "Untreated", pyrethroid = "Pyrethroid-only",
                                                       pbo = "PBO", dual = "Dual-AI")[type]), levels = panels),
         band = factor(case_when(is.na(k_bio) ~ "No bioassay", k_bio < 0.2 ~ "Below 20%", k_bio < 0.9 ~ "20-90%",
                                 TRUE ~ "90% and above"),
                       levels = c("No bioassay", "Below 20%", "20-90%", "90% and above")))
n_per <- pit %>% count(fit, panel)
fig <- ggplot(pit, aes(pit, fill = band)) +
  geom_histogram(breaks = seq(0, 1, by = 0.1), colour = "white", linewidth = 0.3) +
  geom_hline(data = n_per, aes(yintercept = n / 10), linetype = "22", colour = grey(0.3)) +
  facet_grid(fit ~ panel, scales = "free_y") +
  scale_fill_manual(values = c("No bioassay" = grey(0.85), "Below 20%" = "#C6DBEF", "20-90%" = "#6BAED6",
                               "90% and above" = "#08519C"), name = "Bioassay mortality") +
  scale_x_continuous(breaks = c(0, 0.5, 1), name = "PIT") + ylab("Hut arms") +
  theme_classic(base_size = 11) +
  theme(strip.background = element_blank(), strip.text = element_text(face = "bold", size = 11),
        legend.position = "bottom")
n_fits <- n_distinct(pit$fit)
ggsave(file.path(V4, "ppc/pit.png"), fig, width = 11, height = 1.2 + 2.6 * n_fits, dpi = 220, bg = "white")
