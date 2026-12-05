# ARCHIVED SNAPSHOT (copied 5 Dec 2026 from the working folder ~/ir_cube_checks/2026-11-30_epi_impact; not rerun since).
# Paths below are the working-folder originals; to rerun, repoint them with analysis/hut_model/paths.R (HUT, HUT_OUT).
# Raw 24 h against 72 h hut mortality per arm (data_v6, arms with both counts), by net type, field-aged vs new.
suppressMessages(library(tidyverse))
D <- "/home/nick/ir_cube_checks/2026-11-30_epi_impact/dual_ai"
arms <- read_csv(file.path(D, "joint_v4/data_v6/arms.csv"), show_col_types = FALSE)
x <- arms %>% filter(!is.na(d24), !is.na(d72)) %>%
  mutate(m24 = d24 / n, m72 = d72 / n, age = if_else(age_years > 0, "Field-aged or washed", "New"),
         type = factor(c(untreated = "Untreated", pyrethroid = "Pyrethroid-only", pbo = "PBO", dual = "Dual-AI")[type],
                       levels = c("Untreated", "Pyrethroid-only", "PBO", "Dual-AI")))
print(count(x, type, age))
fits <- bind_rows(x %>% group_by(type) %>% summarise(f = sum(d24) / sum(d72)) %>% mutate(line = "Pooled deaths"),
                  x %>% filter(d72 > 0) %>% group_by(type) %>% summarise(f = median(d24 / d72)) %>% mutate(line = "Median arm"))
print(fits)
cols <- c(Untreated = "grey40", `Pyrethroid-only` = "#3182BD", PBO = "#31A354", `Dual-AI` = "#AE017E")
p <- ggplot(x, aes(m72, m24, colour = type)) +
  geom_abline(slope = 1, intercept = 0, colour = grey(0.8)) +
  geom_abline(data = fits, aes(slope = f, intercept = 0, colour = type, linetype = line)) +
  geom_point(aes(size = n, shape = age), alpha = 0.7) +
  facet_wrap(~ type, nrow = 1) + scale_colour_manual(values = cols, guide = "none") +
  scale_shape_manual(values = c(1, 16), name = NULL) + scale_linetype_manual(values = c("Pooled deaths" = "22", "Median arm" = "solid"), name = NULL) + scale_size_area(max_size = 3, name = "Mosquitoes") +
  scale_x_continuous(labels = scales::percent, limits = c(0, 1), name = "72 h mortality") +
  scale_y_continuous(labels = scales::percent, limits = c(0, 1), name = "24 h mortality") + coord_equal() +
  theme_classic(base_size = 9) + theme(strip.background = element_blank(), strip.text = element_text(face = "bold"),
                                       legend.position = "bottom")
ggsave(file.path(D, "late_deaths/figures/m24_vs_m72.png"), p, width = 9, height = 3.3, dpi = 200)
