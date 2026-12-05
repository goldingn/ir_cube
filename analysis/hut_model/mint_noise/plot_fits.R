# ARCHIVED SNAPSHOT (copied 5 Dec 2026 from the working folder ~/ir_cube_checks/2026-11-30_epi_impact; not rerun since).
# Paths below are the working-folder originals; to rerun, repoint them with analysis/hut_model/paths.R (HUT, HUT_OUT).
# Draft diagnostics: MINT cases against net use with the quadratic fits, and
# each setting's effectiveness curve as used and denoised.
suppressPackageStartupMessages(library(tidyverse))
source("R/net_effectiveness.R")
source("/home/nick/ir_cube_checks/2026-11-30_epi_impact/mint_noise/denoise.R")
facet_labels <- function(d) d %>% mutate(
  prevalence = factor(paste0(currentPrevalence, " prevalence"),
                      levels = paste0(c(5, 10, 20, 30, 40, 50, 60), "% prevalence")),
  biting = paste0("people ", bitingPeople, ", indoors ", bitingIndoors, "\n",
                  seasonalityOfTransmission))
mortality_cols <- setNames(RColorBrewer::brewer.pal(9, "Blues")[4:9],
                           sprintf("%.0f%%", seq(0, 100, 20)))
mortality <- function(k) factor(sprintf("%.0f%%", 100 * k), levels = names(mortality_cols))
curves <- net_fits %>% select(all_of(keys), susceptibility, curve) %>% unnest(curve)
fits_plot <- ggplot(mapping = aes(colour = mortality(susceptibility))) +
  geom_line(data = facet_labels(curves), aes(netUse, fit), linewidth = 0.4) +
  geom_point(data = facet_labels(net_runs), aes(netUse, meanCases), size = 0.6) +
  geom_point(data = facet_labels(none_runs), aes(0, meanCases), size = 0.6,
             position = position_jitter(width = 0.02, height = 0, seed = 1)) +
  geom_point(data = facet_labels(distinct(denoised, across(all_of(keys)), none_mean)),
             aes(0, none_mean), colour = "black", shape = 4, size = 1.5) +
  geom_vline(xintercept = 0.6, colour = grey(0.7), linewidth = 0.3, linetype = 2) +
  facet_grid(prevalence ~ biting, scales = "free_y") +
  scale_y_log10(name = "Clinical cases per person per year (log scale)") +
  scale_x_continuous(name = "Net use (no-net runs at 0, their mean as a cross)",
                     breaks = c(0, 0.2, 0.6, 1)) +
  scale_colour_manual(values = mortality_cols, name = "Bioassay mortality") +
  theme_minimal(base_size = 9) +
  theme(legend.position = "bottom", strip.text = element_text(size = 7),
        panel.grid.minor = element_blank())
ggsave(file.path(S, "mint_fits.png"), fits_plot, width = 14, height = 13, dpi = 200, bg = "white")

# residuals of log cases against net use, all tables
resid <- net_runs %>% left_join(select(net_fits, all_of(keys), susceptibility, curve), by = c(keys, "susceptibility")) %>%
  rowwise() %>% mutate(fit = curve$fit[which.min(abs(curve$netUse - netUse))]) %>% ungroup() %>%
  mutate(resid = log(meanCases / fit), prevalence = parse_number(currentPrevalence))
resid_plot <- ggplot(resid, aes(factor(netUse), resid)) +
  geom_hline(yintercept = 0, colour = grey(0.5)) +
  geom_boxplot(outlier.size = 0.5) +
  facet_wrap(~ paste0(prevalence, "% prevalence"), nrow = 1) +
  labs(x = "Net use", y = "Residual of log cases") +
  theme_minimal(base_size = 9) + theme(axis.text.x = element_text(angle = 90, size = 6))
ggsave(file.path(S, "mint_residuals.png"), resid_plot, width = 12, height = 3.5, dpi = 200, bg = "white")

# effectiveness per setting: as used (raw) and denoised
e <- mint_settings %>% select(all_of(keys), susceptibility, raw = effectiveness_cases) %>%
  left_join(select(denoised, all_of(keys), susceptibility, denoised = effectiveness_denoised),
            by = c(keys, "susceptibility")) %>%
  pivot_longer(c(raw, denoised), names_to = "version", values_to = "effectiveness") %>%
  mutate(version = factor(version, c("raw", "denoised"), c("As used", "Denoised")))
e_plot <- ggplot(facet_labels(e), aes(susceptibility, effectiveness, colour = version)) +
  geom_hline(yintercept = break_even, colour = grey(0.7), linetype = 2, linewidth = 0.3) +
  geom_hline(yintercept = 1, colour = grey(0.7), linewidth = 0.3) +
  geom_line(linewidth = 0.5) + geom_point(size = 0.8) +
  facet_grid(prevalence ~ biting) +
  scale_colour_manual(values = c("As used" = grey(0.6), "Denoised" = "black"), name = NULL) +
  scale_x_continuous(labels = scales::percent, breaks = c(0, 0.4, 0.8), name = "Bioassay mortality") +
  scale_y_continuous(labels = scales::percent, breaks = c(0, 0.5, 1), name = "LLIN effectiveness (clinical cases)") +
  theme_minimal(base_size = 9) +
  theme(legend.position = "bottom", strip.text = element_text(size = 7), panel.grid.minor = element_blank())
ggsave(file.path(S, "mint_effectiveness_settings.png"), e_plot, width = 14, height = 13, dpi = 200, bg = "white")
