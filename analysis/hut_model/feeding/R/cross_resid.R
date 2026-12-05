# Misfit diagnosis, step 3 (separate the axes): mean residual z of unused-net arms by every candidate variable and by
# pairs of the candidates that pick out the misfitting arms, for mortality (72 h deaths, or 24 h deaths of 24 h-only arms)
# and blood feeding, at the fitted-trial and new-trial levels, for each fit given.
# Variables: net type, region (East: Ethiopia, Kenya, Tanzania, Uganda), hut design, era (trial before 2015), dominant
# species (bioassay_audit/trial_species.csv), pyrethroid, time points reported, data source (Nash et al. database or later).
#   Rscript analysis/hut_model/feeding/R/cross_resid.R <fit> [<fit> ...]   writes FEED_OUT/results/cross_resid.csv
suppressMessages({library(tidyverse)})
source(file.path(Sys.getenv("HUT_DIR", "analysis/hut_model"), "paths.R"))
source(file.path(HUT, "share_v1", "fit_data.R"))
fits <- commandArgs(TRUE)
z <- function(p) qnorm(pmin(pmax(p, 0.0005), 0.9995))
region <- function(site) if_else(str_detect(site, "_(Tanzania|Uganda|Ethopia|Ethiopia|Kenya)$"), "East", "West and Central")
types <- c("Untreated", "Pyrethroid-only", "PBO", "Dual-AI")

resid <- function(fit) {
  fd <- fit_data(fit)
  arms <- read_csv(file.path(fd$dir, "arms.csv"), show_col_types = FALSE)
  trials <- read_csv(file.path(fd$dir, "trials.csv"), show_col_types = FALSE)
  sp <- read_csv(fd$species, show_col_types = FALSE) %>% select(trial, dominant_species)
  tr <- trials %>% left_join(fd$hut, by = "trial") %>% left_join(sp, by = "trial") %>%
    transmute(trial, region = region(site), hut = coalesce(hut_design, "Not known"), era = if_else(year < 2015, "Before 2015", "2015 on"),
              species = coalesce(dominant_species, "Not known"), source = if_else(str_detect(trial, "^Nash"), "Nash et al.", "Later"))
  rep <- arms %>% transmute(arm = arm_id, trial, pyrethroid = coalesce(pyrethroid, "none"), age_years,
                            reported = case_when(!is.na(d24) & !is.na(d72) ~ "24 and 72 h", !is.na(d72) ~ "72 h only", TRUE ~ "24 h only"))
  mo <- read_csv(file.path(SV_OUT, "results", paste0("pit_", fit, ".csv")), show_col_types = FALSE) %>%
    filter(quantity %in% c("72 h deaths", "24 h deaths (24 h-only arms)")) %>%
    transmute(outcome = "Mortality", level, arm, type, z = z(pit))
  fe_file <- file.path(FEED_OUT, "results", paste0("pit_beh_", fit, ".csv"))   # absent for mortality-only fits
  fe <- if (!file.exists(fe_file)) NULL else read_csv(fe_file, show_col_types = FALSE) %>%
    filter(quantity == "Blood-fed") %>% pivot_longer(c(pit_fit, pit_new), names_to = "level", values_to = "pit") %>%
    transmute(outcome = "Blood-fed", level = if_else(level == "pit_fit", "Fitted trial", "New trial"), arm = arm_id, type, z = z(pit))
  bind_rows(mo, fe) %>% left_join(rep, by = "arm") %>% filter(age_years == 0) %>% left_join(tr, by = "trial") %>%
    mutate(fit = fit, type = factor(type, types))
}
x <- map_dfr(fits, resid)
vars <- c("region", "hut", "era", "species", "pyrethroid", "reported", "source")
one <- map_dfr(vars, function(v) x %>% group_by(fit, outcome, level, type, var = v, value = .data[[v]]) %>%
  summarise(n = n(), mean_z = mean(z), se = sd(z) / sqrt(n()), .groups = "drop"))
pairs <- combn(vars, 2, simplify = FALSE)
two <- map_dfr(pairs, function(p) x %>% group_by(fit, outcome, level, type, var = paste(p, collapse = " x "),
                                                 value = paste(.data[[p[1]]], .data[[p[2]]], sep = " | ")) %>%
  summarise(n = n(), mean_z = mean(z), se = sd(z) / sqrt(n()), .groups = "drop"))
out <- bind_rows(one, two)
write_csv(out, file.path(FEED_OUT, "results", "cross_resid.csv"))
options(width = 220, pillar.print_max = 400)
show <- function(o, ty, lev, vv) {
  d <- out %>% filter(outcome == o, type == ty, level == lev, var %in% vv, n >= 3) %>% mutate(cell = sprintf("%.2f (%.2f) n%d", mean_z, se, n)) %>%
    select(var, value, fit, cell) %>% pivot_wider(names_from = fit, values_from = cell)
  cat("\n==", o, "|", ty, "|", lev, "\n"); print(as.data.frame(d), right = FALSE)
}
for (lev in c("New trial", "Fitted trial")) {
  show("Mortality", "Pyrethroid-only", lev, c(vars, "pyrethroid x region", "pyrethroid x era", "pyrethroid x reported", "region x hut", "region x era", "era x reported", "region x species"))
  show("Mortality", "Untreated", lev, c("region", "hut", "era", "species", "region x hut", "region x era"))
  show("Mortality", "Dual-AI", lev, c("region", "hut", "era", "region x hut"))
  show("Blood-fed", "Pyrethroid-only", lev, c("region", "hut", "era", "pyrethroid", "pyrethroid x region", "region x hut"))
  show("Blood-fed", "PBO", lev, c("region", "hut", "era", "region x hut"))
}

# figure: new-trial mortality residuals of unused nets by hut design and era, for each net type, for each fit
suppressMessages(library(ggplot2))
d <- x %>% filter(outcome == "Mortality", level == "New trial", hut != "Not known") %>%
  mutate(hut = factor(hut, c("West African", "East African", "Ifakara")), era = factor(era, c("Before 2015", "2015 on")))
s <- d %>% group_by(fit, type, hut, era) %>% summarise(n = n(), m = mean(z), se = sd(z) / sqrt(n()), .groups = "drop")
pd <- position_dodge(width = 0.6)
g <- ggplot(d, aes(hut, z, colour = era)) + geom_hline(yintercept = 0, colour = grey(0.6), linewidth = 0.3) +
  geom_point(position = position_jitterdodge(jitter.width = 0.15, dodge.width = 0.6, seed = 1), size = 0.7, alpha = 0.35) +
  geom_pointrange(data = s, aes(y = m, ymin = m - 1.96 * se, ymax = m + 1.96 * se), position = pd, size = 0.3, linewidth = 0.6) +
  geom_text(data = s, aes(y = -3.3, label = n), position = pd, size = 2.3, show.legend = FALSE) +
  facet_grid(fit ~ type) + scale_colour_manual(values = c(`Before 2015` = "#C0703A", `2015 on` = "#5B8DB8"), name = NULL) +
  coord_cartesian(ylim = c(-3.4, 3.4)) + labs(x = NULL, y = "New-trial mortality residual z (below 0: observed below predicted)") +
  theme_minimal(base_size = 9) + theme(legend.position = "top", panel.grid.minor = element_blank(), axis.text.x = element_text(angle = 20, hjust = 1))
ggsave(file.path(FEED_OUT, "figures", "resid_hut_era.png"), g, width = 9, height = 2.6 * length(fits) + 0.8, dpi = 200, bg = "white")
