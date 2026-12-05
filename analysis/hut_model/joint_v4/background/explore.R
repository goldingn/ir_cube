# ARCHIVED SNAPSHOT (copied 5 Dec 2026 from the working folder ~/ir_cube_checks/2026-11-30_epi_impact; not rerun since).
# Paths below are the working-folder originals; to rerun, repoint them with analysis/hut_model/paths.R (HUT, HUT_OUT).
# What tracks control (untreated-arm) mortality in the hut trials? Year, station, region, hut design, holding time.
# Descriptive: binomial GLMMs with a cloglog link (cloglog mortality = log cumulative hazard), one row per arm and
# timepoint, random intercepts for site, trial and arm. Nothing here changes the joint model. (1 Dec 2026)
suppressMessages({library(tidyverse); library(lme4); library(patchwork)})
V4 <- "/home/nick/ir_cube_checks/2026-11-30_epi_impact/dual_ai/joint_v4"
OUT <- file.path(V4, "background")
trials <- read_csv(file.path(V4, "trials.csv"), show_col_types = FALSE)
extra <- read_csv(file.path(V4, "../untreated/data_untreated_arms.csv"), show_col_types = FALSE) %>%
  select(arm_id, hut_design, species)
country_region <- c(Benin = "West", BurkinaFaso = "West", Cotedivoire = "West", Togo = "West", Nigeria = "West",
                    Cameroon = "Central", Tanzania = "East", Uganda = "East", Ethopia = "East")
u <- read_csv(file.path(V4, "arms.csv"), show_col_types = FALSE) %>% filter(type == "untreated") %>%
  left_join(trials, by = "trial") %>% left_join(extra, by = "arm_id") %>%
  mutate(country = str_extract(site, "[^_]+$"), region = country_region[country],
         station = case_when(str_starts(site, "Cove") ~ "Covè (Benin)", region == "West" ~ "Other West Africa",
                             region == "Central" ~ "Central Africa", TRUE ~ "East Africa"),
         hut = case_when(str_detect(hut_design, "West|Cove") ~ "West African",
                         str_detect(hut_design, "East|Ifakara") ~ "East African", TRUE ~ "Other"),
         year_c = (year - 2015) / 10)
stopifnot(!anyNA(u$region))
long <- u %>% pivot_longer(c(d24, d72), names_to = "timepoint", values_to = "dead", names_prefix = "d") %>%
  filter(!is.na(dead)) %>% mutate(t72 = as.integer(timepoint == "72"), mort = dead / n)
fit <- function(f, data = long) glmer(f, data = data, family = binomial(link = "cloglog"),
                                      control = glmerControl(optimizer = "bobyqa"))
coefs <- function(m, name) {
  s <- summary(m)$coefficients
  tibble(model = name, term = rownames(s), est = s[, 1], lo = s[, 1] - 1.96 * s[, 2], hi = s[, 1] + 1.96 * s[, 2])
}
re <- "(1 | site) + (1 | trial) + (1 | arm_id)"
models <- list(
  holding = fit(as.formula(paste("cbind(dead, n - dead) ~ t72 +", re))),
  year_no_site = fit(cbind(dead, n - dead) ~ t72 + year_c + (1 | trial) + (1 | arm_id)),
  year = fit(as.formula(paste("cbind(dead, n - dead) ~ t72 + year_c +", re))),
  year_cove = fit(as.formula(paste("cbind(dead, n - dead) ~ t72 + year_c + I(station == 'Covè (Benin)') +", re))),
  region = fit(as.formula(paste("cbind(dead, n - dead) ~ t72 + year_c + region +", re))),
  hut = fit(as.formula(paste("cbind(dead, n - dead) ~ t72 + year_c + hut +", re))),
  holding_both = fit(cbind(dead, n - dead) ~ t72 + (1 | trial) + (1 | arm_id),
                     data = filter(long, arm_id %in% u$arm_id[!is.na(u$d24) & !is.na(u$d72)])))
res <- imap_dfr(models, coefs) %>% filter(term != "(Intercept)")
sd_site <- map_dfr(models, ~ as.data.frame(VarCorr(.x)) %>% select(grp, sdcor), .id = "model")
aic <- map_dbl(models[c("holding", "year", "year_cove", "region", "hut")], AIC)
write_csv(res, file.path(OUT, "glmm_coefs.csv"))
print(res %>% mutate(across(est:hi, ~ round(.x, 2))), n = 40)
print(sd_site %>% mutate(sdcor = round(sdcor, 2)) %>% pivot_wider(names_from = grp, values_from = sdcor))
print(round(aic - min(aic), 1))
# within-arm 72 h : 24 h cumulative-hazard ratio (a constant hourly hazard gives 3)
both <- u %>% filter(!is.na(d24), !is.na(d72)) %>%
  mutate(ratio = log1p(-d72 / n) / log1p(-d24 / n))
cat("\narms with both timepoints:", nrow(both), " ratio median", round(median(both$ratio[is.finite(both$ratio)]), 2),
    " IQR", round(quantile(both$ratio[is.finite(both$ratio)], c(0.25, 0.75)), 2),
    " pooled", round(log1p(-sum(both$d72) / sum(both$n)) / log1p(-sum(both$d24) / sum(both$n)), 2), "\n")
# untreated-arm PITs (test fit) by the timepoint they were scored at
pit <- read_csv(file.path(V4, "ppc/pit.csv"), show_col_types = FALSE) %>% filter(type == "untreated") %>%
  left_join(select(u, arm_id, station), by = "arm_id")
print(pit %>% group_by(timepoint) %>% summarise(n = n(), mean_pit = mean(pit), ks_p = ks.test(pit, "punif")$p.value))
print(pit %>% group_by(station) %>% summarise(n = n(), mean_pit = mean(pit)))
# figure: control mortality by year and timepoint; 72 h against 24 h
cols <- c("Covè (Benin)" = "#08519C", "Other West Africa" = "#6BAED6", "Central Africa" = "#E6550D",
          "East Africa" = grey(0.45))
p1 <- ggplot(long, aes(year, mort, colour = station, size = n)) +
  geom_point(alpha = 0.8) +
  facet_wrap(~ paste(timepoint, "h")) +
  scale_y_sqrt(labels = scales::percent, breaks = c(0, 0.01, 0.05, 0.1, 0.2, 0.4, 0.6)) +
  scale_size_area(max_size = 4, guide = "none") +
  scale_colour_manual(values = cols, name = NULL) +
  labs(x = "Year", y = "Control mortality") +
  theme_classic(base_size = 11) +
  theme(strip.background = element_blank(), strip.text = element_text(face = "bold", size = 11))
p2 <- ggplot(both, aes(d24 / n, d72 / n, colour = station)) +
  geom_abline(linetype = "22", colour = grey(0.5)) +
  geom_function(fun = function(m) 1 - (1 - m)^3, colour = grey(0.2)) +
  geom_point(aes(size = n), alpha = 0.8) +
  scale_x_sqrt(labels = scales::percent, breaks = c(0, 0.01, 0.05, 0.1, 0.2)) +
  scale_y_sqrt(labels = scales::percent, breaks = c(0, 0.01, 0.05, 0.1, 0.2, 0.4)) +
  scale_size_area(max_size = 4, guide = "none") +
  scale_colour_manual(values = cols, guide = "none") +
  labs(x = "Control mortality, 24 h", y = "Control mortality, 72 h") +
  theme_classic(base_size = 11)
ggsave(file.path(OUT, "control_mortality.png"), p1 + p2 + plot_layout(widths = c(2, 1), guides = "collect") &
         theme(legend.position = "bottom"), width = 11, height = 4.3, dpi = 220, bg = "white")
