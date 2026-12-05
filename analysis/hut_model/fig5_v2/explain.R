# Explanatory figure for Fig. 5: how each net type's protection falls with
# resistance and with net age, at PfPR2-10 30%, MINT's 8 strata averaged with
# equal weight, the hut-model draw set f3a_splPDENL_v7 (200 draws; gamman fitted to our hut killing above background).
#   A  effectiveness against bioassay mortality k: the share of clinical cases
#      averted over the 3 years after the campaign, relative to a
#      pyrethroid-only net against susceptible mosquitoes (k = 1): the saved
#      curves' e (pyrethroid-only) and e_d (dual-AI); posterior median and
#      pointwise 95% interval
#   B  the same by year since the campaign, at k = 20%, 50%, 90%: the share of
#      year t's cases averted (per-year emulator, emulator_year.R), relative to
#      a pyrethroid-only net against susceptible mosquitoes in year 1
# Writes explain.png and explain_numbers.csv here.
suppressMessages({
  library(tidyverse)
  library(mgcv)
  library(patchwork)
})
source(file.path(Sys.getenv("HUT_DIR", "analysis/hut_model"), "paths.R"))
source(file.path(HUT, "mint_sim/common.R"))
OUT <- file.path(HUT_OUT, "fig5_v2")
R <- file.path(MINT_OUT, "results")
cv <- readRDS(file.path(R, "malariasimulation_v2/curves_f3a_splPDENL_v7.rds"))
emulator <- readRDS(file.path(R, "malariasimulation_v2/emulator.rds"))
emulator_year <- readRDS(file.path(OUT, "emulator_year.rds"))
prev <- 0.3
k_years <- c(0.2, 0.5, 0.9)
net_labels <- c(pyr = "Pyrethroid-only", dual = "Dual-AI")
net_cols <- c(pyr = "#56B1F7", dual = "#AE017E")
q <- function(x) tibble(median = median(x), lower = quantile(x, 0.025), upper = quantile(x, 0.975))

# A: the saved curves
a_data <- cv$curves %>%
  filter(near(prevalence, prev)) %>%
  select(draw, k, pyr = e, dual = e_d) %>%
  pivot_longer(c(pyr, dual), names_to = "net") %>%
  group_by(net, k) %>% reframe(q(value)) %>%
  mutate(net = factor(net, names(net_labels)))

# B: the per-year emulator at the net draws (clamped to the design as curves_v2.R)
hut <- read_csv(file.path(R, "net_draws_f3a_splPDENL_v7.csv"), show_col_types = FALSE) %>%
  mutate(k = round(k, 2)) %>% filter(k %in% c(k_years, 1))
lg <- emulator[[1]]$log_g_range
long <- map_dfr(names(net_labels), function(tp) {
  tibble(draw = hut$draw, k = hut$k, net = tp, m = hut[[paste0("m0_", tp)]],
         log_g = log(hut[[paste0("gamman_", tp)]]))
}) %>% mutate(m = pmin(pmax(m, 0), m_max), log_g = pmin(pmax(log_g, lg[1]), lg[2]))
levels <- filter(cv$levels, near(prevalence, prev), !is.na(log_eir))
stopifnot(nrow(levels) == nrow(strata))
b_strata <- pmap_dfr(levels, function(stratum, prevalence, log_eir) {
  map_dfr(1:3, function(t) {
    a <- 1 - exp(as.vector(predict(emulator_year[[stratum]][[t]], mutate(long, log_eir = log_eir))))
    mutate(long, stratum = stratum, year = t, a = a)
  })
}) %>% select(stratum, draw, k, net, year, a)
reference <- b_strata %>% filter(net == "pyr", near(k, 1), year == 1) %>% select(stratum, draw, reference = a)
b_draws <- b_strata %>% filter(k %in% k_years) %>%
  left_join(reference, by = c("stratum", "draw")) %>%
  mutate(e = a / reference) %>%
  group_by(draw, k, net, year) %>% summarise(e = mean(e), .groups = "drop")
b_data <- b_draws %>% group_by(net, k, year) %>% reframe(q(e)) %>%
  mutate(net = factor(net, names(net_labels)))

write_csv(bind_rows(mutate(a_data, panel = "A", year = NA), mutate(b_data, panel = "B")),
          file.path(OUT, "explain_numbers.csv"))
cat("\nA at k = 0, 0.2, 0.5, 0.9, 1 (median [95%]):\n")
a_data %>% filter(round(k, 2) %in% c(0, 0.2, 0.5, 0.9, 1)) %>%
  mutate(text = sprintf("%s k %.0f%%: %.0f%% [%.0f, %.0f]", net, 100 * k, 100 * median, 100 * lower, 100 * upper)) %>%
  pull(text) %>% cat(sep = "\n")
cat("\nB (median [95%]):\n")
b_data %>% arrange(k, net, year) %>%
  mutate(text = sprintf("%s k %.0f%% year %d: %.0f%% [%.0f, %.0f]", net, 100 * k, year, 100 * median, 100 * lower, 100 * upper)) %>%
  pull(text) %>% cat(sep = "\n")

base_theme <- theme_minimal(base_size = 9) +
  theme(panel.grid.minor = element_blank(), legend.position = "bottom",
        axis.line = element_line(colour = grey(0.3), linewidth = 0.3))
p_a <- ggplot(a_data, aes(k, colour = net, fill = net)) +
  geom_hline(yintercept = 1, colour = grey(0.8), linewidth = 0.3) +
  geom_ribbon(aes(ymin = lower, ymax = upper), colour = NA, alpha = 0.3) +
  geom_line(aes(y = median), linewidth = 0.6) +
  scale_colour_manual(values = net_cols, labels = net_labels, name = NULL) +
  scale_fill_manual(values = net_cols, labels = net_labels, name = NULL) +
  scale_x_continuous(labels = scales::percent, breaks = seq(0, 1, 0.25)) +
  scale_y_continuous(labels = scales::percent, limits = c(0, NA)) +
  labs(x = "Bioassay mortality", y = "Effectiveness", title = "By resistance") +
  base_theme
p_b <- ggplot(b_data, aes(year, median, colour = net)) +
  geom_hline(yintercept = 1, colour = grey(0.8), linewidth = 0.3) +
  geom_line(position = position_dodge(width = 0.3), linewidth = 0.4) +
  geom_pointrange(aes(ymin = lower, ymax = upper), position = position_dodge(width = 0.3),
                  size = 0.15, linewidth = 0.5) +
  facet_wrap(~ k, nrow = 1, labeller = as_labeller(function(x) sprintf("Mortality %.0f%%", 100 * as.numeric(x)))) +
  scale_colour_manual(values = net_cols, labels = net_labels, name = NULL, guide = "none") +
  scale_x_continuous(breaks = 1:3) +
  scale_y_continuous(labels = scales::percent, limits = c(0, NA)) +
  labs(x = "Year since campaign", y = "Effectiveness", title = "By net age") +
  base_theme
fig <- (p_a | p_b) + plot_layout(widths = c(1, 1.6), guides = "collect") +
  plot_annotation(tag_levels = "A") & theme(legend.position = "bottom")
ggsave(file.path(OUT, "explain.png"), fig, width = 8, height = 3.4, dpi = 300, bg = "white")
cat("wrote", file.path(OUT, "explain.png"), "\n")
