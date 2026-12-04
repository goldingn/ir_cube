# Figure: each located hut population's posterior bioassay mortality, without and with nearby bioassays (2 Dec 2026).
# Quantity: k_p = 1 - logit^-1(mu_bar + mean_i m_i + beta (y_p - 2015)/10 + c_p), the population's bioassay mortality
# averaged over the four pyrethroids on the logit scale (mu_bar alone is not identified apart from the m_i), from the free-scenario fits without PBO arms (fit.R, 1000 warmup + 2000 draws x 4):
# median and 95% interval. Points: the trial's own bioassays, pooled over pyrethroids (raw mortality). Rows grouped
# into East and West/Central African sites. Writes figures/site_mortality.png and ml/site_mortality.csv.
# Arguments: the option settings to show, as nearby_km:nearby_window:loc_slope (e.g. 100:1:0 200:0:1).
source(file.path(Sys.getenv("HUT_DIR", "analysis/hut_model"), "paths.R"))
source(file.path(HUT, "joint_v4_nearby/common.R"))
args <- commandArgs(TRUE)
settings <- map(args, ~ { v <- as.numeric(str_split(.x, ":")[[1]])
  modifyList(default_opts, list(drop_pbo = 1, nearby_km = v[1], nearby_window = v[2], loc_slope = v[3])) })
base <- modifyList(default_opts, list(drop_pbo = 1))
pops <- populations()
sites <- read_csv(file.path(NB, "sites.csv"), show_col_types = FALSE) %>% filter(!is.na(latitude))
trials <- read_csv(file.path(DATA, "trials.csv"), show_col_types = FALSE)
bio <- read_csv(file.path(DATA, "bioassays.csv"), show_col_types = FALSE) %>%
  mutate(population = trials$population[match(trial, trials$trial)])
own <- bio %>% group_by(population) %>% summarise(own = sum(D) / sum(N), .groups = "drop")
summ_fit <- function(opts) {
  d <- readRDS(file.path(NB, "fits", paste0(run_name("free", "free", "free", opts), ".rds")))$draws
  eta <- as.vector(d$mu_bar) + rowMeans(d$m) + outer(as.vector(d$beta_year), (pops$year - 2015) / 10) +
    sweep(d$z_c, 1, as.vector(d$sigma_c), "*")
  k <- 1 - plogis(eta)
  tibble(population = pops$population, med = apply(k, 2, median), lo = apply(k, 2, quantile, 0.025),
         hi = apply(k, 2, quantile, 0.975), option = option_label(opts))
}
res <- map_dfr(c(list(base), settings), summ_fit) %>%
  left_join(pops, by = "population") %>% inner_join(sites %>% select(site, region, label), by = "site") %>%
  left_join(own, by = "population") %>%
  mutate(row = paste(label, round(year)), width = hi - lo)
write_csv(res, file.path(NB, "ml", "site_mortality.csv"))
# rows: region, then site, then year; repeated populations of one site and year get a suffix
res <- res %>% group_by(option, row) %>% mutate(row = if (n() > 1) paste0(row, " (", row_number(), ")") else row) %>%
  ungroup()
ord <- res %>% filter(option == option_label(base)) %>% arrange(region, label, year, row) %>% pull(row)
res$row <- factor(res$row, levels = rev(ord))
res$region <- factor(res$region, levels = c("East Africa", "West and Central Africa"))
panels <- map_dfr(settings, function(o) res %>% filter(option %in% c(option_label(base), option_label(o))) %>%
                    mutate(panel = option_label(o),
                           with = if_else(option == option_label(base), "Without nearby data", "With nearby data")))
panels$panel <- factor(panels$panel, levels = map_chr(settings, option_label))
panels$with <- factor(panels$with, levels = c("Without nearby data", "With nearby data"))
pd <- position_dodge(width = 0.65)
fig <- ggplot(panels, aes(med, row, colour = with)) +
  geom_errorbar(aes(xmin = lo, xmax = hi), orientation = "y", width = 0, linewidth = 0.55, position = pd) +
  geom_point(size = 1.3, position = pd) +
  geom_point(data = distinct(panels, panel, region, row, own) %>% filter(!is.na(own)), aes(own, row),
             inherit.aes = FALSE, shape = 4, size = 1.4, colour = "black") +
  facet_grid(region ~ panel, scales = "free_y", space = "free_y") +
  scale_colour_manual(values = c("Without nearby data" = grey(0.6), "With nearby data" = "#08519C"), name = NULL) +
  scale_x_continuous(labels = scales::percent, limits = c(0, 1), breaks = c(0, 0.5, 1)) +
  labs(x = "Bioassay mortality (average pyrethroid)", y = NULL) +
  theme_bw(base_size = 9) +
  theme(legend.position = "bottom", strip.background = element_blank(), strip.text = element_text(face = "bold"),
        panel.grid.minor = element_blank(), panel.grid.major.y = element_blank())
ggsave(file.path(NB, "figures", "site_mortality.png"), fig, width = 2.2 + 2.3 * length(settings),
       height = 1.2 + 0.16 * n_distinct(res$row), dpi = 220, bg = "white")
print(res %>% group_by(option, region) %>% summarise(median_width = median(width), .groups = "drop"))
