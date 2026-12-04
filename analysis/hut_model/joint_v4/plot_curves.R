# Hut mortality against the population's bioassay mortality for one joint_v4 fit: posterior mean and 95% credible
# interval for a typical trial (site, trial and arm effects zero), by net type (columns), unused and field-aged nets
# (rows). Unused nets at 24 h (not dual-AI, whose unused arms are scored at 72 h) and 72 h; field-aged nets at 72 h,
# by years of use. Points: arms at their population's pooled bioassay mortality to the same pyrethroid (filled), else
# to its other pyrethroids (open); arms from populations with no bioassay are not shown. Grey lines: the 95% credible
# interval of untreated-net mortality for a typical trial (dotted 24 h, dashed 72 h). Late deaths: the pulse H kills
# 1 - exp(-H) by 72 h, the share H / (H + kappa) of these by 24 h. Argument: fit name in fits/, or label=path.
source(file.path(Sys.getenv("HUT_DIR", "analysis/hut_model"), "paths.R"))
source(file.path(HUT, "joint_v4/common.R"))
arg <- commandArgs(TRUE)[1]
name <- str_remove(arg, "=.*$")
d <- readRDS(if (str_detect(arg, "=")) str_remove(arg, "^[^=]*=") else file.path(V4, "fits", paste0(arg, ".rds")))$draws
arms <- read_csv(file.path(DATA, "arms.csv"), show_col_types = FALSE)
trials <- read_csv(file.path(DATA, "trials.csv"), show_col_types = FALSE)
bio <- read_csv(file.path(DATA, "bioassays.csv"), show_col_types = FALSE) %>%
  mutate(population = trials$population[match(trial, trials$trial)])
arms$population <- trials$population[match(arms$trial, trials$trial)]
net_types <- c(pyrethroid = "Pyrethroid-only", pbo = "PBO", dual = "Dual-AI")
k_grid <- seq(0, 1, by = 0.01)
quants <- function(x) tibble(mean = mean(x), lo = quantile(x, 0.025), hi = quantile(x, 0.975))
curve <- function(type, age, hours) {
  t <- match(type, names(net_types))
  map_dfr(k_grid, function(k) {
    ins <- 2^(-age / d$tau[, 1]) * (d$psi0 + d$psi1 * k)
    if (t > 1) ins <- ins + 2^(-age / d$tau[, t]) * (d$theta[, t - 1] + d$lambda[, t - 1] * d$psi1 * (1 - k))
    bg <- exp(d$alpha)
    m <- if (hours == 24) 1 - exp(-bg) * (1 + ins / (ins + d$kappa) * expm1(-ins)) else 1 - exp(-(1 + d$delta0) * bg - ins)
    quants(m) %>% mutate(k = k)
  }) %>% mutate(type = type, age = age, hours = hours)
}
group_of <- function(age, hours) {
  if_else(age == 0, paste0("Unused, ", hours, " h"),
          paste0(age, if_else(age == 1, " year", " years"), ", 72 h"))
}
groups <- c("Unused, 24 h", "Unused, 72 h", "0.5 years, 72 h", "1 year, 72 h", "2 years, 72 h", "3 years, 72 h")
cols <- setNames(c("#9ECAE1", "#08519C", "#FDD0A2", "#FD8D3C", "#D94801", "#7F2704"), groups)
specs <- bind_rows(expand_grid(type = c("pyrethroid", "pbo"), age = 0, hours = c(24, 72)),
                   tibble(type = "dual", age = 0, hours = 72),
                   expand_grid(type = names(net_types), age = c(1, 2, 3), hours = 72),
                   tibble(type = "dual", age = 0.5, hours = 72))
curves <- pmap_dfr(specs, curve) %>% mutate(group = factor(group_of(age, hours), levels = groups))
# arms at their trial's observed bioassay mortality
k_same <- bio %>% group_by(population, pyrethroid = insecticide) %>%
  summarise(k_same = sum(D) / sum(N), .groups = "drop")
k_any <- bio %>% group_by(population) %>% summarise(k_any = sum(D) / sum(N), .groups = "drop")
pts <- arms %>% filter(type != "untreated") %>%
  left_join(k_same, by = c("population", "pyrethroid")) %>% left_join(k_any, by = "population") %>%
  mutate(k_obs = coalesce(k_same, k_any), same = !is.na(k_same)) %>%
  pivot_longer(c(d24, d72), names_to = "hours", values_to = "dead", names_prefix = "d") %>%
  mutate(hours = as.numeric(hours)) %>%
  filter(!is.na(dead), age_years == 0 | hours == 72) %>%
  mutate(mort = dead / n, age = age_years, group = factor(group_of(age, hours), levels = groups))
cat("arms not shown (no bioassay in the trial):",
    n_distinct(pts$arm_id[is.na(pts$k_obs)]), "of", n_distinct(pts$arm_id), "\n")
pts <- filter(pts, !is.na(k_obs))
untreated <- bind_rows(quants(1 - exp(-exp(d$alpha))) %>% mutate(hours = 24),
                       quants(1 - exp(-(1 + d$delta0) * exp(d$alpha))) %>% mutate(hours = 72)) %>%
  expand_grid(type = names(net_types), aged = c(FALSE, TRUE)) %>%
  filter(!(aged & hours == 24), !(type == "dual" & hours == 24)) %>%
  pivot_longer(c(lo, hi), values_to = "y")
facets <- function(x) mutate(x, net = factor(net_types[type], levels = net_types),
                             row = factor(if_else(aged, "Field-aged", "Unused"), levels = c("Unused", "Field-aged")))
curves <- facets(mutate(curves, aged = age > 0))
pts <- facets(mutate(pts, aged = age > 0))
untreated <- facets(untreated)
fig <- ggplot(curves, aes(k)) +
  geom_hline(data = untreated, aes(yintercept = y, linetype = factor(hours)), colour = grey(0.55), linewidth = 0.4) +
  geom_ribbon(aes(ymin = lo, ymax = hi, fill = group), alpha = 0.18) +
  geom_line(aes(y = mean, colour = group), linewidth = 0.8) +
  geom_point(data = pts, aes(k_obs, mort, colour = group, shape = same, size = n), alpha = 0.75, stroke = 0.6) +
  facet_grid(row ~ net) +
  scale_colour_manual(values = cols, name = NULL, drop = TRUE) +
  scale_fill_manual(values = cols, guide = "none") +
  scale_shape_manual(values = c(`TRUE` = 16, `FALSE` = 1), guide = "none") +
  scale_linetype_manual(values = c(`24` = "11", `72` = "22"), guide = "none") +
  scale_size_area(max_size = 3, guide = "none") +
  scale_x_continuous(labels = scales::percent, name = "Bioassay mortality") +
  scale_y_continuous(labels = scales::percent, limits = c(0, 1), name = "Hut mortality") +
  theme_classic(base_size = 11) +
  theme(strip.background = element_blank(), strip.text = element_text(face = "bold", size = 11),
        legend.position = "bottom", panel.spacing = unit(1, "lines"))
dir.create(file.path(V4, "figures"), showWarnings = FALSE)
ggsave(file.path(V4, "figures", paste0("curves_", name, ".png")), fig, width = 10, height = 7, dpi = 220, bg = "white")
