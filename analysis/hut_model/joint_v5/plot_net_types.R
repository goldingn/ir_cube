# ARCHIVED SNAPSHOT (copied 5 Dec 2026 from the working folder ~/ir_cube_checks/2026-11-30_epi_impact; not rerun since).
# Paths below are the working-folder originals; to rerun, repoint them with analysis/hut_model/paths.R (HUT, HUT_OUT).
# Supplementary figures of the joint_v5 model across the three net types (2 Dec 2026), for the fits with PBO arms and
# a PBO share for each region (dual-AI pyrethroid level fixed at 1, the main model; estimated). PBO nets in one
# column for West and Central Africa (phi) and one for East Africa (phi_E). Hazards at the typical exposure (site, trial and arm effects zero),
# k bioassay mortality, t net age (years): pyrethroid lambda_pyr = (eta0 + eta1 k) 2^(-t / T_pyr); PBO
# phi eta1 (1 - k) 2^(-t / T_PBO), phi_E in the east; chlorfenapyr eta_chl 2^(-t / T_chl); nets: pyrethroid-only lambda_pyr, PBO
# ell_B lambda_pyr + PBO, dual-AI ell_D lambda_pyr + chlorfenapyr. In the hazard stacks, a net's pyrethroid is split
# into the pyrethroid-only level and the extra (ell - 1) lambda_pyr when its posterior mean ell >= 1; otherwise its
# pyrethroid layer is ell lambda_pyr, and a dashed line marks the pyrethroid-only level.
# - Fit to data (fit_<fit>.png): hut mortality, background included (e^alpha by 24 h, (1 + delta0) e^alpha by 72 h),
#   posterior mean and 95% interval, against k for new nets at 24 h and at 72 h, with the new-net arms that report
#   that time point, each at the posterior mean of its population's bioassay mortality for the net's pyrethroid (the
#   fitted k), a horizontal line spanning its 95% interval (open points: no bioassay of the population, so k is from
#   the bioassay model alone); and at 72 h against t at the median bioassay mortality of the
#   arms in trials that tested aged nets (with those trials' arms, pooled by trial, product and age, joined by trial
#   and product).
# - Model behaviour (resistance_<fit>.png against k for new nets; age_<fit>.png against t at k = 50%): no data and no
#   background. Top rows: proportion killed by the net, 1 - exp(-hazard), posterior mean and 95% interval. Bottom rows:
#   posterior means of the killing hazards, stacked, with the proportion killed on the right-hand axis.
source("/home/nick/ir_cube_checks/2026-11-30_epi_impact/dual_ai/joint_v5/common.R")
suppressMessages(library(patchwork))
# fits without PBO arms (the k-form tests: linear, and the log-hazard sensitivity form) are drawn without the PBO
# columns. Log-hazard form: the pyrethroid hazard exp(a + b Phi^-1(k)) 2^(-t / T_pyr), infinite at k = 1, so its
# curves stop at k = 95%
fits <- c(main = "v5_ell_dual0_phi_region", ell_dual_free = "v5_ell_dual1_phi_region",
          linear_no_pbo = "v5_ell_dual0_drop_pbo", log_hazard_no_pbo = "v5_ell_dual0_form3_drop_pbo")
# argument "d6": only the main fit on data_v6 (v5_ell_dual0_phi_region_d6), figures *_main_d6.png
if (identical(commandArgs(TRUE)[1], "d6")) fits <- c(main_d6 = "v5_ell_dual0_phi_region_d6")
stopifnot(length(unique(grepl("_d6$", fits))) == 1)   # one data version per run
use_data_of_fit(fits[[1]])
nets <- c(pyrethroid = "Pyrethroid-only", pbo_west = "PBO, West and Central", pbo_east = "PBO, East",
          dual = "Dual-AI")
net_cols <- setNames(c("#56B1F7", "#8279BE", "#8279BE", "#AE017E"), nets)
part_cols <- c(Pyrethroid = "#56B1F7", `Extra pyrethroid` = "#B9DDFB", PBO = "#8279BE", Chlorfenapyr = "#AE017E")
k_grid <- seq(0, 1, by = 0.01); t_grid <- seq(0, 3, by = 0.05)
k_behaviour <- 0.5
hazard_max <- 2.2

# data: new-net arms (all treated); 72 h arms for the age row, with bioassay mortality pooled over the population's bioassays for the net's pyrethroid (else all)
arms <- read_csv(file.path(DATA, "arms.csv"), show_col_types = FALSE)
trials <- read_csv(file.path(DATA, "trials.csv"), show_col_types = FALSE)
bio <- read_csv(file.path(DATA, "bioassays.csv"), show_col_types = FALSE) %>%
  mutate(population = trials$population[match(trial, trials$trial)])
k_same <- bio %>% group_by(population, insecticide) %>% summarise(k = sum(D) / sum(N), .groups = "drop")
k_any <- bio %>% group_by(population) %>% summarise(k_any = sum(D) / sum(N), .groups = "drop")
obs <- arms %>% filter(!is.na(d72), type != "untreated") %>%
  mutate(population = trials$population[match(trial, trials$trial)], m = d72 / n,
         east = east_sites()[match(trials$site[match(trial, trials$trial)], unique(trials$site))] == 1,
         net = factor(nets[if_else(type == "pbo", if_else(east, "pbo_east", "pbo_west"), type)], levels = nets)) %>%
  left_join(k_same, by = c("population", "pyrethroid" = "insecticide")) %>% left_join(k_any, by = "population") %>%
  mutate(k = coalesce(k, k_any))
# the new-net arms of a fit's data (drop_pbo: without the PBO arms), with their latent bioassay index
new_arm_table <- function(drop_pbo) {
  sdat <- stan_data_v5(modifyList(default_opts_v5, list(drop_pbo = as.numeric(drop_pbo))))
  arms %>% filter(!drop_pbo | type != "pbo") %>% mutate(lat = sdat$lat_a) %>%
    filter(type != "untreated", age_years == 0) %>%
  mutate(population = trials$population[match(trial, trials$trial)],
         east = east_sites()[match(trials$site[match(trial, trials$trial)], unique(trials$site))] == 1,
         net = factor(nets[if_else(type == "pbo", if_else(east, "pbo_east", "pbo_west"), type)], levels = nets),
         has_bio = lat %in% sdat$lat_b)
}
# the new-net arms reporting time point h (24 or 72), at their fitted k (draws x latents)
new_points <- function(k_draws, h) {
  new_all %>% filter(!is.na(.data[[paste0("d", h)]])) %>%
    mutate(m = .data[[paste0("d", h)]] / n, x = colMeans(k_draws)[lat],
           xmin = apply(k_draws, 2, quantile, 0.025)[lat], xmax = apply(k_draws, 2, quantile, 0.975)[lat])
}
aged_trials <- obs %>% filter(age_years > 0) %>% pull(trial) %>% unique()
age_arms <- obs %>% filter(trial %in% aged_trials)
k_age <- median(age_arms$k, na.rm = TRUE)
# arms of the same trial, product and age pooled for display
age_points <- age_arms %>% group_by(trial, product, net, x = age_years) %>%
  summarise(m = sum(d72) / sum(n), n = sum(n), .groups = "drop")

# hazards, and the proportion killed with (hut_*) and without (net_*) background mortality
hazards <- function(p, k, t) {
  crossing(p, k = k, t = t) %>%
    mutate(Pyrethroid = 2^(-t / T_pyr) *
             if (pyr_form == 3) exp(a_probit + b_probit * qnorm(k)) else eta0 + eta1 * k, PBO_west = phi * eta1 * (1 - k) * 2^(-t / T_PBO),
           PBO_east = phi_E * eta1 * (1 - k) * 2^(-t / T_PBO), Chlorfenapyr = eta_chl * 2^(-t / T_chl),
           H_pyrethroid = Pyrethroid, H_pbo_west = ell_B * Pyrethroid + PBO_west,
           H_pbo_east = ell_B * Pyrethroid + PBO_east, H_dual = ell_D * Pyrethroid + Chlorfenapyr,
           across(starts_with("H_"), ~ 1 - exp(-.x), .names = "net_{str_remove(.col, '^H_')}"),
           across(starts_with("H_"), ~ 1 - exp(-Background - .x), .names = "hut_{str_remove(.col, '^H_')}"),
           across(starts_with("H_"), ~ 1 - exp(-Background24) * (1 - .x / (.x + kappa) * -expm1(-.x)),
                  .names = "hut24_{str_remove(.col, '^H_')}"))
}
mortality <- function(h, x, which) {
  h %>% select({{ x }}, starts_with(paste0(which, "_"))) %>%
    pivot_longer(starts_with(paste0(which, "_")), names_to = "net", names_prefix = paste0(which, "_"),
                 values_to = "m") %>%
    group_by(net, x = {{ x }}) %>%
    summarise(mean = mean(m), lo = quantile(m, 0.025), hi = quantile(m, 0.975), .groups = "drop") %>%
    mutate(net = factor(nets[net], levels = nets))
}
# posterior means of the layers; ell_mean: the nets' posterior mean pyrethroid levels
stack <- function(h, x, ell_mean) {
  h <- mutate(h, x = {{ x }}, ell_P = 1)
  layers <- function(net, ell, second) {
    split <- ell_mean[[net]] >= 1
    h %>% mutate(level = .data[[ell]], second = if (is.na(second)) 0 else .data[[second]]) %>%
      group_by(x) %>%
      summarise(`Extra pyrethroid` = if (split) mean((level - 1) * Pyrethroid) else NA,
                second = mean(second), reference = if (split) NA else mean(Pyrethroid),
                Pyrethroid = mean(if (split) Pyrethroid else level * Pyrethroid), .groups = "drop") %>%
      mutate(net = factor(nets[[net]], levels = nets))
  }
  bind_rows(layers("pyrethroid", "ell_P", NA) %>% select(-second),
            layers("pbo_west", "ell_B", "PBO_west") %>% rename(PBO = second),
            layers("pbo_east", "ell_B", "PBO_east") %>% rename(PBO = second),
            layers("dual", "ell_D", "Chlorfenapyr") %>% rename(Chlorfenapyr = second)) %>%
    pivot_longer(any_of(names(part_cols)), names_to = "part", values_to = "hazard") %>%
    filter(!is.na(hazard), !(net == nets[["pyrethroid"]] & part == "Extra pyrethroid")) %>%
    mutate(part = factor(part, levels = rev(names(part_cols))))
}

theme_fig <- theme_classic(base_size = 9) +
  theme(strip.background = element_blank(), strip.text = element_text(face = "bold", size = 9),
        panel.spacing.x = unit(2, "lines"), legend.position = "bottom", legend.key.size = unit(0.35, "cm"),
        plot.tag = element_text(face = "bold"))
no_strips <- theme(strip.text = element_blank())
y_pct <- function(lab) scale_y_continuous(labels = scales::percent, limits = c(0, 1), expand = c(0, 0), name = lab)
x_pct <- scale_x_continuous(labels = scales::percent, expand = c(0, 0), name = "Bioassay mortality")
x_age <- scale_x_continuous(breaks = 0:3, expand = c(0, 0), name = "Net age (years)")
curve_layers <- function() {
  list(geom_ribbon(aes(ymin = lo, ymax = hi, fill = net), alpha = 0.25),
       geom_line(aes(y = mean, colour = net), linewidth = 0.7), facet_wrap(~ net, nrow = 1),
       scale_colour_manual(values = net_cols, guide = "none"), scale_fill_manual(values = net_cols, guide = "none"))
}
# fit to data: curves with the arms; points of the same trial and product joined when `join` (the aged-net trials)
fit_row <- function(s, points, x_scale, h = 72, join = FALSE) {
  k_points <- "xmin" %in% names(points)
  ggplot(s, aes(x)) +
    (if (join) geom_line(data = points, aes(y = m, group = paste(trial, product)), colour = grey(0.82),
                         linewidth = 0.3)) +
    (if (k_points) geom_linerange(data = points, aes(y = m, xmin = xmin, xmax = xmax), colour = grey(0.8),
                                  linewidth = 0.25)) +
    (if (k_points) geom_point(data = points, aes(y = m, size = n, shape = has_bio), colour = grey(0.6), fill = "white",
                              stroke = 0.4) else
      geom_point(data = points, aes(y = m, size = n), colour = grey(0.72), stroke = 0)) +
    scale_shape_manual(values = c(`TRUE` = 16, `FALSE` = 21), guide = "none") +
    curve_layers() + x_scale + y_pct(paste0("Hut mortality, ", h, " h")) +
    scale_size_area(max_size = 2.5, guide = "none") + theme_fig
}
killed_row <- function(s, x_scale) {
  ggplot(s, aes(x)) + curve_layers() + x_scale + y_pct("Killed by the net, 72 h") + theme_fig +
    theme(axis.title.x = element_blank())
}
hazard_row <- function(s, x_scale) {
  reference <- s %>% filter(!is.na(reference)) %>% distinct(net, x, reference)
  ggplot(s, aes(x, hazard, fill = part)) + geom_area(colour = NA) +
    geom_line(data = reference, aes(x, reference), inherit.aes = FALSE, linetype = "22", linewidth = 0.4,
              colour = grey(0.25)) +
    facet_wrap(~ net, nrow = 1) + x_scale +
    scale_fill_manual(values = part_cols, name = NULL, breaks = intersect(names(part_cols), unique(s$part))) +
    scale_y_continuous(limits = c(0, hazard_max), expand = c(0, 0), name = "Killing hazard",
                       sec.axis = sec_axis(~ 1 - exp(-.x), name = "Killed by the net, 72 h",
                                           breaks = if (hazard_max > 3) c(0.5, 0.9, 0.99) else
                                             c(0.1, 0.2, 0.3, 0.4, 0.5, 0.6, 0.7, 0.8),
                                           labels = scales::percent)) +
    theme_fig + no_strips
}
total_hazard <- function(s) s %>% group_by(net, x) %>% summarise(H = sum(hazard), .groups = "drop") %>% pull(H)
ell_draws <- function(d, i) if (length(d$ell_D) == 0) rep(1, length(i)) else as.vector(d$ell_D)[i]
save_fig <- function(plot, name, height = 5.2, columns = 4) {
  ggsave(file.path(V5, "figures", name), plot + plot_annotation(tag_levels = "A"),
         width = 1.5 + 1.9 * columns, height = height, dpi = 300, bg = "white")
}

for (fit in names(fits)) {
  pyr_form <- coalesce(as.integer(str_match(fits[[fit]], "_form(\\d)")[, 2]), 0L)
  drop_pbo <- str_detect(fits[[fit]], "drop_pbo")
  new_all <- new_arm_table(drop_pbo)
  k_grid <- if (pyr_form == 3) seq(0, 0.95, by = 0.01) else seq(0, 1, by = 0.01)
  hazard_max <- if (pyr_form == 3) 9 else 2.2
  # the plotted nets: without PBO when the fit had no PBO arms
  keep <- function(x) if (drop_pbo) x %>% filter(!str_detect(net, "PBO")) %>% mutate(net = droplevels(net)) else x
  d <- readRDS(file.path(V5, "fits", paste0(fits[[fit]], ".rds")))$draws
  i <- round(seq(1, length(d$alpha), length.out = 1000))
  d <- map(d, ~ if (length(dim(.x)) == 1) as.vector(.x) else .x)   # rstan 1-d arrays to vectors
  k_draws <- d$k[i, ]
  p <- tibble(draw = seq_along(i), Background = ((1 + d$delta0) * exp(d$alpha))[i],
              Background24 = exp(d$alpha)[i], kappa = d$kappa[i], eta0 = d$eta0[i],
              eta1 = d$eta1[i], eta_chl = d$eta_chl[i], phi = d$phi[i], phi_E = (d$phi_E %||% d$phi)[i],
              a_probit = (d$a_probit %||% NA)[i], b_probit = (d$b_probit %||% NA)[i], ell_B = d$ell_B[i], ell_D = ell_draws(d, i),
              T_pyr = d$T_half[i, 1], T_PBO = d$T_half[i, 2], T_chl = d$T_half[i, 3])
  rm(d); invisible(gc())
  ell_mean <- list(pyrethroid = 1, pbo_west = mean(p$ell_B), pbo_east = mean(p$ell_B), dual = mean(p$ell_D))
  h_k <- hazards(p, k_grid, 0); h_age <- hazards(p, k_age, t_grid); h_t <- hazards(p, k_behaviour, t_grid)
  s_k <- stack(h_k, k, ell_mean); s_t <- stack(h_t, t, ell_mean)
  stopifnot(max(total_hazard(s_k), total_hazard(s_t)) < hazard_max,
            all(abs(s_k %>% group_by(net, x) %>% summarise(H = sum(hazard), .groups = "drop") %>% pull(H) -
                    (h_k %>% group_by(k) %>% summarise(across(paste0("H_", names(nets)), mean)) %>%
                       pivot_longer(-k) %>% arrange(factor(name, levels = paste0("H_", names(nets))), k) %>%
                       pull(value))) < 1e-9))

  save_fig((fit_row(keep(mortality(h_k, k, "hut24")), keep(new_points(k_draws, 24)), x_pct, h = 24) +
              theme(axis.title.x = element_blank())) /
             (fit_row(keep(mortality(h_k, k, "hut")), keep(new_points(k_draws, 72)), x_pct) + no_strips) /
             (fit_row(keep(mortality(h_age, t, "hut")), keep(age_points), x_age, join = TRUE) + no_strips),
           paste0("fit_", fit, ".png"), height = 7.6, columns = 4 - 2 * drop_pbo)
  save_fig(killed_row(keep(mortality(h_k, k, "net")), x_pct) / hazard_row(keep(s_k), x_pct),
           paste0("resistance_", fit, ".png"), columns = 4 - 2 * drop_pbo)
  save_fig(killed_row(keep(mortality(h_t, t, "net")), x_age) / hazard_row(keep(s_t), x_age),
           paste0("age_", fit, ".png"), columns = 4 - 2 * drop_pbo)
  q <- function(x) sprintf("%.2f [%.2f, %.2f]", median(x), quantile(x, 0.025), quantile(x, 0.975))
  cat(fit, ": ell_B", q(p$ell_B), "; ell_D", q(p$ell_D), "; phi west", q(p$phi), "; phi east", q(p$phi_E), "; half-lives (y) pyrethroid",
      q(p$T_pyr), ", PBO", q(p$T_PBO), ", chlorfenapyr", q(p$T_chl), "\n")
}
cat("bioassay mortality for the fit-to-data age row:", scales::percent(k_age, 0.1), "(", nrow(age_arms), "arms in",
    length(aged_trials), "trials,", sum(is.na(age_arms$k)), "without bioassays )\n")
