# Supplement figures of the final hut model: the fit to the data, the deviations of the arms from the typical trial, and
# the modelled killing against resistance and net age. Predictions at a typical trial (site, trial, arm and 24 h share
# trial effects zero), killing of the An. gambiae complex in West and Central Africa (resistance scaling 1): hut
# mortality by 72 h 1 - exp(-(e^alpha + H)), by 24 h plogis(beta_t + gamma_t t) (1 - exp(-(e^alpha + H))), t net age
# (years), beta_t, gamma_t by net type. Spline k form: pyrethroid hazard lambda(k) 2^(-t / T_pyr), PBO
# phi (lambda(1) - lambda(k)) 2^(-t / T_PBO), chlorfenapyr eta_chl 2^(-t / T_chl); nets: pyrethroid-only lambda,
# PBO ell_B lambda + PBO, dual-AI lambda + chlorfenapyr.
# Survey product weights (survey_product_weights.csv: product shares within each net type, DHS/MIS 2017-22 pooled): a net
# type's curves are the weighted average over its products of the proportion killed, each product's net hazard times
# exp(nu_p); products not in the hut data get a new draw nu ~ N(0, sigma_nu^2). The stacked hazards are scaled by the
# effective multiplier -log(1 - weighted proportion killed by the net) / H, per draw.
# - Fit to data (fit_<FIT>.png): hut mortality (background included), posterior mean and 95% interval, against k for
#   new nets at 24 h and at 72 h, with the new-net arms that report that time point at the posterior mean of their
#   population's fitted k, a horizontal line spanning its 95% interval (open points: no own bioassay of the population,
#   k from the bioassay model and nearby bioassays); and at 72 h against t at the median bioassay mortality of the arms
#   in trials that tested aged nets (those trials' arms pooled by trial, product and age, joined by trial and product;
#   open points: trial-product series whose population has no bioassay). Every data point has a vertical Jeffreys 95%
#   interval of its raw proportion; the data are drawn first, then the 95% ribbon on top at alpha 0.7 with its fill
#   chosen so that over white it renders the ribbon colour at alpha 0.25 (per channel c = (t - (1 - a)) / a,
#   t = 0.75 + 0.25 net colour), then the mean line. Arms of PermaNet Dual: blue squares. Non-deltamethrin nets; the
#   deltamethrin nets in fit_<FIT>_deltamethrin.png.
# - Population deviation (popdev_<FIT>.png, and popdev_<FIT>_deltamethrin.png): new nets, 24 h and 72 h by net type.
#   Per arm a 30% normal ellipse of the posterior joint of (population k, the arm's fitted mortality at that time with
#   all effects); grey raw point (x: pooled own bioassays for the net's pyrethroid, else all the population's;
#   posterior-mean k when the population has none (open); y: d/n) joined by a solid line to the ellipse centre; dashed
#   line from the centre to the typical-trial mortality averaged over the population's k draws. Typical curve and
#   ribbon (alpha 0.25) beneath.
# - Model behaviour (resistance_<FIT>.png against k for new nets; age_<FIT>.png against t at k = 50%): no data and no
#   background; three columns, pyrethroid-only, pyrethroid-PBO, dual-AI, PBO at East African sites (phi_E). Top row:
#   proportion killed by the net by 72 h, 1 - exp(-hazard), posterior mean and 95% interval; bottom row: posterior means
#   of the killing hazards, stacked (top to bottom: PBO, pyrethroid type difference [the (ell_B - 1) part of the
#   pyrethroid hazard of a PBO net: a difference in the pyrethroid's effect in that net type (concentration,
#   bioavailability, design), not extra chemical], pyrethroid, chlorfenapyr), proportion killed on the right-hand axis.
#   Dotted, PBO column: the PBO net at West and Central African sites (phi), posterior mean (top) and top of its hazard
#   stack (bottom).
#   Rscript analysis/hut_model/checks/plot_fit.R
suppressMessages({library(tidyverse); library(patchwork)})
source(file.path(Sys.getenv("HUT_DIR", "analysis/hut_model"), "paths.R"))
source(file.path(HUT, "checks/R/tables.R")); source(file.path(HUT, "checks/R/spline.R"))
tb <- hut_tables()
sd <- readRDS(file.path(HUT_OUT, "stan_data", paste0(FIT, ".rds")))
hl_arms <- tb$key %>% filter(product == "PermaNet Dual") %>% pull(arm_id)
nets <- c(pyrethroid = "Pyrethroid-only", pbo_west = "PBO, West and Central", pbo_east = "PBO, East",
          dual = "Dual-AI")
net_cols <- setNames(c("#56B1F7", "#8279BE", "#8279BE", "#AE017E"), nets)
part_cols <- c(Pyrethroid = "#56B1F7", `Pyrethroid, type difference` = "#B9DDFB", PBO = "#8279BE", Chlorfenapyr = "#AE017E")
k_grid <- seq(0, 1, by = 0.01); t_grid <- seq(0, 3, by = 0.05)
k_behaviour <- 0.5

# data: new-net arms (all treated); 72 h arms for the age row, with bioassay mortality pooled over the population's
# bioassays for the net's pyrethroid (else all)
arms <- tb$arms; trials <- tb$trials
stopifnot(nrow(arms) == sd$A, all(arms$age_years == sd$age_a))
arms <- arms %>% mutate(east = sd$east_s[sd$site_t[sd$trial_a]] == 1, lat = sd$lat_a, a = row_number())
bio <- tb$bioassays %>% mutate(population = trials$population[match(trial, trials$trial)])
k_same <- bio %>% group_by(population, insecticide) %>% summarise(k = sum(D) / sum(N), .groups = "drop")
k_any <- bio %>% group_by(population) %>% summarise(k_any = sum(D) / sum(N), .groups = "drop")
obs <- arms %>% filter(!is.na(d72), type != "untreated") %>%
  mutate(population = trials$population[match(trial, trials$trial)], m = d72 / n,
         net = factor(nets[if_else(type == "pbo", if_else(east, "pbo_east", "pbo_west"), type)], levels = nets)) %>%
  left_join(k_same, by = c("population", "pyrethroid" = "insecticide")) %>% left_join(k_any, by = "population") %>%
  mutate(k = coalesce(k, k_any))
# the new-net arms, with their latent bioassay index
new_all <- arms %>% filter(type != "untreated", age_years == 0) %>%
  mutate(population = trials$population[match(trial, trials$trial)],
         net = factor(nets[if_else(type == "pbo", if_else(east, "pbo_east", "pbo_west"), type)], levels = nets),
         has_bio = lat %in% sd$lat_b, dm = coalesce(pyrethroid == "deltamethrin", FALSE))
# the new-net arms reporting time point h (24 or 72), at their fitted k (draws x latents)
new_points <- function(k_draws, h, dm) {
  new_all %>% filter(!is.na(.data[[paste0("d", h)]]), .data$dm == .env$dm) %>%
    mutate(dd = .data[[paste0("d", h)]], m = dd / n, x = colMeans(k_draws)[lat],
           xmin = apply(k_draws, 2, quantile, 0.025)[lat], xmax = apply(k_draws, 2, quantile, 0.975)[lat])
}
aged_trials <- obs %>% filter(age_years > 0) %>% pull(trial) %>% unique()
age_arms <- obs %>% filter(trial %in% aged_trials) %>% mutate(dm = coalesce(pyrethroid == "deltamethrin", FALSE))
k_age <- median(age_arms$k, na.rm = TRUE)
# arms of the same trial, product and age pooled for display (dm: deltamethrin nets)
age_points <- age_arms %>% group_by(trial, product, net, dm, x = age_years) %>%
  summarise(dd = sum(d72), m = sum(d72) / sum(n), n = sum(n), has_bio = !all(is.na(k)), .groups = "drop")

wts <- tb$weights %>% filter(type %in% c("Pyrethroid-only", "PBO", "Dual-AI")) %>%
  mutate(tk = c(`Pyrethroid-only` = "pyr", PBO = "pbo", `Dual-AI` = "dual")[type])
pidx <- tb$index
stopifnot(all(wts$product[wts$in_huts] %in% pidx$product))
W <- map(split(wts, wts$tk), \(w) w$weight / sum(w$weight))
# weighted proportion killed, background B: sum_p w_p (1 - exp(-B - exp(nu_p) H))
wkill <- function(draw, B, H, tk) {
  nu <- NU[[tk]]; w <- W[[tk]]; out <- 0
  for (q in seq_along(w)) out <- out + w[q] * (1 - exp(-B - H - expm1(nu[draw, q]) * H))
  out
}
# hazards, and the proportion killed with (hut_*) and without (net_*) background mortality
hazards <- function(p, k, t) {
  crossing(p, k = k, t = t) %>%
    mutate(lam = lam_k(draw, k), Pyrethroid = 2^(-t / T_pyr) * lam,
           PBO_west = phi * (lam1[draw] - lam) * 2^(-t / T_PBO),
           PBO_east = phi_E * (lam1[draw] - lam) * 2^(-t / T_PBO), Chlorfenapyr = eta_chl * 2^(-t / T_chl),
           H_pyrethroid = Pyrethroid, H_pbo_west = ell_B * Pyrethroid + PBO_west,
           H_pbo_east = ell_B * Pyrethroid + PBO_east, H_dual = Pyrethroid + Chlorfenapyr,
           net_pyrethroid = wkill(draw, 0, H_pyrethroid, "pyr"),
           net_pbo_west = wkill(draw, 0, H_pbo_west, "pbo"), net_pbo_east = wkill(draw, 0, H_pbo_east, "pbo"),
           net_dual = wkill(draw, 0, H_dual, "dual"),
           hut_pyrethroid = wkill(draw, Background, H_pyrethroid, "pyr"),
           hut_pbo_west = wkill(draw, Background, H_pbo_west, "pbo"),
           hut_pbo_east = wkill(draw, Background, H_pbo_east, "pbo"),
           hut_dual = wkill(draw, Background, H_dual, "dual"),
           m_pyr = -log1p(-net_pyrethroid) / H_pyrethroid, m_pbo_west = -log1p(-net_pbo_west) / H_pbo_west,
           m_pbo_east = -log1p(-net_pbo_east) / H_pbo_east, m_dual = -log1p(-net_dual) / H_dual,
           hut24_pyrethroid = plogis(beta_pyr + gamma_pyr * t) * hut_pyrethroid,
           hut24_pbo_west = plogis(beta_pbo + gamma_pbo * t) * hut_pbo_west,
           hut24_pbo_east = plogis(beta_pbo + gamma_pbo * t) * hut_pbo_east,
           hut24_dual = plogis(beta_dual + gamma_dual * t) * hut_dual)
}
mortality <- function(h, x, which) {
  h %>% select({{ x }}, starts_with(paste0(which, "_"))) %>%
    pivot_longer(starts_with(paste0(which, "_")), names_to = "net", names_prefix = paste0(which, "_"),
                 values_to = "m") %>%
    group_by(net, x = {{ x }}) %>%
    summarise(mean = mean(m), lo = quantile(m, 0.025), hi = quantile(m, 0.975), .groups = "drop") %>%
    mutate(net = factor(nets[net], levels = nets))
}
# fill that renders over white as net colour at alpha 0.25 when drawn at alpha a_top
a_top <- 0.7
top_cols <- sapply(net_cols, function(cl) { t <- 0.75 + 0.25 * col2rgb(cl)[, 1] / 255; rgb(t(pmin(pmax((t - (1 - a_top)) / a_top, 0), 1))) })
theme_fig <- theme_classic(base_size = 9) +
  theme(strip.background = element_blank(), strip.text = element_text(face = "bold", size = 9),
        panel.spacing.x = unit(2, "lines"), legend.position = "bottom", legend.key.size = unit(0.35, "cm"),
        plot.tag = element_text(face = "bold"))
no_strips <- theme(strip.text = element_blank())
y_pct <- function(lab) scale_y_continuous(labels = scales::percent, limits = c(0, 1), expand = c(0, 0), name = lab)
x_pct <- scale_x_continuous(labels = scales::percent, expand = c(0, 0), name = "Bioassay mortality")
x_age <- scale_x_continuous(breaks = 0:3, expand = c(0, 0), name = "Net age (years)")
curve_layers <- function(top = FALSE) {
  list(geom_ribbon(aes(ymin = lo, ymax = hi, fill = net), alpha = if (top) a_top else 0.25),
       geom_line(aes(y = mean, colour = net), linewidth = 0.7), facet_wrap(~ net, nrow = 1),
       scale_colour_manual(values = net_cols, guide = "none"), scale_fill_manual(values = if (top) top_cols else net_cols, guide = "none"))
}
# fit to data: curves with the arms; points of the same trial and product joined when `join` (the aged-net trials)
fit_row <- function(s, points, x_scale, h = 72, join = FALSE) {
  k_points <- "xmin" %in% names(points)
  ggplot(s, aes(x)) +
    (if (join) geom_line(data = points, aes(y = m, group = paste(trial, product)), colour = grey(0.82),
                         linewidth = 0.3)) +
    (if (k_points) geom_linerange(data = points, aes(y = m, xmin = xmin, xmax = xmax), colour = grey(0.8),
                                  linewidth = 0.25)) +
    geom_linerange(data = mutate(points, ylo = qbeta(0.025, dd + 0.5, n - dd + 0.5), yhi = qbeta(0.975, dd + 0.5, n - dd + 0.5)),
                   aes(ymin = ylo, ymax = yhi), colour = grey(0.8), linewidth = 0.25) +
    geom_point(data = points, aes(y = m, size = n, shape = has_bio), colour = grey(0.6), fill = "white", stroke = 0.4) +
    scale_shape_manual(values = c(`TRUE` = 16, `FALSE` = 21), guide = "none") +
    (if ("arm_id" %in% names(points)) geom_point(data = filter(points, arm_id %in% hl_arms), aes(y = m), shape = 22, size = 4.8,
                                                  colour = "#08519C", fill = NA, stroke = 0.7)) +
    curve_layers(top = TRUE) + x_scale + y_pct(paste0("Hut mortality, ", h, " h")) +
    scale_size_area(max_size = 2.5, guide = "none") + theme_fig
}
# population deviation row at time h: ellipses, raw points, sample and population deviation lines
popdev_row <- function(s, h, dm) {
  pts <- new_all %>% filter(!is.na(.data[[paste0("d", h)]]), .data$dm == .env$dm) %>%
    left_join(k_same %>% rename(k_raw = k), by = c("population", "pyrethroid" = "insecticide")) %>%
    left_join(k_any, by = "population") %>%
    mutate(y = .data[[paste0("d", h)]] / n, ex = colMeans(k_draws)[lat],
           x_raw = if_else(has_bio, coalesce(k_raw, k_any), ex))
  fitted <- function(r) { m72 <- -expm1(-L72[, pts$a[r]]); if (h == 72) m72 else plogis(lf[, pts$a[r]]) * m72 }
  typical <- function(r) {
    kv <- k_draws[, pts$lat[r]]; draw <- seq_along(kv); lam <- lam_k(draw, kv)
    H <- switch(pts$type[r], pyrethroid = lam,
                pbo = p$ell_B * lam + (if (pts$east[r]) p$phi_E else p$phi) * (lam1[draw] - lam),
                dual = lam + p$eta_chl)
    m72 <- -expm1(-(p$Background + H))
    mean(if (h == 72) m72 else plogis(switch(pts$type[r], pyrethroid = p$beta_pyr, pbo = p$beta_pbo, dual = p$beta_dual)) * m72)
  }
  pts <- pts %>% mutate(ey = map_dbl(seq_len(n()), ~ mean(fitted(.x))), ty = map_dbl(seq_len(n()), typical))
  th <- seq(0, 2 * pi, length.out = 80); u <- rbind(cos(th), sin(th)) * sqrt(qchisq(0.3, 2))
  ell <- map_dfr(seq_len(nrow(pts)), function(r) {
    xy <- cbind(k_draws[, pts$lat[r]], fitted(r)); e <- t(colMeans(xy) + t(chol(cov(xy))) %*% u)
    tibble(arm = r, net = pts$net[r], ex = e[, 1], ey = e[, 2])
  })
  ggplot(s, aes(x)) + curve_layers() +
    geom_polygon(data = ell, aes(ex, ey, group = arm), fill = scales::alpha(grey(0.45), 0.09),
                 colour = scales::alpha(grey(0.45), 0.45), linewidth = 0.15, inherit.aes = FALSE) +
    geom_segment(data = pts, aes(x = x_raw, y = y, xend = ex, yend = ey), colour = grey(0.6), linewidth = 0.25) +
    geom_segment(data = pts, aes(x = ex, y = ey, xend = ex, yend = ty), colour = grey(0.6), linewidth = 0.3, linetype = "22") +
    geom_point(data = pts, aes(x_raw, y, shape = has_bio), size = 0.7, colour = grey(0.55), fill = "white", stroke = 0.3) +
    scale_shape_manual(values = c(`TRUE` = 16, `FALSE` = 21), guide = "none") +
    x_pct + scale_y_continuous(labels = scales::percent, name = paste0("Hut mortality, ", h, " h")) +
    coord_cartesian(xlim = c(0, 1), ylim = c(0, 1), expand = FALSE) + theme_fig   # clip: ellipses cross 0 and 1
}
popdev_legend <- function() {
  th <- seq(0, 2 * pi, length.out = 60)
  ggplot() + xlim(0, 1) + ylim(0, 1) + theme_void() +
    geom_point(aes(0.1, 0.85), size = 1.2, colour = grey(0.55)) +
    geom_polygon(aes(0.1 + 0.08 * cos(th), 0.65 + 0.03 * sin(th)), fill = scales::alpha(grey(0.45), 0.09),
                 colour = scales::alpha(grey(0.45), 0.45), linewidth = 0.15) +
    geom_segment(aes(x = 0.02, xend = 0.18, y = 0.45, yend = 0.45), colour = grey(0.6), linewidth = 0.3) +
    geom_segment(aes(x = 0.02, xend = 0.18, y = 0.25, yend = 0.25), colour = grey(0.6), linewidth = 0.35, linetype = "22") +
    annotate("text", x = 0.25, y = c(0.85, 0.65, 0.45, 0.25), hjust = 0, size = 2.8,
             label = c("Sample mean", "Population estimate", "Sample deviation", "Population deviation"))
}
figs <- out_dir("figures")
save_fig <- function(plot, name, height = 5.2, columns = 4) {
  ggsave(file.path(figs, name), plot + plot_annotation(tag_levels = "A"),
         width = 1.5 + 1.9 * columns, height = height, dpi = 300, bg = "white")
}

# posterior draws: 1000, evenly spaced
d <- readRDS(file.path(HUT_OUT, "fits", paste0(FIT, ".rds")))$draws
i <- round(seq(1, length(d$alpha), length.out = 1000))
d <- map(d, ~ if (length(dim(.x)) == 1) as.vector(.x) else .x)   # rstan 1-d arrays to vectors
k_draws <- d$k[i, ]
# unused-net pyrethroid hazard lam_k(draw, k); lam1 = lambda(1)
cs <- d$c_spl[i, ]; lam1 <- exp(cs[, ncol(cs)])
lam_k <- function(draw, k) exp(rowSums(cs[draw, , drop = FALSE] * spline_basis(k, ncol(cs))))
p <- tibble(draw = seq_along(i), Background = exp(d$alpha)[i],
            beta_pyr = d$beta_f[i, 2], beta_pbo = d$beta_f[i, 3], beta_dual = d$beta_f[i, 4],
            gamma_pyr = d$gamma_f[i, 1], gamma_pbo = d$gamma_f[i, 2], gamma_dual = d$gamma_f[i, 3],
            eta_chl = d$eta_chl[i], phi = d$phi[i], phi_E = d$phi_E[i], ell_B = d$ell_B[i],
            T_pyr = d$T_half[i, 1], T_PBO = d$T_half[i, 2], T_chl = d$T_half[i, 3])
L72 <- d$L72[i, ]; lf <- d$lf[i, ]   # arms' fitted 72 h hazard and logit share, all effects (popdev figure)
# product effects per draw for each net type's survey products (columns in the order of W)
set.seed(11)
NU <- map(split(wts, wts$tk), \(w) do.call(cbind, lapply(seq_len(nrow(w)), \(q)
  if (w$in_huts[q]) d$sigma_nu[i] * d$z_nu[i, pidx$p[match(w$product[q], pidx$product)]] else d$sigma_nu[i] * rnorm(length(i)))))
rm(d); invisible(gc())
h_k <- hazards(p, k_grid, 0); h_age <- hazards(p, k_age, t_grid); h_t <- hazards(p, k_behaviour, t_grid)

# data and curve figures: non-deltamethrin nets (fit_, popdev_) and deltamethrin nets (*_deltamethrin)
for (dm in c(FALSE, TRUE)) {
  sfx <- if (dm) "_deltamethrin" else ""
  save_fig((fit_row(mortality(h_k, k, "hut24"), new_points(k_draws, 24, dm), x_pct, h = 24) +
              theme(axis.title.x = element_blank())) /
             (fit_row(mortality(h_k, k, "hut"), new_points(k_draws, 72, dm), x_pct) + no_strips) /
             (fit_row(mortality(h_age, t, "hut"), filter(age_points, .data$dm == .env$dm), x_age, join = TRUE) + no_strips),
           paste0("fit_", FIT, sfx, ".png"), height = 7.6, columns = 4)
  pd <- ((popdev_row(mortality(h_k, k, "hut24"), 24, dm) + theme(axis.title.x = element_blank())) /
           (popdev_row(mortality(h_k, k, "hut"), 72, dm) + no_strips) | popdev_legend()) + plot_layout(widths = c(4, 0.7))
  ggsave(file.path(figs, paste0("popdev_", FIT, sfx, ".png")), pd, width = 1.5 + 1.9 * 4 + 1.4, height = 5.4, dpi = 300, bg = "white")
}

# model behaviour: each net type's killing hazards, PBO at East African sites; PBO at West and Central African sites
# dotted
cols3 <- c(`Pyrethroid-only` = "#56B1F7", `Pyrethroid-PBO` = "#8279BE", `Dual-AI` = "#AE017E")
three <- function(h, x) {
  h %>% mutate(x = {{ x }}, main_pyr = m_pyr * Pyrethroid,
               main_pbo = m_pbo_east * (ell_B * Pyrethroid + PBO_east), west_pbo = m_pbo_west * (ell_B * Pyrethroid + PBO_west),
               main_dual = m_dual * (Pyrethroid + Chlorfenapyr))
}
lab3 <- function(n) factor(c(pyr = "Pyrethroid-only", pbo = "Pyrethroid-PBO", dual = "Dual-AI")[n], names(cols3))
killed3 <- function(h3) {
  s <- h3 %>% pivot_longer(starts_with("main_"), names_to = "net", names_prefix = "main_", values_to = "H") %>%
    group_by(net, x) %>% summarise(mean = mean(-expm1(-H)), lo = quantile(-expm1(-H), 0.025), hi = quantile(-expm1(-H), 0.975), .groups = "drop") %>%
    mutate(net = lab3(net))
  w <- h3 %>% group_by(x) %>% summarise(mean = mean(-expm1(-west_pbo)), .groups = "drop") %>% mutate(net = lab3("pbo"))
  ggplot(s, aes(x)) + geom_ribbon(aes(ymin = lo, ymax = hi, fill = net), alpha = 0.25) +
    geom_line(aes(y = mean, colour = net), linewidth = 0.7) +
    geom_line(data = w, aes(y = mean, colour = net), linewidth = 0.6, linetype = "11") +
    facet_wrap(~ net, nrow = 1, drop = FALSE) + scale_colour_manual(values = cols3, guide = "none") +
    scale_fill_manual(values = cols3, guide = "none") + y_pct("Killed by the net, 72 h") + theme_fig +
    theme(axis.title.x = element_blank())
}
stack3 <- function(h3) {
  s <- h3 %>% group_by(x) %>%
    summarise(pyr.Pyrethroid = mean(m_pyr * Pyrethroid),
              pbo.Pyrethroid = mean(m_pbo_east * Pyrethroid), `pbo.Pyrethroid, type difference` = mean(m_pbo_east * (ell_B - 1) * Pyrethroid),
              pbo.PBO = mean(m_pbo_east * PBO_east),
              dual.Pyrethroid = mean(m_dual * Pyrethroid),
              dual.Chlorfenapyr = mean(m_dual * Chlorfenapyr), .groups = "drop") %>%
    pivot_longer(-x, names_to = c("net", "part"), names_sep = "\\.", values_to = "hazard") %>%
    mutate(net = lab3(net), part = factor(part, c("PBO", "Pyrethroid, type difference", "Pyrethroid", "Chlorfenapyr")))
  w <- h3 %>% group_by(x) %>% summarise(H = mean(west_pbo), .groups = "drop") %>% mutate(net = lab3("pbo"))
  stopifnot(mean(h3$ell_B) >= 1)
  hm <- max(s %>% group_by(net, x) %>% summarise(H = sum(hazard), .groups = "drop") %>% pull(H), w$H)
  hmx <- if (hm < 2.2) 2.2 else if (hm < 4) 4 else ceiling(hm * 1.05)
  ggplot(s, aes(x, hazard, fill = part)) + geom_area(colour = NA) +
    geom_line(data = w, aes(x, H), inherit.aes = FALSE, linetype = "11", linewidth = 0.6, colour = grey(0.2)) +
    facet_wrap(~ net, nrow = 1, drop = FALSE) +
    scale_fill_manual(values = part_cols, name = NULL, breaks = names(part_cols)) +
    scale_y_continuous(limits = c(0, hmx), expand = c(0, 0), name = "Killing hazard",
                       sec.axis = sec_axis(~ 1 - exp(-.x), name = "Killed by the net, 72 h",
                                           breaks = if (hmx > 3) c(0.5, 0.9, 0.99) else c(0.1, 0.2, 0.3, 0.4, 0.5, 0.6, 0.7, 0.8),
                                           labels = scales::percent)) + theme_fig + no_strips
}
rk <- three(h_k, k); rt <- three(h_t, t)
save_fig((killed3(rk) + x_pct) / (stack3(rk) + x_pct), paste0("resistance_", FIT, ".png"), columns = 3)
save_fig((killed3(rt) + x_age) / (stack3(rt) + x_age), paste0("age_", FIT, ".png"), columns = 3)
q <- function(x) sprintf("%.2f [%.2f, %.2f]", median(x), quantile(x, 0.025), quantile(x, 0.975))
cat(FIT, ": ell_B", q(p$ell_B), "; phi west", q(p$phi), "; phi east", q(p$phi_E), "; half-lives (y) pyrethroid",
    q(p$T_pyr), ", PBO", q(p$T_PBO), ", chlorfenapyr", q(p$T_chl), "\n")
cat("bioassay mortality for the fit-to-data age row:", scales::percent(k_age, 0.1), "(", nrow(age_arms), "arms in",
    length(aged_trials), "trials,", sum(is.na(age_arms$k)), "without bioassays )\n")
