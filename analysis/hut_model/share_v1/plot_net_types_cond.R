# MAIN FIGURE SET (Nick, 3 Dec 2026). share_v1: the joint_v5 supplementary figure set (plot_net_types.R) for the conditional-share fits (3 Dec 2026):
# f3a_log (log-hazard k form: pyrethroid hazard exp(a + b Phi^-1(k)) 2^(-t / T_pyr); PBO phi eta1 (1 - k) 2^(-t / T_PBO))
# and f3a_pow (power form: pyrethroid (eta0 + eta1 k^gamma_k) 2^(-t / T_pyr); PBO phi eta1 (1 - k^gamma_k) 2^(-t / T_PBO)).
# Layout, styling, net columns and semantics as joint_v5/plot_net_types.R; only the predictions differ. Conditional
# share model at the typical trial (site, trial, arm and share trial effects zero): hut mortality by 72 h
# 1 - exp(-(e^alpha + H)), by 24 h plogis(beta_t + gamma_t t) (1 - exp(-(e^alpha + H))), t net age (years), beta_t,
# gamma_t by net type. Chlorfenapyr eta_chl 2^(-t / T_chl); nets: pyrethroid-only lambda_pyr, PBO ell_B lambda_pyr +
# PBO, dual-AI ell_D lambda_pyr + chlorfenapyr (ell_D = 1 in these fits). Log-hazard curves stop at k = 99% (hazard
# infinite at k = 1); power curves go to 100%. f3a_spl (monotone spline, pyr_form 5): pyrethroid exp(s(k)) 2^(-t / T_pyr),
# PBO phi (lambda_pyr(1) - lambda_pyr(k)) 2^(-t / T_PBO), to 100%.
# - Data and curve figures (fit_, popdev_; Nick 3 Dec 2026): non-deltamethrin nets (arms and curves, delta off);
#   *_deltamethrin.png the same for deltamethrin nets (curves with exp(delta) on the pyrethroid and PBO-restored hazards).
# - Fit to data (fit_<fit>.png): hut mortality (background included), posterior mean and 95% interval, against k for
#   new nets at 24 h and at 72 h, with the new-net arms that report that time point at the posterior mean of their
#   population's fitted k, a horizontal line spanning its 95% interval (open points: no own bioassay of the population,
#   k from the bioassay model and nearby bioassays); and at 72 h against t at the median bioassay mortality of the arms
#   in trials that tested aged nets (those trials' arms pooled by trial, product and age, joined by trial and product).
#   Style C (3 Dec, Nick): every data point also has a vertical Jeffreys 95% interval of its raw proportion; the data
#   are drawn first, then the 95% ribbon on top at alpha 0.7 with its fill chosen so that over white it renders the
#   ribbon colour at alpha 0.25 (per channel c = (t - (1 - a)) / a, t = 0.75 + 0.25 net colour), then the mean line.
#   Age row: open points are trial-product series whose population has no bioassay.
# - Population deviation (popdev_<fit>.png, style F): new nets, 24 h and 72 h by net type. Per arm a 30% normal
#   ellipse of the posterior joint of (population k, the arm's fitted mortality at that time with all effects); grey
#   raw point (x: pooled own bioassays for the net's pyrethroid, else all the population's; posterior-mean k when the
#   population has none (open); y: d/n) joined by a solid line to the ellipse centre; dashed line from the centre to
#   the typical-trial mortality averaged over the population's k draws. Typical curve and ribbon (alpha 0.25) beneath.
# - Model behaviour (resistance_<fit>.png against k for new nets; age_<fit>.png against t at k = 50%; main layout, Nick
#   3 Dec 2026): no data and no background; three columns, pyrethroid-only, pyrethroid-PBO, dual-AI, all deltamethrin
#   nets (pyrethroid and PBO-restored hazards times exp(delta)), PBO at East African sites (phi_E). Top row: proportion
#   killed by the net by 72 h, 1 - exp(-hazard), posterior mean and 95% interval; bottom row: posterior means of the
#   killing hazards, stacked (top to bottom: PBO, pyrethroid type difference [the (ell - 1) part of the pyrethroid hazard of a PBO or dual-AI net, ell_B or ell_D: a difference in the pyrethroid's effect in that net type (concentration, bioavailability, design), not extra chemical], pyrethroid, chlorfenapyr), proportion killed on the
#   right-hand axis. Dotted: the non-deltamethrin net's posterior mean (top) and top of its hazard stack (bottom), for
#   PBO non-deltamethrin at West and Central African sites (phi). delta from the fit (delta_k), else the value in the
#   environment variable DELTA (default 0: no deltamethrin effect, dotted on solid).
source(file.path(Sys.getenv("HUT_DIR", "analysis/hut_model"), "paths.R"))
source(file.path(HUT, "joint_v5/common.R"))
suppressMessages(library(patchwork))
# fits without PBO arms (the k-form tests: linear, and the log-hazard sensitivity form) are drawn without the PBO
# columns. Log-hazard form: the pyrethroid hazard exp(a + b Phi^-1(k)) 2^(-t / T_pyr), infinite at k = 1, so its
# curves stop at k = 95%
SV <- file.path(HUT, "share_v1")
source(file.path(SV, "pyr_hazard.R"))   # spline_basis()
fits <- c(f3a_log = "f3a_log", f3a_pow = "f3a_pow", f3a_spl = "f3a_spl", f3a_splT = "f3a_splT", f3a_splP = "f3a_splP", f3a_splPD = "f3a_splPD", f3a_splPY = "f3a_splPY", f3a_splPM = "f3a_splPM", f3a_splPYD = "f3a_splPYD", f3a_splPE = "f3a_splPE", f3a_splPDE = "f3a_splPDE", f3a_splPEN = "f3a_splPEN", f3a_splPDEN = "f3a_splPDEN", f3a_splPDEN_v7 = "f3a_splPDEN_v7", f3a_splPDENL_v7 = "f3a_splPDENL_v7")
# environment HUT=1: the fit_* figures only, points shaped by hut design (results/hut_design_trials.csv; filled: own
# bioassay, open: none), written as fit_hut_<fit>.png
HUT_FIG <- Sys.getenv("HUT") == "1"   # (HUT is the code root, paths.R)
# PITFLAG=1: only the pyrethroid-only fit panels (fit_<fit>_pitflag.png), with red circles round the arms whose new-trial
# PIT (results/pit_<fit>.csv, pit_hist.R) is below 0.1 or above 0.9: 72 h deaths on the 72 h and age rows, 24 h deaths
# of 24 h-only arms on the 24 h row
PITFLAG <- Sys.getenv("PITFLAG") == "1"
# RESID=1: only the residual version of the fit figure (fit_resid_<fit>.png): all arms (every pyrethroid), aged-net arms
# unpooled, red circles round arms whose new-trial PIT (results/pit_<fit>.csv) is outside the central 95%, and per
# panel a KS test of its PITs against uniform (resid_tests.R) in the title, the panel tinted orange (p < 0.05) or red
# (below the min-p threshold for familywise error 0.05 over the figure's 12 panels). PITs: 24 h row, 24 h deaths of
# 24 h-only arms and 24 h deaths given 72 h of arms with both; 72 h and age rows, 72 h deaths. Untreated arms (no curve)
# are not shown. Curves at delta = 0 and nu = 0.
RESID <- Sys.getenv("RESID") == "1"
# data version: data_v7 when the fits asked for are _v7 fits (fit_data.R), else data_v6; one version per run
source(file.path(SV, "fit_data.R"))
V7 <- length(commandArgs(TRUE)) > 0 && all(grepl("_v7(_tnet|_feed[a-z0-9]*)?$", commandArgs(TRUE)))
stopifnot(!length(commandArgs(TRUE)) || V7 || !any(grepl("_v7(_tnet|_feed[a-z0-9]*)?$", commandArgs(TRUE))))
fd <- fit_data(if (V7) commandArgs(TRUE)[1] else "f3a_splP")
# HL (default PermaNet Dual): that product's arms marked with a blue square on the fit figures
HL <- Sys.getenv("HL", "PermaNet Dual")
hl_arms <- read_csv(fd$key, show_col_types = FALSE) %>% filter(product == HL) %>% pull(arm_id)
source(file.path(SV, "resid_tests.R"))
hut_lv <- c("West African", "East African", "Ifakara", "Not known")
hut_tab <- fd$hut
hut_of <- function(tr) factor(coalesce(hut_tab$hut_design[match(tr, hut_tab$trial)], "Not known"), hut_lv)
hut_shapes <- c(`West African.TRUE` = 16, `West African.FALSE` = 1, `East African.TRUE` = 17, `East African.FALSE` = 2,
                `Ifakara.TRUE` = 15, `Ifakara.FALSE` = 0, `Not known.TRUE` = 4, `Not known.FALSE` = 4)
# argument: fits to draw (default all)
if (length(commandArgs(TRUE))) fits <- setNames(commandArgs(TRUE), commandArgs(TRUE))
if (V7) {   # data_v7: arm order and latent indices from the fit's own Stan data
  DATA <- fd$dir; sd <- readRDS(file.path(SV_OUT, "runpod/data", paste0(commandArgs(TRUE)[1], ".rds")))
} else {
  use_data_of_fit("x_d6")   # data_v6, as the share_v1 fits
  sd <- readRDS(file.path(SV_OUT, "runpod/data/f3a_log.rds"))   # arm order and latent indices (identical in f3a_pow)
  stopifnot(identical(sd$lat_a, readRDS(file.path(SV_OUT, "runpod/data/f3a_pow.rds"))$lat_a))
}
nets <- c(pyrethroid = "Pyrethroid-only", pbo_west = "PBO, West and Central", pbo_east = "PBO, East",
          dual = "Dual-AI")
net_cols <- setNames(c("#56B1F7", "#8279BE", "#8279BE", "#AE017E"), nets)
part_cols <- c(Pyrethroid = "#56B1F7", `Pyrethroid, type difference` = "#B9DDFB", PBO = "#8279BE", Chlorfenapyr = "#AE017E")
k_grid <- seq(0, 1, by = 0.01); t_grid <- seq(0, 3, by = 0.05)
k_behaviour <- 0.5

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
  sdat <- sd; stopifnot(nrow(arms) == sdat$A, all(arms$age_years == sdat$age_a))
  arms %>% mutate(lat = sdat$lat_a, a = row_number()) %>%
    filter(type != "untreated", age_years == 0) %>%
  mutate(population = trials$population[match(trial, trials$trial)],
         east = east_sites()[match(trials$site[match(trial, trials$trial)], unique(trials$site))] == 1,
         net = factor(nets[if_else(type == "pbo", if_else(east, "pbo_east", "pbo_west"), type)], levels = nets),
         has_bio = lat %in% sdat$lat_b, dm = coalesce(pyrethroid == "deltamethrin", FALSE))
}
# the new-net arms reporting time point h (24 or 72), at their fitted k (draws x latents)
new_points <- function(k_draws, h, dm = FALSE) {
  new_all %>% filter(!is.na(.data[[paste0("d", h)]]), is.na(.env$dm) | .data$dm == .env$dm) %>%
    mutate(dd = .data[[paste0("d", h)]], m = dd / n, x = colMeans(k_draws)[lat],
           xmin = apply(k_draws, 2, quantile, 0.025)[lat], xmax = apply(k_draws, 2, quantile, 0.975)[lat])
}
aged_trials <- obs %>% filter(age_years > 0) %>% pull(trial) %>% unique()
age_arms <- obs %>% filter(trial %in% aged_trials) %>% mutate(dm = coalesce(pyrethroid == "deltamethrin", FALSE))
k_age <- median(age_arms$k, na.rm = TRUE)
# arms of the same trial, product and age pooled for display (dm: deltamethrin nets)
age_points <- age_arms %>% mutate(hut = hut_of(trial)) %>% group_by(trial, product, net, hut, dm, x = age_years) %>%
  summarise(dd = sum(d72), m = sum(d72) / sum(n), n = sum(n), has_bio = !all(is.na(k)), .groups = "drop")

# Survey product weights (procurement/survey_product_weights.csv: product shares within each net type, DHS/MIS 2017-22
# pooled). A net type's curves are the weighted average over its products of the proportion killed, each product's net
# hazard H with the part S its effect scales multiplied by exp(nu_p): H + (exp(nu_p) - 1) S (S = H with prod_net = 1;
# without prod_net, the pyrethroid and PBO-restored hazards). Products not in the hut data get a new draw nu ~ N(0,
# sigma_nu^2). Fits without a product effect: nu = 0, the type's curve. The stacked hazards are scaled by the effective
# multiplier -log(1 - weighted proportion killed by the net) / H, per draw.
wts <- read_csv(file.path(SV, "../procurement/survey_product_weights.csv"), show_col_types = FALSE) %>%
  filter(type %in% c("Pyrethroid-only", "PBO", "Dual-AI")) %>%
  mutate(tk = c(`Pyrethroid-only` = "pyr", PBO = "pbo", `Dual-AI` = "dual")[type])
pidx <- read_csv(fd$index, show_col_types = FALSE)
stopifnot(all(wts$product[wts$in_huts] %in% pidx$product))
W <- map(split(wts, wts$tk), \(w) w$weight / sum(w$weight))
# weighted proportion killed, background B: sum_p w_p (1 - exp(-B - H - (exp(nu_p) - 1) S))
wkill <- function(draw, B, H, S, tk) {
  nu <- NU[[tk]]; w <- W[[tk]]; out <- 0
  for (q in seq_along(w)) out <- out + w[q] * (1 - exp(-B - H - expm1(nu[draw, q]) * S))
  out
}
# hazards, and the proportion killed with (hut_*) and without (net_*) background mortality
# dm: deltamethrin nets, pyrethroid and PBO-restored hazards times exp(delta)
hazards <- function(p, k, t, dm = FALSE) {
  crossing(p, k = k, t = t) %>%
    mutate(lam = lam_k(draw, k), f = if (dm) exp(delta) else 1, Pyrethroid = f * 2^(-t / T_pyr) * lam,
           PBO_west = f * phi * pbo_k(draw, k, lam) * 2^(-t / T_PBO),
           PBO_east = f * phi_E * pbo_k(draw, k, lam) * 2^(-t / T_PBO), Chlorfenapyr = eta_chl * 2^(-t / T_chl),
           H_pyrethroid = Pyrethroid, H_pbo_west = ell_B * Pyrethroid + PBO_west,
           H_pbo_east = ell_B * Pyrethroid + PBO_east, H_dual = ell_D * Pyrethroid + Chlorfenapyr,
           S_dual = if (whole) H_dual else ell_D * Pyrethroid,
           net_pyrethroid = wkill(draw, 0, H_pyrethroid, H_pyrethroid, "pyr"),
           net_pbo_west = wkill(draw, 0, H_pbo_west, H_pbo_west, "pbo"), net_pbo_east = wkill(draw, 0, H_pbo_east, H_pbo_east, "pbo"),
           net_dual = wkill(draw, 0, H_dual, S_dual, "dual"),
           hut_pyrethroid = wkill(draw, Background, H_pyrethroid, H_pyrethroid, "pyr"),
           hut_pbo_west = wkill(draw, Background, H_pbo_west, H_pbo_west, "pbo"),
           hut_pbo_east = wkill(draw, Background, H_pbo_east, H_pbo_east, "pbo"),
           hut_dual = wkill(draw, Background, H_dual, S_dual, "dual"),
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
fit_row <- function(s, points, x_scale, h = 72, join = FALSE, tests = NULL) {
  k_points <- "xmin" %in% names(points)
  ggplot(s, aes(x)) +
    (if (!is.null(tests)) geom_rect(data = filter(tests, fail != "Passes") %>% select(net, fail) %>% mutate(tint = I(fail_fill[as.character(fail)])),
                                    aes(xmin = -Inf, xmax = Inf, ymin = -Inf, ymax = Inf, fill = tint), alpha = 0.5, inherit.aes = FALSE)) +
    (if (join) geom_line(data = points, aes(y = m, group = paste(trial, product)), colour = grey(0.82),
                         linewidth = 0.3)) +
    (if (k_points) geom_linerange(data = points, aes(y = m, xmin = xmin, xmax = xmax), colour = grey(0.8),
                                  linewidth = 0.25)) +
    geom_linerange(data = mutate(points, ylo = qbeta(0.025, dd + 0.5, n - dd + 0.5), yhi = qbeta(0.975, dd + 0.5, n - dd + 0.5)),
                   aes(ymin = ylo, ymax = yhi), colour = grey(0.8), linewidth = 0.25) +
    (if (HUT_FIG) geom_point(data = mutate(points, hs = paste(hut, if (k_points) has_bio else TRUE, sep = ".")),
                         aes(y = m, size = n, shape = hs), colour = grey(0.35), stroke = 0.5) else
      geom_point(data = points, aes(y = m, size = n, shape = has_bio), colour = grey(0.6), fill = "white", stroke = 0.4)) +
    (if (HUT_FIG) scale_shape_manual(values = hut_shapes, limits = names(hut_shapes), breaks = paste0(hut_lv, ".TRUE"), labels = hut_lv, name = NULL,
                                 drop = FALSE) else
      scale_shape_manual(values = c(`TRUE` = 16, `FALSE` = 21), guide = "none")) +
    (if ("arm_id" %in% names(points)) geom_point(data = filter(points, arm_id %in% hl_arms), aes(y = m), shape = 22, size = 4.8,
                                                  colour = "#08519C", fill = NA, stroke = 0.7)) +
    (if ("flag" %in% names(points)) geom_point(data = filter(points, flag), aes(y = m), shape = 21, size = 4.2,
                                                colour = "red", fill = NA, stroke = 0.7)) +
    curve_layers(top = TRUE) + x_scale + y_pct(paste0("Hut mortality, ", h, " h")) +
    scale_size_area(max_size = 2.5, guide = "none") + theme_fig +
    (if (!is.null(tests)) facet_wrap(~ net, nrow = 1, drop = FALSE,
                                     labeller = as_labeller(setNames(sprintf("%s\nn = %d, p = %s", tests$net, tests$n, fmt_p(tests$p)),
                                                                     as.character(tests$net)))))
}
# population deviation row (style F) at time h: ellipses, raw points, sample and population deviation lines
popdev_row <- function(s, h, dm = FALSE) {
  pts <- new_all %>% filter(!is.na(.data[[paste0("d", h)]]), .data$dm == .env$dm) %>%
    left_join(k_same %>% rename(k_raw = k), by = c("population", "pyrethroid" = "insecticide")) %>%
    left_join(k_any, by = "population") %>%
    mutate(y = .data[[paste0("d", h)]] / n, ex = colMeans(k_draws)[lat],
           x_raw = if_else(has_bio, coalesce(k_raw, k_any), ex))
  fitted <- function(r) { m72 <- -expm1(-L72[, pts$a[r]]); if (h == 72) m72 else plogis(lf[, pts$a[r]]) * m72 }
  typical <- function(r) {
    kv <- k_draws[, pts$lat[r]]; draw <- seq_along(kv); lam <- lam_k(draw, kv); f <- if (dm) exp(p$delta) else 1
    H <- switch(pts$type[r], pyrethroid = f * lam,
                pbo = f * (p$ell_B * lam + (if (pts$east[r]) p$phi_E else p$phi) * pbo_k(draw, kv, lam)),
                dual = p$ell_D * f * lam + p$eta_chl)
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
ell_draws <- function(d, i) if (length(d$ell_D) == 0) rep(1, length(i)) else as.vector(d$ell_D)[i]
save_fig <- function(plot, name, height = 5.2, columns = 4) {
  ggsave(file.path(SV_OUT, "figures", name), plot + plot_annotation(tag_levels = "A"),
         width = 1.5 + 1.9 * columns, height = height, dpi = 300, bg = "white")
}

for (fit in names(fits)) {
  pyr_form <- c(f3a_log = 3L, f3a_pow = 4L, f3a_spl = 5L, f3a_splT = 5L, f3a_splP = 5L, f3a_splPD = 5L, f3a_splPY = 5L, f3a_splPM = 5L, f3a_splPYD = 5L, f3a_splPE = 5L, f3a_splPDE = 5L, f3a_splPEN = 5L, f3a_splPDEN = 5L, f3a_splPDEN_v7 = 5L, f3a_splPDENL_v7 = 5L, f3a_splPDENL_v7_tnet = 5L, f3a_splPDENL_v7_feed = 5L, f3a_splPDENL_v7_feedsplit = 5L, f3a_splPDENL_v7_feedonly = 5L, f3a_splPDENL_v7_feedexit = 5L, f3a_splPDENL_v7_feedhz = 5L, f3a_splPDENL_v7_feedhz2 = 5L, f3a_splPDENL_v7_feedpw = 5L, f3a_splPDENL_v7_feedpw2 = 5L, f3a_splPDENL_v7_feedpw3 = 5L, f3a_splPDENL_v7_feedpw3t = 5L, f3a_splPDENL_v7_feedpw3nn = 5L, f3a_splPDENL_v7_feedpw3d = 5L, f3a_splPDENL_v7_feedpw3r = 5L, f3a_splPDENL_v7_feedpw3ro = 5L, f3a_splPDENL_v7_feedro = 5L)[[fit]]
  drop_pbo <- FALSE
  new_all <- new_arm_table(drop_pbo)
  k_grid <- if (pyr_form == 3) seq(0, 0.99, by = 0.01) else seq(0, 1, by = 0.01)
  # the plotted nets: without PBO when the fit had no PBO arms
  keep <- function(x) if (drop_pbo) x %>% filter(!str_detect(net, "PBO")) %>% mutate(net = droplevels(net)) else x
  d <- readRDS(file.path(SV_OUT, "fits", paste0(fits[[fit]], ".rds")))$draws
  i <- round(seq(1, length(d$alpha), length.out = 1000))
  d <- map(d, ~ if (length(dim(.x)) == 1) as.vector(.x) else .x)   # rstan 1-d arrays to vectors
  # j_f3a_splT saved no delta_k: recovered exactly from its fitted hazards (recover_delta.R)
  dfile <- file.path(SV_OUT, "fits", paste0(fits[[fit]], "_delta.rds"))
  if (is.null(d$delta_k) && file.exists(dfile)) d$delta_k <- readRDS(dfile)
  k_draws <- d$k[i, ]
  # unused-net pyrethroid hazard lam_k(draw, k) and PBO hazard per unit phi pbo_k(draw, k, lam) of the k form
  if (pyr_form == 5) {
    cs <- d$c_spl[i, ]; lam1 <- exp(cs[, ncol(cs)])
    lam_k <- function(draw, k) exp(rowSums(cs[draw, , drop = FALSE] * spline_basis(k, ncol(cs))))
    pbo_k <- function(draw, k, lam) lam1[draw] - lam
  } else {
    pa <- (d$a_probit %||% rep(NA, length(d$alpha)))[i]; pb <- (d$b_probit %||% rep(NA, length(d$alpha)))[i]
    e0 <- d$eta0[i]; e1 <- d$eta1[i]; gk <- (d$gamma_k %||% rep(1, length(d$alpha)))[i]
    lam_k <- function(draw, k) if (pyr_form == 3) exp(pa[draw] + pb[draw] * qnorm(k)) else e0[draw] + e1[draw] * k^gk[draw]
    pbo_k <- function(draw, k, lam) e1[draw] * (1 - k^(if (pyr_form == 3) 1 else gk[draw]))
  }
  stopifnot(ncol(d$gamma_f) == 3, ncol(d$beta_f) == 4)
  p <- tibble(draw = seq_along(i), Background = exp(d$alpha)[i], gamma_k = (d$gamma_k %||% rep(1, length(d$alpha)))[i],
              beta_pyr = d$beta_f[i, 2], beta_pbo = d$beta_f[i, 3], beta_dual = d$beta_f[i, 4],
              gamma_pyr = d$gamma_f[i, 1], gamma_pbo = d$gamma_f[i, 2], gamma_dual = d$gamma_f[i, 3], eta0 = d$eta0[i],
              eta1 = d$eta1[i], eta_chl = d$eta_chl[i], phi = d$phi[i], phi_E = (d$phi_E %||% d$phi)[i],
              a_probit = (d$a_probit %||% NA)[i], b_probit = (d$b_probit %||% NA)[i], ell_B = d$ell_B[i], ell_D = ell_draws(d, i),
              T_pyr = d$T_half[i, 1], T_PBO = d$T_half[i, 2], T_chl = d$T_half[i, 3],
              delta = if (is.null(d$delta_k)) rep(as.numeric(Sys.getenv("DELTA", "0")), length(i)) else as.vector(d$delta_k)[i])
  L72 <- d$L72[i, ]; lf <- d$lf[i, ]   # arms' fitted 72 h hazard and logit share, all effects (popdev figure)
  # product effects per draw for each net type's survey products (columns in the order of W)
  sdf <- readRDS(file.path(SV_OUT, "runpod/data", paste0(fits[[fit]], ".rds")))
  nu_on <- isTRUE(sdf$product_eff == 1); whole <- isTRUE(sdf$prod_net == 1)
  set.seed(11)
  NU <- map(split(wts, wts$tk), \(w) do.call(cbind, lapply(seq_len(nrow(w)), \(q)
    if (!nu_on) rep(0, length(i)) else if (w$in_huts[q]) d$sigma_nu[i] * d$z_nu[i, pidx$p[match(w$product[q], pidx$product)]]
    else d$sigma_nu[i] * (if (is.null(d$nu_re)) rnorm(length(i)) else rt(length(i), df = as.vector(d$nu_re)[i])))))
  rm(d); invisible(gc())
  h_k <- hazards(p, k_grid, 0); h_age <- hazards(p, k_age, t_grid); h_t <- hazards(p, k_behaviour, t_grid)

  if (PITFLAG) {
    pit <- read_csv(file.path(SV_OUT, "results", paste0("pit_", fit, ".csv")), show_col_types = FALSE) %>%
      filter(level == "New trial", type == "Pyrethroid-only", pit < 0.1 | pit > 0.9)
    f72 <- pit$arm[pit$quantity == "72 h deaths"]; f24 <- pit$arm[pit$quantity == "24 h deaths (24 h-only arms)"]
    print(pit %>% left_join(arms %>% select(arm = arm_id, trial, product, n, d24, d72, age_years), by = "arm") %>%
            select(arm, trial, product, age_years, n, d24, d72, quantity, pit) %>% arrange(quantity, pit), n = 50, width = 200)
    pyr <- function(x) x %>% filter(net == nets[["pyrethroid"]]) %>% mutate(net = droplevels(net))
    agef <- arms %>% filter(arm_id %in% f72) %>% distinct(trial, product, x = age_years) %>% mutate(flag = TRUE)
    save_fig((fit_row(pyr(mortality(h_k, k, "hut24")), pyr(new_points(k_draws, 24) %>% mutate(flag = arm_id %in% f24)), x_pct, h = 24) +
                theme(axis.title.x = element_blank())) /
               (fit_row(pyr(mortality(h_k, k, "hut")), pyr(new_points(k_draws, 72) %>% mutate(flag = arm_id %in% f72)), x_pct) + no_strips) /
               (fit_row(pyr(mortality(h_age, t, "hut")), pyr(age_points %>% left_join(agef, by = c("trial", "product", "x")) %>%
                                                             mutate(flag = coalesce(flag, FALSE))), x_age, join = TRUE) + no_strips),
             paste0("fit_", fit, "_pitflag.png"), height = 7.6, columns = 1)
    next
  }
  if (RESID) {
    pit <- read_csv(file.path(SV_OUT, "results", paste0("pit_", fit, ".csv")), show_col_types = FALSE) %>%
      filter(level == "New trial") %>% mutate(r = row_number())
    pick <- function(pts, q) pts %>% left_join(pit %>% filter(quantity %in% q) %>% select(arm_id = arm, pit, r), by = "arm_id") %>%
      mutate(flag = coalesce(pit < 0.025 | pit > 0.975, FALSE))
    p24 <- pick(new_points(k_draws, 24, NA), c("24 h deaths (24 h-only arms)", "24 h deaths given 72 h"))
    p72 <- pick(new_points(k_draws, 72, NA), "72 h deaths")
    pag <- pick(age_arms %>% transmute(arm_id, trial, product, net, x = age_years, dd = d72, n, m = d72 / n, has_bio = !is.na(k)),
                "72 h deaths")
    stopifnot(!anyDuplicated(p24$arm_id), !anyDuplicated(p72$arm_id), !anyDuplicated(pag$arm_id))
    rows <- list(`24 h` = p24, `72 h` = p72, Age = pag)
    tests <- imap_dfr(rows, \(pts, row) pts %>% filter(!is.na(r)) %>% group_by(net) %>%
                        summarise(idx = list(r), .groups = "drop") %>% complete(net, fill = list(idx = list(integer(0)))) %>%
                        mutate(row = row)) %>% filter(lengths(idx) > 0) %>% test_groups(pit$pit)
    thr <- attr(tests, "threshold")
    write_csv(tests %>% select(row, net, n, p, fail), file.path(SV_OUT, "results", paste0("fit_resid_tests_", fit, ".csv")))
    print(tests %>% select(row, net, n, p, fail) %>% mutate(p = signif(p, 2)))
    cat("min-p threshold", signif(thr, 3), "; 24 h row arms without a PIT (24 h and 72 h reported, 0 deaths by 72 h):", sum(is.na(p24$r)), "\n")
    tr <- function(rw) filter(tests, row == rw)
    g <- (fit_row(mortality(h_k, k, "hut24"), p24, x_pct, h = 24, tests = tr("24 h")) + theme(axis.title.x = element_blank())) /
      fit_row(mortality(h_k, k, "hut"), p72, x_pct, tests = tr("72 h")) /
      fit_row(mortality(h_age, t, "hut"), pag, x_age, join = TRUE, tests = tr("Age")) +
      plot_annotation(tag_levels = "A", caption = sprintf(paste("Red circles: new-trial PIT outside the central 95%%.\nPanel tint: KS test of the panel's",
                                                                "PITs, orange p < 0.05, red p < %s (min-p threshold, familywise error 0.05 over 12 panels)."), fmt_p(thr)))
    ggsave(file.path(SV_OUT, "figures", paste0("fit_resid_", fit, ".png")), g, width = 1.5 + 1.9 * 4, height = 8.2, dpi = 300, bg = "white")
    next
  }
  if (HUT_FIG) {
    save_fig(((fit_row(keep(mortality(h_k, k, "hut24")), keep(new_points(k_draws, 24) %>% mutate(hut = hut_of(trial))), x_pct, h = 24) +
                theme(axis.title.x = element_blank())) /
               (fit_row(keep(mortality(h_k, k, "hut")), keep(new_points(k_draws, 72) %>% mutate(hut = hut_of(trial))), x_pct) + no_strips + guides(shape = "none")) /
               (fit_row(keep(mortality(h_age, t, "hut")), keep(age_points), x_age, join = TRUE) + no_strips + guides(shape = "none"))) +
               plot_layout(guides = "collect") & theme(legend.position = "bottom"),
             paste0("fit_hut_", fit, ".png"), height = 8, columns = 4)
    next
  }
  # data and curve figures: main (fit_, popdev_) non-deltamethrin nets; secondary (*_deltamethrin) deltamethrin nets
  for (dm in c(FALSE, TRUE)) {
    sfx <- if (dm) "_deltamethrin" else ""
    hk <- if (dm) hazards(p, k_grid, 0, dm = TRUE) else h_k; ha <- if (dm) hazards(p, k_age, t_grid, dm = TRUE) else h_age
    save_fig((fit_row(keep(mortality(hk, k, "hut24")), keep(new_points(k_draws, 24, dm)), x_pct, h = 24) +
                theme(axis.title.x = element_blank())) /
               (fit_row(keep(mortality(hk, k, "hut")), keep(new_points(k_draws, 72, dm)), x_pct) + no_strips) /
               (fit_row(keep(mortality(ha, t, "hut")), keep(filter(age_points, .data$dm == .env$dm)), x_age, join = TRUE) + no_strips),
             paste0("fit_", fit, sfx, ".png"), height = 7.6, columns = 4 - 2 * drop_pbo)
    pd <- ((popdev_row(keep(mortality(hk, k, "hut24")), 24, dm) + theme(axis.title.x = element_blank())) /
             (popdev_row(keep(mortality(hk, k, "hut")), 72, dm) + no_strips) | popdev_legend()) + plot_layout(widths = c(4, 0.7))
    ggsave(file.path(SV_OUT, "figures", paste0("popdev_", fit, sfx, ".png")), pd, width = 1.5 + 1.9 * 4 + 1.4, height = 5.4, dpi = 300, bg = "white")
  }
  cols3 <- c(`Pyrethroid-only` = "#56B1F7", `Pyrethroid-PBO` = "#8279BE", `Dual-AI` = "#AE017E")
  three <- function(h, x) {
    h %>% mutate(x = {{ x }}, f = exp(delta),
                 main_pyr = m_pyr * f * Pyrethroid, weak_pyr = m_pyr * Pyrethroid,
                 main_pbo = m_pbo_east * f * (ell_B * Pyrethroid + PBO_east), weak_pbo = m_pbo_west * (ell_B * Pyrethroid + PBO_west),
                 main_dual = m_dual * (f * ell_D * Pyrethroid + Chlorfenapyr), weak_dual = m_dual * (ell_D * Pyrethroid + Chlorfenapyr))
  }
  lab3 <- function(n) factor(c(pyr = "Pyrethroid-only", pbo = "Pyrethroid-PBO", dual = "Dual-AI")[n], names(cols3))
  killed3 <- function(h3) {
    s <- h3 %>% pivot_longer(starts_with("main_"), names_to = "net", names_prefix = "main_", values_to = "H") %>%
      group_by(net, x) %>% summarise(mean = mean(-expm1(-H)), lo = quantile(-expm1(-H), 0.025), hi = quantile(-expm1(-H), 0.975), .groups = "drop") %>%
      mutate(net = lab3(net))
    w <- h3 %>% pivot_longer(starts_with("weak_"), names_to = "net", names_prefix = "weak_", values_to = "H") %>%
      group_by(net, x) %>% summarise(mean = mean(-expm1(-H)), .groups = "drop") %>% mutate(net = lab3(net))
    ggplot(s, aes(x)) + geom_ribbon(aes(ymin = lo, ymax = hi, fill = net), alpha = 0.25) +
      geom_line(aes(y = mean, colour = net), linewidth = 0.7) +
      geom_line(data = w, aes(y = mean, colour = net), linewidth = 0.6, linetype = "11") +
      facet_wrap(~ net, nrow = 1, drop = FALSE) + scale_colour_manual(values = cols3, guide = "none") +
      scale_fill_manual(values = cols3, guide = "none") + y_pct("Killed by the net, 72 h") + theme_fig +
      theme(axis.title.x = element_blank())
  }
  stack3 <- function(h3) {
    s <- h3 %>% group_by(x) %>%
      summarise(pyr.Pyrethroid = mean(m_pyr * f * Pyrethroid),
                pbo.Pyrethroid = mean(m_pbo_east * f * Pyrethroid), `pbo.Pyrethroid, type difference` = mean(m_pbo_east * f * (ell_B - 1) * Pyrethroid),
                pbo.PBO = mean(m_pbo_east * f * PBO_east),
                dual.Pyrethroid = mean(m_dual * f * pmin(ell_D, 1) * Pyrethroid),
                `dual.Pyrethroid, type difference` = mean(m_dual * f * pmax(ell_D - 1, 0) * Pyrethroid),
                dual.Chlorfenapyr = mean(m_dual * Chlorfenapyr), .groups = "drop") %>%
      pivot_longer(-x, names_to = c("net", "part"), names_sep = "\\.", values_to = "hazard") %>%
      mutate(net = lab3(net), part = factor(part, c("PBO", "Pyrethroid, type difference", "Pyrethroid", "Chlorfenapyr")))
    w <- h3 %>% group_by(x) %>% summarise(pyr = mean(weak_pyr), pbo = mean(weak_pbo), dual = mean(weak_dual), .groups = "drop") %>%
      pivot_longer(-x, names_to = "net", values_to = "H") %>% mutate(net = lab3(net))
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
  cat("delta: mean", round(mean(p$delta), 3), "; phi (West)", round(mean(p$phi), 3), "; phi_E (East)", round(mean(p$phi_E), 3), "\n")
  rk <- three(h_k, k); rt <- three(h_t, t)
  save_fig((killed3(rk) + x_pct) / (stack3(rk) + x_pct), paste0("resistance_", fit, ".png"), columns = 3)
  save_fig((killed3(rt) + x_age) / (stack3(rt) + x_age), paste0("age_", fit, ".png"), columns = 3)
  q <- function(x) sprintf("%.2f [%.2f, %.2f]", median(x), quantile(x, 0.025), quantile(x, 0.975))
  cat(fit, ": ell_B", q(p$ell_B), "; ell_D", q(p$ell_D), "; phi west", q(p$phi), "; phi east", q(p$phi_E), "; half-lives (y) pyrethroid",
      q(p$T_pyr), ", PBO", q(p$T_PBO), ", chlorfenapyr", q(p$T_chl), "\n")
}
cat("bioassay mortality for the fit-to-data age row:", scales::percent(k_age, 0.1), "(", nrow(age_arms), "arms in",
    length(aged_trials), "trials,", sum(is.na(age_arms$k)), "without bioassays )\n")
