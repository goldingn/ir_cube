# ARCHIVED SNAPSHOT (copied 5 Dec 2026 from the working folder ~/ir_cube_checks/2026-11-30_epi_impact; not rerun since).
# Paths below are the working-folder originals; to rerun, repoint them with analysis/hut_model/paths.R (HUT, HUT_OUT).
# New-net arms of one net type (second argument: pyrethroid, default, or dual; dual-AI curves at arm effect zero) against bioassay mortality, 24 h and 72 h side by side, under a fit (argument; default the
# linear form without PBO arms, v5_ell_dual0_drop_pbo), 2 Dec 2026. As the fit-to-data rows of plot_net_types.R: hut
# mortality at the typical exposure and background (trial and site effects zero), posterior mean and 95% interval;
# arms at the posterior mean of their population's bioassay mortality for the net's pyrethroid, lines its 95% interval,
# open points populations without bioassays. Writes figures/pyr_24_72_<fit>.png.
source("/home/nick/ir_cube_checks/2026-11-30_epi_impact/dual_ai/joint_v5/common.R")
args <- c(commandArgs(TRUE), "v5_ell_dual0_drop_pbo", "pyrethroid")
name <- args[1]; net <- args[2]                           # net type: pyrethroid or dual
use_data_of_fit(name)                                     # data_v6 for a "_d6" fit
net_col <- c(pyrethroid = "#56B1F7", dual = "#AE017E")[[net]]
pyr_form <- coalesce(as.integer(str_match(name, "_form(\\d)")[, 2]), 0L)
drop_pbo <- str_detect(name, "drop_pbo")
arms <- read_csv(file.path(DATA, "arms.csv"), show_col_types = FALSE)
sdat <- stan_data_v5(modifyList(default_opts_v5, list(drop_pbo = as.numeric(drop_pbo))))
pyr_arms <- arms %>% filter(!drop_pbo | type != "pbo") %>% mutate(lat = sdat$lat_a) %>%
  filter(type == net, age_years == 0) %>% mutate(has_bio = lat %in% sdat$lat_b)
d <- readRDS(file.path(V5, "fits", paste0(name, ".rds")))$draws
d <- map(d, ~ if (length(dim(.x)) == 1) as.vector(.x) else .x)
i <- round(seq(1, length(d$alpha), length.out = 1000))
k_draws <- d$k[i, ]
points <- bind_rows(lapply(c(24, 72), function(h) {
  pyr_arms %>% filter(!is.na(.data[[paste0("d", h)]])) %>%
    mutate(time = paste(h, "h"), m = .data[[paste0("d", h)]] / n, x = colMeans(k_draws)[lat],
           xmin = apply(k_draws, 2, quantile, 0.025)[lat], xmax = apply(k_draws, 2, quantile, 0.975)[lat])
}))
k_grid <- if (pyr_form == 3) seq(0, 0.99, by = 0.01) else seq(0, 1, by = 0.01)   # log-hazard form: infinite at k = 1
p <- tibble(bg = exp(d$alpha)[i], delta0 = d$delta0[i], kappa = d$kappa[i], eta0 = d$eta0[i], eta1 = d$eta1[i],
            a = as.vector(d$a_probit %||% NA)[i], b = as.vector(d$b_probit %||% NA)[i],
            chl = if (net == "dual") d$eta_chl[i] else 0, ell = if (net == "dual") as.vector(d$ell_D)[i] else 1)
curves <- crossing(p, k = k_grid) %>%
  mutate(H = if_else(rep(pyr_form == 3, n()), exp(a + b * qnorm(k)), eta0 + eta1 * k) * ell + chl,
         `24 h` = 1 - exp(-bg) * (1 - H / (H + kappa) * -expm1(-H)), `72 h` = 1 - exp(-(1 + delta0) * bg - H)) %>%
  pivot_longer(c(`24 h`, `72 h`), names_to = "time", values_to = "m") %>%
  group_by(time, x = k) %>% summarise(mean = mean(m), lo = quantile(m, 0.025), hi = quantile(m, 0.975), .groups = "drop")
fig <- ggplot(curves, aes(x)) +
  geom_linerange(data = points, aes(y = m, xmin = xmin, xmax = xmax), colour = grey(0.8), linewidth = 0.25) +
  geom_point(data = points, aes(y = m, size = n, shape = has_bio), colour = grey(0.6), fill = "white", stroke = 0.4) +
  geom_ribbon(aes(ymin = lo, ymax = hi), fill = net_col, alpha = 0.25) +
  geom_line(aes(y = mean), colour = net_col, linewidth = 0.7) +
  facet_wrap(~ time) + scale_shape_manual(values = c(`TRUE` = 16, `FALSE` = 21), guide = "none") +
  scale_size_area(max_size = 2.5, guide = "none") +
  scale_x_continuous(labels = scales::percent, expand = c(0, 0), name = "Bioassay mortality") +
  scale_y_continuous(labels = scales::percent, limits = c(0, 1), expand = c(0, 0), name = "Hut mortality") +
  theme_classic(base_size = 9) +
  theme(strip.background = element_blank(), strip.text = element_text(face = "bold", size = 9),
        panel.spacing.x = unit(2, "lines"))
ggsave(file.path(V5, "figures", paste0(net, "_24_72_", name, ".png")), fig, width = 6.4, height = 3, dpi = 300, bg = "white")
print(count(points, time, has_bio))
