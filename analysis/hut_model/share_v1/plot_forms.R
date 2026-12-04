# share_v1: log-hazard vs power k form, both with the F2a share (linear net age by type). New pyrethroid-only and
# dual-AI nets, 24 h and 72 h, against k: both forms' curves (typical trial: all effects 0; mean and 95% interval) on the
# same axes, arms at their population's posterior mean k under the log-hazard fit (lines: 95% interval), Zeneti and
# Mabogini arms marked. Hut mortality of new nets at k = 0.5, 0.9, 0.99, 1 for both forms.
# Writes figures/forms_24_72_f2a.png, results/forms_hut_mortality_at_k.csv.
source(file.path(Sys.getenv("HUT_DIR", "analysis/hut_model"), "paths.R"))
suppressMessages(library(tidyverse))
m <- c(commandArgs(TRUE), "f2a")[1]   # share model: f2a or f3a (fits <m>_log and <m>_pow)
D <- HUT; SV <- file.path(D, "share_v1")
arms <- read_csv(file.path(D, "joint_v4/data_v6/arms.csv"), show_col_types = FALSE)
trials <- read_csv(file.path(D, "joint_v4/data_v6/trials.csv"), show_col_types = FALSE)
sd <- readRDS(file.path(SV_OUT, paste0("runpod/data/", m, "_log.rds")))
vec <- function(d) { for (v in names(d)) if (length(dim(d[[v]])) == 1) d[[v]] <- as.vector(d[[v]]); d }
fits <- list(`Log hazard` = vec(readRDS(file.path(SV_OUT, paste0("fits/", m, "_log.rds")))$draws),
             `Power` = vec(readRDS(file.path(SV_OUT, paste0("fits/", m, "_pow.rds")))$draws))
pyr_h <- function(d, k) if (!is.null(d$gamma_k)) d$eta0 + d$eta1 * k^d$gamma_k else exp(d$a_probit + d$b_probit * qnorm(k))
pbo_k <- function(d, k) if (!is.null(d$gamma_k)) 1 - k^d$gamma_k else 1 - k
net_lab <- c(pyrethroid = "Pyrethroid-only", dual = "Dual-AI")
site <- trials$site[match(arms$trial, trials$trial)]
kd <- fits$`Log hazard`$k
pts <- arms %>% mutate(lat = sd$lat_a, site = site) %>% filter(type %in% names(net_lab), age_years == 0) %>%
  mutate(x = colMeans(kd)[lat], xmin = apply(kd, 2, quantile, 0.025)[lat], xmax = apply(kd, 2, quantile, 0.975)[lat],
         marked = case_when(str_detect(site, "Zeneti") ~ "Zeneti", str_detect(site, "Mabogini") ~ "Mabogini", TRUE ~ "Other"))
pts <- bind_rows(pts %>% filter(!is.na(d24)) %>% mutate(time = "24 h", y = d24 / n),
                 pts %>% filter(!is.na(d72)) %>% mutate(time = "72 h", y = d72 / n)) %>% mutate(net = factor(net_lab[type], net_lab))
kg <- c(seq(0.005, 0.99, by = 0.005), 0.995, 0.999)
cur <- imap_dfr(fits, function(d, form) {
  i <- round(seq(1, length(d$alpha), length.out = 1000)); di <- map(d, ~ if (is.matrix(.x)) .x[i, , drop = FALSE] else .x[i])
  map_dfr(c(pyrethroid = 2, dual = 4), function(t) map_dfr(kg, function(k) {
    H <- pyr_h(di, k); if (t == 4) H <- di$ell_D * H + di$eta_chl
    m72 <- -expm1(-(exp(di$alpha) + H))
    tibble(k = k, time = c("24 h", "72 h"), v = list(plogis(di$beta_f[, t]) * m72, m72))
  }) %>% mutate(net = net_lab[(t == 4) + 1]))  %>% mutate(form = form)
}) %>% mutate(mean = map_dbl(v, mean), lo = map_dbl(v, quantile, 0.025), hi = map_dbl(v, quantile, 0.975), v = NULL,
              net = factor(net, net_lab))
fcols <- c(`Log hazard` = "#3182BD", Power = "#E6550D")
g <- ggplot(cur, aes(k)) +
  geom_linerange(data = pts, aes(x = x, y = y, xmin = xmin, xmax = xmax), colour = grey(0.85), linewidth = 0.25) +
  geom_point(data = filter(pts, marked == "Other"), aes(x = x, y = y, size = n), colour = grey(0.6), shape = 16) +
  geom_point(data = filter(pts, marked != "Other"), aes(x = x, y = y, size = n, shape = marked), colour = "black", stroke = 0.6) +
  geom_ribbon(aes(ymin = lo, ymax = hi, fill = form), alpha = 0.15) + geom_line(aes(y = mean, colour = form), linewidth = 0.7) +
  facet_grid(net ~ time) + scale_colour_manual(values = fcols, name = NULL) + scale_fill_manual(values = fcols, guide = "none") +
  scale_shape_manual(values = c(Zeneti = 2, Mabogini = 5), name = NULL) + scale_size_area(max_size = 2.5, guide = "none") +
  scale_x_continuous(labels = scales::percent, limits = c(0, 1), expand = c(0, 0), name = "Bioassay mortality") +
  scale_y_continuous(labels = scales::percent, limits = c(0, 1), expand = c(0, 0), name = "Hut mortality") +
  theme_classic(base_size = 9) + theme(strip.background = element_blank(), strip.text = element_text(face = "bold", size = 9),
                                       panel.spacing = unit(1.5, "lines"), legend.position = "bottom")
ggsave(file.path(SV_OUT, "figures", paste0("forms_24_72_", m, ".png")), g, width = 6.4, height = 6, dpi = 250, bg = "white")
fmt <- function(x) sprintf("%.2f (%.2f–%.2f)", mean(x), quantile(x, 0.025), quantile(x, 0.975))
tab <- imap_dfr(fits, function(d, form) map_dfr(c(0.5, 0.9, 0.99, 1), function(k) {
  pyr <- pyr_h(d, k); bg <- exp(d$alpha)
  H <- list(`Pyrethroid-only` = pyr, `PBO, West` = d$ell_B * pyr + d$phi * d$eta1 * pbo_k(d, k),
            `PBO, East` = d$ell_B * pyr + d$phi_E * d$eta1 * pbo_k(d, k), `Dual-AI` = d$ell_D * pyr + d$eta_chl)
  tt <- c(2, 3, 3, 4)
  m72 <- map(H, ~ -expm1(-(bg + .x))); m24 <- imap(m72, ~ plogis(d$beta_f[, tt[match(.y, names(H))]]) * .x)
  m24$`Dual-AI minus pyrethroid-only` <- m24$`Dual-AI` - m24$`Pyrethroid-only`; m72$`Dual-AI minus pyrethroid-only` <- m72$`Dual-AI` - m72$`Pyrethroid-only`
  bind_rows(imap_dfr(m24, ~ tibble(net = .y, time = "24 h", s = fmt(.x))), imap_dfr(m72, ~ tibble(net = .y, time = "72 h", s = fmt(.x)))) %>%
    mutate(k = k, form = form)
})) %>% pivot_wider(names_from = form, values_from = s) %>% arrange(time, factor(net, unique(net)), k)
write_csv(tab, file.path(SV_OUT, "results", paste0("forms_hut_mortality_at_k_", m, ".csv"))); print(tab, n = 50, width = 200)
if (!is.null(fits$Power$gamma_k)) cat("gamma_k", fmt(fits$Power$gamma_k), "| eta0", fmt(fits$Power$eta0), "| eta1", fmt(fits$Power$eta1), "\n")
