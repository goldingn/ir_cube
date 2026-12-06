# Hut mortality of unused nets against bioassay mortality k, by net type (columns) and timepoint (rows: 72 h, and 24 h
# for arms reporting 24 h only), for one fit, with named trials circled (#75, 6 Dec 2026). Ribbons: posterior mean and
# pointwise 95% interval for a typical trial at an East African site (site, trial, arm and product effects 0, era from
# 2015, background included; killing resistance psi_kill,E, PBO share phi_E); 24 h = the new-net 24 h share x 72 h
# mortality. Points: unused arms at the posterior mean k of their population (horizontal: 95% interval), observed
# proportion dead with Jeffreys 95% interval; East African sites coloured, others grey; open = no own bioassays. For
# circled arms with own bioassays, a cross marks the pooled own-bioassay mortality, joined to the model's k.
#   Rscript analysis/hut_model/feeding/R/plot_mort_k_sites.R <fit> <trial> [<trial> ...]   writes FEED_OUT/figures/mort_k_sites_<fit>.png
suppressMessages(library(tidyverse))
source(file.path(Sys.getenv("HUT_DIR", "analysis/hut_model"), "paths.R"))
source(file.path(HUT, "share_v1", "pyr_hazard.R")); source(file.path(HUT, "share_v1", "fit_data.R"))
args <- commandArgs(TRUE); fit <- args[1]; hl <- args[-1]; tag <- str_remove(fit, "f3a_splPDENL_v7_")
sd <- readRDS(file.path(SV_OUT, "runpod/data", paste0(fit, ".rds"))); D <- readRDS(file.path(SV_OUT, "fits", paste0(fit, ".rds")))$draws
fd <- fit_data(fit); arms <- read_csv(file.path(fd$dir, "arms.csv"), show_col_types = FALSE)
trials <- read_csv(file.path(fd$dir, "trials.csv"), show_col_types = FALSE)
set.seed(1); i <- sample(length(D$alpha), 2000)
kg <- seq(0.005, 0.995, by = 0.01); cs <- D$c_spl[i, ]; lg <- cs %*% t(spline_basis(kg, ncol(cs))); cN <- cs[, ncol(cs)]
R <- exp(exp(D$log_rho_or[i, 1]) * (lg - cN)); g1 <- exp(cN)
H <- list(`Pyrethroid-only` = g1 * R, PBO = as.vector(D$ell_B[i]) * g1 * R + as.vector(D$phi_E[i]) * g1 * (1 - R), `Dual-AI` = g1 * R + as.vector(D$eta_chl[i]))
bg <- exp(as.vector(D$alpha[i])); fsh <- plogis(D$beta_f[i, 2:4])
curves <- imap_dfr(H, function(h, ty) {
  m72 <- 1 - exp(-(bg + h)); m24 <- m72 * fsh[, match(ty, names(H))]
  bind_rows(tibble(time = "72 h", k = kg, m = colMeans(m72), lo = apply(m72, 2, quantile, 0.025), hi = apply(m72, 2, quantile, 0.975)),
            tibble(time = "24 h", k = kg, m = colMeans(m24), lo = apply(m24, 2, quantile, 0.025), hi = apply(m24, 2, quantile, 0.975))) %>% mutate(type = ty)
})
tyl <- c("Untreated", "Pyrethroid-only", "PBO", "Dual-AI")
own <- tibble(l = sd$lat_b, n = sd$N_b, dead = sd$N_b - sd$X_b) %>% group_by(l) %>% summarise(k_own = sum(dead) / sum(n), .groups = "drop")
east <- function(site) str_detect(site, "_(Tanzania|Uganda|Ethopia|Ethiopia|Kenya)$")
pts <- tibble(a = seq_len(sd$A), arm = arms$arm_id, trial = arms$trial, type = tyl[sd$type_a + 1], age = sd$age_a, n = sd$n_a, l = sd$lat_a,
              time = if_else(sd$has72 == 1, "72 h", "24 h"), dead = if_else(sd$has72 == 1, sd$n_a - sd$x72, sd$n_a - sd$x24)) %>%
  filter(type != "Untreated", age == 0) %>% left_join(trials %>% select(trial, site, year), by = "trial") %>%
  mutate(k = colMeans(D$k[i, l, drop = FALSE]), klo = apply(D$k[i, l, drop = FALSE], 2, quantile, 0.025), khi = apply(D$k[i, l, drop = FALSE], 2, quantile, 0.975),
         p = dead / n, plo = qbeta(0.025, dead + 0.5, n - dead + 0.5), phi = qbeta(0.975, dead + 0.5, n - dead + 0.5),
         region = if_else(east(site), "East", "West and Central"), owned = l %in% own$l, hl = trial %in% hl,
         lab = if_else(hl, paste0(str_remove(site, "_Tanzania"), " ", year), NA_character_)) %>% left_join(own, by = "l")
lv <- function(d) d %>% mutate(type = factor(type, tyl[-1]), time = factor(time, c("72 h", "24 h")))
curves <- lv(curves); pts <- lv(pts)
cols <- c(`Pyrethroid-only` = "#5B8DB8", PBO = "#7A9A5B", `Dual-AI` = "#C0703A")
g <- ggplot() +
  geom_ribbon(data = curves, aes(k * 100, ymin = lo * 100, ymax = hi * 100, fill = type), alpha = 0.25) +
  geom_line(data = curves, aes(k * 100, m * 100, colour = type), linewidth = 0.6) +
  geom_errorbar(data = filter(pts, region == "East"), aes(k * 100, ymin = plo * 100, ymax = phi * 100, colour = type), width = 0, linewidth = 0.25, alpha = 0.6) +
  geom_errorbarh(data = filter(pts, region == "East"), aes(y = p * 100, xmin = klo * 100, xmax = khi * 100, colour = type), height = 0, linewidth = 0.25, alpha = 0.6) +
  geom_point(data = filter(pts, region != "East"), aes(k * 100, p * 100, size = n), colour = grey(0.7), shape = 16, alpha = 0.5) +
  geom_point(data = filter(pts, region == "East"), aes(k * 100, p * 100, size = n, colour = type, shape = owned), stroke = 0.6) +
  geom_segment(data = filter(pts, hl, owned), aes(x = k_own * 100, xend = k * 100, y = p * 100, yend = p * 100), linetype = "dotted", linewidth = 0.5) +
  geom_point(data = filter(pts, hl, owned), aes(k_own * 100, p * 100), shape = 4, size = 2.5, stroke = 0.9) +
  geom_point(data = filter(pts, hl), aes(k * 100, p * 100), shape = 21, size = 6, stroke = 0.9, colour = "black", fill = NA) +
  geom_text(data = filter(pts, hl), aes(k * 100, p * 100, label = lab), size = 2.4, nudge_y = 7) +
  facet_grid(time ~ type) + scale_colour_manual(values = cols, guide = "none") + scale_fill_manual(values = cols, guide = "none") +
  scale_shape_manual(values = c(`TRUE` = 16, `FALSE` = 1), labels = c(`TRUE` = "own bioassays", `FALSE` = "no own bioassays"), name = NULL) +
  scale_size_area(max_size = 4, guide = "none") + coord_cartesian(xlim = c(0, 100), ylim = c(0, 100)) +
  labs(x = "Bioassay mortality k (%)", y = "Hut mortality (%)") +
  theme_minimal(base_size = 9) + theme(panel.grid.minor = element_blank(), legend.position = "top")
ggsave(file.path(FEED_OUT, "figures", paste0("mort_k_sites_", tag, ".png")), g, width = 9, height = 6, dpi = 200, bg = "white")
print(pts %>% filter(hl) %>% transmute(trial, site, year, arm, type, time, n, p = round(p, 3), k = round(k, 2), klo = round(klo, 2), khi = round(khi, 2), k_own = round(k_own, 2)) %>% as.data.frame())
