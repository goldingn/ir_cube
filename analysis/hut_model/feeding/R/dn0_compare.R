# Net parameters for malariasimulation from our fitted hut relations against Churcher's chain (mint_sim/common.R
# net_params()), for new nets at a typical trial (site, trial, dual-AI arm and product effects 0; era 0), per net type
# and bioassay mortality k. 1000 posterior draws.
# Ours (definitions of Churcher's chain, Mosq-Net-Efficacy Part 5): H the net hazard (pyrethroid-only g(k); PBO
# ell_B g(k) + phi_r (g(1) - g(k)); dual-AI g(k) + eta_chl), entering mosquitoes per feeding attempt relative to no net
# 1 - det, det = 1 - exp(-lam_det H); killed m = 1 - exp(-H) (net killing, above background: the untreated hut's
# background deaths are not caused by the net); fed (alive or dead) F = p0 exp(-lam_fed H), p0 = inv_logit(mu_p0) (the
# typical block's untreated feeding); successfully fed suc = F (1 - m) (fed and alive, Churcher's N fed x proportion
# surviving); repeating rep = 1 - suc - m; kp0 = p0 (untreated); then as net_params(): n1n0 = 1 - det,
# kp1 = n1n0 suc, lp1 = n1n0 m, jp1 = n1n0 rep + det, rn0 = (1 - kp1/kp0) jp1/(lp1 + jp1), dn0 = (1 - kp1/kp0) lp1/(lp1 + jp1),
# sn0 = 1 - dn0 - rn0. beh_split fits: chlorfenapyr part of H with lam_*_c.
# Two references for ours (function ours()). Churcher: net_params(m_hut), m_hut = 1 - exp(-(exp(alpha) + H)) our 72 h hut mortality with background (as the Fig. 5
# draws, share_v1/make_draws_share.R), their Part 3 medians and kp0 = 0.699.
#   Rscript dn0_compare.R <fit>   writes results/dn0_<fit>.csv (k = 0.1, 0.5, 0.9 summary), results/dn0_curves_<fit>.csv,
#                                 figures/dn0_<fit>.png
suppressMessages({library(tidyverse)})
source(file.path(Sys.getenv("HUT_DIR", "analysis/hut_model"), "paths.R"))
SV <- file.path(HUT, "share_v1")
FD <- file.path(HUT, "feeding")
source(file.path(SV, "pyr_hazard.R"))
checks_dir <- HUT_CHECKS
part3 <- local({
  mne <- file.path(checks_dir, "nash_replicate/Mosq-Net-Efficacy")
  det <- readRDS(file.path(mne, "stan model outputs/April_2022_ento_deterrence_AllRec_extract.rds"))
  fed <- readRDS(file.path(mne, "stan model outputs/April_2022_ento_feeding_0washes_AllRec_extract.rds"))
  c(c = median(det$c), d = median(det$d), e = median(det$e), f = median(fed$a), g = median(fed$b))
})
net_params <- function(m, p = part3) {   # copy of mint_sim/common.R net_params()
  s <- 1 - m
  det <- p[["e"]] * exp(p[["d"]] * (1 - exp(p[["c"]] * s)) / p[["c"]])
  suc <- 1 - exp(p[["g"]] * (1 - exp(p[["f"]] * s)) / p[["f"]])
  rep <- 1 - suc - m
  kp0 <- 0.699
  n1n0 <- 1 - det
  kp1 <- pmin(n1n0 * suc, kp0)
  lp1 <- n1n0 * m
  jp1 <- n1n0 * rep + (1 - n1n0)
  tibble(dn0 = (1 - kp1 / kp0) * lp1 / (lp1 + jp1), rn0 = (1 - kp1 / kp0) * jp1 / (lp1 + jp1), det = det, suc = suc)
}
# ref "untreated net": kp0 = p0 and m = net killing above background (the insecticide's effect on top of an untreated
# net); ref "no net": kp0 = 0.699 (Churcher's no-net feeding, Lines 1987 / Curtis 1990) and m = hut mortality with
# background, exactly Churcher's construction (their suc is the absolute fed-and-alive share in the treated hut)
ours <- function(H, Hc, d, ref) {
  e <- function(l, lc) if (is.null(lc)) l * H else l * (H - Hc) + lc * Hc
  det <- 1 - exp(-e(d$lam_det, d$lam_det_c)); p0 <- plogis(d$mu_p0)
  m <- if (ref == "untreated net") 1 - exp(-H) else 1 - exp(-(exp(d$alpha) + H))
  kp0 <- if (ref == "untreated net") p0 else 0.699
  F <- p0 * exp(-e(d$lam_fed, d$lam_fed_c)); suc <- F * (1 - m); rep <- 1 - suc - m
  n1n0 <- 1 - det; kp1 <- pmin(n1n0 * suc, kp0); lp1 <- n1n0 * m; jp1 <- n1n0 * rep + det
  tibble(dn0 = (1 - kp1 / kp0) * lp1 / (lp1 + jp1), rn0 = (1 - kp1 / kp0) * jp1 / (lp1 + jp1), det = det, suc = suc)
}
fit <- commandArgs(TRUE)[1]
d <- readRDS(file.path(SV_OUT, "fits", paste0(fit, ".rds")))$draws
for (v in names(d)) if (length(dim(d[[v]])) == 1) d[[v]] <- as.vector(d[[v]])
i <- round(seq(1, length(d$alpha), length.out = 1000))
d <- map(d, ~ if (is.null(dim(.x))) .x[i] else .x[i, , drop = FALSE])
if (is.null(d$lam_det)) stop("fit has no deterrence part")
ell_D <- if (length(d$ell_D)) d$ell_D else 1
ks <- seq(0, 1, by = 0.05)
res <- map_dfr(ks, function(k) {
  g <- pyr_h(d, max(k, 0.005)); g1 <- pyr_h(d, 1)
  nets <- list(`Pyrethroid-only` = list(H = g, Hc = 0 * g),
               `PBO, West and Central` = list(H = d$ell_B * g + d$phi * (g1 - g), Hc = 0 * g),
               `PBO, East` = list(H = d$ell_B * g + d$phi_E * (g1 - g), Hc = 0 * g),
               `Dual-AI` = list(H = ell_D * g + d$eta_chl, Hc = d$eta_chl))
  imap_dfr(nets, function(n, net) {
    m_hut <- 1 - exp(-(exp(d$alpha) + n$H))
    bind_rows(ours(n$H, n$Hc, d, "no net") %>% mutate(chain = "Ours, no-net reference"),
              ours(n$H, n$Hc, d, "untreated net") %>% mutate(chain = "Ours, untreated-net reference"),
              net_params(m_hut) %>% mutate(chain = "Churcher chain")) %>%
      mutate(draw = rep(seq_along(i), 3), net = net, k = k, m_hut = rep(m_hut, 3))
  })
}) %>% mutate(sn0 = 1 - dn0 - rn0)
curves <- res %>% pivot_longer(c(dn0, rn0, sn0, det, suc), names_to = "quantity") %>%
  group_by(chain, net, k, quantity) %>%
  summarise(med = median(value), lo = quantile(value, 0.025), hi = quantile(value, 0.975), .groups = "drop")
write_csv(curves, file.path(FEED_OUT, "results", paste0("dn0_curves_", fit, ".csv")))
tab <- curves %>% filter(abs(k - 0.1) < 1e-9 | abs(k - 0.5) < 1e-9 | abs(k - 0.9) < 1e-9, quantity %in% c("dn0", "rn0", "sn0")) %>%
  mutate(v = sprintf("%.3f (%.3f-%.3f)", med, lo, hi)) %>% select(net, k, quantity, chain, v) %>%
  pivot_wider(names_from = c(quantity, chain), values_from = v, names_sep = " | ")
write_csv(tab, file.path(FEED_OUT, "results", paste0("dn0_", fit, ".csv")))
print(tab, n = 50, width = 300)
nets_lv <- c("Pyrethroid-only", "PBO, West and Central", "PBO, East", "Dual-AI")
cols <- c(`Ours, no-net reference` = "#08519C", `Ours, untreated-net reference` = "#6BAED6", `Churcher chain` = "#BD0026")
g <- ggplot(curves %>% filter(quantity %in% c("dn0", "rn0", "sn0")) %>% mutate(net = factor(net, nets_lv),
              quantity = factor(quantity, c("dn0", "rn0", "sn0"), c("Killed (dn0)", "Repelled (rn0)", "Fed (sn0)"))),
            aes(k, med, colour = chain, fill = chain)) +
  geom_ribbon(aes(ymin = lo, ymax = hi), colour = NA, alpha = 0.2) + geom_line(linewidth = 0.6) +
  facet_grid(quantity ~ net) + scale_colour_manual(values = cols, name = NULL) + scale_fill_manual(values = cols, name = NULL) +
  scale_x_continuous(labels = scales::percent, name = "Bioassay mortality k") +
  scale_y_continuous(limits = c(0, 1), name = "Probability per feeding attempt") +
  theme_classic(base_size = 9) + theme(strip.background = element_blank(), strip.text = element_text(face = "bold"), legend.position = "bottom")
ggsave(file.path(FEED_OUT, "figures", paste0("dn0_", fit, ".png")), g, width = 9, height = 6, dpi = 200, bg = "white")
