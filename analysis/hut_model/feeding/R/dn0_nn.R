# feedpw3nn: killed / repelled / fed-and-survived (dn0 / rn0 / sn0) of new nets with the MODEL's no-net reference.
# Typical site and trial (all effects 0, era 0, E = 1, product effect 0). Per posterior draw:
#   no net (West African huts): fed F0 = exp(-exp(alpha_f[W])), survives S0 = exp(-exp(alpha)), kp0 = F0 S0;
#   net with insecticide hazard H (chlorfenapyr part Hc), barrier terms bn_*:
#     deterred det = 1 - exp(-(bn_det + lam_det (H - Hc) + lam_det_c Hc)), killed m = 1 - exp(-(exp(alpha) + bn_mort + H)),
#     fed F = exp(-(exp(alpha_f[h]) + bn_fed + lam_fed (H - Hc)^g + lam_fed_c Hc^g)), suc = F (1 - m), rep = 1 - suc - m;
#   Churcher's construction: n1n0 = 1 - det, kp1 = min(n1n0 suc, kp0), lp1 = n1n0 m, jp1 = n1n0 rep + det,
#     dn0 = (1 - kp1 / kp0) lp1 / (lp1 + jp1), rn0 = (1 - kp1 / kp0) jp1 / (lp1 + jp1), sn0 = kp1 / kp0.
# Chains: "West, model no-net reference" (h = West, kp0 = F0 S0); "East, kp0 = 0.699" (h = East incl. Ifakara, Churcher's
# fixed reference); "Churcher chain" (net_params() on our hut mortality m). Nets: untreated (H = 0: the barrier alone),
# pyrethroid-only and dual-AI at k = 10/50/90%.   Rscript dn0_nn.R <fit>   writes results/dn0_nn_<fit>.csv, results/noref_<fit>.csv
suppressMessages({library(tidyverse)})
source(file.path(Sys.getenv("HUT_DIR", "analysis/hut_model"), "paths.R"))
SV <- file.path(HUT, "share_v1")
FD <- file.path(HUT, "feeding")
source(file.path(SV, "pyr_hazard.R"))
src <- readLines(file.path(FD, "R/dn0_compare.R"))
eval(parse(text = src[grep("^checks_dir <-", src):(grep("^ours <- function", src) - 1)]))   # net_params()
fit <- commandArgs(TRUE)[1]
d <- readRDS(file.path(SV_OUT, "fits", paste0(fit, ".rds")))$draws
for (v in names(d)) if (length(dim(d[[v]])) == 1) d[[v]] <- as.vector(d[[v]])
i <- round(seq(1, length(d$alpha), length.out = 1000))
d <- map(d, ~ if (is.null(dim(.x))) .x[i] else .x[i, , drop = FALSE])
v1 <- function(x) as.vector(x)[seq_along(i)]
g <- v1(d$gam_fed); ell_D <- if (length(d$ell_D)) d$ell_D else 1
F0 <- exp(-exp(d$alpha_f[, 1])); S0 <- exp(-exp(d$alpha)); kp0_W <- F0 * S0
q3 <- function(x) sprintf("%.3f (%.3f-%.3f)", median(x), quantile(x, 0.025), quantile(x, 0.975))
noref <- tibble(quantity = c("no net: P(fed), West typical site", "no net: P(survive 72 h)", "no net: kp0 = P(fed) P(survive)",
                             "untreated net: P(fed), West", "untreated net: P(survive 72 h)", "untreated net: P(not deterred) vs no net",
                             "no net, East (assumes the West-identified barrier): P(fed)", "untreated net: P(fed), East"),
                value = c(q3(F0), q3(S0), q3(kp0_W), q3(exp(-(exp(d$alpha_f[, 1]) + v1(d$bn_fed)))),
                          q3(exp(-(exp(d$alpha) + v1(d$bn_mort)))), q3(exp(-v1(d$bn_det))), q3(exp(-exp(d$alpha_f[, 2]))),
                          q3(exp(-(exp(d$alpha_f[, 2]) + v1(d$bn_fed))))))
write_csv(noref, file.path(FEED_OUT, "results", paste0("noref_", fit, ".csv"))); print(noref, width = 200)
chain <- function(H, Hc, h, kp0) {
  det <- 1 - exp(-(v1(d$bn_det) + v1(d$lam_det) * (H - Hc) + v1(d$lam_det_c) * Hc))
  m <- 1 - exp(-(exp(d$alpha) + v1(d$bn_mort) + H))
  F <- exp(-(exp(d$alpha_f[, h]) + v1(d$bn_fed) + v1(d$lam_fed) * pmax(H - Hc, 0)^g + v1(d$lam_fed_c) * pmax(Hc, 0)^g))
  suc <- F * (1 - m); rep <- 1 - suc - m
  n1n0 <- 1 - det; kp1 <- pmin(n1n0 * suc, kp0); lp1 <- n1n0 * m; jp1 <- n1n0 * rep + det
  tibble(dn0 = (1 - kp1 / kp0) * lp1 / (lp1 + jp1), rn0 = (1 - kp1 / kp0) * jp1 / (lp1 + jp1), sn0 = kp1 / kp0)
}
nets <- function(k) { gk <- pyr_h(d, k); c(if (k == 0.1) list(`Untreated net` = list(H = 0 * gk, Hc = 0 * gk)), list(`Pyrethroid-only` = list(H = gk, Hc = 0 * gk),
                                              `Dual-AI` = list(H = ell_D * gk + d$eta_chl, Hc = d$eta_chl))) }
res <- map_dfr(c(0.1, 0.5, 0.9), function(k) imap_dfr(nets(k), function(n, nm) {
  m_hut <- 1 - exp(-(exp(d$alpha) + v1(d$bn_mort) + n$H))
  bind_rows(chain(n$H, n$Hc, 1, kp0_W) %>% mutate(chain = "West, model no-net reference"),
            chain(n$H, n$Hc, 2, 0.699) %>% mutate(chain = "East, kp0 = 0.699"),
            net_params(m_hut) %>% select(dn0, rn0) %>% mutate(sn0 = 1 - dn0 - rn0, chain = "Churcher chain")) %>%
    mutate(net = nm, k = if (nm == "Untreated net") NA else k)
})) %>% pivot_longer(c(dn0, rn0, sn0), names_to = "q") %>%
  group_by(net, k, chain, q) %>% summarise(v = q3(value), .groups = "drop") %>%
  pivot_wider(names_from = q, values_from = v) %>% arrange(factor(net, c("Untreated net", "Pyrethroid-only", "Dual-AI")), k, chain)
write_csv(res, file.path(FEED_OUT, "results", paste0("dn0_nn_", fit, ".csv"))); print(res, n = 50, width = 200)
