# dn0 / rn0 / sn0 of new nets from a hazard-form feeding fit (feed 2, with or without the power link), no-net reference
# (Churcher's construction, kp0 = 0.699, m = hut mortality with background), against Churcher's chain on the same hut
# mortality (net_params()), as dn0_compare.R. Typical trial and site (all effects 0, era 0, E = 1, product effect 0).
# Feeding: P(fed) = exp(-(exp(alpha_f[h]) + lam_fed (H - Hc)^g + lam_fed_c Hc^g)) for hut design h (West African, the
# design of most trials, and East African); suc = P(fed) (1 - m); det = 1 - exp(-(lam_det (H - Hc) + lam_det_c Hc)).
#   Rscript dn0_hz.R <fit>   writes results/dn0_hz_<fit>.csv
suppressMessages({library(tidyverse)})
source(file.path(Sys.getenv("HUT_DIR", "analysis/hut_model"), "paths.R"))
SV <- file.path(HUT, "share_v1")
FD <- file.path(HUT, "feeding")
source(file.path(SV, "pyr_hazard.R"))
src <- readLines(file.path(FD, "R/dn0_compare.R"))
eval(parse(text = src[grep("^checks_dir <-", src):(grep("^ours <- function", src) - 1)]))   # part3 and net_params()
fit <- commandArgs(TRUE)[1]
d <- readRDS(file.path(SV_OUT, "fits", paste0(fit, ".rds")))$draws
for (v in names(d)) if (length(dim(d[[v]])) == 1) d[[v]] <- as.vector(d[[v]])
i <- round(seq(1, length(d$alpha), length.out = 1000))
d <- map(d, ~ if (is.null(dim(.x))) .x[i] else .x[i, , drop = FALSE])
v1 <- function(x) if (is.null(x)) NULL else as.vector(x)[seq_along(i)]
gp <- if (is.null(d$gam_fed)) 1 else v1(d$gam_fed)
zd <- if (is.null(d$zeta_d)) 1 else v1(d$zeta_d)   # det_pow: power on the entering insecticide term
ell_D <- if (length(d$ell_D)) d$ell_D else 1
ours <- function(H, Hc, h) {
  det <- 1 - exp(-(v1(d$lam_det) * pmax(H - Hc, 0)^zd + v1(d$lam_det_c) * pmax(Hc, 0)^zd))
  m <- 1 - exp(-(exp(d$alpha) + H))
  F <- exp(-(exp(d$alpha_f[, h]) + v1(d$lam_fed) * pmax(H - Hc, 0)^gp + v1(d$lam_fed_c) * pmax(Hc, 0)^gp))
  suc <- F * (1 - m); rep <- 1 - suc - m; kp0 <- 0.699
  n1n0 <- 1 - det; kp1 <- pmin(n1n0 * suc, kp0); lp1 <- n1n0 * m; jp1 <- n1n0 * rep + det
  tibble(dn0 = (1 - kp1 / kp0) * lp1 / (lp1 + jp1), rn0 = (1 - kp1 / kp0) * jp1 / (lp1 + jp1))
}
res <- map_dfr(c(0.1, 0.5, 0.9), function(k) {
  g <- pyr_h(d, k); g1 <- pyr_h(d, 1)
  nets <- list(`Pyrethroid-only` = list(H = g, Hc = 0 * g),
               `PBO, West and Central` = list(H = d$ell_B * g + d$phi * (g1 - g), Hc = 0 * g),
               `PBO, East` = list(H = d$ell_B * g + d$phi_E * (g1 - g), Hc = 0 * g),
               `Dual-AI` = list(H = ell_D * g + d$eta_chl, Hc = d$eta_chl))
  imap_dfr(nets, function(n, net) {
    m_hut <- 1 - exp(-(exp(d$alpha) + n$H))
    bind_rows(ours(n$H, n$Hc, 1) %>% mutate(chain = "Ours, West African huts"),
              ours(n$H, n$Hc, 2) %>% mutate(chain = "Ours, East African huts"),
              net_params(m_hut) %>% select(dn0, rn0) %>% mutate(chain = "Churcher chain")) %>% mutate(net = net, k = k)
  })
}) %>% mutate(sn0 = 1 - dn0 - rn0) %>% pivot_longer(c(dn0, rn0, sn0), names_to = "q") %>%
  group_by(net, k, chain, q) %>% summarise(v = sprintf("%.3f (%.3f-%.3f)", median(value), quantile(value, 0.025), quantile(value, 0.975)), .groups = "drop") %>%
  pivot_wider(names_from = c(q, chain), values_from = v, names_sep = " | ")
write_csv(res, file.path(FEED_OUT, "results", paste0("dn0_hz_", fit, ".csv")))
print(res, width = 300)
