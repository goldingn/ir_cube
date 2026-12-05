# Retention-weighted mean (0-3 y) of the chain's dn, rn, sn (= 1 - dn - rn, attempting mosquitoes that feed) along the
# hut model's m(t), against malariasimulation's single-gamman trajectories, per net type and k (median over draws)
source(file.path(Sys.getenv("HUT_DIR", "analysis/hut_model"), "paths.R"))
source(file.path(HUT, "review_bias/decay_variant.R"))
G <- matrix(pyr_h(d, k_grid), nd, nk)
res <- list()
for (kk in c(0, 0.2, 0.4, 0.6, 0.8, 1)) {
  j <- which(near(k_grid, kk))
  for (ty in c("pyr", "dual")) {
    rows <- lapply(seq_len(nd), function(i) {
      hp <- G[i, j] * 2^(-t_y / d$T_half[i, 1])
      h <- if (ty == "pyr") hp else d$ell_D[i] * hp + d$eta_chl[i] * 2^(-t_y / d$T_half[i, 3])
      x <- if (ty == "pyr") NU$pyr else NU$dual
      m <- 0; for (q in seq_along(x$w)) m <- m + x$w[q] * -expm1(-B[i] - h * exp(x$nu[i, q]))
      np <- net_params(m); mbg <- -expm1(-B[i]); fb <- net_params(mbg)$dn0
      g <- fit_g(np$dn0 - fb); dec <- exp(-t_d / g)
      dn_s <- np$dn0[1] * dec; rn_s <- (np$rn0[1] - net_rnm) * dec + net_rnm
      c(dn_chain = sum(w * np$dn0), rn_chain = sum(w * np$rn0), sn_chain = sum(w * (1 - np$dn0 - np$rn0)),
        dn_sim = sum(w * dn_s), rn_sim = sum(w * rn_s), sn_sim = sum(w * (1 - dn_s - rn_s)),
        sn_chain_1y = 1 - np$dn0[101] - np$rn0[101], sn_sim_1y = 1 - dn_s[101] - rn_s[101])
    })
    res[[paste(kk, ty)]] <- c(k = kk, type = ty, round(apply(do.call(rbind, rows), 2, median), 3))
  }
}
x <- as.data.frame(do.call(rbind, res)); print(x, row.names = FALSE)
write_csv(x, file.path(file.path(HUT_OUT, "review_bias"), "rn_check.csv"))
