# Validation of the simulator (R/model_sim.R) and of the pointwise mortality log likelihood (R/mort_ll.R) for one fit,
# before its checks, so that a model simulated wrongly cannot pass as misfit:
#   1. at NS posterior draws spread over the chains, the draw's fitted effects reproduce the fit's saved 72 h hazards,
#      24 h shares, net hazards and log likelihoods (sim$check: arms whose mortality carries likelihood), and the saved
#      72 h hazards of the arms that carry none; at every draw, mort_ll() summed by net type reproduces the fit's
#      log likelihoods;
#   2. the simulated counts follow their distributions: at NM of those draws, RS datasets with the fitted effects;
#      each count's mean and variance against its distribution's (deaths by 72 h, or by 24 h where only that is
#      reported, and deaths by 24 h of arms reporting both: beta-binomial margins of the Dirichlet-multinomial; fed:
#      beta-binomial; entered: negative binomial), as z-scores of the Monte Carlo error (variance: from the sample's
#      fourth moment, for counts whose expected value is at least 1 from either bound of their range: the variance of a
#      count all but certain to take one value comes from rare large deviations, which a sample does not estimate).
#   FIT=<fit> Rscript analysis/hut_model/checks/check_sim.R [NS=200] [NM=4] [RS=4000]   (FIT: default the final model)
suppressMessages(library(tidyverse))
source(file.path(Sys.getenv("HUT_DIR", "analysis/hut_model"), "paths.R"))
source(file.path(HUT, "checks/R/model_sim.R")); source(file.path(HUT, "checks/R/mort_ll.R"))
fit <- Sys.getenv("FIT", FIT)
args <- commandArgs(TRUE); num <- function(i, d) if (length(args) >= i) as.integer(args[i]) else d
NS <- num(1, 200); NM <- num(2, 4); RS <- num(3, 4000)
sim <- model_sim(fit); sd <- sim$sd; dr <- sim$dr; A <- sd$A; ty <- sd$type_a; n <- sd$n_a
draws <- round(seq(1, sim$ndraw, length.out = NS))
set.seed(2026)

# 1. saved quantities
err <- sim$check(draws, quiet = TRUE)
nl <- !sim$lik
nolik <- if (any(nl)) max(vapply(draws, function(s) { q <- sim$dist(s, sim$re_fit(s))
  max(abs(q$L72[nl] - dr("L72", s)[nl]) / (1 + abs(dr("L72", s)[nl]))) }, numeric(1))) else NA_real_
ll <- mort_ll(sim$D, sd); tys <- intersect(0:3, ty[sim$lik])
gq <- sim$D[c("ll_untr", "ll_pyr", "ll_pbo", "ll_dual")[tys + 1]]
mll <- max(vapply(seq_along(tys), function(i) max(abs(rowSums(ll[, ty == tys[i], drop = FALSE]) - as.vector(gq[[i]]))), numeric(1)))

# 2. simulated counts against their distributions
bvar <- function(n, p, rho) n * p * (1 - p) * (1 + (n - 1) * rho)
o24 <- sd$has24 == 1 & sd$has72 == 0; both <- sd$has24 == 1 & sd$has72 == 1
zs <- map_dfr(draws[round(seq(1, NS, length.out = NM))], function(s) {
  q <- sim$dist(s, sim$re_fit(s)); X <- replicate(RS, sim$simulate(q), simplify = FALSE)
  pm <- ifelse(o24, q$f * q$m72, q$m72)   # deaths by 72 h (24 h where only that is reported)
  obs <- list(dead = sapply(X, \(x) ifelse(o24, x$d24, x$d24 + x$d2472)), dead24 = sapply(X, \(x) x$d24[both]))
  mu <- list(dead = n * pm, dead24 = n[both] * q$f[both] * q$m72[both])
  nmax <- list(dead = n, dead24 = n[both])   # counts' upper bounds
  v <- list(dead = bvar(n, pm, q$rh), dead24 = bvar(n[both], q$f[both] * q$m72[both], q$rh))
  if (sim$feed) { obs$fed <- sapply(X, \(x) x$fed); mu$fed <- sd$n_f * q$pf; v$fed <- bvar(sd$n_f, q$pf, q$rf); nmax$fed <- sd$n_f }
  if (sim$enter) { obs$entered <- sapply(X, \(x) x$ent); mu$entered <- q$mud; v$entered <- q$mud + q$mud^2 / q$phid; nmax$entered <- Inf }
  imap_dfr(obs, function(Y, nm) {
    Y <- matrix(Y, ncol = RS); m <- rowMeans(Y); vv <- apply(Y, 1, var); m4 <- rowMeans((Y - m)^4)
    ok <- v[[nm]] > 0
    tibble(draw = s, count = nm, units = nrow(Y), z_mean = (m - mu[[nm]])[ok] / sqrt(v[[nm]][ok] / RS),
           z_var = if_else(pmin(mu[[nm]], nmax[[nm]] - mu[[nm]]) >= 1, (vv - v[[nm]]) / sqrt((m4 - vv^2) / RS), NA_real_)[ok])
  })
})

cat("==", fit, "(k_form", sd$k_form, "): arms with likelihood", sum(sim$lik), "of", A, "\n")
cat(sprintf("1. %d draws, max relative error against the saved quantities: %s\n", NS,
            paste(sprintf("%s %.1e", colnames(err), apply(err, 2, max)), collapse = ", ")))
cat(sprintf("   arms with no likelihood, 72 h hazard: max relative error %.1e\n", nolik))
cat(sprintf("   mort_ll() by net type against the fit's log likelihoods, %d draws: max absolute error %.1e\n", sim$ndraw, mll))
cat(sprintf("2. %d draws x %d datasets with the fitted effects: z-scores of the simulated means and variances\n", NM, RS))
print(zs %>% group_by(count) %>% summarise(units = n() / NM, max_abs_z_mean = max(abs(z_mean)), sd_z_mean = sd(z_mean),
                                          var_units = sum(!is.na(z_var)) / NM,
                                          max_abs_z_var = max(abs(z_var), na.rm = TRUE), sd_z_var = sd(z_var, na.rm = TRUE)) %>% mutate(across(where(is.double), \(x) round(x, 2))) %>% as.data.frame())
