# Leave-one-out PITs of the counts for the error-model checks, by Pareto-smoothed importance sampling: each arm's
# mortality (and its 24 h share), feeding and entering count against its leave-one-out predictive distribution
# (loo::psis on minus the count's pointwise log likelihood: mortality per arm from mort_ll(), feeding ll_fed_i,
# entering ll_det_i). Replicates: one dataset per posterior draw with the draw's fitted effects (model_sim.R);
# statistics as check_panel.R; randomised PIT = sum of weights over replicates below the observed value (plus U x the
# weight of ties). Pareto k > 0.7 marks counts whose leave-one-out weights are unreliable; loo_integrated.R scores those.
# Counts that carry no likelihood in the fit (sim$counts) are left out.
#   FIT=<fit> Rscript analysis/hut_model/checks/psis_pit.R   writes results/psis_pit_<fit>.csv (FIT: default the final model)
suppressMessages({library(tidyverse); library(loo); library(parallel)})
source(file.path(Sys.getenv("HUT_DIR", "analysis/hut_model"), "paths.R"))
source(file.path(HUT, "checks/R/model_sim.R")); source(file.path(HUT, "checks/R/mort_ll.R"))
fit <- Sys.getenv("FIT", FIT)                   # the fit checked: the final model or a k-form fit
CORES <- as.integer(Sys.getenv("CORES", "4"))   # the random numbers depend on CORES (one stream per worker)
RNGkind("L'Ecuyer-CMRG")                        # reproducible streams in the parallel workers
sim <- model_sim(fit); sd <- sim$sd; d <- sim$D; A <- sd$A; n <- sd$n_a
sha <- which(sd$has24 == 1 & sd$has72 == 1); stat <- sim$count_stats
K <- sim$counts %>% mutate(i = row_number()) %>% filter(lik)   # i: the count's place in count_stats()
yobs <- stat(n - sd$x24, n - sd$x72, sd$y_f, sd$y_d)[K$i]
LL <- cbind(mort_ll(d, sd)[, c(seq_len(A), sha)], d$ll_fed_i, d$ll_det_i)[, K$i, drop = FALSE]
t0 <- Sys.time(); set.seed(2026)
Y <- do.call(cbind, mclapply(seq_len(sim$ndraw), function(s) { x <- sim$simulate(sim$dist(s, sim$re_fit(s))); stat(x$d24, x$d24 + x$d2472, x$fed, x$ent)[K$i] },
                             mc.cores = CORES, mc.set.seed = TRUE))   # units x draws
cat("replicates:", ncol(Y), "in", round(as.numeric(difftime(Sys.time(), t0, units = "mins")), 1), "min\n")
ps <- suppressWarnings(psis(-LL, r_eff = NA)); W <- exp(weights(ps, log = TRUE, normalize = TRUE))   # draws x units
pit <- vapply(seq_len(nrow(K)), function(i) sum(W[, i] * (Y[i, ] < yobs[i])) + runif(1) * sum(W[, i] * (Y[i, ] == yobs[i])), numeric(1))
res <- K %>% transmute(outcome, a, pit = pit, k = pareto_k_values(ps))
write_csv(res, file.path(out_dir("results"), paste0("psis_pit_", fit, ".csv")))
z <- function(u) qnorm(pmin(pmax(u, 5e-4), 1 - 5e-4)); ks <- function(u) signif(suppressWarnings(ks.test(u, "punif")$p.value), 2)
options(width = 200)
print(res %>% group_by(outcome) %>% summarise(units = n(), k_over_0.7 = sum(k > 0.7), k_over_1 = sum(k > 1), sd_z = round(sd(z(pit)), 2), ks_p = ks(pit),
                                              sd_z_k_ok = round(sd(z(pit[k <= 0.7])), 2), ks_p_k_ok = ks(pit[k <= 0.7])) %>% as.data.frame())
