# ARCHIVED SNAPSHOT (copied 5 Dec 2026 from the working folder ~/ir_cube_checks/2026-11-30_epi_impact; not rerun since).
# Paths below are the working-folder originals; to rerun, repoint them with analysis/hut_model/paths.R (HUT, HUT_OUT).
# Refit Nash's A1 log-logistic Stan model (identical to Mosq-Net-Efficacy's) to
# (a) the Mosq-Net-Efficacy Part 1 subset (51 rows; Churcher 2024 Fig S1A code), and
# (b) all public East/West rows of the Mosq-Net-Efficacy file (80 rows = Nash public 77 + 3 unpublished),
# to check whether (a) reproduces Churcher 2024's estimates (shape 0.27, scale 0.86).
library(rstan)
rstan_options(auto_write = TRUE)
setwd("/home/nick/ir_cube_checks/2026-11-30_epi_impact/churcher_check")
mt0 <- read.csv("related/code/Mosq-Net-Efficacy/mortality_data_from_Nash2021.csv")
mt0 <- subset(mt0, Hut != "Ifakara")
sel <- c("Olyset Net", "Interceptor", "PermaNet 2.0", "PermaNet", "MiraNet", "DuraNet", "Duranet",
         "Yahe", "MAGNet", "DawaPlus 2.0", "Yorkool", "Panda Net 2.0", "PandaNet 2.0", "Royal Sentry")
sm <- stan_model("refit/A1_loglogistic_newsyntax.stan")  # Nash Supplementary file 4, array syntax updated for Stan 2.32
fit_one <- function(mt, label) {
  dl <- list(S = nrow(mt), N_b = mt$Bioassay_N_tested, N_h = mt$N_total,
             X_b = mt$Bioassay_N_tested - mt$Bioassay_N_dead, X_h = mt$N_total - mt$N_dead,
             nsite = length(unique(mt$Site)), site = as.numeric(factor(mt$Site)),
             S_test = 101, theta_b_test = seq(0, 1, length = 101))
  set.seed(1)
  f <- sampling(sm, data = dl, warmup = 1000, iter = 2000, chains = 4, cores = 2,
                control = list(adapt_delta = 0.8, max_treedepth = 20), refresh = 0)
  e <- rstan::extract(f)
  s <- summary(f, pars = c("a", "b", "sigma", "sigma_b", "sigma_h"))$summary
  cat("\n=====", label, " rows:", nrow(mt), "\n")
  print(round(s[, c("mean", "2.5%", "50%", "97.5%", "n_eff", "Rhat")], 3))
  # posterior of hut mortality at selected bioassay mortalities
  m <- c(0.001, 0.01, 0.05, 0.1, 0.2, 0.5, 1)
  h <- sapply(m, function(mm) 1 / (1 + (mm / e$b)^(-e$a)))
  out <- apply(h, 2, quantile, c(0.025, 0.5, 0.975))
  colnames(out) <- paste0("m=", m)
  cat("hut mortality posterior (2.5/50/97.5%):\n"); print(round(100 * out, 1))
}
fit_one(mt0[mt0$Net %in% sel, ], "Mosq-Net-Efficacy Part 1 subset")
fit_one(mt0, "All East/West rows in Mosq-Net-Efficacy file")
