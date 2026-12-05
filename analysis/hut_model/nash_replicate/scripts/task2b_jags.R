# Task 2b: Churcher et al. 2016 eLife, relationship R1 (Figure 2A), from the OpenBUGS Source code 1,
# run in JAGS 5.0.2 because OpenBUGS is not available on this machine.
# Changes from the distributed code (all listed in ../churcher2016_jags_changes.diff):
#  1. Only the Figure 2A block is run. The distributed model also contains the Figure 2B (M2, PBO)
#     block, which shares no parameters with it (k[1:5], k[8] vs k[6], k[7], k[9]); its data are
#     not needed for alpha1, alpha2.
#  2. Priors dnorm(0,0) (flat; precision 0) are rejected by JAGS ("Invalid parent values"), so they
#     are written dnorm(0,1.0E-6). k[9] is the random-effect precision; negative proposals get zero
#     density, as the paper describes ("constrained to be positive (though were still uninformative)").
#  3. The data list and initial values are not distributed. assay_study = Paper_Reference in the
#     eLife Figure 2 source data 2 (12 studies; the code calls the index "study"). A sensitivity run
#     groups by Paper_Reference x Country (14 groups; Corbel et al. 2010 covers 3 countries).
# Settings from the Methods: 3 chains, first 5000 iterations discarded, 10,000 iterations kept
# (applied per chain).
source(file.path(Sys.getenv("HUT_DIR", "analysis/hut_model"), "paths.R"))
N <- file.path(HUT_CHECKS, "nash_replicate")   # outputs and third-party inputs (Mosq-Net-Efficacy clone, supplements); code: HUT/nash_replicate
J <- file.path(N, "jags_local/root")
options(jags.moddir = file.path(J, "usr/lib/x86_64-linux-gnu/JAGS/modules-5"))
suppressMessages({library(rjags, lib.loc = file.path(J, "usr/lib/R/site-library")); library(posterior)})

model_txt <- paste(readLines(file.path(HUT, "nash_replicate/churcher2016_M1_jags_model.bug")), collapse = "\n")

src <- readxl::read_excel(file.path(N, "../churcher_check/papers/churcher2016_supp/elife-16090-fig2-data2.xlsx"))
src <- as.data.frame(src)

run_one <- function(group, label, burn = 5000, iter = 10000, thin = 1) {
  g <- as.integer(factor(group))
  dat <- list(n_convert = nrow(src), n_study = max(g), assay_study = g,
              assay_dead = as.integer(src$Total_Dead_In_Bioassay),
              assay_N = as.integer(src$Total_Tested_In_Bioassay),
              hut_dead = as.integer(src$Total_Dead_In_Hut_Trial),
              hut_N = as.integer(src$Total_Collected_In_Hut_Trial))
  p0 <- pmin(pmax(dat$assay_dead / dat$assay_N, 0.02), 0.98)
  inits <- lapply(1:3, function(ch) list(
    k = c(rep(NA, 5), c(-0.5, 0, 0.5)[ch], c(1, 4, 7)[ch], NA, c(0.5, 2, 8)[ch]),
    ap = p0, my_rand = rep(0, dat$n_study),
    .RNG.name = "base::Mersenne-Twister", .RNG.seed = 100 + ch))
  m <- jags.model(textConnection(model_txt), data = dat, inits = inits, n.chains = 3, quiet = TRUE)
  update(m, burn)
  s <- coda.samples(m, c("k[6]", "k[7]", "k[9]", "ap"), n.iter = iter, thin = thin)
  d <- as_draws_df(s)
  d$sd_rand <- 1 / sqrt(d$`k[9]`)
  ss <- summarise_draws(subset_draws(d, c("k[6]", "k[7]", "k[9]", "sd_rand")), median,
                        ~quantile(.x, c(0.025, 0.975)), rhat, ess_bulk, ess_tail)
  ss$grouping <- label
  ss$n_groups <- dat$n_study
  lat <- summarise_draws(subset_draws(d, "ap"), median, ~quantile(.x, c(0.025, 0.975)), rhat, ess_bulk)
  diag_all <- summarise_draws(subset_draws(d, c("k[6]", "k[7]", "k[9]", "ap")), rhat, ess_bulk, ess_tail)
  list(summary = ss, latent = lat, diag = diag_all)
}

cat("start", format(Sys.time(), tz = "Australia/Perth", usetz = TRUE), "\n")
main <- run_one(src$Paper_Reference, "study = Paper_Reference (12)")
sens <- run_one(paste(src$Paper_Reference, src$Country), "study x country (14)")
# Longer runs (same model and data) to check the stated-length run is not dominated by MCMC error
main_long <- run_one(src$Paper_Reference, "study = Paper_Reference (12), long run: burn 50000, 200000 iter, thin 20",
                     burn = 50000, iter = 200000, thin = 20)
sens_long <- run_one(paste(src$Paper_Reference, src$Country), "study x country (14), long run: burn 50000, 200000 iter, thin 20",
                     burn = 50000, iter = 200000, thin = 20)

pub <- data.frame(variable = c("k[6]", "k[7]"), median = c(0.634, 3.99),
                  `2.5%` = c(0.012, 3.171), `97.5%` = c(1.29, 5.12), check.names = FALSE)
pub$grouping <- "published (Churcher 2016 Results; point estimate, 95% CrI)"
tab <- rbind(cbind(pub, rhat = NA, ess_bulk = NA, ess_tail = NA, n_groups = NA)[, names(main$summary)],
             main$summary, sens$summary, main_long$summary, sens_long$summary)
tab$name <- c("k[6]" = "alpha1", "k[7]" = "alpha2", "k[9]" = "tau (RE precision)",
              sd_rand = "RE SD (1/sqrt(tau))")[tab$variable]
tab <- tab[, c("grouping", "variable", "name", "median", "2.5%", "97.5%", "rhat", "ess_bulk", "ess_tail", "n_groups")]
tab[, 4:9] <- lapply(tab[, 4:9], signif, 4)
write.csv(tab, file.path(N, "churcher2016_alpha.csv"), row.names = FALSE)
print(tab)
for (r in list(main, sens, main_long, sens_long)) cat(r$summary$grouping[1], ": max Rhat", max(r$diag$rhat),
                                "min ESS bulk", min(r$diag$ess_bulk), "min ESS tail", min(r$diag$ess_tail), "\n")

obs <- src$Total_Dead_In_Bioassay / src$Total_Tested_In_Bioassay
ci <- t(mapply(function(x, n) binom.test(x, n)$conf.int, src$Total_Dead_In_Bioassay, src$Total_Tested_In_Bioassay))
lt <- data.frame(ID = src$ID, N_tested = src$Total_Tested_In_Bioassay, obs_mortality = obs,
                 binom_lo = ci[, 1], binom_hi = ci[, 2],
                 lat_med = main$latent$median, lat_lo = main$latent$`2.5%`, lat_hi = main$latent$`97.5%`)
lt$binom_width <- lt$binom_hi - lt$binom_lo
lt$latent_width <- lt$lat_hi - lt$lat_lo
write.csv(round(lt, 3), file.path(N, "churcher2016_latent_bioassay_intervals.csv"), row.names = FALSE)
cat("median width latent 95% CrI", median(lt$latent_width), "binomial 95% CI", median(lt$binom_width), "\n")
cat("end", format(Sys.time(), tz = "Australia/Perth", usetz = TRUE), "\n")
