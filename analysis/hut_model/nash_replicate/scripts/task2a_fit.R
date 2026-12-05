# Task 2a: Nash et al. 2021 Supplementary files 4 (log-logistic) and 5 (logistic), array syntax
# converted only (../nash_stan_syntax.diff), fitted with the paper's stated settings ("Four chains
# were run for 4000 iterations each, with the first 2000 iterations discarded as warm-up"; other
# sampler settings rstan defaults, no seed stated so seed fixed here for repeatability).
# Nash's data-preparation code is not distributed; the data list follows the Stan data block and
# the same construction used in Mosq-Net-Efficacy "Part 1 log logistic fit.R" (site = factor(Site)).
# Data sets:
#   D77: Nash Supplementary file 2 (Database A1, sheet Data), Hut East or West: 77 rows (public).
#   D80: Mosq-Net-Efficacy data/mortality_data_from_Nash2021.csv, Hut East or West: 80 rows
#        (D77 plus 3 rows of the unpublished trials 36 and 37).
# Nash analysed 107 rows; neither set is the same set.
suppressMessages({library(rstan); library(readxl)})
options(mc.cores = 4)
rstan_options(auto_write = TRUE)
source(file.path(Sys.getenv("HUT_DIR", "analysis/hut_model"), "paths.R"))
N <- file.path(HUT_CHECKS, "nash_replicate")   # outputs and third-party inputs (Mosq-Net-Efficacy clone, supplements); code: HUT/nash_replicate
out <- file.path(N, "nash_fits"); dir.create(out, showWarnings = FALSE)

d77 <- as.data.frame(read_excel(file.path(N, "../churcher_check/papers/nash_supp/mmc2.xlsx"), "Data"))
d80 <- read.csv(file.path(N, "Mosq-Net-Efficacy/data/mortality_data_from_Nash2021.csv"))
sets <- list(D77 = d77[d77$Hut %in% c("East", "West"), ],
             D80 = d80[d80$Hut %in% c("East", "West"), ])

make_data <- function(mt) list(S = nrow(mt),
                                N_b = as.integer(mt$Bioassay_N_tested),
                                N_h = as.integer(mt$N_total),
                                X_b = as.integer(mt$Bioassay_N_tested - mt$Bioassay_N_dead),
                                X_h = as.integer(mt$N_total - mt$N_dead),
                                nsite = length(unique(mt$Site)),
                                site = as.numeric(factor(mt$Site)),
                                S_test = 101, theta_b_test = seq(0, 1, length = 101))

models <- c(loglogistic = file.path(N, "nash_supp/nash_A1_loglogistic.stan"),
            logistic = file.path(N, "nash_supp/nash_A1_logistic.stan"))
for (ds in names(sets)) for (hut in c("All", "West", "East")) for (m in names(models)) {
  mt <- sets[[ds]]
  if (hut != "All") mt <- mt[mt$Hut == hut, ]
  dl <- make_data(mt)
  cat(format(Sys.time(), tz = "Australia/Perth", usetz = TRUE), ds, hut, m,
      "rows", dl$S, "sites", dl$nsite, "\n")
  fit <- stan(file = models[[m]], data = dl, chains = 4, iter = 4000, warmup = 2000,
              seed = 20211, refresh = 0)
  saveRDS(list(fit = fit, data = mt), file.path(out, sprintf("%s_%s_%s.rds", ds, hut, m)))
  print(summary(fit, pars = c("a", "b", "sigma", "sigma_b", "sigma_h"))$summary[, c("50%", "2.5%", "97.5%", "n_eff", "Rhat")])
  cat("divergences", get_num_divergent(fit), "treedepth hits", get_num_max_treedepth(fit), "\n")
}
cat("done", format(Sys.time(), tz = "Australia/Perth", usetz = TRUE), "\n")
