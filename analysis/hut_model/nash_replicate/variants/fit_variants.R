# Four variants of the Churcher et al. 2024 bioassay-EHT fit on its 51 rows.
#   v1 log-logistic, binomial bioassay      = Mosq-Net-Efficacy Part 1 script and Stan model as
#                                             distributed (array syntax converted only)
#   v2 log-logistic, beta-binomial bioassay = v1 with the bioassay likelihood line changed
#   v3 logistic, binomial bioassay          = v1 with Nash Supplementary file 5's logistic function
#                                             and unbounded a (identical to Supp 5 apart from comments)
#   v4 logistic, beta-binomial bioassay     = v3 with the bioassay likelihood line changed
# Diffs: model_changes_vs_v1.diff, model_change_v4_vs_v3.diff.
# Data: built by evaluating the distributed script's own lines (read, drop Ifakara, product filter,
# data_list_MT). Settings as in the script: 4 chains, iter 2000, warmup 1000, adapt_delta 0.8,
# max_treedepth 20; seed added. If a fit has divergences it is rerun with adapt_delta 0.95, then 0.99.
suppressMessages({library(rstan); library(dplyr)})
source(file.path(Sys.getenv("HUT_DIR", "analysis/hut_model"), "paths.R"))
N <- file.path(HUT_CHECKS, "nash_replicate")   # outputs and third-party inputs (Mosq-Net-Efficacy clone, supplements); code: HUT/nash_replicate
V <- file.path(N, "variants")
dir.create(file.path(V, "fits"), showWarnings = FALSE)
rstan_options(auto_write = TRUE)

setwd(file.path(N, "churcher2024_run"))
ex <- parse("R code/Part 1 log logistic fit.R")
for (i in 4:9) eval(ex[[i]])   # mt and data_list_MT exactly as the script builds them
options(mc.cores = 4)
stopifnot(nrow(mt) == 51, data_list_MT$nsite == 13)

# Fixed beta-binomial ICC per row by bioassay insecticide (bioassay_rho_hierarchical.csv, read only).
# Mapping as nash_refit/prepare_data.R: "pyrethroid" (pre-2000 rows) takes the net's insecticide;
# cypermethrin -> Alpha-cypermethrin; bifenthrin -> Permethrin (neither occurs in these 51 rows).
rho_tab <- read.csv(file.path(HUT, "../../outputs/bioassay_rho_hierarchical.csv"))   # the IR cube outputs
rho_by_type <- setNames(rho_tab$rho, rho_tab$insecticide_type)
ins <- ifelse(mt$Bioassay_insecticide == "pyrethroid", mt$Net_insecticide, mt$Bioassay_insecticide)
ins <- recode(ins, deltamethrin = "Deltamethrin", permethrin = "Permethrin",
              alphacypermethrin = "Alpha-cypermethrin", lambdacyhalothrin = "Lambda-cyhalothrin",
              cypermethrin = "Alpha-cypermethrin", bifenthrin = "Permethrin")
rho_b <- unname(rho_by_type[ins])
stopifnot(!anyNA(rho_b))
rho_rows <- data.frame(row = seq_len(nrow(mt)), Trial_code = mt$Trial_code, Site = mt$Site, Net = mt$Net,
                       Bioassay_insecticide = mt$Bioassay_insecticide, Net_insecticide = mt$Net_insecticide,
                       rho_insecticide = ins, rho = rho_b)
write.csv(rho_rows, file.path(V, "rho_by_row.csv"), row.names = FALSE)
print(count(rho_rows, Bioassay_insecticide, rho_insecticide, rho))

variants <- data.frame(id = c("v1", "v2", "v3", "v4"),
                       form = c("loglogistic", "loglogistic", "logistic", "logistic"),
                       bioassay = c("binomial", "betabinomial", "binomial", "betabinomial"),
                       file = c("v1_loglogistic_binomial.stan", "v2_loglogistic_betabinomial.stan",
                                "v3_logistic_binomial.stan", "v4_logistic_betabinomial.stan"))
seed <- 20241130
for (k in seq_len(nrow(variants))) {
  v <- variants[k, ]
  dl <- data_list_MT
  if (v$bioassay == "betabinomial") dl$rho_b <- rho_b
  for (ad in c(0.8, 0.95, 0.99)) {
    cat(format(Sys.time(), tz = "Australia/Perth", usetz = TRUE), v$id, v$form, v$bioassay,
        "adapt_delta", ad, "\n")
    fit <- rstan::stan(file = file.path(HUT, "nash_replicate/variants/stan", v$file), data = dl, warmup = 1000,
                       control = list(adapt_delta = ad, max_treedepth = 20),
                       iter = 2000, chains = 4, seed = seed, refresh = 0)
    nd <- get_num_divergent(fit)
    cat("  divergences", nd, "treedepth hits", get_num_max_treedepth(fit), "\n")
    if (nd == 0) break
  }
  saveRDS(list(fit = fit, variant = v, adapt_delta = ad, seed = seed, mt = mt, rho_b = rho_b),
          file.path(V, "fits", paste0(v$id, ".rds")))
  print(summary(fit, pars = c("a", "b", "sigma", "sigma_b", "sigma_h"))$summary[, c("50%", "2.5%", "97.5%", "n_eff", "Rhat")])
}
cat("done", format(Sys.time(), tz = "Australia/Perth", usetz = TRUE), "\n")
