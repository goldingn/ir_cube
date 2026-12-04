# Which case definition reproduces MINT's no-net meanCases? Uses
# malariasimulation 3.0.1's own human equilibrium (the state set_equilibrium
# starts every burn-in from; no simulation, no seasonality, so it stands for
# the perennial strata) at our treatment coverage, to get clinical incidence
# by age at a given PfPR0-5, and compares candidate definitions with MINT's
# no-net meanCases (Zenodo 8344312 tables, mean of the setting's 6 "none" rows
# as R/net_effectiveness.R's none_cases_smoothed). Read-only; writes
# equilibrium_age_bands.csv here.
# Usage: Rscript equilibrium_age_bands.R
source(file.path(Sys.getenv("HUT_DIR", "analysis/hut_model"), "paths.R"))
source(file.path(HUT, "mint_sim/common.R"))
out_dir <- file.path(mint_sim_dir, "case_definitions")

# equilibrium by age at one EIR (per adult per year, as set_equilibrium),
# with malariasimulation's default human parameters and our ft (0.416)
p <- malariasimulation::get_parameters()
p <- malariasimulation::set_drugs(
  p, list(malariasimulation::AL_params, malariasimulation::SP_AQ_params))
p <- malariasimulation::set_clinical_treatment(
  p, drug = 1, timesteps = 1, coverages = treatment[["AL"]])
p <- malariasimulation::set_clinical_treatment(
  p, drug = 2, timesteps = 1, coverages = treatment[["SP_AQ"]])
eq_params <- malariasimulation:::translate_parameters(p)
ft <- sum(treatment)
ages <- 0:999 / 10  # malariasimulation's EQUILIBRIUM_AGES (years)

summarise_eq <- function(eir) {
  e <- malariaEquilibrium::human_equilibrium(
    EIR = eir, ft = ft, p = eq_params, age = ages,
    h = malariaEquilibrium::gq_normal(p$n_heterogeneity_groups))$states
  # each row is the age band [age, next age); prop, pos_M and inc are shares
  # of the whole population, inc per day
  u5 <- e[, "age"] < 5
  m6_5 <- e[, "age"] >= 0.5 & e[, "age"] < 5
  b2_10 <- e[, "age"] >= 2 & e[, "age"] < 10
  data.frame(
    eir = eir,
    pfpr_0_5 = sum(e[u5, "pos_M"]) / sum(e[u5, "prop"]),
    pfpr_6m_5 = sum(e[m6_5, "pos_M"]) / sum(e[m6_5, "prop"]),
    pfpr_2_10 = sum(e[b2_10, "pos_M"]) / sum(e[b2_10, "prop"]),
    share_u5 = sum(e[u5, "prop"]),
    # clinical cases per person per year, all ages (what we extract)
    inc_all = 365 * sum(e[, "inc"]),
    # clinical cases in children under 5, per child under 5 per year
    inc_u5_per_child = 365 * sum(e[u5, "inc"]) / sum(e[u5, "prop"]),
    # clinical cases in children under 5, per person (all ages) per year
    inc_u5_per_person = 365 * sum(e[u5, "inc"]),
    # severe cases, all ages, per person per year
    sev_all = 365 * sum(e[, "sev_inc"])
  )
}

scan <- do.call(rbind, lapply(exp(seq(log(0.05), log(500), length.out = 300)),
                              summarise_eq))
at <- function(target, column = "pfpr_0_5") {
  eir <- exp(approx(qlogis(scan[[column]]), log(scan$eir), qlogis(target))$y)
  summarise_eq(eir)
}
levels <- c(0.05, 0.1, 0.2, 0.3, 0.4, 0.5, 0.6)
eq <- do.call(rbind, lapply(levels, at))
eq$prevalence <- levels

# MINT's no-net meanCases, mean over the 6 resistance levels, by seasonality
mint_dir <- "data/raw/mint_zenodo_8344312"
index <- subset(readRDS(file.path(mint_dir, "index.rds")),
                itnUsage == "0%" & sprayInput == "0%")
files <- paste0("table/", index$index, ".rds")
tmp <- tempfile()
unzip(file.path(mint_dir, "table.zip"), files = files, exdir = tmp)
index$none_cases <- sapply(file.path(tmp, files), function(f) {
  d <- readRDS(f)
  d$meanCases[d$intervention == "none"]
})
index$none_prev_y1_3 <- sapply(file.path(tmp, files), function(f) {
  d <- readRDS(f)
  mean(unlist(d[d$intervention == "none", c("prevYear1", "prevYear2",
                                             "prevYear3")]))
})
index$prevalence <- as.numeric(sub("%", "", index$currentPrevalence)) / 100
mint <- aggregate(cbind(none_cases, none_prev_y1_3) ~ prevalence +
                    seasonalityOfTransmission, data = index, FUN = mean)
mint <- reshape(mint, idvar = "prevalence", timevar = "seasonalityOfTransmission",
                direction = "wide")

res <- merge(eq, mint, by = "prevalence")
res$ratio_all_to_mint_perennial <- res$inc_all / res$none_cases.perennial
res$ratio_u5_person_to_mint_perennial <- res$inc_u5_per_person /
  res$none_cases.perennial
# the same, at the PfPR0-5 MINT's no-net runs actually reached (mean of
# prevYear1-3, perennial) rather than at the nominal level
res$u5_person_at_mint_prev <- sapply(res$none_prev_y1_3.perennial, function(x) {
  at(x)$inc_u5_per_person
})
res$ratio_u5_person_at_mint_prev_to_mint_perennial <-
  res$u5_person_at_mint_prev / res$none_cases.perennial
write.csv(res, file.path(out_dir, "equilibrium_age_bands.csv"),
          row.names = FALSE)
print(res, digits = 3)
