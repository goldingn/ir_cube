# The third simulation design (malariasimulation, 5 Dec 2026): net retention from prospective all-cause cohorts of
# campaign nets instead of the MITN crop-loss curve (dual_ai/net_retention/NOTES.md: PMI durability monitoring, pooled
# median 2.5 y, 37% of nets left at 3 y; compact sigmoid, kappa 20 fits the cohorts within 0.01 at 1-3 y). Retention
# "logistic" with logistic_half_life = 2.5 y = 912.5 days and logistic_k = 20 (columns retention_half_life_days,
# retention_k; run_malsim_group.R). To run on the Linux box overnight the design is the second design's runs at its
# first 20 log EIRs per stratum (burn_in_index <= 20 of 40: the first 20 points of each stratum's scrambled Sobol
# sequence, themselves space-filling), with the same burn-ins, seeds and 12 nets each: 160 burn-ins, 2080 runs. The
# second design's runs at the same points (Tan's curve) are thus paired with these. Writes results/design_v3.csv; the
# runs go to results/malariasimulation_v3/ (run_malsim_group.R <design> <burn_in> malariasimulation_v3).
# Arguments [half-life years = 2.5] [design file = design_v3.csv] [log EIRs per stratum = 20]: the sensitivity
# design at the high end of the cohort range is Rscript design_v3.R 3.5 design_v4.csv 10 (runs in
# results/malariasimulation_v4/; 10 log EIRs per stratum, to fit the box's night: the box runs ~4 runs a minute).
source(file.path(Sys.getenv("HUT_DIR", "analysis/hut_model"), "paths.R"))
source(file.path(HUT, "mint_sim/common.R"))
args <- commandArgs(trailingOnly = TRUE)
h <- if (length(args) > 0) as.numeric(args[1]) else 2.5
out_file <- if (length(args) > 1) args[2] else "design_v3.csv"
n_eir <- if (length(args) > 2) as.integer(args[3]) else 20L
v2 <- read.csv(file.path(mint_sim_dir, "results", "design_v2.csv"))
design <- v2[v2$burn_in_index <= n_eir, ]
design$retention_half_life_days <- h * year
design$retention_k <- 20
stopifnot(length(unique(design$burn_in)) == nrow(strata) * n_eir, all(design$retention == "logistic"))
write.csv(design, file.path(mint_sim_dir, "results", out_file), row.names = FALSE)
cat(out_file, ": retention half-life", h, "y,", nrow(design), "runs,", length(unique(design$burn_in)), "burn-ins\n")
