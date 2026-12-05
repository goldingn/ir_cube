# Driver: runs the distributed Part 1 script unchanged except for the substitutions in
# ../churcher2024_script.diff (colour helper) and ../churcher2024_stan_syntax.diff (array syntax).
# Working directory = copy of the repo layout, so the script's relative paths resolve.
source(file.path(Sys.getenv("HUT_DIR", "analysis/hut_model"), "paths.R"))
setwd(file.path(HUT_CHECKS, "nash_replicate/churcher2024_run"))   # third-party code and data (copy of the repo layout), not in git
cat("start", format(Sys.time(), tz = "Australia/Perth", usetz = TRUE), "\n")
png("figS1A_rerun.png", width = 6, height = 5.5, units = "in", res = 150)
source("R code/Part 1 log logistic fit.R", echo = TRUE, max.deparse.length = Inf)
dev.off()
saveRDS(stan_base, "fit_rerun.rds")
cat("seed used:", stan_base@stan_args[[1]]$seed, "\n")
cat("end", format(Sys.time(), tz = "Australia/Perth", usetz = TRUE), "\n")
print(sessionInfo())
