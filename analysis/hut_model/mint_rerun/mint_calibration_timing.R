# ARCHIVED SNAPSHOT (copied 5 Dec 2026 from the working folder ~/ir_cube_checks/2026-11-30_epi_impact; not rerun since).
# Paths below are the working-folder originals; to rerun, repoint them with analysis/hut_model/paths.R (HUT, HUT_OUT).
# What prevalence did MINT v2 calibrate to? Compares each no-prior-
# intervention setting's simulated PfPR (no nets) before distribution with its
# nominal prevalence, from the published monthly series (Zenodo 8344312,
# prevalence.zip, 400 MB; not kept). Also: do the "none" and "llin" series
# share runs before distribution (they would, with common random numbers)?
# Usage: Rscript mint_calibration_timing.R <dir holding prevalence.zip>
args <- commandArgs(trailingOnly = TRUE)
setwd(args[1])
idx <- readRDS("/home/nick/Dropbox/github/ir_cube_epi_impact/data/raw/mint_zenodo_8344312/index.rds")
sel <- subset(idx, itnUsage == "0%" & sprayInput == "0%")
unzip("prevalence.zip", files = paste0("prevalence/", sel$index, ".rds"), exdir = ".")
res <- do.call(rbind, lapply(seq_len(nrow(sel)), function(i) {
  d <- readRDS(paste0("prevalence/", sel$index[i], ".rds"))
  n <- subset(d, intervention == "none" & netUse == 0 & irsUse == 0)
  l <- subset(d, intervention == "llin" & abs(netUse - 0.6) < 1e-9 & irsUse == 0)
  pre <- n$month %in% -12:-1
  data.frame(sel[i, c("currentPrevalence", "seasonalityOfTransmission",
                      "bitingPeople", "bitingIndoors", "levelOfResistance")],
             target = as.numeric(sub("%", "", sel$currentPrevalence[i])) / 100,
             mean_months_m12_m1 = mean(n$value[pre]),
             month_0 = n$value[n$month == 0],
             max_months_m12_m1 = max(n$value[pre]),
             month_of_max = n$month[pre][which.max(n$value[pre])],
             mean_abs_llin60_minus_none_before = mean(abs(
               l$value[l$month %in% -12:-1] - n$value[pre])))
}))
write.csv(res, "/home/nick/ir_cube_checks/2026-11-30_epi_impact/dual_ai/mint_rerun/mint_calibration_timing.csv",
          row.names = FALSE)
agg <- aggregate(cbind(ratio_mean_prev_year = mean_months_m12_m1 / target,
                       ratio_month_0 = month_0 / target,
                       ratio_peak = max_months_m12_m1 / target,
                       month_of_max) ~ seasonalityOfTransmission + target,
                 data = res, FUN = mean)
print(agg, digits = 3)
