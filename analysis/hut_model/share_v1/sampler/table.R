tags <- commandArgs(TRUE)
key <- c("sigma_x", "sigma_epsx", "sigma_eps0", "sigma_0", "c1_s[1]", "tau_s[1]", "mu_x[1]", "alpha")
rows <- lapply(tags, function(t) {
  s <- readRDS(sprintf("jobs/%s/fits/f3a_splPDEN_%s_summary.rds", t, t))
  c(fit = t, div = s$div, total_min = round(s$minutes, 1), sample_min = round(s$samp_s / 60, 1), max_rhat = round(max(s$rh), 3),
    min_ess = round(min(s$ess)), min_ess_par = names(which.min(s$ess)), med_ess = round(median(s$ess)),
    min_ess_s = round(min(s$ess) / s$samp_s, 2), med_ess_s = round(median(s$ess) / s$samp_s, 2),
    leapfrog = paste(round(s$nleap), collapse = "/"), step = paste(signif(s$step, 2), collapse = "/"),
    setNames(round(s$ess[key] / s$samp_s, 2), paste0("ess/s ", key)))
})
print(t(do.call(rbind, rows)), quote = FALSE)
