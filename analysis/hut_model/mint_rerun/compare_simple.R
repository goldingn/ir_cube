# ARCHIVED SNAPSHOT (copied 5 Dec 2026 from the working folder ~/ir_cube_checks/2026-11-30_epi_impact; not rerun since).
# Paths below are the working-folder originals; to rerun, repoint them with analysis/hut_model/paths.R (HUT, HUT_OUT).
# malariasimple (deterministic) against malariasimulation, from the outputs of
# bench_simple.R: PfPR 0-5 in the year before nets, and all-age clinical cases
# per person per year over the 3 years after, without and with nets.
dir <- "/home/nick/ir_cube_checks/2026-11-30_epi_impact/dual_ai/mint_rerun"
s <- readRDS(file.path(dir, "bench_simple_out.rds"))
m <- readRDS(file.path(dir, "bench_simple_malsim_out.rds"))
yr <- 365; td <- 6 * yr + 1; te <- 9 * yr; pop <- 50000
simple <- function(o) {
  w <- o$time >= td & o$time <= te
  wb <- o$time >= td - yr & o$time < td
  c(pfpr = mean(o$n_detect_0_1825[wb] / o$n_0_1825[wb]),
    cases = sum(o$n_clin_inc_0_Inf[w]) / pop / 3)
}
malsim_cases <- function(o) {
  w <- o$timestep >= td & o$timestep <= te
  sum(o$n_inc_clinical_0_36500[w]) / mean(o$n_age_0_36500[w]) / 3
}
wb <- m$burn$timestep >= td - yr
res <- data.frame(
  model = c("malariasimple_det", "malariasimulation_50k"),
  pfpr_0_5_year_before = c(simple(s$none)[["pfpr"]],
    mean(m$burn$n_detect_lm_0_1825[wb] / m$burn$n_age_0_1825[wb])),
  cases_none = c(simple(s$none)[["cases"]], malsim_cases(m$none)),
  cases_nets = c(simple(s$nets)[["cases"]], malsim_cases(m$nets)))
res$cases_averted <- res$cases_none - res$cases_nets
res$relative_reduction <- res$cases_averted / res$cases_none
print(res, digits = 3)
write.csv(res, file.path(dir, "bench_simple_comparison.csv"), row.names = FALSE)
