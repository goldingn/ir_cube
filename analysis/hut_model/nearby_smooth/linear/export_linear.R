# ARCHIVED SNAPSHOT (copied 5 Dec 2026 from the working folder ~/ir_cube_checks/2026-11-30_epi_impact; not rerun since).
# Paths below are the working-folder originals; to rerun, repoint them with analysis/hut_model/paths.R (HUT, HUT_OUT).
# Linear (nearby_v2) model refits on the cleaned nearby set (exclusions in common.R): 25 km +-3 y, 25 km all years and
# 10 km all years; data saved to linear/data/<id>__<fold>.rds with nearby_v2's stan_data_for(), unchanged.
source("/home/nick/ir_cube_checks/2026-11-30_epi_impact/dual_ai/nearby_smooth/common.R")
sites <- sites_tbl(); own <- own_bioassays(sites)
rho_tbl <- own %>% distinct(insecticide, rho)
pops_own <- own %>% distinct(population, site, year) %>% arrange(population)
lin <- tribble(~id, ~km, ~window, "r25w3", 25, 3, "r25wall", 25, Inf, "r10wall", 10, Inf)
names <- character(0)
for (k in seq_len(nrow(lin))) {
  nb <- nearby_for(lin$km[k], lin$window[k], sites)
  for (f in c("full", unique(own$site))) {
    d <- stan_data_for(own, nb, sites, rho_tbl, pops_own, holdout_site = if (f == "full") NULL else f)
    name <- paste0(lin$id[k], "__", f)
    saveRDS(d, file.path(OUT, "linear", "data", paste0(name, ".rds"))); names <- c(names, name)
  }
  message(lin$id[k], ": NN ", d$NN)
}
writeLines(names, file.path(OUT, "linear", "data", "tasks.txt"))
