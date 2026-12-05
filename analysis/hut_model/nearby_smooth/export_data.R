# ARCHIVED SNAPSHOT (copied 5 Dec 2026 from the working folder ~/ir_cube_checks/2026-11-30_epi_impact; not rerun since).
# Paths below are the working-folder originals; to rerun, repoint them with analysis/hut_model/paths.R (HUT, HUT_OUT).
# Saves the Stan data of every fit to data/<option id>__<fold>.rds (fold = "full" or the held-out site) and
# data/tasks.txt (fit names). Snapshot of the nearby records' md5 in logs/records_md5.txt.
source("/home/nick/ir_cube_checks/2026-11-30_epi_impact/dual_ai/nearby_smooth/common.R")
sites <- sites_tbl(); own <- own_bioassays(sites)
rho_tbl <- own %>% distinct(insecticide, rho)
pops_own <- own %>% distinct(population, site, year) %>% arrange(population)
writeLines(c(format(Sys.time()), tools::md5sum(file.path(NB, "nearby", c("records.csv", "distances.csv")))),
           file.path(OUT, "logs", "records_md5.txt"))
names <- character(0)
for (k in seq_len(nrow(opts))) {
  nb <- nearby_for(opts$km[k], opts$window[k], sites)
  for (f in c("full", unique(own$site))) {
    d <- stan_data_smooth(own, nb, sites, rho_tbl, pops_own, holdout_site = if (f == "full") NULL else f)
    name <- paste0(opts$id[k], "__", f)
    saveRDS(d, file.path(OUT, "data", paste0(name, ".rds")))
    names <- c(names, name)
  }
  message(opts$id[k], ": NN ", d$NN, ", Y ", d$Y, ", NLOC ", d$NLOC)
}
writeLines(names, file.path(OUT, "data", "tasks.txt"))
