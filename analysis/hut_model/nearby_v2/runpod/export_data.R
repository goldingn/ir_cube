# Saves the Stan data of every fit to runpod/data/<range id>__<fold>.rds (fold = "full" or the held-out site), and
# runpod/tasks.csv (fit name, data size) for launch.sh. Runs on the box.
source(file.path(Sys.getenv("HUT_DIR", "analysis/hut_model"), "paths.R"))
source(file.path(HUT, "nearby_v2/common.R"))
sites <- sites_tbl(); own <- own_bioassays(sites)
rho_tbl <- own %>% distinct(insecticide, rho)
pops_own <- own %>% distinct(population, site, year) %>% arrange(population)
tasks <- list()
for (k in seq_len(nrow(ranges))) {
  nb <- nearby_for(ranges$km[k], ranges$window[k], sites)
  for (f in c("full", unique(own$site))) {
    d <- stan_data_for(own, nb, sites, rho_tbl, pops_own, holdout_site = if (f == "full") NULL else f)
    name <- paste0(ranges$id[k], "__", f)
    saveRDS(d, file.path(OUT, "runpod", "data", paste0(name, ".rds")))
    tasks[[name]] <- tibble(name = name, NN = d$NN, NB = d$NB)
  }
}
write_csv(bind_rows(tasks), file.path(OUT, "runpod", "tasks.csv"))
