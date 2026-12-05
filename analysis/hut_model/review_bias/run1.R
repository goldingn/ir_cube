source(file.path(Sys.getenv("HUT_DIR", "analysis/hut_model"), "paths.R"))
source(file.path(HUT, "review_bias/engine.R"))
res <- list()
# baseline from the saved curves (no re-prediction), and re-predicted (checks the engine)
sc0 <- base_cv$stratum_curves %>% select(stratum, prevalence, draw, k, e, e_d)
res$base_saved <- summ("baseline (saved curves)", sc0)
t0 <- Sys.time(); sc_b <- curves_from(base_hut); cat("predict time", format(Sys.time() - t0), "\n")
cat("max |diff| e, e_d vs saved:", max(abs(sc_b$e - sc0$e)), max(abs(sc_b$e_d - sc0$e_d)), "\n")
saveRDS(sc0, file.path(OUT, "sc_base.rds"))
# e* sensitivity on baseline curves
for (es in c(0.75, 0.80, 0.85, 0.87, 0.90, 0.95)) res[[paste0("estar", es)]] <- summ(sprintf("e* = %.2f", es), sc0, es)
# current-prevalence proxy: each 2000 band read at about 0.6 x its prevalence
res$prev_shift <- summ("bands at ~0.6 x PfPR2000 (5,5,10,20,20,30,40)", sc0, band_prev = c(0.05, 0.05, 0.1, 0.2, 0.2, 0.3, 0.4))
# (a) dual-AI gamman = pyrethroid-only gamman (same draw, k): MINT's convention for pyrrole nets
sc_a <- curves_from(mutate(base_hut, g_dual = g_pyr)); saveRDS(sc_a, file.path(OUT, "sc_a.rds"))
res$a <- summ("(a) dual gamman = pyr gamman", sc_a)
# (a2) both nets H = 2.64 y (the first design's decay), with v2's MITN retention
sc_a2 <- curves_from(mutate(base_hut, g_dual = net_gamman_days, g_pyr = net_gamman_days)); saveRDS(sc_a2, file.path(OUT, "sc_a2.rds"))
res$a2 <- summ("(a2) both H = 2.64 y", sc_a2)
# (a3) dual gamman doubled (half-life x2), and dual half-life = geometric mean of its own and pyr's
sc_a3 <- curves_from(mutate(base_hut, g_dual = 2 * g_dual)); res$a3 <- summ("(a3) dual half-life x 2", sc_a3)
sc_a4 <- curves_from(mutate(base_hut, g_dual = sqrt(g_dual * g_pyr))); res$a4 <- summ("(a4) dual half-life = geo mean(dual, pyr)", sc_a4)
# (a5) pyr gamman = 2.64 y only (pyr decay as MINT), dual unchanged
sc_a5 <- curves_from(mutate(base_hut, g_pyr = net_gamman_days)); res$a5 <- summ("(a5) pyr H = 2.64 y, dual own", sc_a5)
out <- bind_rows(res); write_csv(out, file.path(OUT, "scenarios_1.csv"))
print(as.data.frame(out), digits = 3)
