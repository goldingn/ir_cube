source(file.path(Sys.getenv("HUT_DIR", "analysis/hut_model"), "paths.R"))
source(file.path(HUT, "review_bias/engine.R"))
source(file.path(HUT, "review_bias/decay_variant.R"))
res <- list()
# replication check
v0 <- decay_variant()
chk <- inner_join(v0, base_hut, by = c("draw", "k"), suffix = c("", ".b"))
cat("replication max |diff| m_pyr, m_dual, rel g_pyr, rel g_dual:",
    max(abs(chk$m_pyr - chk$m_pyr.b)), max(abs(chk$m_dual - chk$m_dual.b)),
    max(abs(chk$g_pyr / chk$g_pyr.b - 1)), max(abs(chk$g_dual / chk$g_dual.b - 1)), "\n")
med <- function(v, nm) { v %>% filter(k %in% c(0, 0.5, 1)) %>% group_by(k) %>%
  summarise(m_pyr = median(m_pyr), H_pyr = median(g_pyr) * log(2) / 365, m_dual = median(m_dual), H_dual = median(g_dual) * log(2) / 365) %>%
  mutate(scenario = nm) }
meds <- list(med(v0, "base"))
vars <- list(
  c_pnd = list("(c) dual = PermaNet Dual nu", list(dual_product = "PermaNet Dual")),
  d_era1 = list("(d) era-1 exposure (x exp(mu_x))", list(exposure = "era1")),
  g_remean = list("(g) mortality averaged over exposure REs", list(exposure = "remean")),
  e_tpyr = list("(e) T_pyr = 2.64 y both nets, refit", list(T_pyr = 2.64)),
  e_tpyr2 = list("(e2) T_pyr = 2 y (prior median) both nets, refit", list(T_pyr = 2)),
  f_abbott = list("(f) Abbott-corrected m into chain, both nets", list(abbott = TRUE)))
for (nm in names(vars)) {
  v <- do.call(decay_variant, vars[[nm]][[2]]); meds[[nm]] <- med(v, vars[[nm]][[1]])
  sc <- curves_from(v); saveRDS(sc, file.path(OUT, paste0("sc_", nm, ".rds")))
  res[[nm]] <- summ(vars[[nm]][[1]], sc)
  # combined with dual gamman = pyr gamman (bracket for the single-gamman rn problem)
  if (nm %in% c("d_era1", "e_tpyr")) {
    sc2 <- curves_from(mutate(v, g_dual = g_pyr)); res[[paste0(nm, "_a")]] <- summ(paste(vars[[nm]][[1]], "+ (a)"), sc2)
  }
  cat(nm, "done\n")
}
out <- bind_rows(res); write_csv(out, file.path(OUT, "scenarios_2.csv"))
write_csv(bind_rows(meds), file.path(OUT, "scenarios_2_inputs.csv"))
options(width = 250); print(as.data.frame(bind_rows(meds)), digits = 3); print(as.data.frame(out), digits = 3)
