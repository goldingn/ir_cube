source(file.path(Sys.getenv("HUT_DIR", "analysis/hut_model"), "paths.R"))
source(file.path(HUT, "review_bias/engine.R"))
# retention: v1 emulator (exponential retention mean 5 y, all nets H = 2.64 y) at v2's m0 draws, vs (a2) (v2 emulator,
# Tan retention, H = 2.64 y)
em1 <- readRDS(file.path(R, "malariasimulation/emulator.rds"))
lv1 <- readRDS(file.path(R, "malariasimulation/curves_share_spl.rds"))$levels
print(head(lv1)); print(all.equal(lv1$log_eir, levels_tab$log_eir))
long <- bind_rows(tibble(draw = base_hut$draw, k = base_hut$k, type = "pyr", m = pmin(base_hut$m_pyr, m_max)),
                  tibble(draw = base_hut$draw, k = base_hut$k, type = "dual", m = pmin(base_hut$m_dual, m_max)))
sc_r <- lv1 %>% filter(!is.na(log_eir)) %>% pmap_dfr(function(stratum, prevalence, log_eir, ...) {
  a <- 1 - exp(as.vector(predict(em1[[stratum]]$effect, mutate(long, log_eir = log_eir))))
  long %>% select(draw, k, type) %>% mutate(a = a) %>% pivot_wider(names_from = type, values_from = a) %>%
    group_by(draw) %>% mutate(reference = pyr[near(k, 1)]) %>% ungroup() %>%
    transmute(stratum = stratum, prevalence = prevalence, draw, k, e = pyr / reference, e_d = dual / reference)
})
res <- bind_rows(summ("(r) v1 emulator: exp. retention 5 y, H 2.64 y all", sc_r),
                 read_csv(file.path(OUT, "scenarios_1.csv"), show_col_types = FALSE) %>% filter(grepl("a2", scenario)))
# absolute cases averted at k = 1 (pyr) under each retention, mean over strata and prevalence
a_abs <- function(em, lv, m, g = NULL) mean(unlist(lapply(seq_len(nrow(lv)), function(i) {
  if (is.na(lv$log_eir[i])) return(NULL)
  nd <- data.frame(log_eir = lv$log_eir[i], m = m); if (!is.null(g)) nd$log_g <- log(g)
  1 - exp(predict(em[[lv$stratum[i]]]$effect, nd)) })))
cat("share of cases averted, m = 0.56 (pyr k=1) and 0.758 (dual k=1): v1 retention",
    a_abs(em1, lv1, 0.56), a_abs(em1, lv1, 0.758), "; Tan retention H 2.64",
    a_abs(emulator, levels_tab, 0.56, net_gamman_days), a_abs(emulator, levels_tab, 0.758, net_gamman_days), "\n")
write_csv(res, file.path(OUT, "scenarios_3.csv")); options(width = 250); print(as.data.frame(res), digits = 3)
