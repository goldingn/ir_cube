# Model-implied ratio of clinical cases (3 y after one campaign, 60% use), dual-AI vs pyrethroid-only nets, at the
# bioassay mortality of the IG2 RCT sites, against the trials' rate ratios (~0.5-0.55 over 2 y)
source(file.path(Sys.getenv("HUT_DIR", "analysis/hut_model"), "paths.R"))
source(file.path(HUT, "review_bias/engine.R"))
source(file.path(HUT, "review_bias/decay_variant.R"))
vt <- decay_variant(T_pyr = 2.64)
sets <- list(baseline = base_hut, a_dual_g_eq_pyr = mutate(base_hut, g_dual = g_pyr), e_Tpyr_2.64 = vt,
             e_plus_a = mutate(vt, g_dual = g_pyr))
out <- map_dfr(names(sets), function(nm) {
  h <- sets[[nm]] %>% filter(k %in% c(0.1, 0.2, 0.3, 0.5))
  long <- bind_rows(tibble(draw = h$draw, k = h$k, type = "pyr", m = pmin(h$m_pyr, m_max), log_g = pmin(pmax(log(h$g_pyr), lg_rng[1]), lg_rng[2])),
                    tibble(draw = h$draw, k = h$k, type = "dual", m = pmin(h$m_dual, m_max), log_g = pmin(pmax(log(h$g_dual), lg_rng[1]), lg_rng[2])))
  levels_tab %>% filter(prevalence %in% c(0.2, 0.4, 0.6)) %>% pmap_dfr(function(stratum, prevalence, log_eir) {
    y <- as.vector(predict(emulator[[stratum]]$effect, mutate(long, log_eir = log_eir)))
    long %>% select(draw, k, type) %>% mutate(y = y) %>% pivot_wider(names_from = type, values_from = y) %>%
      mutate(stratum = stratum, prevalence = prevalence)
  }) %>% group_by(k, prevalence) %>%
    summarise(rr_dual_vs_pyr = mean(exp(dual - pyr)), cases_averted_pyr = mean(1 - exp(pyr)), .groups = "drop") %>% mutate(set = nm)
})
write_csv(out, file.path(OUT, "rct_check.csv"))
print(out %>% select(set, k, prevalence, rr_dual_vs_pyr) %>% pivot_wider(names_from = prevalence, values_from = rr_dual_vs_pyr, names_prefix = "PfPR") %>% as.data.frame(), digits = 3)
