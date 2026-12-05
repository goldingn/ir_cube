# ARCHIVED SNAPSHOT (copied 5 Dec 2026 from the working folder ~/ir_cube_checks/2026-11-30_epi_impact; not rerun since).
# Paths below are the working-folder originals; to rerun, repoint them with analysis/hut_model/paths.R (HUT, HUT_OUT).
# With vs without nearby bioassays (50 km, all years, location slopes): log Bayes factors of the pyrethroid forms
# against linear (drop_pbo = 1), and ell_D, phi (West and Central Africa), phi_E (East Africa) in the phi_region fits
suppressMessages(library(tidyverse))
V5 <- "/home/nick/ir_cube_checks/2026-11-30_epi_impact/dual_ai/joint_v5"
NBD <- "/home/nick/ir_cube_checks/2026-11-30_epi_impact/dual_ai/joint_v5_nearby"
ev <- bind_rows(read_csv(file.path(V5, "ml", "evidence.csv"), show_col_types = FALSE) %>% mutate(nearby = "none"),
                read_csv(file.path(NBD, "ml", "evidence.csv"), show_col_types = FALSE) %>%
                  mutate(nearby = "50 km, all years")) %>%
  mutate(form = case_when(str_detect(run, "form1") ~ "mixture", str_detect(run, "form2") ~ "equal resistance",
                          str_detect(run, "form3") ~ "probit", TRUE ~ "linear"))
print(ev %>% select(nearby, form, seed, log_ml, se, min_ess, max_rhat_ll, divergent), width = Inf)
evm <- ev %>% group_by(nearby, form) %>% summarise(log_ml = mean(log_ml), se = sqrt(sum(se^2)) / n(), .groups = "drop")
lin <- evm %>% filter(form == "linear") %>% select(nearby, lin = log_ml, lin_se = se)
cat("\nlog BF against linear (seeds averaged where two)\n")
print(evm %>% left_join(lin, by = "nearby") %>% filter(form != "linear") %>%
        transmute(nearby, form, log_bf = round(log_ml - lin, 1), se = round(sqrt(se^2 + lin_se^2), 1)))
q <- function(x) sprintf("%.2f (%.2f-%.2f)", median(x), quantile(x, 0.025), quantile(x, 0.975))
for (f in c("v5_ell_dual0_phi_region", "v5_ell_dual1_phi_region")) {
  a <- readRDS(file.path(V5, "fits", paste0(f, ".rds")))
  b <- readRDS(file.path(NBD, "fits", paste0(f, "_nb50_all_slope.rds")))
  cat("\n", f, "\n")
  for (p in c("ell_D", "phi", "phi_E", "eta0", "eta1", "beta_year", "sigma_c", "sigma_b", "sigma_loc", "sigma_slope")) {
    cat(sprintf("  %-11s none %-22s nearby %s\n", p, if (!is.null(a$draws[[p]])) q(a$draws[[p]]) else "-",
                if (!is.null(b$draws[[p]])) q(b$draws[[p]]) else "-"))
  }
  cat(sprintf("  convergence: none %.0f min ESS, Rhat %.3f, %d div; nearby %.0f, %.3f, %d div, %.1f min\n",
              a$min_ess, a$max_rhat, a$divergent, b$min_ess, b$max_rhat, b$divergent, b$minutes))
}
