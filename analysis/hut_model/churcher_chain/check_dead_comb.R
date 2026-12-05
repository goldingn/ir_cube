# What N_dead_comb is (24 h or 72 h) by net class, in the data the Part 3 fits read.
suppressPackageStartupMessages(library(dplyr))
source(file.path(Sys.getenv("HUT_DIR", "analysis/hut_model"), "paths.R"))
repo <- file.path(HUT_CHECKS, "nash_replicate/Mosq-Net-Efficacy")
pub <- read.csv(file.path(repo, "data/All Hut Studies April 2022 public.csv"))
pyr_only <- c("Olyset Net", "Interceptor", "PermaNet 2.0", "PermaNet2", "MiraNet", "DuraNet", "Duranet",
              "Yahe", "MAGNet", "DawaPlus 2.0", "Yorkool", "Panda Net 2.0", "PandaNet 2.0", "Royal Sentry")
pbo <- c("Olyset Plus", "OlysetPlus", "PermaNet 3.0", "PermaNet3", "Veeralin", "DawaPlus 3.0", "DawaPlus 4.0", "Dawaplus 4.0")
pyrrole <- c("Interceptor G2", "InterceptorG2", "Phantom SC + Fendona SC", "PermaNetP191")
r <- pub %>% filter(!is.na(N_dead_comb), Totals_known != 0, !is.na(N_total), Intervention != "Untreated",
                    Hut != "Ifakara", No_washes == 0, Intervention %in% c(pyr_only, pbo, pyrrole)) %>%
  mutate(class = case_when(Intervention %in% pyr_only ~ "pyr-only", Intervention %in% pbo ~ "PBO", TRUE ~ "pyrrole"),
         def = case_when(!is.na(N_72h_mort) & N_dead_comb == N_72h_mort & (is.na(N_24h_mort) | N_24h_mort != N_72h_mort) ~ "72h",
                         !is.na(N_24h_mort) & N_dead_comb == N_24h_mort ~ "24h",
                         TRUE ~ "other"))
print(table(r$class, r$def))
cat("\npyrrole rows in the public file (Part 3 filter):\n")
print(r %>% filter(class == "pyrrole") %>%
        transmute(Orig_ID, R_ID, Intervention, Hut, N_total, N_fed, N_24h_mort, N_72h_mort, N_dead_comb, N_Control,
                  fed = round(N_fed / N_total, 3), m72 = round(N_dead_comb / N_total, 3),
                  entry_ratio = round(N_total / N_Control, 3)), row.names = FALSE)
ok <- r %>% filter(class == "pyrrole", !is.na(N_24h_mort), !is.na(N_72h_mort), !is.na(N_fed))
cat("\npooled public pyrrole rows with 24h, 72h and fed:", nrow(ok), "\n")
with(ok, cat("  24h", round(sum(N_24h_mort)/sum(N_total),3), " 72h", round(sum(N_72h_mort)/sum(N_total),3),
             " delayed share", round(sum(N_72h_mort-N_24h_mort)/sum(N_72h_mort),3),
             " fed", round(sum(N_fed)/sum(N_total),3),
             " share of deaths fed: min", round(sum(pmax(0,N_fed+N_72h_mort-N_total))/sum(N_72h_mort),3),
             " indep", round(sum(N_fed*N_72h_mort/N_total)/sum(N_72h_mort),3),
             " max", round(sum(pmin(N_fed,N_72h_mort))/sum(N_72h_mort),3), "\n"))
cat("\npc_dead_chlor non-missing rows:", sum(!is.na(pub$pc_dead_chlor)), "\n")
print(pub %>% filter(!is.na(pc_dead_chlor)) %>% select(Orig_ID, Intervention, N_total, N_24h_mort, N_72h_mort, N_dead_comb, pc_dead, pc_dead_chlor, pc_dead_comb) %>% head(20), row.names = FALSE)
