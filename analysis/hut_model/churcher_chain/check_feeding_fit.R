# Observed successful feeding and entry vs the Part 3 curves at their medians, by net class
# (public April 2022 hut file, Part 3 filters). Also washed pyrrole rows.
suppressPackageStartupMessages(library(dplyr))
source(file.path(Sys.getenv("HUT_DIR", "analysis/hut_model"), "paths.R"))
base <- HUT_CHECKS
repo <- file.path(base, "nash_replicate/Mosq-Net-Efficacy")
pub <- read.csv(file.path(repo, "data/All Hut Studies April 2022 public.csv"))
pyr_only <- c("Olyset Net", "Interceptor", "PermaNet 2.0", "PermaNet2", "MiraNet", "DuraNet", "Duranet",
              "Yahe", "MAGNet", "DawaPlus 2.0", "Yorkool", "Panda Net 2.0", "PandaNet 2.0", "Royal Sentry")
pbo <- c("Olyset Plus", "OlysetPlus", "PermaNet 3.0", "PermaNet3", "Veeralin", "DawaPlus 3.0", "DawaPlus 4.0", "Dawaplus 4.0")
pyrrole <- c("Interceptor G2", "InterceptorG2", "Phantom SC + Fendona SC", "PermaNetP191")
det <- readRDS(file.path(repo, "stan model outputs/April_2022_ento_deterrence_AllRec_extract.rds"))
fed <- readRDS(file.path(repo, "stan model outputs/April_2022_ento_feeding_0washes_AllRec_extract.rds"))
pc <- median(det$c); pd <- median(det$d); pe <- median(det$e); pa <- median(fed$a); pb <- median(fed$b)
r <- pub %>% filter(!is.na(N_dead_comb), Totals_known != 0, !is.na(N_total), Intervention != "Untreated",
                    Hut != "Ifakara", Intervention %in% c(pyr_only, pbo, pyrrole)) %>%
  mutate(class = case_when(Intervention %in% pyr_only ~ "pyr-only", Intervention %in% pbo ~ "PBO", TRUE ~ "pyrrole"),
         m = N_dead_comb / N_total, s = 1 - m,
         k_obs = N_fed * (1 - m) / N_total,          # Part 3 line 309: fed x survival
         k_fit = 1 - exp(pb * (1 - exp(pa * s)) / pa),
         entry_obs = N_total / N_Control,
         entry_fit = 1 - pe * exp(pd * (1 - exp(pc * s)) / pc))
u <- r %>% filter(No_washes == 0, !is.na(N_fed))
cat("Unwashed rows (Part 3 fit set): pooled by class\n")
print(u %>% group_by(class) %>%
        summarise(rows = n(), mosquitoes = sum(N_total),
                  mortality = sum(N_dead_comb) / sum(N_total),
                  fed_alive_obs = sum(N_fed * (1 - m)) / sum(N_total),
                  fed_alive_fit = sum(k_fit * N_total) / sum(N_total),
                  entry_obs = sum(N_total) / sum(N_Control),
                  entry_fit = sum(entry_fit * N_Control) / sum(N_Control)) %>%
        mutate(across(where(is.double), ~ round(.x, 3))), width = 200)
cat("\nUnwashed rows binned by hut mortality (all classes): observed vs fitted fed-and-alive and entry\n")
print(u %>% mutate(bin = cut(m, c(0, 0.2, 0.4, 0.6, 0.8, 1), include.lowest = TRUE)) %>%
        group_by(bin) %>%
        summarise(rows = n(), mortality = sum(N_dead_comb) / sum(N_total),
                  fed_alive_obs = sum(N_fed * (1 - m)) / sum(N_total),
                  fed_alive_fit = sum(k_fit * N_total) / sum(N_total),
                  entry_obs = sum(N_total) / sum(N_Control),
                  entry_fit = sum(entry_fit * N_Control) / sum(N_Control)) %>%
        mutate(across(where(is.double), ~ round(.x, 3))), width = 200)
cat("\nPyrrole rows, unwashed: per row\n")
print(u %>% filter(class == "pyrrole") %>%
        transmute(Orig_ID, Intervention, N_total, m = round(m, 3), fed = round(N_fed / N_total, 3),
                  k_obs = round(k_obs, 3), k_fit = round(k_fit, 3),
                  entry_obs = round(entry_obs, 3), entry_fit = round(entry_fit, 3)), row.names = FALSE)
cat("\nWashed vs unwashed rows, pyrrole and pyr-only, same Orig_ID (all public rows, any hut except Ifakara)\n")
w <- r %>% filter(Orig_ID %in% unique(r$Orig_ID[r$class == "pyrrole"]), class %in% c("pyrrole", "pyr-only")) %>%
  transmute(Orig_ID, class, Intervention, No_washes, N_total, m24 = round(N_24h_mort / N_total, 3),
            m_comb = round(m, 3), fed = round(N_fed / N_total, 3))
print(w %>% arrange(Orig_ID, class, No_washes), row.names = FALSE)
