# share_v1: fitted trial log exposure (site + trial effect, posterior mean) of trials with treated arms, by which time
# points the trial reports (24 h only, 72 h only, both), under several fits. A systematic difference means the
# between-trial comparison of 24 h-only and 72 h-only trials is being absorbed by exposure, and can pull the 24 h share.
suppressMessages(library(tidyverse))
D <- "/home/nick/ir_cube_checks/2026-11-30_epi_impact/dual_ai"; SV <- file.path(D, "share_v1"); S2 <- file.path(D, "nearby_v2/stage2")
sd <- readRDS(file.path(SV, "runpod/data/s0_log.rds"))
ff <- c(s0_log = file.path(S2, "fits/nb25w3_form3.rds"), s0_lin = file.path(S2, "fits/nb25w3.rds"),
        s2_log = file.path(SV, "fits/s2_log.rds"), s3_log = file.path(SV, "fits/s3_log.rds"))
tr <- tibble(j = sd$trial_a, has24 = sd$has24, has72 = sd$has72, treated = sd$type_a > 0) %>% filter(treated) %>%
  group_by(j) %>% summarise(rep = case_when(all(has24 == 1 & has72 == 1) ~ "both", all(has24 == 1 & has72 == 0) ~ "24 h only",
                                             all(has72 == 1 & has24 == 0) ~ "72 h only", TRUE ~ "mixed"), arms = n())
res <- imap_dfr(ff, function(f, m) {
  d <- readRDS(f)$draws
  LE <- as.vector(d$sigma_x) * d$z_rx[, sd$site_t] + as.vector(d$sigma_epsx) * d$z_epsx
  tr %>% mutate(logE = colMeans(LE)[j], model = m)
})
print(res %>% group_by(model, rep) %>% summarise(trials = n(), arms = sum(arms), mean_logE = round(mean(logE), 2), .groups = "drop") %>%
        pivot_wider(names_from = model, values_from = mean_logE))
