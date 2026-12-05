# feedpw3nn (Nick, 5 Dec 2026): feedpw3 + the four clean no-net arms of data/no_net_arms.csv (condition no_net_clean;
# NOT the IRS / wall-lining no-net arms). Writes
#   share_v1/runpod/data/f3a_splPDENL_v7_feedpw3nn.rds   (feedpw3 data with 4 arms and 2 trials appended, nn = 1)
#   feeding/data/data_v7nn/{arms,trials,...}.csv          (data_v7 copied with the same rows appended; data_v7 untouched)
# Arms (type code 0 = no insecticide, so zero net hazard and the untreated 24 h share coefficient; net_a = 0):
#   NN1 syme2021 untreated hut      -> trial syme2021_cove_2018 (same trial as U39); 72 h dead 12 of 711
#   NN2 asale2014 unsprayed hut     -> Nash trial 3 (same trial as U1); 24 h dead 324 of 793
#   NN3 ngufor2014a trial-1 control -> NEW trial ngufor2014a_tiassale_t1 at Tiassale (its own trial, before Nash trial 14)
#   NN4 ngufor2014b trial-1 control -> NEW trial ngufor2014b_vdk_t1 at VDK (its own trial, before Nash trials 17, 18)
# Feeding for all four (West African huts); entering for NN1, NN2 (hut-nights 96 and 40, as U39 and U1, same blocks).
# New trials take their site, era and bioassay population from the matching trial; arms take lat/g_start/g_len/prod
# from the matching untreated arm (unused: no insecticide; marg24 = 0).
suppressMessages(library(tidyverse))
source(file.path(Sys.getenv("HUT_DIR", "analysis/hut_model"), "paths.R"))
SV <- file.path(HUT, "share_v1"); FD <- file.path(HUT, "feeding")
V7 <- file.path(HUT, "bioassay_audit/data_v7"); NV <- file.path(FD, "data/data_v7nn")
d <- readRDS(file.path(SV_OUT, "runpod/data/f3a_splPDENL_v7_feedpw3.rds"))
arms <- read_csv(file.path(V7, "arms.csv"), show_col_types = FALSE); trials <- read_csv(file.path(V7, "trials.csv"), show_col_types = FALSE)
stopifnot(all(d$trial_a == match(arms$trial, trials$trial)), d$A == nrow(arms), d$T == nrow(trials))
nn <- tribble(~arm_id, ~match, ~trial, ~new_trial, ~n, ~d24, ~d72, ~fed, ~nights, ~src,
  "NN1", "U39", "syme2021_cove_2018", FALSE, 711, NA, 12, 675, 96, "NO NET: Syme 2021 untreated hut (Tables 3-5)",
  "NN2", "U1", "Nash trial 3", FALSE, 793, 324, NA, 641, 40, "NO NET: Asale 2014 unsprayed hut (Results p5, Table 2)",
  "NN3", "U14", "ngufor2014a_tiassale_t1", TRUE, 53, 9, NA, 50, NA, "NO NET: Ngufor 2014a trial-1 control, untreated wall lining (Table 2)",
  "NN4", "U17", "ngufor2014b_vdk_t1", TRUE, 995, 81, NA, 781, NA, "NO NET: Ngufor 2014b trial-1 control, untreated lining (Table 3)")
im <- match(nn$match, arms$arm_id)
# trials
newt <- nn %>% filter(new_trial) %>% mutate(jm = d$trial_a[match(match, arms$arm_id)])
trials2 <- bind_rows(trials, tibble(trial = newt$trial, site = trials$site[newt$jm], year = trials$year[newt$jm],
                                    year_imputed = FALSE, population = trials$population[newt$jm]))
d$site_t <- c(d$site_t, d$site_t[newt$jm]); d$era_t <- c(d$era_t, d$era_t[newt$jm]); d$T <- nrow(trials2)
# arms
arms2 <- bind_rows(arms, tibble(arm_id = nn$arm_id, trial = nn$trial, type = "untreated", product = "untreated",   # scripts key on these; arm_id NN* and net_a = 0 mark no net
                                pyrethroid = NA, n = nn$n, d24 = nn$d24, d72 = nn$d72, age_years = 0, sources = nn$src))
ja <- match(nn$trial, trials2$trial)
add <- function(x, v) c(x, v)
d$type_a <- add(d$type_a, rep(0L, 4)); d$trial_a <- add(d$trial_a, ja); d$lat_a <- add(d$lat_a, d$lat_a[im])
d$age_a <- add(d$age_a, rep(0, 4)); d$xi_a <- add(d$xi_a, rep(0L, 4)); d$n_a <- add(d$n_a, nn$n)
d$has24 <- add(d$has24, as.integer(!is.na(nn$d24))); d$has72 <- add(d$has72, as.integer(!is.na(nn$d72)))
d$x24 <- add(d$x24, ifelse(is.na(nn$d24), 0L, nn$n - nn$d24)); d$x72 <- add(d$x72, ifelse(is.na(nn$d72), 0L, nn$n - nn$d72))
d$prod_a <- add(d$prod_a, d$prod_a[im]); d$pyr_a <- add(d$pyr_a, d$pyr_a[im])
d$g_len <- add(d$g_len, d$g_len[im]); d$g_start <- add(d$g_start, d$g_start[im])
ia <- d$A + 1:4; d$A <- d$A + 4L
# feeding (all four, West African huts = 1), entering (NN1, NN2)
bf <- d$blk_f[match(im, d$a_f)]
d$a_f <- add(d$a_f, ia); d$blk_f <- add(d$blk_f, bf); d$n_f <- add(d$n_f, nn$n); d$y_f <- add(d$y_f, nn$fed)
d$hut_f <- add(d$hut_f, rep(1L, 4)); d$NF <- length(d$a_f)
w <- which(!is.na(nn$nights))
d$a_d <- add(d$a_d, ia[w]); d$blk_d <- add(d$blk_d, d$blk_d[match(im[w], d$a_d)]); d$y_d <- add(d$y_d, nn$n[w])
d$off_d <- add(d$off_d, log(nn$nights[w])); d$ND <- length(d$a_d)
d$nn <- 1L; d$net_a <- c(rep(1L, d$A - 4), rep(0L, 4))
stopifnot(!anyNA(d$blk_f), !anyNA(d$blk_d), length(d$type_a) == d$A, all(d$trial_a == match(arms2$trial, trials2$trial)))
saveRDS(d, file.path(SV_OUT, "runpod/data/f3a_splPDENL_v7_feedpw3nn.rds"))
dir.create(NV, showWarnings = FALSE)
for (f in setdiff(list.files(V7), c("arms.csv", "trials.csv"))) file.copy(file.path(V7, f), file.path(NV, f), overwrite = TRUE)
write_csv(arms2, file.path(NV, "arms.csv"), na = "NA"); write_csv(trials2, file.path(NV, "trials.csv"), na = "NA")
cat("A", d$A, "T", d$T, "NF", d$NF, "ND", d$ND, "\n"); print(tail(arms2, 4)); print(tail(trials2, 2))
