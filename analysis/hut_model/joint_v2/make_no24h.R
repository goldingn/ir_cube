# ARCHIVED SNAPSHOT (copied 5 Dec 2026 from the working folder ~/ir_cube_checks/2026-11-30_epi_impact; not rerun since).
# Paths below are the working-folder originals; to rerun, repoint them with analysis/hut_model/paths.R (HUT, HUT_OUT).
# Sensitivity data: data_base.rds without the dual-AI trials whose pyrethroid-only arm has only a 24 h count
# (Bayili 2017, Oruni 2026 x2). Writes data_no24h.rds
suppressMessages(library(tidyverse))
V <- "/home/nick/ir_cube_checks/2026-11-30_epi_impact/dual_ai/joint_v2"
d <- readRDS(file.path(V, "data_base.rds"))
tr <- read_csv(file.path(V, "data_dual_trials.csv"), show_col_types = FALSE)
keep <- which(is.na(tr$pyr_tp) | tr$pyr_tp == 72)
cat("dropping trials:", paste(tr$trial_id[-keep], collapse = ", "), "\n")
newj <- match(seq_len(d$J), keep)
ka <- which(!is.na(newj[d$trial_k]))
wi <- d$wi[keep]; used <- sort(unique(wi[wi > 0])); wi_new <- ifelse(wi > 0, match(wi, used), 0L)
wbk <- which(d$wb %in% used)
d2 <- d
d2$J <- length(keep); d2$n1 <- d$n1[keep]; d2$y1 <- d$y1[keep]; d2$site_j <- d$site_j[keep]; d2$link <- d$link[keep]
d2$d1 <- d$d1[keep]; d2$W <- length(used); d2$wi <- as.integer(wi_new)
d2$Wb <- length(wbk); d2$wb <- match(d$wb[wbk], used); d2$N_bw <- d$N_bw[wbk]; d2$X_bw <- d$X_bw[wbk]; d2$site_w <- d$site_w[wbk]
d2$K <- length(ka); d2$trial_k <- newj[d$trial_k[ka]]; d2$n2 <- d$n2[ka]; d2$y2 <- d$y2[ka]; d2$d2 <- d$d2[ka]
stopifnot(all((d2$link > 0) + (d2$wi > 0) == 1))
saveRDS(d2, file.path(V, "data_no24h.rds"))
cat("J", d2$J, "K", d2$K, "W", d2$W, "Wb", d2$Wb, "\n")
