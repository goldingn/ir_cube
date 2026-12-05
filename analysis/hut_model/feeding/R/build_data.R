# feeding (5 Dec 2026): Stan data for the behavioural-outcome fits, from the main fit's data
# (share_v1/runpod/data/f3a_splPDENL_v7.rds, unchanged in every mortality field) plus data/arms_outcomes.csv and
# data/blocks.csv. Writes share_v1/runpod/data/<name>.rds for
#   f3a_splPDENL_v7_feed       primary: mortality + feeding + deterrence (one scaling per outcome)
#   f3a_splPDENL_v7_feedsplit  as primary, chlorfenapyr part with its own feeding and deterrence scalings (beh_split 1)
#   f3a_splPDENL_v7_feedonly   mortality + feeding
#   f3a_splPDENL_v7_feedhz     feeding in hazard form (feed 2: E_a (B_f[hut] + lam H0_a), no block effect), beh_split 1,
#                              deterrence as feedsplit
#   f3a_splPDENL_v7_feedhz2    feedhz with deter 2 (log entry rate: site + trial + experiment effects)
#   f3a_splPDENL_v7_feedpw     feedhz + power link (fed_pow 1) + rho_fed by hut design (fed_rho_hut 1)
#   f3a_splPDENL_v7_feedpw2    feedpw with deter 2
#   f3a_splPDENL_v7_feedpw3    feedpw2 with Ifakara merged into East African for the feeding baseline (NH 2)
#   f3a_splPDENL_v7_feedpw3t   feedpw3 + Student-t random effects (re_t 1)
#   f3a_splPDENL_v7_feedexit   split variant + exiting, beh_split 1 (only written if EXIT=1)
# and data/beh_index.csv (one row per behavioural observation: quantity, arm, block, y, n / offset).
suppressMessages(library(tidyverse))
source(file.path(Sys.getenv("HUT_DIR", "analysis/hut_model"), "paths.R"))
SV <- file.path(HUT, "share_v1")
FD <- file.path(HUT, "feeding")
V7 <- file.path(HUT, "bioassay_audit/data_v7")
source(file.path(FD, "R/beh_defaults.R"))
arms <- read_csv(file.path(V7, "arms.csv"), show_col_types = FALSE) %>% mutate(a = row_number())
d0 <- readRDS(file.path(SV_OUT, "runpod/data/f3a_splPDENL_v7.rds")); stopifnot(all(d0$n_a == arms$n))
out <- read_csv(file.path(FD, "data/arms_outcomes.csv"), show_col_types = FALSE)
blk <- read_csv(file.path(FD, "data/blocks.csv"), show_col_types = FALSE)
stopifnot(setequal(out$arm_id, arms$arm_id), setequal(blk$arm_id, arms$arm_id))
x <- arms %>% select(a, arm_id, trial, type, n) %>% left_join(out %>% select(-trial), by = "arm_id") %>%
  left_join(blk %>% select(arm_id, block), by = "arm_id") %>% mutate(b = as.integer(factor(block)))
NBK <- max(x$b)
# exclusions from the behavioural likelihoods (NOTES.md decisions 6, 7): U12 (Mosha 2008 control is an untreated bed
# sheet, not a net: no physical barrier, not the untreated-net reference); Yewhalaw 2022 B44, Q57 (the per-hut fed %
# may be human-blood-fed only: they sum to 19 fed while the text gives 26 fed)
excl_beh <- c("U12", "B44", "Q57")
x <- x %>% filter(!arm_id %in% excl_beh)
# feeding: arms with a blood-fed count (printed, derived from a printed % or digitised) and its denominator
fe <- x %>% filter(!is.na(fed_total), !is.na(fed_denominator), fed_denominator > 0) %>%
  transmute(quantity = "feeding", a, arm_id, trial, block, b, y = as.integer(fed_total), n = as.integer(fed_denominator), off = NA_real_)
stopifnot(all(fe$y <= fe$n))
# deterrence: arms with the number collected and hut-nights, in blocks with at least two such arms (the comparison is
# within block); the count is the arm's n_collected as extracted
de <- x %>% filter(!is.na(n_collected), !is.na(hut_nights), hut_nights > 0) %>%
  group_by(block) %>% filter(n() >= 2) %>% ungroup() %>%
  transmute(quantity = "deterrence", a, arm_id, trial, block, b, y = as.integer(n_collected), n = NA_integer_, off = log(hut_nights))
# exiting
ex <- x %>% filter(!is.na(exited), !is.na(exit_denominator), exit_denominator > 0) %>%
  transmute(quantity = "exiting", a, arm_id, trial, block, b, y = as.integer(exited), n = as.integer(exit_denominator), off = NA_real_)
stopifnot(all(ex$y <= ex$n))
idx <- bind_rows(fe, de, ex)
write_csv(idx, file.path(FD, "data/beh_index.csv"))
cat("blocks", NBK, "; feeding", nrow(fe), "arms in", n_distinct(fe$block), "blocks; deterrence", nrow(de), "arms in",
    n_distinct(de$block), "blocks; exiting", nrow(ex), "arms in", n_distinct(ex$block), "blocks\n")
mk <- function(feed, deter, exitl, split) {
  d <- beh_defaults(d0)
  d$feed <- feed; d$deter <- deter; d$exitl <- exitl; d$beh_split <- split; d$NBK <- NBK
  if (feed) { d$NF <- nrow(fe); d$a_f <- fe$a; d$blk_f <- fe$b; d$n_f <- fe$n; d$y_f <- fe$y }
  if (deter) { d$ND <- nrow(de); d$a_d <- de$a; d$blk_d <- de$b; d$y_d <- de$y; d$off_d <- de$off }
  if (exitl) { d$NX <- nrow(ex); d$a_x <- ex$a; d$blk_x <- ex$b; d$n_x <- ex$n; d$y_x <- ex$y }
  d
}
saveRDS(mk(1L, 1L, 0L, 0L), file.path(SV_OUT, "runpod/data/f3a_splPDENL_v7_feed.rds"))
saveRDS(mk(1L, 1L, 0L, 1L), file.path(SV_OUT, "runpod/data/f3a_splPDENL_v7_feedsplit.rds"))
saveRDS(mk(1L, 0L, 0L, 0L), file.path(SV_OUT, "runpod/data/f3a_splPDENL_v7_feedonly.rds"))
# feed 2: hut design of each feeding observation (share_v1/fit_data.R hut table with the 4 Dec full-text corrections)
source(file.path(HUT, "share_v1/fit_data.R"))
hut_lv <- c("West African", "East African", "Ifakara")
hut_tab <- fit_data("f3a_splPDENL_v7_feedhz")$hut
d <- mk(1L, 1L, 0L, 1L); d$feed <- 2L; d$NH <- length(hut_lv)
d$hut_f <- match(hut_tab$hut_design[match(fe$trial, hut_tab$trial)], hut_lv); stopifnot(!anyNA(d$hut_f))
saveRDS(d, file.path(SV_OUT, "runpod/data/f3a_splPDENL_v7_feedhz.rds"))
d$deter <- 2L   # feedhz2: deterrence entry rate with site, trial and experiment effects
saveRDS(d, file.path(SV_OUT, "runpod/data/f3a_splPDENL_v7_feedhz2.rds"))
# feedpw, feedpw2 (Nick 5 Dec): feedhz / feedhz2 + power link on the feeding insecticide term + rho_fed by hut design
d$fed_pow <- 1L; d$fed_rho_hut <- 1L
saveRDS(d, file.path(SV_OUT, "runpod/data/f3a_splPDENL_v7_feedpw2.rds"))
d$deter <- 1L
saveRDS(d, file.path(SV_OUT, "runpod/data/f3a_splPDENL_v7_feedpw.rds"))
# feedpw3, feedpw3t (Nick, 5 Dec ~13:40 AWST): feedpw2 with Ifakara huts MERGED into East African for the feeding
# baseline alpha_f and rho_fed (two levels). DO NOT UNDO: all three Ifakara-hut trials (dual_w22, dual_w23,
# pbo_alou2026_Lupiro) are at one site, Lupiro (Tanzania), so an Ifakara effect is identified by a single site and
# confounded with Lupiro's site effect; the new-trial check redraws the site effect and overpredicted feeding for a new
# "Ifakara site" (untreated 0.18 predicted vs 0.04-0.14 observed), and its KS test treated 17 arms of one site as
# independent. Lupiro's low feeding is carried by its site and trial effects. Mortality's own hut handling is unchanged.
d$deter <- 2L
hut_lv2 <- c("West African", "East African")
hut_m <- hut_tab$hut_design[match(fe$trial, hut_tab$trial)]
hut_m[hut_m == "Ifakara"] <- "East African"
d$hut_f <- match(hut_m, hut_lv2); stopifnot(!anyNA(d$hut_f)); d$NH <- length(hut_lv2)
saveRDS(d, file.path(SV_OUT, "runpod/data/f3a_splPDENL_v7_feedpw3.rds"))
# feedpw3t: + Student-t random effects (all families, one shared nu ~ Gamma(2, 0.1))
d$re_t <- 1L
saveRDS(d, file.path(SV_OUT, "runpod/data/f3a_splPDENL_v7_feedpw3t.rds"))
if (Sys.getenv("EXIT") == "1") saveRDS(mk(1L, 1L, 1L, 1L), file.path(SV_OUT, "runpod/data/f3a_splPDENL_v7_feedexit.rds"))
