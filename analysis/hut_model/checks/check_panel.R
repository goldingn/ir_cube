# Posterior predictive checks of a hut-model fit (the final model, or a k-form fit) at the level of a new trial, with
# every replicate simulated from the full model at once. For each of R posterior draws: new site effects (shared by the trials of a site), trial and
# experiment-block effects drawn from their fitted distributions (product, k, net age and era as fitted), then every
# count of every arm (model_sim.R). Statistics are raw-data estimates, computed in the same way from the observed and
# from each replicate dataset:
#   arm hazards: mortality -log((survivors + 0.5) / (n + 1)) at 72 h (24 h if 72 h not reported); feeding
#     -log((fed + 0.5) / (n + 1)); entering log((entered + 0.5) / hut-nights); feeding success (fed and alive per
#     hut-night, as the model treats them: entering rate x P(fed) x P(survive)) log rate = entering - feeding - mortality.
#   Families of statistics:
#     Arm: each arm's statistic (level: site, trial and exposure effects and the net together)
#     Against control: each treated arm minus its experiment's untreated arm (block; one block per trial for arms
#       with no behavioural counts): killing hazard, feeding hazard, deterrence (minus the log entering ratio) and
#       log feeding-success ratio; mortality at the timepoint both arms report (72 h preferred)
#     Between nets: two treated arms of different types in the same trial and of the same net age: the log ratio of
#       their insecticide hazards, first over second (PBO / pyrethroid-only, dual-AI / pyrethroid-only, dual-AI / PBO),
#       each insecticide hazard the arm's hazard minus that of its experiment's untreated arm (killing, feeding) or
#       the log entering ratio to it (deterrence), floored at FL = 0.02 before the log (arms doing no better than their
#       control); a ratio, so the trial's exposure, which multiplies both, cancels
#     Aged vs new: the same log ratio, an aged arm over a new arm of the same type and product in the same trial
#     Counts left out (the error model): each count's statistic against its leave-one-out predictive distribution:
#       PSIS (psis_pit.R) where the count's Pareto k <= 0.7, else integrated leave-one-out (loo_integrated.R, its
#       trial's effects redrawn and weighted by the site's other counts); both must have been run. The replicates kept
#       for these units (pred) are counts given the draw's fitted effects. Leave-one-out PITs are close to independent
#       uniform under the model, so the null of these tests uses independent uniforms (one per unit, shared across the
#       tests that contain it). Outcomes: mortality, feeding, entering, and the 24 h share
#       log((24 h deaths + 0.5) / (24-72 h deaths + 0.5)) of arms reporting both; one value per count (no averaging).
# Tests: Kolmogorov-Smirnov of the PITs of a family x outcome, overall and by every grouping variable (net type or pair,
# region, hut design, era, dominant species, data source, pyrethroid, net age, mortality timepoints reported, bioassay
# mortality k in thirds). Statistics of one site share its effects, so each test averages its statistics within site,
# in the observed data and in every replicate alike, and takes one PIT per site (randomised for ties) against the
# replicates: one conditionally independent value per site; tests need >= 3 sites.
# Null distribution: RN null datasets, each simulated from one posterior draw with new effects, its site PITs taken
# against M further datasets from the same draw (new effects each), then the same tests: it carries the overlap of
# groups and any dependence left, but not the parameter uncertainty, which every statistic of a dataset shares (against
# the posterior predictive, PITs of a dataset simulated from one draw all lean the same way).
# Per test, the calibrated 0.05 threshold is the 5% quantile of its null p-values; the familywise (min-p) threshold is
# the 5% quantile of the smallest null p-value over the primary tests (below), the others being exploratory.
# Units are those of the fit's outcomes and of the arms that carry likelihood in it: a k-form fit, with mortality only
# and no likelihood on its PBO arms, keeps the mortality and 24 h share statistics of its other arms, and its
# familywise threshold is calibrated over the primary tests it keeps.
#   FIT=<fit> Rscript analysis/hut_model/checks/check_panel.R [R=2000] [RN=500] [M=300]
#   writes results/check_panel_<fit>.csv, .rds (with each test's site PITs) and check_panel_units_<fit>.csv (FIT:
#   default the final model)
suppressMessages({library(tidyverse); library(parallel)})
source(file.path(Sys.getenv("HUT_DIR", "analysis/hut_model"), "paths.R"))
source(file.path(HUT, "R/tables.R")); source(file.path(HUT, "checks/R/model_sim.R"))
args <- commandArgs(TRUE); R <- if (length(args) > 0) as.integer(args[1]) else 2000
RN <- if (length(args) > 1) as.integer(args[2]) else 500; M <- if (length(args) > 2) as.integer(args[3]) else 300
fit <- Sys.getenv("FIT", FIT)                   # the fit checked: the final model or a k-form fit
CORES <- as.integer(Sys.getenv("CORES", "4"))   # the random numbers depend on CORES (one stream per worker)
RNGkind("L'Ecuyer-CMRG")                        # reproducible streams in the parallel workers
ks_p <- function(u) suppressWarnings(ks.test(u, "punif")$p.value)
sim <- model_sim(fit); sd <- sim$sd; A <- sd$A; lik <- sim$lik
sim$check(c(1, 4000))

# arm and trial attributes
tb <- hut_tables(); arms <- tb$arms
stopifnot(nrow(arms) == A)
kbar <- rep(NA_real_, A); kbar[sd$type_a > 0] <- colMeans(sim$D$k)[sd$lat_a[sd$type_a > 0]]
kcut <- quantile(kbar[lik], c(1, 2) / 3, na.rm = TRUE)   # thirds of the arms that carry likelihood
att <- arms %>% transmute(a = row_number(), arm_id, trial, product, pyrethroid = coalesce(pyrethroid, "none"),
                          type = c("Untreated", "Pyrethroid-only", "PBO", "Dual-AI")[sd$type_a + 1], age = if_else(sd$age_a > 0, "Aged", "New"),
                          reported = case_when(sd$has24 == 1 & sd$has72 == 1 ~ "24 and 72 h", sd$has72 == 1 ~ "72 h only", TRUE ~ "24 h only"),
                          kband = case_when(is.na(kbar) ~ "untreated", kbar < kcut[1] ~ "k lowest third", kbar < kcut[2] ~ "k middle third", TRUE ~ "k highest third")) %>%
  left_join(tb$trials %>% select(trial, site, year), by = "trial") %>% left_join(tb$hut, by = "trial") %>% left_join(tb$species, by = "trial") %>%
  mutate(region = if_else(sd$east_s[sd$site_t[sd$trial_a]] == 1, "East", "West and Central"), hut = coalesce(hut_design, "Not known"), era = if_else(year < 2015, "Before 2015", "2015 on"),
         species = coalesce(dominant_species, "Not known"), source = if_else(str_detect(trial, "^Nash"), "Nash et al.", "Later"))
# experiment blocks: those of the arms' feeding and entering counts, from the final fit's data, which hold every such
# count (the k-form fits' data have none; every fit has the same arms)
bk <- readRDS(file.path(HUT_OUT, "stan_data", paste0(FIT, ".rds")))
stopifnot(identical(bk$trial_a, sd$trial_a), identical(bk$type_a, sd$type_a), identical(bk$n_a, sd$n_a))
blk <- rep(NA_integer_, A); blk[bk$a_f] <- bk$blk_f; blk[bk$a_d] <- bk$blk_d
blk <- ifelse(is.na(blk), 10000L + sd$trial_a, blk)   # arms with no behavioural counts: one block per trial
fi <- rep(NA_integer_, A); fi[sd$a_f] <- seq_len(sd$NF)   # arm -> feeding observation
di <- rep(NA_integer_, A); di[sd$a_d] <- seq_len(sd$ND)   # arm -> entering observation

# arm-level raw statistics from counts (d24, d72 deaths; fed; entered), NA where not reported
arm_stats <- function(d24, d72, fed, ent) {
  n <- sd$n_a
  H72 <- ifelse(sd$has72 == 1, -log((n - d72 + 0.5) / (n + 1)), NA)
  H24 <- ifelse(sd$has24 == 1, -log((n - d24 + 0.5) / (n + 1)), NA)
  Fh <- rep(NA, A); Fh[sd$a_f] <- -log((fed + 0.5) / (sd$n_f + 1))
  Er <- rep(NA, A); Er[sd$a_d] <- log(ent + 0.5) - sd$off_d
  Sh <- ifelse(sd$has24 == 1 & sd$has72 == 1, log((d24 + 0.5) / (d72 - d24 + 0.5)), NA)
  list(H72 = H72, H24 = H24, Fh = Fh, Er = Er, Sh = Sh)
}
obs <- arm_stats(sd$n_a - sd$x24, sd$n_a - sd$x72, sd$y_f, sd$y_d)

# statistic units: family, outcome, the arms (a1 minus a2 for contrasts), the mortality timepoint
units <- list()
add <- function(fam, a1, a2 = NA_integer_) {
  tp <- if (is.na(a2)) if_else(sd$has72[a1] == 1, "72", "24") else
    case_when(sd$has72[a1] == 1 & sd$has72[a2] == 1 ~ "72", sd$has24[a1] == 1 & sd$has24[a2] == 1 ~ "24", TRUE ~ NA_character_)
  hasF <- !is.na(fi[a1]) & (is.na(a2) | !is.na(fi[a2])); hasD <- !is.na(di[a1]) & (is.na(a2) | !is.na(di[a2]))
  u <- tibble(family = fam, a1, a2, tp)
  bind_rows(if (!is.na(tp)) mutate(u, outcome = "Mortality"), if (hasF) mutate(u, outcome = "Feeding"),
            if (hasD) mutate(u, outcome = "Entering"), if (!is.na(tp) && hasF && hasD) mutate(u, outcome = "Feeding success"))
}
for (a in seq_len(A)) units[[length(units) + 1]] <- add("Arm", a)
GF <- "Counts left out"
for (a in seq_len(A)) {
  units[[length(units) + 1]] <- add(GF, a) %>% filter(outcome != "Feeding success")
  if (sd$has24[a] == 1 && sd$has72[a] == 1) units[[length(units) + 1]] <- tibble(family = GF, a1 = a, a2 = NA_integer_, tp = "72", outcome = "24 h share")
}
for (a in which(sd$type_a > 0)) {
  c0 <- which(blk == blk[a] & sd$type_a == 0)
  if (length(c0) == 1) units[[length(units) + 1]] <- add("Against control", a, c0)
}
pairs <- list(c(2, 1), c(3, 1), c(3, 2))
for (j in unique(sd$trial_a)) for (pp in pairs) {
  a1s <- which(sd$trial_a == j & sd$type_a == pp[1]); a2s <- which(sd$trial_a == j & sd$type_a == pp[2])
  for (a1 in a1s) for (a2 in a2s) if (sd$age_a[a1] == sd$age_a[a2]) units[[length(units) + 1]] <- add("Between nets", a1, a2)
}
for (a1 in which(sd$type_a > 0 & sd$age_a > 0)) {
  a2s <- which(sd$trial_a == sd$trial_a[a1] & sd$type_a == sd$type_a[a1] & sd$age_a == 0 & arms$product == arms$product[a1])
  for (a2 in a2s) units[[length(units) + 1]] <- add("Aged vs new", a1, a2)
}
# ratio families: each arm's own experiment control, which must report the same mortality timepoint and the outcome
ctl <- function(a) { c0 <- which(blk == blk[a] & sd$type_a == 0); if (length(c0) == 1) c0 else NA_integer_ }
U <- bind_rows(units) %>% mutate(c1 = map_int(a1, ctl), c2 = map_int(a2, \(a) if (is.na(a)) NA_integer_ else ctl(a)))
rat <- c("Between nets", "Aged vs new")
okc <- function(c, outcome, tp) !is.na(c) & case_when(outcome == "Mortality" ~ if_else(tp == "72", sd$has72[c] == 1, sd$has24[c] == 1),
                                                      outcome == "Feeding" ~ !is.na(fi[c]), outcome == "Entering" ~ !is.na(di[c]), TRUE ~ FALSE)
# units whose arms (and, for the ratio families, their controls) carry likelihood in the fit
U <- U %>% filter(!family %in% rat | (okc(c1, outcome, tp) & okc(c2, outcome, tp))) %>%
  filter(lik[a1], is.na(a2) | lik[a2], !family %in% rat | (lik[c1] & lik[c2])) %>% mutate(u = row_number())
FL <- 0.02
cat("statistics:", nrow(U), "\n"); print(count(U, family, outcome) %>% pivot_wider(names_from = outcome, values_from = n))

# statistic of every unit from arm statistics (sign: contrasts as effects, larger = stronger net effect for killing,
# feeding and deterrence; feeding success as the log ratio, more negative = more protection)
ustat <- function(st) {
  H <- ifelse(U$tp == "72", st$H72[U$a1], st$H24[U$a1]); H2 <- ifelse(U$tp == "72", st$H72[U$a2], st$H24[U$a2])
  S1 <- st$Er[U$a1] - st$Fh[U$a1] - H; S2 <- st$Er[U$a2] - st$Fh[U$a2] - H2
  lvl <- U$family %in% c("Arm", GF)
  Hc1 <- ifelse(U$tp == "72", st$H72[U$c1], st$H24[U$c1]); Hc2 <- ifelse(U$tp == "72", st$H72[U$c2], st$H24[U$c2])
  ins <- function(x1, x2) log(pmax(x1, FL)) - log(pmax(x2, FL))
  r <- case_when(U$outcome == "Mortality" ~ ins(H - Hc1, H2 - Hc2), U$outcome == "Feeding" ~ ins(st$Fh[U$a1] - st$Fh[U$c1], st$Fh[U$a2] - st$Fh[U$c2]),
                 U$outcome == "Entering" ~ ins(st$Er[U$c1] - st$Er[U$a1], st$Er[U$c2] - st$Er[U$a2]), TRUE ~ NA_real_)
  if_else(U$family %in% rat, r, case_when(U$outcome == "24 h share" ~ st$Sh[U$a1], U$outcome == "Mortality" ~ if_else(lvl, H, H - H2), U$outcome == "Feeding" ~ if_else(lvl, st$Fh[U$a1], st$Fh[U$a1] - st$Fh[U$a2]),
            U$outcome == "Entering" ~ if_else(lvl, st$Er[U$a1], -(st$Er[U$a1] - st$Er[U$a2])), TRUE ~ if_else(lvl, S1, S1 - S2)))
}
y_obs <- ustat(obs)
stopifnot(all(is.finite(y_obs)))

# replicates: new sites, trials, arms and blocks for each of R posterior draws, all counts simulated together
set.seed(2026); draws <- sample(sim$ndraw, R)
# (counts given fitted effects: a second dataset from the same draw with its fitted effects)
gf <- U$family == GF
rep_one <- function(s) {
  st <- function(re) { x <- sim$simulate(sim$dist(s, re)); ustat(arm_stats(x$d24, x$d24 + x$d2472, x$fed, x$ent)) }
  ifelse(gf, st(sim$re_fit(s)), st(sim$re_new(s)))
}
t0 <- Sys.time()
Y <- do.call(cbind, mclapply(draws, rep_one, mc.cores = CORES, mc.set.seed = TRUE))   # units x R
cat("replicates:", R, "in", round(as.numeric(difftime(Sys.time(), t0, units = "mins")), 1), "min\n")

# tests: a family x outcome, overall and by each grouping variable. Statistics of one site share its effects, so each
# test averages its statistics within site (the same in every replicate) and takes one PIT per site: conditionally
# independent values, one per site
vars <- c("type", "region", "hut", "era", "species", "source", "pyrethroid", "age", "reported", "kband", "untreated_hut")
U <- U %>% left_join(att %>% rename_with(~ paste0(.x, "1"), -a), by = c(a1 = "a")) %>%
  mutate(pair = if_else(family == "Between nets", paste(type1, "/", att$type[a2]), type1),
         type = if_else(family == "Between nets", pair, type1))
for (v in setdiff(vars, c("type", "untreated_hut"))) U[[v]] <- U[[paste0(v, "1")]]
U$untreated_hut <- if_else(U$family == "Arm" & U$type1 == "Untreated", U$hut1, NA_character_)   # baseline by hut design
tests <- U %>% group_by(family, outcome) %>% group_modify(function(g, k) {
  out <- list(tibble(var = "All", level = "All", idx = list(g$u)))
  for (v in vars) out <- c(out, list(g %>% group_by(level = .data[[v]]) %>% summarise(idx = list(u), .groups = "drop") %>% filter(!is.na(level)) %>% mutate(var = v)))
  bind_rows(out)
}) %>% ungroup()
# primary tests, one set per model component, which carry the familywise threshold; the rest are
# exploratory (calibrated 0.05 only):
#   error model: counts given fitted effects, each outcome (mortality, 24 h share, feeding, entering) by net type
#   baseline: untreated arms, each outcome (mortality, feeding, entering), all sites and by hut design
#   exposure: against control, each outcome by net type and by era
#   net structure: between nets, each outcome by pair; aged vs new, each outcome
o3 <- c("Mortality", "Feeding", "Entering")
tests <- tests %>% mutate(component = case_when(
  family == GF & var == "type" & outcome %in% c(o3, "24 h share") ~ "Error model",
  family == "Arm" & ((var == "type" & level == "Untreated") | var == "untreated_hut") & outcome %in% o3 ~ "Baseline",
  family == "Against control" & var %in% c("type", "era") & outcome %in% o3 ~ "Exposure",
  family == "Between nets" & var == "type" & outcome %in% o3 ~ "Net structure",
  family == "Aged vs new" & var == "All" & outcome %in% o3 ~ "Net structure"), primary = !is.na(component))
# a grouping that repeats a group already tested adds nothing: one test per group of units, the primary one where the
# group is a primary test's (as the one pair of a fit with two net types, whose pair is all its between-net units)
tests <- tests %>% mutate(key = map_chr(idx, ~ paste(sort(.x), collapse = ","))) %>% group_by(family, outcome, key) %>%
  filter(row_number() == if (any(primary)) which(primary)[1] else 1L) %>% ungroup() %>% select(-key) %>%
  mutate(site = map(idx, ~ factor(if_else(U$family[.x] == GF, paste("arm", U$a1[.x]), U$site1[.x]))), n_units = lengths(idx), n = map_int(site, nlevels)) %>% filter(n >= 3) %>%
  relocate(component, primary, .after = n)
cat("tests:", nrow(tests), "; primary:", sum(tests$primary), "\n")
agg <- function(v, t) { i <- tests$idx[[t]]; g <- tests$site[[t]]; rowsum(v[i, , drop = FALSE], g) / as.vector(table(g)) }
pit_of <- function(y, Yref) (rowSums(Yref < y) + runif(length(y)) * rowSums(Yref == y)) / ncol(Yref)
set.seed(7)
# leave-one-out PITs of the error-model units: PSIS where Pareto k <= 0.7, else integrated
lp <- read_csv(file.path(HUT_OUT, "results", paste0("psis_pit_", fit, ".csv")), show_col_types = FALSE)
li <- read_csv(file.path(HUT_OUT, "results", paste0("loo_integrated_", fit, ".csv")), show_col_types = FALSE) %>% filter(mode == "loo")
lk <- lp %>% left_join(li %>% select(outcome, a, pit_i = pit), by = c("outcome", "a")) %>%
  mutate(pit_loo = if_else(k <= 0.7, pit, pit_i), method = if_else(k <= 0.7, "PSIS", "integrated"))
stopifnot(!anyNA(lk$pit_loo))
mi <- match(paste(U$outcome, U$a1), paste(lk$outcome, lk$a)); lpit <- if_else(U$family == GF, lk$pit_loo[mi], NA_real_)
stopifnot(!anyNA(lpit[U$family == GF]))
cat("error-model units: PSIS", sum(lk$method == "PSIS"), "; integrated (Pareto k > 0.7)", sum(lk$method == "integrated"), "\n")
gord <- function(t) { i <- tests$idx[[t]]; i[order(paste("arm", U$a1[i]))] }   # the units in the order of the test's site levels
tests$pit <- lapply(seq_len(nrow(tests)), function(t) if (tests$family[t] == GF) lpit[gord(t)] else pit_of(agg(matrix(y_obs), t)[, 1], agg(Y, t)))
tests$p <- vapply(tests$pit, ks_p, numeric(1))
# null: RN datasets, each from one posterior draw with new effects, its site PITs against M datasets from the same draw
null_one <- function(s) {
  Yr <- vapply(seq_len(M + 1), function(i) rep_one(s), numeric(nrow(U))); un <- runif(nrow(U))
  vapply(seq_len(nrow(tests)), function(t) if (tests$family[t] == GF) ks_p(un[tests$idx[[t]]]) else {
    a <- agg(Yr, t); ks_p(pit_of(a[, 1], a[, -1, drop = FALSE])) }, numeric(1))
}
t0 <- Sys.time()
Pnull <- do.call(cbind, mclapply(sample(sim$ndraw, RN), null_one, mc.cores = CORES, mc.set.seed = TRUE))   # tests x RN
cat("null datasets:", RN, "x", M + 1, "in", round(as.numeric(difftime(Sys.time(), t0, units = "mins")), 1), "min\n")
tests$thr05 <- apply(Pnull, 1, quantile, 0.05)
thr_adj <- unname(quantile(apply(Pnull[tests$primary, , drop = FALSE], 2, min), 0.05))   # familywise over the primary tests
tests <- tests %>% mutate(fail = factor(case_when(primary & p < thr_adj ~ "Fails (adjusted)", p < thr05 ~ "Fails (0.05, calibrated)", TRUE ~ "Passes"),
                                        c("Passes", "Fails (0.05, calibrated)", "Fails (adjusted)")),
                          mean_z = vapply(pit, \(u) mean(qnorm(pmin(pmax(u, 5e-4), 1 - 5e-4))), numeric(1)))
pit_obs <- pit_of(y_obs, Y)   # unit-level PITs, for plots only (not independent within site)
pit_obs[U$family == GF] <- lpit[U$family == GF]   # error-model units: leave-one-out
res <- out_dir("results")
write_csv(tests %>% select(-idx, -site, -pit) %>% mutate(thr_adj = thr_adj), file.path(res, paste0("check_panel_", fit, ".csv")))
saveRDS(tests %>% mutate(site = map(site, levels), thr_adj = thr_adj) %>% select(-idx), file.path(res, paste0("check_panel_", fit, ".rds")))   # with each test's site PITs
write_csv(U %>% select(family, outcome, a1, a2, tp, type, region, hut, era, species, source, pyrethroid, age, reported, kband) %>%
            mutate(arm1 = arms$arm_id[a1], arm2 = arms$arm_id[a2], trial = arms$trial[a1], y = y_obs, pit = pit_obs,
                   pred = apply(Y, 1, median), pred_lo = apply(Y, 1, quantile, 0.025), pred_hi = apply(Y, 1, quantile, 0.975)),
          file.path(res, paste0("check_panel_units_", fit, ".csv")))
cat("\n==", fit, ": familywise threshold", signif(thr_adj, 3), "over", sum(tests$primary), "primary tests\n")
options(width = 200)
print(tests %>% filter(primary) %>% transmute(component, family, outcome, var, level, sites = n, p = signif(p, 2), thr05 = signif(thr05, 2), fail) %>% as.data.frame())
print(tests %>% filter(var == "All") %>% transmute(family, outcome, sites = n, units = n_units, p = signif(p, 2), thr05 = signif(thr05, 2), fail) %>% as.data.frame())
cat("\nfailing groups (calibrated 0.05 or adjusted):\n")
print(tests %>% filter(fail != "Passes", var != "All") %>% arrange(p) %>%
        transmute(family, outcome, var, level, sites = n, units = n_units, mean_z = round(mean_z, 2), p = signif(p, 2), thr05 = signif(thr05, 2), fail) %>% as.data.frame())
