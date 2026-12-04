# share_v1: does a dose trend in the 24 h share remain once a trial effect is in? For arms with both counts, the exact
# randomised PIT of 24 h deaths given 72 h deaths (with each arm's fitted effects, 300 draws), by net type x age and by
# within-trial tertile of fitted insecticide dose H (treated arms; rank of posterior mean log H within the trial, trials
# with >= 2 treated arms with both counts), plus the within-trial slope of PIT on centred log H. Also the fitted trial
# log exposure by time points reported.
#   S0-type fits (joint_share.stan, L24/L72/H_a saved): P(d24 | d72) by enumeration of the joint
#     x24 ~ BB(n, S24), x72 | x24 ~ BB(x24, S72 / S24) over x24 >= x72 (survivors).
#   F fits (joint_cond.stan): d24 | d72 ~ BB(d72, f); H = L72 - background.
#   Rscript pit_dose.R s0t_log:s f3a_log:f [f3a_pow:f ...]
# Writes results/pit_dose.csv, results/pit_dose_slope.csv, results/exposure_dose.csv.
source(file.path(Sys.getenv("HUT_DIR", "analysis/hut_model"), "paths.R"))
suppressMessages(library(tidyverse))
D <- HUT; SV <- file.path(D, "share_v1")
args <- commandArgs(TRUE)
arms <- read_csv(file.path(D, "joint_v4/data_v6/arms.csv"), show_col_types = FALSE)
sd <- readRDS(file.path(SV_OUT, "runpod/data/f1_log.rds"))
vec <- function(d) { for (v in names(d)) if (length(dim(d[[v]])) == 1) d[[v]] <- as.vector(d[[v]]); d }
lbb <- function(x, n, p, rho) { phi <- (1 - rho) / rho; p <- pmin(pmax(p, 1e-12), 1 - 1e-12)
  lchoose(n, x) + lbeta(x + p * phi, n - x + (1 - p) * phi) - lbeta(p * phi, (1 - p) * phi) }
tlab <- c("Untreated", "Pyrethroid-only", "PBO", "Dual-AI")
both <- which(sd$has24 == 1 & sd$has72 == 1)
set.seed(7)
res <- map_dfr(args, function(a) {
  m <- sub(":.*", "", a); kind <- sub(".*:", "", a)
  d <- vec(readRDS(file.path(SV_OUT, "fits", paste0(m, ".rds")))$draws)
  i <- sample(length(d$alpha), 300)
  map_dfr(both, function(r) {
    n <- arms$n[r]; x24 <- sd$x24[r]; x72 <- sd$x72[r]; d24 <- n - x24; d72 <- n - x72; j <- sd$trial_a[r]
    if (kind == "s") {
      H <- d$H_a[i, r]
      pr <- sapply(seq_along(i), function(q) {   # P(D24 = y | d72), y = d72 - (x24 - x72) ... via survivors x24 = x72..n
        xs <- x72:n
        lp <- lbb(xs, n, exp(-d$L24[i[q], r]), d$rho_h[i[q]]) + lbb(x72, xs, exp(-(d$L72[i[q], r] - d$L24[i[q], r])), d$rho_h[i[q]])
        p <- exp(lp - max(lp)); p <- p / sum(p)
        c(sum(p[xs > x24]), sum(p[xs == x24]))   # deaths D24 < d24  <=>  survivors X24 > x24
      })
    } else {
      bg <- exp(d$alpha[i] + d$sigma_0[i] * d$z_r0[i, sd$site_t[j]] + d$sigma_eps0[i] * d$z_eps0[i, j])
      H <- d$L72[i, r] - bg; f <- plogis(d$lf[i, r])
      pr <- sapply(seq_along(i), function(q) {
        if (d72 == 0) return(c(0, 1))
        p <- exp(lbb(0:d72, d72, f[q], d$rho_f[i[q]])); p <- p / sum(p)
        c(sum(p[0:d72 < d24]), p[d24 + 1])
      })
    }
    tibble(model = m, arm = r, trial = j, type = tlab[sd$type_a[r] + 1], age = if (sd$age_a[r] > 0) "aged" else "new",
           logH = if (sd$type_a[r] > 0) mean(log(pmax(H, 1e-12))) else NA_real_,
           pit = mean(pr[1, ]) + runif(1) * mean(pr[2, ]), d72 = d72)
  })
})
res <- res %>% filter(d72 > 0) %>% group_by(model, trial) %>%
  mutate(nt = sum(!is.na(logH)), rk = rank(logH, na.last = "keep"),
         pos = ifelse(nt >= 2, (rk - 1) / (nt - 1), NA), cH = logH - mean(logH, na.rm = TRUE),
         tert = case_when(is.na(pos) ~ NA_character_, pos < 1/3 ~ "1 low H", pos > 2/3 ~ "3 high H", TRUE ~ "2 mid H")) %>% ungroup()
ps <- function(x) sprintf("%.2f (%.2f; n %d)", mean(x), mean(x < 0.025 | x > 0.975), length(x))
tab <- bind_rows(
  res %>% group_by(model, group = paste0(type, ", ", age)) %>% summarise(s = ps(pit), .groups = "drop"),
  res %>% filter(!is.na(tert)) %>% group_by(model, group = paste0("within-trial H tertile: ", tert)) %>% summarise(s = ps(pit), .groups = "drop")) %>%
  pivot_wider(names_from = model, values_from = s)
write_csv(tab, file.path(SV_OUT, "results", "pit_dose.csv")); print(tab, n = 30, width = 200)
slope <- res %>% filter(!is.na(tert)) %>% group_by(model) %>%
  summarise(arms = n(), trials = n_distinct(trial),
            slope = coef(summary(lm(pit ~ cH)))[2, 1], se = coef(summary(lm(pit ~ cH)))[2, 2],
            spearman = cor(pit, cH, method = "spearman"), .groups = "drop") %>% mutate(across(where(is.double), ~ round(., 3)))
write_csv(slope, file.path(SV_OUT, "results", "pit_dose_slope.csv")); print(slope)
# exposure by time points reported (trials with treated arms)
tp <- ifelse(sd$has24 == 1 & sd$has72 == 1, "both", ifelse(sd$has24 == 1, "24 h only", "72 h only"))
tr <- tibble(j = sd$trial_a, tp, treated = sd$type_a > 0) %>% filter(treated) %>% group_by(j) %>%
  summarise(rep = if (n_distinct(tp) == 1) first(tp) else "mixed", .groups = "drop")
fits0 <- c(s0_log = file.path(HUT_OUT, "nearby_v2/stage2/fits/nb25w3_form3.rds"),
           setNames(file.path(SV_OUT, "fits", paste0(sub(":.*", "", args), ".rds")), sub(":.*", "", args)))
expo <- imap_dfr(fits0, function(f, m) {
  d <- vec(readRDS(f)$draws)
  LE <- as.vector(d$sigma_x) * d$z_rx[, sd$site_t] + as.vector(d$sigma_epsx) * d$z_epsx
  tr %>% mutate(logE = colMeans(LE)[j]) %>% group_by(rep) %>% summarise(trials = n(), mean_logE = round(mean(logE), 2), .groups = "drop") %>% mutate(model = m)
}) %>% pivot_wider(names_from = model, values_from = mean_logE)
write_csv(expo, file.path(SV_OUT, "results", "exposure_dose.csv")); print(expo)
