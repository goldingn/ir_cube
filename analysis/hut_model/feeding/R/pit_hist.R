# share_v1: randomised PIT histograms of the hut counts for a conditional-share fit, at two levels:
#   fitted trial: each arm's own fitted effects (site, trial, background, exposure, dual-AI arm, share), i.e. the
#     posterior predictive of the arm's counts given its trial (tests the beta-binomial noise and the type x age
#     structure within trials);
#   new trial: site and trial background, site and trial exposure, the dual-AI arm effect and the trial share effect
#     redrawn from their fitted distributions (k and net age as fitted), i.e. the arm as it would come out in a new
#     trial (tests whether the model covers the spread between trials).
# Quantities: 72 h deaths (arms with 72 h counts), 24 h deaths given 72 h deaths (arms with both, d72 > 0), and 24 h
# deaths in 24 h-only arms. PIT = P(X < x) + U P(X = x) over 2000 posterior draws; uniform if the model is right.
# era_eff: fitted and new trials both include the trial's early-era shifts (mu_x, mu_f): a new trial is a new draw of
# the trial effects within the trial's own era. (Predictions for current nets use era 0; that is not a residual check.)
# Observation model as fitted: with dm = 1 the share's overdispersion is 1 / (1 + phi_h m72) (phi_h = (1 - rho_h) / rho_h)
# instead of rho_f; with marg24 = 1 the 24 h deaths of 24 h-only arms are drawn through the unobserved 72 h deaths. The raw
# 24 h deaths of arms with both counts (pit24) are always drawn through their 72 h deaths (the model's generative form).
#   Rscript pit_hist.R f3a_spl      writes figures/pit_<fit>.png, results/pit_<fit>.csv and results/pit24_<fit>.csv
suppressMessages({library(tidyverse)})
source(file.path(Sys.getenv("HUT_DIR", "analysis/hut_model"), "paths.R"))
D <- HUT; SV <- file.path(D, "share_v1")
fit <- commandArgs(TRUE)[1]
source(file.path(HUT, "feeding/R/fit_data.R")); fd <- fit_data(fit)
arms <- read_csv(file.path(fd$dir, "arms.csv"), show_col_types = FALSE)
sd <- readRDS(file.path(SV_OUT, "runpod/data", paste0(fit, ".rds")))
stopifnot(all(sd$n_a == arms$n))
d <- map(readRDS(file.path(SV_OUT, "fits", paste0(fit, ".rds")))$draws, ~ if (length(dim(.x)) == 1) as.vector(.x) else .x)
for (v in c("sigma_f")) if (!is.null(dim(d[[v]]))) d[[v]] <- as.vector(d[[v]])
# SEED (env, default 2026): Monte Carlo replicate; other seeds write results/pit_<fit>_s<SEED>.csv only (no figures)
SEED <- as.integer(Sys.getenv("SEED", "2026")); tag <- if (SEED == 2026) "" else paste0("_s", SEED)
set.seed(SEED); i <- sample(nrow(d$L72), 2000); n_i <- length(i)
rz <- function(n) if (is.null(d$nu_re)) rnorm(n) else rt(n, df = as.vector(d$nu_re)[i])   # new random effects: N(0, 1), or t(nu) (re_t 1)
tlab <- c("Untreated", "Pyrethroid-only", "PBO", "Dual-AI")
rbb <- function(n, p, rho) { phi <- (1 - rho) / rho; p <- pmin(pmax(p, 1e-12), 1 - 1e-12); rbinom(length(p), n, rbeta(length(p), p * phi, (1 - p) * phi)) }
pit <- function(xs, v) mean(xs < v) + runif(1) * mean(xs == v)
is_on <- function(v) isTRUE(sd[[v]] == 1)
# early-era shifts of trial j (era_eff)
era_x <- function(j) if (is_on("era_eff")) as.vector(d$mu_x)[i] * sd$era_t[j] else 0
era_f <- function(j) if (is_on("era_eff")) as.vector(d$mu_f)[i] * sd$era_t[j] else 0
# overdispersion of 24 h deaths given 72 h deaths, per draw
rho_c <- function(m72) if (is_on("dm")) 1 / (1 + (1 - d$rho_h[i]) / d$rho_h[i] * m72) else d$rho_f[i]
# 24 h deaths drawn through the 72 h deaths
r24 <- function(n, m72, f) rbb(rbb(n, m72, d$rho_h[i]), f, rho_c(m72))
tp <- case_when(sd$has24 == 1 & sd$has72 == 1 ~ "both", sd$has24 == 1 ~ "24 h only", TRUE ~ "72 h only")
out <- map_dfr(seq_len(nrow(arms)), function(a) {
  j <- sd$trial_a[a]; s <- sd$site_t[j]; t <- sd$type_a[a]
  bg_fit <- exp(d$alpha[i] + d$sigma_0[i] * d$z_r0[i, s] + d$sigma_eps0[i] * d$z_eps0[i, j])
  logE_fit <- d$sigma_x[i] * d$z_rx[i, s] + d$sigma_epsx[i] * d$z_epsx[i, j] + era_x(j)
  if (t == 3 && sd$xi_a[a] > 0) logE_fit <- logE_fit + d$sigma_xi[i] * d$z_xi[i, sd$xi_a[a]]
  bnm <- if (isTRUE(sd$nn == 1)) as.vector(d$bn_mort)[i] * sd$net_a[a] else 0   # nn: net barrier in the background
  H <- if (t > 0) (d$L72[i, a] - bg_fit - bnm) / exp(logE_fit) else 0
  bg_new <- exp(d$alpha[i] + d$sigma_0[i] * rz(n_i) + d$sigma_eps0[i] * rz(n_i))
  logE_new <- era_x(j) + d$sigma_x[i] * rz(n_i) + d$sigma_epsx[i] * rz(n_i) + if (t == 3 && sd$K > 0) d$sigma_xi[i] * rz(n_i) else 0
  lf_fit <- d$lf[i, a]
  lf_new <- lf_fit + if (!is.null(d$sigma_f)) d$sigma_f[i] * (rz(n_i) - d$z_f[i, j]) else 0
  lev <- list(`Fitted trial` = list(L = d$L72[i, a], lf = lf_fit), `New trial` = list(L = pmax(bg_new + bnm, 0) + exp(logE_new) * H, lf = lf_new))
  imap_dfr(lev, function(x, level) {
    m72 <- -expm1(-x$L); f <- plogis(x$lf); r <- list()
    if (tp[a] != "24 h only") r[["72 h deaths"]] <- pit(rbb(arms$n[a], m72, d$rho_h[i]), arms$d72[a])
    if (tp[a] == "both" && arms$d72[a] > 0) {
      # 24 h given 72 h: the share given the observed d72 (the share's own trial effect redrawn at the new-trial level)
      r[["24 h deaths given 72 h"]] <- pit(rbb(arms$d72[a], f, rho_c(m72)), arms$d24[a])
    }
    if (tp[a] == "24 h only") r[["24 h deaths (24 h-only arms)"]] <- pit(if (is_on("marg24")) r24(arms$n[a], m72, f) else rbb(arms$n[a], f * m72, d$rho_h[i]), arms$d24[a])
    tibble(level = level, quantity = names(r), pit = unlist(r))
  }) %>% mutate(arm = arms$arm_id[a], type = tlab[t + 1], age = if_else(arms$age_years[a] > 0, "Aged", "New"))
})
write_csv(out, file.path(file.path(FEED_OUT, "results"), paste0("pit_", fit, tag, ".csv")))
if (SEED != 2026) quit(save = "no")
# raw 24 h deaths of arms reporting both time points (new trial; drawn through their 72 h deaths), in a separate
# pass with its own seed so the PITs above are unchanged: results/pit24_<fit>.csv
set.seed(2027)
out24 <- map_dfr(which(tp == "both"), function(a) {
  j <- sd$trial_a[a]; s <- sd$site_t[j]; t <- sd$type_a[a]
  bg_fit <- exp(d$alpha[i] + d$sigma_0[i] * d$z_r0[i, s] + d$sigma_eps0[i] * d$z_eps0[i, j])
  logE_fit <- d$sigma_x[i] * d$z_rx[i, s] + d$sigma_epsx[i] * d$z_epsx[i, j] + era_x(j)
  if (t == 3 && sd$xi_a[a] > 0) logE_fit <- logE_fit + d$sigma_xi[i] * d$z_xi[i, sd$xi_a[a]]
  bnm <- if (isTRUE(sd$nn == 1)) as.vector(d$bn_mort)[i] * sd$net_a[a] else 0   # nn: net barrier in the background
  H <- if (t > 0) (d$L72[i, a] - bg_fit - bnm) / exp(logE_fit) else 0
  bg_new <- exp(d$alpha[i] + d$sigma_0[i] * rz(n_i) + d$sigma_eps0[i] * rz(n_i))
  logE_new <- era_x(j) + d$sigma_x[i] * rz(n_i) + d$sigma_epsx[i] * rz(n_i) + if (t == 3 && sd$K > 0) d$sigma_xi[i] * rz(n_i) else 0
  lf_new <- d$lf[i, a] + if (!is.null(d$sigma_f)) d$sigma_f[i] * (rz(n_i) - d$z_f[i, j]) else 0
  m72_new <- -expm1(-(pmax(bg_new + bnm, 0) + exp(logE_new) * H))
  tibble(level = "New trial", quantity = "24 h deaths (24 + 72 h arms)", pit = pit(r24(arms$n[a], m72_new, plogis(lf_new)), arms$d24[a]),
         arm = arms$arm_id[a], type = tlab[t + 1], age = if_else(arms$age_years[a] > 0, "Aged", "New"))
})
write_csv(out24, file.path(file.path(FEED_OUT, "results"), paste0("pit24_", fit, ".csv")))
out <- out %>% mutate(type = factor(type, tlab), quantity = factor(quantity, c("72 h deaths", "24 h deaths given 72 h", "24 h deaths (24 h-only arms)")))
print(out %>% group_by(level, quantity, type) %>% summarise(n = n(), mean = round(mean(pit), 2), tails_5pct = round(mean(pit < 0.05 | pit > 0.95), 2), .groups = "drop"), n = 60)
for (lv in unique(out$level)) {
  x <- filter(out, level == lv)
  ref <- x %>% count(quantity, type) %>% mutate(y = n / 10)
  g <- ggplot(x, aes(pit)) +
    geom_histogram(aes(fill = age), breaks = seq(0, 1, 0.1), colour = "white", linewidth = 0.2) +
    geom_hline(data = ref, aes(yintercept = y), linetype = "22", colour = grey(0.3)) +
    facet_grid(quantity ~ type, scales = "free_y", labeller = label_wrap_gen(14)) +
    scale_fill_manual(values = c(New = "grey35", Aged = "grey70"), name = NULL) +
    scale_x_continuous(breaks = c(0, 0.5, 1)) + labs(x = "PIT", y = "Arms", title = lv) +
    theme_classic(base_size = 9) + theme(strip.background = element_blank(), strip.text = element_text(face = "bold"),
                                         legend.position = "top")
  ggsave(file.path(file.path(FEED_OUT, "figures"), paste0("pit_", fit, "_", if (lv == "New trial") "new" else "fitted", ".png")), g,
         width = 7.5, height = 5.4, dpi = 220, bg = "white")
}
