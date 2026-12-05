# (1) within-trial dual-AI vs pyrethroid-only feeding contrast by region (feedpw3); (2) trace why new-trial 72 h mortality
# of pyrethroid-only alpha-cypermethrin arms rises from the main fit to feedpw3: decompose each arm's predicted mortality
# into the background, the exposure distribution and the arm's net hazard H (log H = nu_product + log g(k_trial), new nets)
suppressMessages({library(tidyverse)}); options(width = 170)
source(file.path(Sys.getenv("HUT_DIR", "analysis/hut_model"), "paths.R"))
SV <- file.path(HUT, "share_v1"); FD <- file.path(HUT, "feeding")
source(file.path(SV, "fit_data.R"))
z <- function(p) qnorm(pmin(pmax(p, 0.0005), 0.9995))
fit <- "f3a_splPDENL_v7_feedpw3"; fd <- fit_data(fit)
trials <- read_csv(file.path(fd$dir, "trials.csv"), show_col_types = FALSE) %>% select(trial, site)
east <- function(site) str_detect(site, "_(Tanzania|Uganda|Ethopia|Ethiopia|Kenya)$")
f <- read_csv(file.path(FEED_OUT, "results", paste0("pit_beh_", fit, ".csv")), show_col_types = FALSE) %>% filter(quantity == "Blood-fed", age == 0) %>% left_join(trials, by = "trial")
orr <- f %>% filter(type %in% c("Dual-AI", "Pyrethroid-only")) %>% group_by(trial, site, type) %>%
  summarise(lo = qlogis((sum(y) + 0.5) / (sum(n) + 1)), lp = qlogis(weighted.mean(pred_fit, n)), .groups = "drop") %>%
  pivot_wider(names_from = type, values_from = c(lo, lp)) %>% filter(!is.na(`lo_Dual-AI`), !is.na(`lo_Pyrethroid-only`)) %>%
  mutate(dd = (`lo_Dual-AI` - `lo_Pyrethroid-only`) - (`lp_Dual-AI` - `lp_Pyrethroid-only`), region = if_else(east(site), "East", "West and Central"))
cat("(1) Dual-AI vs pyrethroid-only feeding log odds, observed minus predicted (fitted level), within trial:\n")
print(as.data.frame(orr %>% group_by(region) %>% summarise(trials = n(), diff = mean(dd), se = sd(dd) / sqrt(n()))), digits = 2)

# (2) decomposition
arms <- read_csv(file.path(fd$dir, "arms.csv"), show_col_types = FALSE)
idx <- which(arms$type %in% c("pyrethroid-only", "pyr", "P") | grepl("^(P|D)", arms$arm_id))
idx <- idx[arms$pyrethroid[idx] == "alpha-cypermethrin" & arms$age_years[idx] == 0]
key <- read_csv(fd$key, show_col_types = FALSE); pidx <- read_csv(file.path(dirname(fd$key), "product_index.csv"), show_col_types = FALSE)
comp <- function(fx) {
  d <- readRDS(file.path(SV_OUT, "fits", paste0(fx, ".rds")))$draws; sd <- readRDS(file.path(SV_OUT, "runpod/data", paste0(fx, ".rds")))
  set.seed(1); i <- sample(nrow(d$L72), 2000); v <- function(x) as.vector(x)[i]
  map_dfr(idx, function(a) {
    j <- sd$trial_a[a]; s <- sd$site_t[j]
    bg <- exp(v(d$alpha) + v(d$sigma_0) * d$z_r0[i, s] + v(d$sigma_eps0) * d$z_eps0[i, j])
    logE <- v(d$sigma_x) * d$z_rx[i, s] + v(d$sigma_epsx) * d$z_epsx[i, j] + v(d$mu_x) * sd$era_t[j]
    H <- (d$L72[i, a] - bg) / exp(logE)
    p <- sd$prod_a[a]; nu <- if (p > 0) v(d$sigma_nu) * d$z_nu[i, p] else 0
    tibble(arm = arms$arm_id[a], a = a, era = sd$era_t[j], draw = seq_along(i), logH = log(H), nu = nu, logg = log(H) - nu,
           alpha = v(d$alpha), s0 = v(d$sigma_0), se0 = v(d$sigma_eps0), sx = v(d$sigma_x), sex = v(d$sigma_epsx), mux = v(d$mu_x))
  })
}
m <- comp("f3a_splPDENL_v7"); p <- comp(fit)
cat("\n(2) alpha-cypermethrin pyrethroid-only new-net arms:", length(idx), "\n")
med <- function(x) x %>% group_by(arm) %>% summarise(across(c(logH, nu, logg), median), .groups = "drop") %>% summarise(across(c(logH, nu, logg), mean))
cat("mean over arms of posterior-median log H, nu (Interceptor etc.), log g(k_trial):\n"); print(bind_rows(main = med(m), feedpw3 = med(p), .id = "fit"), digits = 3)
glob <- function(x) x %>% distinct(draw, .keep_all = TRUE) %>% summarise(across(c(alpha, s0, se0, sx, sex, mux), median))
cat("global parameters (medians):\n"); print(bind_rows(main = glob(m), feedpw3 = glob(p), .id = "fit"), digits = 3)
# expected new-trial 72 h mortality of these arms, Monte Carlo over new site/trial effects, with components swapped
set.seed(2); nr <- 2000
pred <- function(H_from, bg_from, E_from) {
  map_dbl(unique(m$a), function(a) {
    hs <- H_from %>% filter(a == !!a); bs <- bg_from %>% filter(a == !!a); es <- E_from %>% filter(a == !!a)
    bg <- exp(bs$alpha + bs$s0 * rnorm(nr) + bs$se0 * rnorm(nr))
    E <- exp(es$mux * es$era + es$sx * rnorm(nr) + es$sex * rnorm(nr))
    mean(1 - exp(-(bg + E * exp(hs$logH))))
  }) %>% mean()
}
obs <- mean(arms$d72[idx] / arms$n[idx], na.rm = TRUE)
res <- tribble(~scenario, ~value,
  "main fit (all from main)", pred(m, m, m),
  "H from feedpw3", pred(p, m, m),
  "background from feedpw3", pred(m, p, m),
  "exposure distribution from feedpw3", pred(m, m, p),
  "feedpw3 (all from feedpw3)", pred(p, p, p))
cat("\nmean predicted new-trial 72 h mortality of these arms (observed mean", round(obs, 3), "where 72 h reported):\n"); print(as.data.frame(res), digits = 3)
