# share_v1: which split year best separates the trial effects (exposure, background, 24 h share; see trial_effects.R)
# into two eras? For each split year Y (trials before Y vs from Y) and each posterior draw: the within-era sum of squared
# deviations of the trial effects, divided by their total sum of squares (1 - R^2; lower = better separation), per
# effect and summed over effects; reported as posterior mean and 95% interval over draws.
#   Rscript era_split.R <fit>
suppressMessages(library(tidyverse))
source(file.path(Sys.getenv("HUT_DIR", "analysis/hut_model"), "paths.R"))
D <- HUT; SV <- file.path(D, "share_v1")
fit <- commandArgs(TRUE)[1]
arms <- read_csv(file.path(D, "joint_v4/data_v6/arms.csv"), show_col_types = FALSE)
trials <- read_csv(file.path(D, "joint_v4/data_v6/trials.csv"), show_col_types = FALSE)
sd <- readRDS(file.path(SV_OUT, "runpod/data", paste0(fit, ".rds")))
d <- map(readRDS(file.path(SV_OUT, "fits", paste0(fit, ".rds")))$draws, ~ if (length(dim(.x)) == 1) as.vector(.x) else .x)
s <- sd$site_t; treated <- trials$trial %in% arms$trial[arms$type != "untreated"]
# with era_eff, the trial effects include the fitted early-era shifts (mu_x, mu_f)
ex <- if (isTRUE(sd$era_eff == 1)) outer(as.vector(d$mu_x), sd$era_t) else 0
ef <- if (isTRUE(sd$era_eff == 1)) outer(as.vector(d$mu_f), sd$era_t) else 0
eff <- list(Exposure = (d$sigma_x * d$z_rx[, s] + d$sigma_epsx * d$z_epsx + ex)[, treated],
            Background = d$sigma_0 * d$z_r0[, s] + d$sigma_eps0 * d$z_eps0, Share = as.vector(d$sigma_f) * d$z_f + ef)
yr <- list(Exposure = trials$year[treated], Background = trials$year, Share = trials$year)
ratio <- function(m, g) { tot <- rowSums((m - rowMeans(m))^2)
  w <- Reduce(`+`, lapply(split(seq_len(ncol(m)), g), \(i) rowSums((m[, i, drop = FALSE] - rowMeans(m[, i, drop = FALSE]))^2))); w / tot }
res <- map_dfr(2012:2017, \(Y) {
  r <- imap(eff, \(m, nm) ratio(m, yr[[nm]] < Y))
  bind_rows(imap_dfr(r, \(v, nm) tibble(effect = nm, v = list(v))), tibble(effect = "Sum of three", v = list(Reduce(`+`, r))),
            tibble(effect = "Exposure + share", v = list(r$Exposure + r$Share))) %>%
    mutate(split = Y, n_before = sum(trials$year < Y))
}) %>% mutate(mean = map_dbl(v, mean), lo = map_dbl(v, quantile, 0.025), hi = map_dbl(v, quantile, 0.975)) %>% select(-v)
options(width = 150)
print(res %>% mutate(across(c(mean, lo, hi), ~ round(., 3))) %>% arrange(effect, split), n = 60)
