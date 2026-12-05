# Deterrence (1 - entry relative to the untreated net) of new nets: raw from the data against the model, for one or
# more behavioural fits (Nick, 5 Dec 2026, feedpw3 vs feedpw3d).
#   raw: each new (age 0) treated arm with entry counts against its experiment block's untreated arm(s) (summed), else
#     its trial's: 1 - (y_t / w_t) / (y_u / w_u), y entering, w hut-nights. By net type: median over arms, and pooled
#     1 - sum y_t / sum w_t (y_u / w_u).
#   model, population-averaged, the same arms: each arm's fitted k, age 0, product and era as fitted, but the exposure
#     effects (site, trial, dual-AI arm) AND the product effect redrawn from their fitted distributions (M = 50 per
#     posterior draw, 1000 draws); per draw the arm's expected entry ratio is the average of exp(-[lam_det Hp^z +
#     lam_det_c Hc^z]) over the redrawn effects (z = zeta_d, 1 without det_pow); summarised as the raw values (median
#     over arms; pooled with the raw weights w_t y_u / w_u), posterior median (95% CrI).
#   model, typical site (E = 1), product-averaged with survey weights (as the net-probability figures; products not in
#     the hut data drawn nu ~ N(0, sigma_nu^2), seed 11), new nets at k = 10 / 50 / 90%: pyrethroid-only, PBO East
#     (phi_E), PBO West and Central (phi), dual-AI.
#   Rscript deter_compare.R <fit> ...   writes results/deter_compare_<fits>.csv
suppressMessages(library(tidyverse))
source(file.path(Sys.getenv("HUT_DIR", "analysis/hut_model"), "paths.R"))
SV <- file.path(HUT, "share_v1"); FD <- file.path(HUT, "feeding")
source(file.path(SV, "pyr_hazard.R")); source(file.path(FD, "R/fit_data.R"))
fits <- commandArgs(TRUE); tlab <- c("Untreated", "Pyrethroid-only", "PBO", "Dual-AI")
q3 <- function(x) sprintf("%.0f%% (%.0f-%.0f)", 100 * median(x), 100 * quantile(x, 0.025), 100 * quantile(x, 0.975))

# raw (data are the same for every fit here)
sd <- readRDS(file.path(SV_OUT, "runpod/data", paste0(fits[1], ".rds")))
ent <- tibble(q = seq_len(sd$ND), a = sd$a_d, blk = sd$blk_d, y = sd$y_d, w = exp(sd$off_d)) %>%
  mutate(trial = sd$trial_a[a], type = sd$type_a[a], age = sd$age_a[a])
untr <- filter(ent, type == 0)
ub <- untr %>% group_by(blk) %>% summarise(ru_b = sum(y) / sum(w), .groups = "drop")
ut <- untr %>% group_by(trial) %>% summarise(ru_t = sum(y) / sum(w), .groups = "drop")
arms <- ent %>% filter(type > 0, age == 0) %>% left_join(ub, by = "blk") %>% left_join(ut, by = "trial") %>%
  mutate(ru = coalesce(ru_b, ru_t), ref = if_else(is.na(ru_b), "trial", "block"), wt = w * ru, raw = 1 - (y / w) / ru,
         net = tlab[type + 1]) %>% filter(!is.na(ru))
cat("arms:", nrow(arms), "(untreated reference: block", sum(arms$ref == "block"), ", trial", sum(arms$ref == "trial"), ")\n")
raw <- arms %>% group_by(net) %>% summarise(n = n(), raw_median = median(raw), raw_pooled = 1 - sum(y) / sum(wt), .groups = "drop")

out_pop <- list(); out_typ <- list()
for (fit in fits) {
  d <- map(readRDS(file.path(SV_OUT, "fits", paste0(fit, ".rds")))$draws, ~ if (length(dim(.x)) == 1) as.vector(.x) else .x)
  set.seed(2026); i <- round(seq(1, length(d$alpha), length.out = 1000)); n_i <- length(i); M <- 50
  zd <- if (is.null(d$zeta_d)) rep(1, n_i) else d$zeta_d[i]
  ldc <- if (is.null(d$lam_det_c)) 0 else d$lam_det_c[i]
  logE_fit <- function(a) {
    j <- sd$trial_a[a]; s <- sd$site_t[j]
    x <- d$sigma_x[i] * d$z_rx[i, s] + d$sigma_epsx[i] * d$z_epsx[i, j]
    if (sd$type_a[a] == 3 && sd$xi_a[a] > 0) x <- x + d$sigma_xi[i] * d$z_xi[i, sd$xi_a[a]]
    x   # era shift common to fitted and new: cancels in the ratio
  }
  R <- sapply(seq_len(nrow(arms)), function(r) {   # draws: population-averaged entry ratio of arm r
    a <- arms$a[r]; t3 <- sd$type_a[a] == 3
    base <- -logE_fit(a) - d$sigma_nu[i] * d$z_nu[i, sd$prod_a[a]]   # remove fitted exposure and product effects
    f <- exp(base + matrix(rnorm(n_i * M), n_i) * d$sigma_x[i] + matrix(rnorm(n_i * M), n_i) * d$sigma_epsx[i] +
               (if (t3) matrix(rnorm(n_i * M), n_i) * d$sigma_xi[i] else 0) + matrix(rnorm(n_i * M), n_i) * d$sigma_nu[i])
    Hp <- pmax(d$Hn[i, a] - d$Hc[i, a], 0) * f; Hc <- d$Hc[i, a] * f
    rowMeans(exp(-(d$lam_det[i] * Hp^zd + ldc * Hc^zd)))
  })   # n_i x arms
  for (nt in unique(arms$net)) {
    s <- arms$net == nt
    med <- apply(1 - R[, s, drop = FALSE], 1, median); pool <- 1 - as.vector(R[, s, drop = FALSE] %*% arms$wt[s]) / sum(arms$wt[s])
    out_pop[[length(out_pop) + 1]] <- tibble(fit = fit, net = nt, model_median = q3(med), model_pooled = q3(pool))
  }
  # typical site, E = 1, product-averaged with survey weights
  dd <- map(d, ~ if (is.null(dim(.x))) .x[i] else .x[i, , drop = FALSE])
  wts <- read_csv(file.path(SV, "../procurement/survey_product_weights.csv"), show_col_types = FALSE)
  pidx <- read_csv(fit_data(fit)$index, show_col_types = FALSE)
  set.seed(11)
  nu_of <- function(type) { ww <- filter(wts, type == .env$type)
    list(nu = sapply(seq_len(nrow(ww)), \(q) if (ww$in_huts[q]) dd$sigma_nu * dd$z_nu[, pidx$p[match(ww$product[q], pidx$product)]] else dd$sigma_nu * rnorm(n_i)),
         w = ww$weight / sum(ww$weight)) }
  NU <- list(pyr = nu_of("Pyrethroid-only"), pbo = nu_of("PBO"), dual = nu_of("Dual-AI"))
  ell_D <- if (length(dd$ell_D)) dd$ell_D else 1
  for (k in c(0.1, 0.5, 0.9)) {
    G <- pyr_h(dd, k); Pb <- pbo_h(dd, k)
    nets <- list(`Pyrethroid-only` = list("pyr", G, 0), `PBO East` = list("pbo", dd$ell_B * G + dd$phi_E * Pb, 0),
                 `PBO West and Central` = list("pbo", dd$ell_B * G + dd$phi * Pb, 0), `Dual-AI` = list("dual", ell_D * G, dd$eta_chl))
    for (nm in names(nets)) {
      x <- nets[[nm]]; nu <- NU[[x[[1]]]]; pe <- 0
      for (q in seq_along(nu$w)) { f <- exp(nu$nu[, q]); pe <- pe + nu$w[q] * exp(-(dd$lam_det * (f * x[[2]])^zd + ldc * (f * x[[3]])^zd)) }
      out_typ[[length(out_typ) + 1]] <- tibble(fit = fit, net = nm, k = k, deterrence = q3(1 - pe))
    }
  }
}
pop <- bind_rows(out_pop) %>% left_join(raw %>% mutate(raw_median = sprintf("%.0f%%", 100 * raw_median), raw_pooled = sprintf("%.0f%%", 100 * raw_pooled)), by = "net")
typ <- bind_rows(out_typ) %>% pivot_wider(names_from = fit, values_from = deterrence)
options(width = 220)
cat("\nRaw vs model population-averaged deterrence, same arms (median over arms; pooled):\n"); print(as.data.frame(pop))
cat("\nModel deterrence at a typical site (E = 1), new nets, product-averaged, posterior median (95% CrI):\n"); print(as.data.frame(typ))
write_csv(bind_rows(pop %>% mutate(table = "arms"), typ %>% mutate(table = "typical") %>% mutate(across(everything(), as.character))),
          file.path(FEED_OUT, "results", paste0("deter_compare_", paste(fits, collapse = "+"), ".csv")))
