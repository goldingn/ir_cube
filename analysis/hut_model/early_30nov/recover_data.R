# ARCHIVED SNAPSHOT (copied 5 Dec 2026 from the working folder ~/ir_cube_checks/2026-11-30_epi_impact; not rerun since).
# Paths below are the working-folder originals; to rerun, repoint them with analysis/hut_model/paths.R (HUT, HUT_OUT).
# Recover the pyrethroid-only hut mortality of each comparison in Churcher et
# al. 2024's dual-AI fit (saved stanfit: alpha[i] = alpha_1 + alpha_2 x[i]),
# and match the public rows (with counts) to them
suppressMessages({library(rstan); library(tidyverse)})
repo <- "/home/nick/ir_cube_checks/2026-11-30_epi_impact/nash_replicate/Mosq-Net-Efficacy"
fit <- readRDS(file.path(repo, "stan model outputs/ento_g2_beta_binomial_benefit_inv_link_LancetGH2024.RDS"))
s <- rstan::extract(fit)
x_draws <- sweep(sweep(s$alpha, 1, s$alpha_1), 1, s$alpha_2, "/")
x <- colMeans(x_draws)
cat("rows:", length(x), " max SD of recovered x across draws:", signif(max(apply(x_draws, 2, sd)), 3), "\n")
public <- read_csv(file.path(repo, "data/pyrethroid-pyrrole nets April 2024 no unpublished data shown.csv"),
                   show_col_types = FALSE) %>%
  transmute(author, year = publishedDate, n_pyr = N_total_pyrethroid, d_pyr = N_dead_comb_pyrethroid,
            x_public = x, n = N_total_B, d = N_dead_comb_B, washed = is_washed)
recovered <- tibble(row = seq_along(x), x = x) %>%
  mutate(match = map_int(x, function(v) {
    i <- which(abs(public$x_public - v) < 1e-6)
    if (length(i) == 1) i else NA_integer_
  }))
out <- recovered %>%
  left_join(mutate(public, match = row_number()), by = "match") %>%
  mutate(source = if_else(is.na(match), "unpublished", "public"))
print(out %>% select(row, x, source, author, year, n_pyr, d_pyr, n, d) %>% arrange(x), n = 30)
cat("public rows matched:", sum(out$source == "public"), "of", nrow(public), "\n")
write_csv(out, file.path(Sys.getenv("D"), "churcher2024_dual_ai_rows.csv"))
