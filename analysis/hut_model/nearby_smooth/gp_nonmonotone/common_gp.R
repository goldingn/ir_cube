# ARCHIVED SNAPSHOT (copied 5 Dec 2026 from the working folder ~/ir_cube_checks/2026-11-30_epi_impact; not rerun since).
# Paths below are the working-folder originals; to rerun, repoint them with analysis/hut_model/paths.R (HUT, HUT_OUT).
# nearby_smooth (stage 1, #75): data for nearby_smooth.stan. Reuses nearby_v2's data preparation (sites, own
# bioassays, nearby attachment) unchanged, and adds the per-site year grid of the site GP.
source("/home/nick/ir_cube_checks/2026-11-30_epi_impact/dual_ai/nearby_v2/common.R")
OUT_V2 <- OUT
OUT <- file.path(BASE, "nearby_smooth")

opts <- tribble(~id, ~range, ~km, ~window,
                "s25wall", "smooth, 25 km, all years", 25, Inf,
                "s10wall", "smooth, 10 km, all years", 10, Inf,
                "s25w3", "smooth, 25 km, ±3 y", 25, 3)

# grid of (site, year): every own population's year (all folds, so held-out years are on the grid) and every year of
# the nearby bioassays attached to the site (both sites of a tied record), sorted by site then year
grid_for <- function(nb, sites, pops_own) {
  g <- pops_own %>% select(site, year)
  if (!is.null(nb) && nrow(nb) > 0) g <- bind_rows(g, nb %>% select(site_group, year) %>%
                                                   separate_rows(site_group, sep = ";") %>% rename(site = site_group))
  g %>% distinct(site, year) %>% mutate(s = match(site, sites$site)) %>% arrange(s, year) %>% mutate(g = row_number())
}

stan_data_smooth <- function(own, nb, sites, rho_tbl, pops_own, holdout_site = NULL) {
  S <- nrow(sites)
  grid <- grid_for(nb, sites, pops_own)
  gidx <- function(site, year) { k <- match(paste(site, year), paste(grid$site, grid$year)); stopifnot(!anyNA(k)); k }
  n_s <- tabulate(grid$s, S)
  start_s <- pmax(1L, as.integer(cumsum(c(0L, n_s[-S])) + 1L))
  fit_own <- if (is.null(holdout_site)) own else filter(own, site != holdout_site)
  d <- list(R = length(regions), S = S, r_s = sites$r, free_s = as.integer(sites$region != "Ethiopia"),
            I = length(pyrethroids), G = nrow(grid), n_s = n_s, start_s = start_s, yr_g = grid$year,
            P = nrow(pops_own), site_p = match(pops_own$site, sites$site),
            grid_p = gidx(pops_own$site, pops_own$year), t_p = (pops_own$year - 2015) / 10,
            NB = nrow(fit_own), pop_b = match(fit_own$population, pops_own$population),
            pyr_b = match(fit_own$insecticide, pyrethroids), N_b = fit_own$N, X_b = fit_own$N - fit_own$D,
            rho_b = fit_own$rho)
  if (is.null(nb) || nrow(nb) == 0) stop("no nearby data")
  s2 <- map_chr(nb$sites, ~ .x[length(.x)])
  stopifnot(all(lengths(nb$sites) <= 2), all(sites$r[match(nb$site_first, sites$site)] == sites$r[match(s2, sites$site)]))
  locs <- unique(nb$cell)
  c(d, list(NN = nrow(nb), NLOC = length(locs), reg_n = sites$r[match(nb$site_first, sites$site)],
            g1_n = gidx(nb$site_first, nb$year), g2_n = gidx(s2, nb$year), loc_n = match(nb$cell, locs),
            pyr_n = match(nb$insecticide, pyrethroids), t_n = (nb$year - 2015) / 10,
            N_n = as.integer(nb$N), X_n = as.integer(nb$N - nb$D),
            rho_n = rho_tbl$rho[match(nb$insecticide, rho_tbl$insecticide)]),
    list(grid = grid))
}
