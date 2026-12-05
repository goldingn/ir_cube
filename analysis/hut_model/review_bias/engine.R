# Scenario engine (review only): emulator curves -> k* and panel C classes, as curves_v2.R and fig_ento_epi_impact.R
suppressMessages({library(tidyverse); library(mgcv)})
source(file.path(Sys.getenv("HUT_DIR", "analysis/hut_model"), "paths.R"))
source(file.path(HUT, "mint_sim/common.R"))
R <- file.path(MINT_OUT, "results")
OUT <- file.path(HUT_OUT, "review_bias")
emulator <- readRDS(file.path(R, "malariasimulation_v2/emulator.rds"))
base_cv <- readRDS(file.path(R, "malariasimulation_v2/curves_f3a_splPDENL_v7.rds"))
levels_tab <- base_cv$levels
estar0 <- base_cv$break_even
cells <- readRDS(file.path(OUT, "panelC_cells.rds"))
mint_prev <- c(0.05, 0.1, 0.2, 0.3, 0.4, 0.5, 0.6)
lg_rng <- emulator[[1]]$log_g_range

# hut: draw, k, m_pyr, g_pyr (days), m_dual, g_dual (days). Returns stratum curves (stratum, prevalence, draw, k, e, e_d)
curves_from <- function(hut) {
  long <- bind_rows(tibble(draw = hut$draw, k = hut$k, type = "pyr", m = hut$m_pyr, log_g = log(hut$g_pyr)),
                    tibble(draw = hut$draw, k = hut$k, type = "dual", m = hut$m_dual, log_g = log(hut$g_dual))) %>%
    mutate(m = pmin(pmax(m, 0), m_max), log_g = pmin(pmax(log_g, lg_rng[1]), lg_rng[2]))
  levels_tab %>% filter(!is.na(log_eir)) %>% pmap_dfr(function(stratum, prevalence, log_eir) {
    a <- 1 - exp(as.vector(predict(emulator[[stratum]]$effect, mutate(long, log_eir = log_eir))))
    long %>% select(draw, k, type) %>% mutate(a = a) %>% pivot_wider(names_from = type, values_from = a) %>%
      group_by(draw) %>% mutate(reference = pyr[near(k, 1)]) %>% ungroup() %>%
      transmute(stratum = stratum, prevalence = prevalence, draw, k, e = pyr / reference, e_d = dual / reference)
  })
}

bek <- function(susceptibility, difference) {   # break_even_susceptibility() of R/net_effectiveness.R
  below <- which(difference < 0)
  if (length(below) == 0) return(0)
  i <- max(below); if (i == length(difference)) return(1)
  susceptibility[i] + diff(susceptibility[i + 0:1]) * -difference[i] / diff(difference[i + 0:1])
}
above_share <- function(e0, e1, e_star) {
  share <- (pmax(e0, e1) - e_star) / abs(e1 - e0)
  share[e0 == e1] <- (e0 > e_star)[e0 == e1]
  pmin(pmax(share, 0), 1)
}
# panel C class shares (% of population at risk 2025 within limits). sc: stratum curves; draws = TRUE: every
# (stratum, draw) a setting (the figure); FALSE: posterior-mean curves per stratum. band_map: band -> prevalence level
classes <- function(sc, estar = estar0, draws = TRUE, band_prev = mint_prev) {
  sc <- sc %>% mutate(d = e - estar * e_d)
  if (!draws) sc <- sc %>% group_by(prevalence, stratum, k) %>% summarise(d = mean(d), .groups = "drop") %>% mutate(draw = 0)
  shares <- sapply(mint_prev, function(p) {
    m <- sc %>% filter(near(prevalence, p)) %>% arrange(stratum, draw, k)
    D <- matrix(m$d, nrow = 101)   # k x settings
    rowMeans(above_share(D[-101, , drop = FALSE], D[-1, , drop = FALSE], 0))
  })
  col <- match(band_prev, mint_prev)[cells$band]
  p <- rowSums(cells$ip * t(shares)[col, ])
  cl <- case_when(p >= 0.9 ~ "pyr90", p >= 0.75 ~ "pyr75", 1 - p >= 0.9 ~ "dual90", 1 - p >= 0.75 ~ "dual75",
                  .default = "uncertain")
  w <- cells$people * cells$in_limits
  out <- tapply(w, factor(cl, c("pyr90", "pyr75", "uncertain", "dual75", "dual90")), sum) / sum(w)
  out[is.na(out)] <- 0
  round(100 * out, 1)
}
kstar_tab <- function(sc, estar = estar0) {
  cur <- sc %>% group_by(draw, prevalence, k) %>% summarise(e = mean(e), e_d = mean(e_d), .groups = "drop")
  per_draw <- cur %>% group_by(draw, prevalence) %>% summarise(ks = bek(k, e - estar * e_d), .groups = "drop") %>%
    group_by(prevalence) %>% summarise(med = median(ks), .groups = "drop")
  mean_c <- cur %>% group_by(prevalence, k) %>% summarise(e = mean(e), e_d = mean(e_d), .groups = "drop") %>%
    group_by(prevalence) %>% summarise(kmean = bek(k, e - estar * e_d), .groups = "drop")
  left_join(mean_c, per_draw, by = "prevalence")
}
summ <- function(name, sc, estar = estar0, band_prev = mint_prev) {
  ks <- kstar_tab(sc, estar)
  cd <- classes(sc, estar, TRUE, band_prev); cm <- classes(sc, estar, FALSE, band_prev)
  e01 <- sc %>% filter(near(k, 0) | near(k, 1)) %>% group_by(k) %>% summarise(e = mean(e), e_d = mean(e_d), .groups = "drop")
  tibble(scenario = name, estar = estar,
         kstar_mean_curves = paste(round(100 * ks$kmean), collapse = "/"),
         kstar_median_draws = paste(round(100 * ks$med), collapse = "/"),
         e0 = e01$e[1], ed0 = e01$e_d[1], ed1 = e01$e_d[2],
         draws_pyr90 = cd[1], draws_pyr75 = cd[2], draws_unc = cd[3], draws_dual75 = cd[4], draws_dual90 = cd[5],
         mean_pyr90 = cm[1], mean_pyr75 = cm[2], mean_unc = cm[3], mean_dual75 = cm[4], mean_dual90 = cm[5])
}
base_hut <- read_csv(file.path(R, "net_draws_f3a_splPDENL_v7.csv"), show_col_types = FALSE) %>%
  transmute(draw, k, m_pyr = m0_pyr, g_pyr = gamman_pyr, m_dual = m0_dual, g_dual = gamman_dual)
