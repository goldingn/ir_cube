# Posterior of the difference in mean site (and trial) effects, East minus West and Central, per draw
suppressMessages({library(tidyverse)}); options(width = 170)
source(file.path(Sys.getenv("HUT_DIR", "analysis/hut_model"), "paths.R"))
SV <- file.path(HUT, "share_v1"); source(file.path(SV, "fit_data.R"))
region <- function(site) if_else(str_detect(site, "_(Tanzania|Uganda|Ethopia|Ethiopia|Kenya)$"), "East", "West and Central")
q <- function(x) sprintf("%.2f (%.2f to %.2f)", median(x), quantile(x, 0.025), quantile(x, 0.975))
for (fit in c("f3a_splPDENL_v7", "f3a_splPDENL_v7_feedpw3")) {
  fd <- fit_data(fit); tr <- read_csv(file.path(fd$dir, "trials.csv"), show_col_types = FALSE)
  d <- readRDS(file.path(SV_OUT, "fits", paste0(fit, ".rds")))$draws; sd <- readRDS(file.path(SV_OUT, "runpod/data", paste0(fit, ".rds")))
  v <- function(x) as.vector(x)
  site_reg <- region(tr$site[match(seq_len(ncol(d$z_rx)), sd$site_t)]); tri_reg <- region(tr$site)
  dif <- function(z, s, reg) { e <- z * v(s); rowMeans(e[, which(reg == "East"), drop = FALSE]) - rowMeans(e[, which(reg == "West and Central"), drop = FALSE]) }
  cat("\n==", fit, "(East minus West and Central, log scale)\n")
  cat(" exposure, site effects: ", q(dif(d$z_rx, d$sigma_x, site_reg)), "\n")
  cat(" exposure, site + trial:  ", q(dif(d$z_rx, d$sigma_x, site_reg) + dif(d$z_epsx, d$sigma_epsx, tri_reg)), "\n")
  cat(" background, site effects:", q(dif(d$z_r0, d$sigma_0, site_reg)), "\n")
  if (!is.null(d$z_r0f)) cat(" feeding baseline, site:  ", q(dif(d$z_r0f, d$sigma_0f, site_reg)), "\n")
}
