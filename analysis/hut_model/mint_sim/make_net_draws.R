# The hut-model draws for curves_v2.R: per posterior draw and bioassay
# mortality k, each net type's new-net hut mortality m0 and insecticidal decay
# gamman, from the decay fits of dual_ai/net_age/decay/decay.R. Rerun this
# (and curves_v2.R, then Fig. 5) for a new hut-model fit; the simulations and
# the emulator do not change. Steps:
#   1. cd <HUT_OUT>/dual_ai/net_age/decay
#      DECAY_FIT=net Rscript decay.R 1.777518945739618 18.602930195299088 _net_tan
#      (retention: the MITN loss curve of common.R, half-life h in years and
#      kappa; the fit is decay.R's fit_name; 200 draws, k = 0, 0.01, ..., 1)
#   2. Rscript analysis/hut_model/mint_sim/make_net_draws.R [decay tag] [name]
# decay.R gives, per draw, net type and k: m0, the 72 h hut mortality of a new
# net at a typical trial, background included, the survey-weighted average
# over the type's products; and gamman_days, the least-squares gamman of the
# net-attributable killing dn(t) - dn_bg over net ages 0-3 years, weighted by
# the share of nets still held (decay/NOTES.md). Net types: pyr
# (pyrethroid-only), pbo_east (pyrethroid-PBO, the East's phi_E), pbo_west
# (pyrethroid-PBO, West and Central's phi), dual (dual-AI, chlorfenapyr).
# Writes results/net_draws_<name>.csv (MINT_OUT): columns draw, k, m0_<type>,
# gamman_<type> (days).
source(file.path(Sys.getenv("HUT_DIR", "analysis/hut_model"), "paths.R"))
suppressMessages(library(tidyverse))
args <- commandArgs(trailingOnly = TRUE)
tag <- if (length(args) > 0) args[1] else "_net_tan"
name <- if (length(args) > 1) args[2] else "f3a_splPDENL_v7"

decay <- read_csv(file.path(HUT_OUT, "net_age/decay",
                            paste0("decay_draws", tag, ".csv")),
                  show_col_types = FALSE)
stopifnot(!any(decay$at_bound))
types <- c(pyrethroid = "pyr", pbo_east = "pbo_east", pbo_west = "pbo_west",
           dual = "dual")
draws <- decay %>%
  transmute(draw, k = round(k, 2), type = types[net_type], m0,
            gamman = gamman_days) %>%
  pivot_wider(names_from = type, values_from = c(m0, gamman)) %>%
  arrange(draw, k)
stopifnot(!anyNA(draws), n_distinct(draws$draw) == 200,
          n_distinct(draws$k) == 101)
file <- file.path(MINT_OUT, "results", paste0("net_draws_", name, ".csv"))
write_csv(draws, file)
cat("wrote", file, ":", nrow(draws), "rows\n")
