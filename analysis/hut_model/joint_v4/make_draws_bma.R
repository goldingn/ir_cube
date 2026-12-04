# Model-averaged hut-mortality draws (2 Dec 2026), a sensitivity set for the transmission simulations: draws of the
# three mechanistic dual-AI scenarios (full data, theta_D prior scale 1.5; draws_main/reversion/superiority.csv from
# make_draws.R), mixed in proportion to their posterior probabilities in ml/evidence.csv (evidence.R). Writes
# draws_bma.csv (draw, k, m_pyr, m_dual), 1000 draws.
source(file.path(Sys.getenv("HUT_DIR", "analysis/hut_model"), "paths.R"))
source(file.path(HUT, "joint_v4/common.R"))
files <- c(free = "draws_main.csv", `reversion-only` = "draws_reversion.csv", `superiority-only` = "draws_superiority.csv")
w <- read_csv(file.path(V4, "ml", "evidence.csv"), show_col_types = FALSE) %>%
  filter(data == "With PBO arms", theta_scale == 1.5, dual %in% names(files))
n <- setNames(round(1000 * w$prob[match(names(files), w$dual)]), names(files))
n[1] <- 1000 - sum(n[-1])
set.seed(1)
draws <- imap_dfr(files, function(file, dual) {
  d <- read_csv(file.path(V4, file), show_col_types = FALSE)
  keep <- sort(sample(unique(d$draw), n[[dual]]))
  filter(d, draw %in% keep) %>% mutate(scenario = dual, draw = match(draw, keep))
}) %>% mutate(draw = as.integer(factor(paste(scenario, draw), levels = unique(paste(scenario, draw))))) %>%
  select(draw, k, m_pyr, m_dual)
write_csv(draws, file.path(V4, "draws_bma.csv"))
print(n)
