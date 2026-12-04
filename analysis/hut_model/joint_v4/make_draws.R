# Hut-mortality draws for the transmission simulations (mint_sim/curves.R), 2 Dec 2026: for posterior draws of one
# joint_v4 fit, the 72 h hut mortality of unused pyrethroid-only (m_pyr) and dual-AI (m_dual) nets at a typical trial
# (site, trial and arm effects zero), background mortality included (as in the hut data that Churcher et al.'s chain
# from hut mortality to the simulator's net parameters was fitted to), against the population's bioassay
# mortality k = 0, 0.01, ..., 1. Writes draws_<label>.csv (draw, k, m_pyr, m_dual), 1000 draws evenly thinned.
# Arguments: label=fit (a name in fits/ or a path); for the churcher scenario, add churcher.
source(file.path(Sys.getenv("HUT_DIR", "analysis/hut_model"), "paths.R"))
source(file.path(HUT, "joint_v4/common.R"))
args <- commandArgs(TRUE)
arg <- args[1]
x <- str_remove(arg, "^[^=]*=")
d <- readRDS(if (file.exists(x)) x else file.path(V4, "fits", paste0(x, ".rds")))$draws
d <- map(d, ~ if (length(dim(.x)) == 1) as.vector(.x) else .x)   # rstan 1-d arrays to vectors
label <- str_remove(arg, "=.*$")
ch <- read_csv(file.path(V4, "churcher_scenario.csv"), show_col_types = FALSE)
i <- round(seq(1, length(d$alpha), length.out = 1000))
k_grid <- seq(0, 1, by = 0.01)
bg72 <- (1 + d$delta0[i]) * exp(d$alpha[i])
gam <- if (is.null(d[["gamma"]])) rep(1, length(i)) else d$gamma[i]
draws <- map_dfr(k_grid, function(k) {
  g <- k^gam
  hp <- d$psi0[i] + d$psi1[i] * g
  hd <- if ("churcher" %in% args) ch$a_C + (ch$b_C - 1) * hp else d$theta[i, 2] + d$lambda[i, 2] * d$psi1[i] * (1 - g)
  tibble(draw = seq_along(i), k = k, m_pyr = 1 - exp(-bg72 - hp), m_dual = 1 - exp(-bg72 - hp - hd))
}) %>% arrange(draw, k)
write_csv(draws, file.path(V4, paste0("draws_", label, ".csv")))
print(draws %>% filter(k %in% c(0, 0.1, 0.5, 1)) %>% group_by(k) %>%
        summarise(across(c(m_pyr, m_dual), list(mean = mean, lo = ~ quantile(.x, 0.025), hi = ~ quantile(.x, 0.975))),
                  ratio = mean(m_dual / m_pyr)))
