# Posterior points of the Stan model for the density check (check_density.R): the saved Stan fits keep only some
# parameters (not z_d, z_a, z_b, the sampler's raw effects, nor lr_main of the k-form fits), so each model is rerun
# briefly in Stan with every parameter kept: 4 chains, 300 warmup + 50 draws (200 points), seed 11, the compiled
# model of the k-form job (share_v1/jobs/box_kform_fin/joint_cond.rds; its joint_cond.stan is share_v1/joint_cond.stan
# as committed, the file of every fit compared here). 4 cores, < 2 GB.
#   Rscript analysis/hut_model/greta_final/stan_points.R [fit ...]   (from the repository root)
# Writes outputs/stan_points_<fit>.rds: a list of points, each a named list of Stan's parameters (constrained).
source(file.path(Sys.getenv("HUT_DIR", "analysis/hut_model"), "paths.R"))
suppressMessages(library(rstan))
GF <- file.path(HUT_OUT, "greta_final")
dir.create(file.path(GF, "outputs"), showWarnings = FALSE)
fits <- read.csv(file.path(GF, "data", "fits.csv"))
which_fits <- if (length(commandArgs(TRUE))) commandArgs(TRUE) else fits$fit
sm <- readRDS(file.path(SV_OUT, "jobs/box_kform_fin/joint_cond.rds"))
for (fit_name in which_fits) {
  d <- readRDS(file.path(GF, "data", paste0("stan_", fit_name, ".rds")))
  fit <- sampling(sm, data = d, chains = 4, cores = 4, warmup = 300, iter = 350, seed = 11, refresh = 0)
  template <- get_inits(fit)[[1]]                       # parameters (to rho_exit, the last), with dimensions
  template <- template[seq_len(match("rho_exit", names(template)))]
  draws <- rstan::extract(fit, pars = names(template), permuted = FALSE)
  # one point per draw: each parameter with the template's dimensions
  points <- list()
  for (ch in seq_len(dim(draws)[2])) for (it in seq_len(dim(draws)[1])) {
    x <- draws[it, ch, ]
    points[[length(points) + 1]] <- lapply(setNames(names(template), names(template)), function(p) {
      t <- template[[p]]
      if (length(t) == 0) return(t)
      cols <- if (p %in% names(x)) p else grep(paste0("^", p, "\\["), names(x), value = TRUE)
      v <- unname(x[cols])
      if (is.null(dim(t))) v else array(v, dim(t))
    })
  }
  sp <- get_sampler_params(fit, inc_warmup = FALSE)
  cat(fit_name, ": ", length(points), " points, divergent ", sum(sapply(sp, function(s) sum(s[, "divergent__"]))),
      "\n", sep = "")
  saveRDS(points, file.path(GF, "outputs", paste0("stan_points_", fit_name, ".rds")))
}
