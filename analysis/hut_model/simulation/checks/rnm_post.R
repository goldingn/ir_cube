d <- readRDS("~/ir_cube_checks/hut_model_greta/fits/final.rds")$draws
a <- as.vector(d$alpha); af <- d$alpha_f; af <- if (length(dim(af)) == 1) as.vector(af) else af[, 2]
r <- 1 - exp(-exp(af)) * exp(-exp(a)) / 0.699
cat("draws", length(r), "\n"); print(round(quantile(r, c(0, 0.0005, 0.005, 0.025, 0.5, 0.975, 0.995, 0.9995, 1)), 3)); cat("mean", round(mean(r), 3), "\n")
