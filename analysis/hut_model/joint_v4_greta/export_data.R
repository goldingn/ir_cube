# ARCHIVED SNAPSHOT (copied 5 Dec 2026 from the working folder ~/ir_cube_checks/2026-11-30_epi_impact; not rerun since).
# Paths below are the working-folder originals; to rerun, repoint them with analysis/hut_model/paths.R (HUT, HUT_OUT).
# Freeze the Stan data of the main joint_v4 fit (stan_data("free", "free", 1), default options: theta_scale_dual 1.5,
# concave 0, drop_pbo 0) as an RDS, so that the greta model reads exactly the data the Stan fit used, and a pod needs
# neither rstan nor the tables
source("/home/nick/ir_cube_checks/2026-11-30_epi_impact/dual_ai/joint_v4/common.R")
d <- stan_data("free", "free", psi0_free = 1)
stopifnot(d$psi0_free == 1, all(d$theta_free == 1), all(d$lambda_free == 1), all(d$theta_scale == 1.5),
          d$concave == 0, d$churcher == 0, d$temper_pyr == 1, d$temper_pbo == 1, d$temper_dual == 1)
saveRDS(d, "/home/nick/ir_cube_checks/2026-11-30_epi_impact/dual_ai/joint_v4_greta/data/stan_data_main.rds")
str(d[c("T", "S", "P", "I", "L", "NB", "A", "K")])
print(table(type = d$type_a, has24 = d$has24, has72 = d$has72))
print(summary(d$rho_b)); print(summary(d$n_a)); print(summary(d$N_b))
