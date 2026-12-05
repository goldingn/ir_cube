source(file.path(Sys.getenv("HUT_DIR", "analysis/hut_model"), "paths.R"))
source(file.path(HUT, "mint_sim/common.R"))
x <- net_params(c(0, 0.05, 0.079, 0.1, 0.147, 0.2, 0.235, 0.3, 0.4, 0.5, 0.526, 0.56, 0.6, 0.7, 0.76, 0.8, 0.9, 0.95))
x$sn0 <- 1 - x$dn0 - x$rn0
print(round(x, 3))
print(part3_medians)
