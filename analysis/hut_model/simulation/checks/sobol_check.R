Sys.setenv(HUT_OUT = file.path(Sys.getenv("S"), "hutout"))
source("analysis/hut_model/simulation/settings.R")
# t-value of each 2-D projection of the first 2^m points: the least t such that every box 2^-a x 2^-b, a + b = m - t,
# holds 2^t points
tval <- function(x, y, m) {
  for (t in 0:m) {
    ok <- all(sapply(0:(m - t), function(a) { b <- m - t - a
      all(table(factor(floor(x * 2^a) * 2^b + floor(y * 2^b), levels = 0:(2^(m - t) - 1))) == 2^t) }))
    if (ok) return(t)
  }
}
u <- sobol_4d_owen(64, seed = 5001)
for (m in c(4, 5, 6)) { n <- 2^m; cat("first", n, "points: t of pairs",
  sapply(combn(4, 2, simplify = FALSE), function(p) paste0(p[1], p[2], ":", tval(u[1:n, p[1]], u[1:n, p[2]], m))), "\n") }
# 1-D stratification of the first 64 per dimension
cat("1-D strata of 64 all filled:", apply(u, 2, function(x) all(table(floor(x * 64)) == 1)), "\n")
# the first three dimensions against the old design's nets (3-D sequence with the same seeds)
old <- read.csv("~/ir_cube_checks/hut_model_final/sim/design.csv")
o <- old[old$burn_in == "s3_b07" & old$branch > 0, ]
v <- sobol_4d_owen(64, seed = 5000 + 100 * 3 + 7)[1:24, ]
cat("max diff s, q vs old design:", max(abs(s_max * v[, 1] - o$s_n0)), max(abs(q_max * v[, 2] - o$q_kill)), "\n")
