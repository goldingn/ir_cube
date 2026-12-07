# Check of sobol_4d_owen() (settings.R), the design's hand-written scrambled Sobol sequence: the t-value of each 2-D
# projection of the first 16, 32 and 64 points of one net design (the least t such that every box 2^-a x 2^-b,
# a + b = m - t, holds 2^t of the first 2^m points; 0 is perfect stratification), and whether the first 64 points
# fill each of the 64 1-D strata of every dimension. Prints only.
#   HUT_OUT=<any folder> Rscript analysis/hut_model/simulation/checks/sobol_check.R   (from the repository root)
source(file.path(Sys.getenv("HUT_DIR", "analysis/hut_model"), "simulation/settings.R"))
t_value <- function(x, y, m) {
  for (t in 0:m) {
    filled <- all(sapply(0:(m - t), function(a) {
      b <- m - t - a
      boxes <- factor(floor(x * 2^a) * 2^b + floor(y * 2^b), levels = 0:(2^(m - t) - 1))
      all(table(boxes) == 2^t)
    }))
    if (filled) return(t)
  }
}
u <- sobol_4d_owen(64, seed = 5001)
for (m in c(4, 5, 6)) {
  n <- 2^m
  cat("first", n, "points: t of pairs", sapply(combn(4, 2, simplify = FALSE), function(p) {
    paste0(p[1], p[2], ":", t_value(u[1:n, p[1]], u[1:n, p[2]], m))
  }), "\n")
}
cat("1-D strata of 64 all filled:", apply(u, 2, function(x) all(table(floor(x * 64)) == 1)), "\n")
