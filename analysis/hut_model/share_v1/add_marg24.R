# share_v1: add the marg24 fields (joint_cond.stan) to Stan data files: the grid over the unobserved 72 h deaths of each
# 24 h-only arm, k from d24 to n with spacing max(1, floor(h min(k - d24 + 1, n - k))), h = 0.05, and log trapezoid
# weights (the number of integers each point stands for). marg24 = 0 unless named in `on`.
#   Rscript add_marg24.R <out> <in> [marg24 0/1]      e.g. Rscript add_marg24.R f3a_splPM f3a_splP 1
suppressMessages(library(tidyverse))
SV <- "/home/nick/ir_cube_checks/2026-11-30_epi_impact/dual_ai/share_v1"
args <- commandArgs(TRUE); out <- args[1]; inp <- args[2]; on <- as.integer(args[3] %||% "0")
d <- readRDS(file.path(SV, "runpod/data", paste0(inp, ".rds")))
grid_k <- function(n, d24, h = 0.05) {
  k <- d24; while (tail(k, 1) < n) { j <- tail(k, 1); k <- c(k, min(n, j + max(1, floor(h * min(j - d24 + 1, n - j))))) }
  k
}
g <- map(seq_len(d$A), function(a) {
  if (!(d$has24[a] == 1 && d$has72[a] == 0)) return(NULL)
  k <- grid_k(d$n_a[a], d$n_a[a] - d$x24[a])
  w <- c(diff(k), 0) / 2 + c(0, diff(k)) / 2; w[1] <- w[1] + 0.5; w[length(k)] <- w[length(k)] + 0.5
  if (length(k) == 1) w <- 1
  stopifnot(abs(sum(w) - (d$n_a[a] - (d$n_a[a] - d$x24[a]) + 1)) < 1e-9)
  list(k = k, lw = log(w))
})
len <- map_int(g, \(x) length(x$k))
d$marg24 <- on; d$NKG <- sum(len); d$k_g <- as.integer(unlist(map(g, "k"))); d$lw_g <- unlist(map(g, "lw"))
d$g_len <- len; d$g_start <- as.integer(pmax(1, cumsum(len) - len + 1))
d$lw_g <- if (d$NKG == 0) numeric(0) else d$lw_g
saveRDS(d, file.path(SV, "runpod/data", paste0(out, ".rds")))
cat(out, ": marg24", on, "; 24 h-only arms", sum(len > 0), "; grid points", d$NKG, "\n")
