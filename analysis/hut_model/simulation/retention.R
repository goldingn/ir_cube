# The simulations' net retention (settings.R): the share of campaign nets still held at net age t, from the PMI
# durability-monitoring cohorts (data/raw/durability: one row per cohort net, its status at rounds 0-3, 13 countries;
# not in git). A net fails when it is no longer in the household for any reason (given away, discarded or used
# otherwise, used by family elsewhere, lost; households that moved or refused are censored), and its failure time is
# interval-censored between the last round it was present and the round it was found gone (months since
# distribution, the round's median where missing). Fitted by maximum likelihood, all countries pooled: the compact
# sigmoid of Bhatt et al. 2015 (malariasimulation's logistic retention),
#   S(t) = exp(k - k / (1 - (t / tau)^2)) for t < tau, 0 after, median tau sqrt(log 2 / (k + log 2)).
# The simulations take its median, rounded to 2.5 years, with k 20; printed: the fit, and the shares held at 1, 2 and
# 3 years under it and under the simulations' curve.
#   Rscript analysis/hut_model/simulation/retention.R   (from the repository root)
source(file.path(Sys.getenv("HUT_DIR", "analysis/hut_model"), "simulation/settings.R"))
library(data.table)
root <- "data/raw/durability"
files <- c(
  BurkinaFaso = "Burkina Faso DM csv datasets/Burkina Faso_cnet_master_m36_anonym.csv",
  Burundi = "Burundi DM csv datasets/Burundi_cnet_master_m36_anonym.csv",
  DRC = "DRC DM csv Datasets/DRC_36m_csv/drc_cnet_master_m36.csv",
  Ghana = "Ghana DM csv datasets/Ghana_cnet_master_m36_anonym.csv",
  Kenya = "Kenya DM csv datasets/Kenya_cnet_master_m36_anonym.csv",
  Liberia = "Liberia DM csv datasets/Liberia_cnet_master_m36_anonym.csv",
  Madagascar = "Madagascar DM csv datasets/Madagascar_cnet_master_m36_anonym.csv",
  Mozambique = "Mozambique DM csv Datasets/Mozambique DM csv Datasets/Moz 36m csv/moz_cnet_master_m36.csv",
  Niger = "Niger DM csv datasets/Niger_cnet_master_m36_anonym.csv",
  Nigeria = "Nigeria DM csv Datasets/Nigeria DM csv Datasets/Nigeria 36m csv/nga_cnet_master_m36.csv",
  Rwanda = "Rwanda DM csv datasets/Rwanda_cnet_master_m36_anonym.csv",
  SierraLeone = "Sierra Leone DM csv datasets/Sierra Leone_cnet_master_m36_anonym.csv",
  Zanzibar = "Zanzibar DM csv datasets/Zanzibar_cnet_master_m36_anonym.csv")

# some rows carry an unquoted date "Month D, YYYY" whose comma splits the field; rejoin it before parsing
read_dm <- function(path) {
  x <- readLines(path, warn = FALSE, encoding = "latin1")
  x <- gsub(",([A-Z][a-z]+ [0-9]{1,2}), ([0-9]{4})(?=,|$)", ",\\1 \\2", x, perl = TRUE, useBytes = TRUE)
  d <- fread(text = x, sep = ",", header = TRUE, fill = FALSE, na.strings = c("", "NA", "."))
  stopifnot(ncol(d) == length(strsplit(x[1], ",")[[1]]))
  as.data.frame(d)
}
lab2code <- c("net present" = 0, "given away to others" = 1, "discarded or used otherwise" = 2,
              "used by family elsewhere" = 3, "hh moved away or refused" = 4, "net lost unknown reason" = 5,
              "unknown" = 9)
to_code <- function(x) if (is.numeric(x)) x else unname(lab2code[trimws(x)])
fail_codes <- c(1, 2, 3, 5)

# per net: (l, r] in years; r = Inf for right-censored
net_intervals <- function(d) {
  R <- 0:3; R <- R[paste0("attr", R) %in% names(d)]
  A <- sapply(R, function(r) to_code(d[[paste0("attr", r)]]))
  Tm <- sapply(R, function(r) d[[paste0("tdistr", r)]])
  med <- apply(Tm, 2, median, na.rm = TRUE)
  for (j in seq_along(R)) Tm[is.na(Tm[, j]), j] <- med[j]
  out <- t(sapply(seq_len(nrow(d)), function(i) {
    a <- A[i, ]; pres <- which(a == 0)
    L <- if (length(pres)) max(pres) else 0
    l <- if (L > 0) Tm[i, L] else 0
    after <- if (L < length(R)) (L + 1):length(R) else integer(0)
    lost <- after[!is.na(a[after]) & a[after] %in% c(1, 2, 3, 5)]
    if (length(lost)) {
      j <- lost[1]
      if (a[j] %in% fail_codes) return(c(l, Tm[i, j], a[j]))
      return(c(l, Inf, a[j]))
    }
    c(l, Inf, if (L > 0) 0 else NA)
  }))
  data.frame(l = out[, 1] / 12, r = out[, 2] / 12, code = out[, 3])
}

S_sc <- function(t, lk, lt) { k <- exp(lk); tau <- exp(lt); u <- pmin(t / tau, 1)
  ifelse(u >= 1, 0, exp(k - k / (1 - u^2))) }
nll <- function(p, x) {
  Sl <- S_sc(x$l, p[1], p[2]); Sr <- ifelse(is.finite(x$r), S_sc(x$r, p[1], p[2]), 0)
  pr <- ifelse(is.finite(x$r), Sl - Sr, Sl)
  -sum(log(pmax(pr, 1e-300)))
}
fit <- function(x) {
  best <- NULL
  for (s in list(c(log(2), log(5)), c(log(10), log(8)), c(log(0.5), log(3)))) {
    o <- try(optim(s, nll, x = x, method = "Nelder-Mead", control = list(maxit = 2000)), silent = TRUE)
    if (!inherits(o, "try-error") && (is.null(best) || o$value < best$value)) best <- o
  }
  best$par
}
median_sc <- function(p) exp(p[2]) * sqrt(log(2) / (exp(p[1]) + log(2)))

nets <- do.call(rbind, lapply(names(files), function(country) {
  x <- net_intervals(read_dm(file.path(root, files[[country]])))
  x[!is.na(x$code) | x$l > 0, ]
}))
p <- fit(nets)
h <- net_retention_half_life_days / year
lk20 <- log(net_retention_k)
lt20 <- log(h / sqrt(log(2) / (net_retention_k + log(2))))
cat(sprintf("%d nets, %d failed; pooled fit: k %.3g, tau %.3g years, median %.3f years\n", nrow(nets),
            sum(is.finite(nets$r)), exp(p[1]), exp(p[2]), median_sc(p)))
cat("Shares held at 1, 2, 3 years: fit", sprintf("%.3f", S_sc(1:3, p[1], p[2])),
    sprintf("; simulations (half-life %.2f years, k %g)", h, net_retention_k), sprintf("%.3f", S_sc(1:3, lk20, lt20)),
    "\n")
