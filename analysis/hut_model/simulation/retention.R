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
# the status codes of a net at a round, from codes or their labels; a net fails (is lost) with codes fail_codes
status_codes <- c("net present" = 0, "given away to others" = 1, "discarded or used otherwise" = 2,
                  "used by family elsewhere" = 3, "hh moved away or refused" = 4, "net lost unknown reason" = 5,
                  "unknown" = 9)
to_code <- function(x) if (is.numeric(x)) x else unname(status_codes[trimws(x)])
fail_codes <- c(1, 2, 3, 5)

# per net: the interval (l, r] of its loss, in years since distribution (r = Inf if it was not seen lost), and the
# code of the loss (0 if present when last seen and not seen lost; NA if never seen present or lost)
net_intervals <- function(d) {
  rounds <- (0:3)[paste0("attr", 0:3) %in% names(d)]
  status <- sapply(rounds, function(r) to_code(d[[paste0("attr", r)]]))     # nets x rounds
  months <- sapply(rounds, function(r) d[[paste0("tdistr", r)]])            # nets x rounds, since distribution
  round_median <- apply(months, 2, median, na.rm = TRUE)
  for (j in seq_along(rounds)) months[is.na(months[, j]), j] <- round_median[j]
  one_net <- function(status, months) {
    present <- which(status == 0)
    last_present <- if (length(present)) max(present) else 0
    l <- if (last_present > 0) months[last_present] else 0
    lost <- which(seq_along(status) > last_present & !is.na(status) & status %in% fail_codes)
    if (length(lost)) return(c(l, months[lost[1]], status[lost[1]]))
    c(l, Inf, if (last_present > 0) 0 else NA)
  }
  out <- t(sapply(seq_len(nrow(d)), function(i) one_net(status[i, ], months[i, ])))
  data.frame(l = out[, 1] / 12, r = out[, 2] / 12, code = out[, 3])
}

# the retention with log shape and log end p = (log k, log l), l in years (compact_sigmoid(), settings.R); the
# negative log-likelihood of the nets' intervals; the maximum likelihood fit, the best of three starts; its median
retention_of <- function(t, p) compact_sigmoid(t, exp(p[1]), exp(p[2]))
negative_log_likelihood <- function(p, x) {
  held_l <- retention_of(x$l, p)
  held_r <- ifelse(is.finite(x$r), retention_of(x$r, p), 0)
  probability <- ifelse(is.finite(x$r), held_l - held_r, held_l)
  -sum(log(pmax(probability, 1e-300)))
}
fit_retention <- function(x) {
  best <- NULL
  for (start in list(c(log(2), log(5)), c(log(10), log(8)), c(log(0.5), log(3)))) {
    o <- try(optim(start, negative_log_likelihood, x = x, method = "Nelder-Mead", control = list(maxit = 2000)),
             silent = TRUE)
    if (!inherits(o, "try-error") && (is.null(best) || o$value < best$value)) best <- o
  }
  best$par
}
median_of <- function(p) exp(p[2]) * sqrt(log(2) / (exp(p[1]) + log(2)))

# the nets with an interval: seen present at some round, or seen lost
nets <- do.call(rbind, lapply(names(files), function(country) {
  x <- net_intervals(read_dm(file.path(root, files[[country]])))
  x[!is.na(x$code) | x$l > 0, ]
}))
p <- fit_retention(nets)
h <- net_retention_half_life_days / year
simulations <- c(log(net_retention_k), log(compact_sigmoid_end(h, net_retention_k)))
cat(sprintf("%d nets, %d failed; pooled fit: k %.3g, tau %.3g years, median %.3f years\n", nrow(nets),
            sum(is.finite(nets$r)), exp(p[1]), exp(p[2]), median_of(p)))
cat("Shares held at 1, 2, 3 years: fit", sprintf("%.3f", retention_of(1:3, p)),
    sprintf("; simulations (half-life %.2f years, k %g)", h, net_retention_k),
    sprintf("%.3f", retention_of(1:3, simulations)), "\n")
