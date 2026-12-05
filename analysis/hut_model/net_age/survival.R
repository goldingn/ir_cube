# Physical survivorship of campaign cohort nets from the DM cohort master files (one row per cohort net,
# status at rounds 0-3). Interval-censored smooth-compact fit per country and pooled; cluster bootstrap.
source(file.path(Sys.getenv("HUT_DIR", "analysis/hut_model"), "paths.R"))
OUT <- file.path(HUT_OUT, "net_age")   # outputs (code and the digitised half-lives: HUT/net_age)
source(file.path(HUT, "net_age/read_dm.R")); source(file.path(HUT, "net_age/files.R"))
set.seed(1)
lab2code <- c("net present" = 0, "given away to others" = 1, "discarded or used otherwise" = 2,
              "used by family elsewhere" = 3, "hh moved away or refused" = 4, "net lost unknown reason" = 5,
              "unknown" = 9)
to_code <- function(x) if (is.numeric(x)) x else unname(lab2code[trimws(x)])

# per net: (l, r] in years; r = Inf for right-censored. fail_codes = attr codes counted as failure
net_intervals <- function(d, fail_codes) {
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
  data.frame(clus = d$clus, l = out[, 1] / 12, r = out[, 2] / 12, code = out[, 3])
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
mean_age <- function(p, upper) {
  g <- seq(0, upper, length.out = 2001); s <- S_sc(g, p[1], p[2])
  sum(g * s) / sum(s)
}
summ <- function(p) c(k = exp(p[1]), tau = exp(p[2]), median = median_sc(p),
                      S1 = S_sc(1, p[1], p[2]), S2 = S_sc(2, p[1], p[2]), S3 = S_sc(3, p[1], p[2]),
                      mean_age_0_3 = mean_age(p, 3), mean_age_all = mean_age(p, min(exp(p[2]), 30)))

boot_clus <- function(x) { cl <- unique(x$clus); s <- sample(cl, replace = TRUE)
  do.call(rbind, lapply(s, function(c) x[x$clus == c, ])) }

NB <- 200
defs <- list(weartear = 2, allcause = c(1, 2, 3, 5))
dat <- lapply(names(files), function(k) read_dm(file.path(root, files[k]))); names(dat) <- names(files)

# coding check: attr against functional-survival flag, last round
for (k in names(dat)) { d <- dat[[k]]; r <- max((0:3)[paste0("attr", 0:3) %in% names(d)])
  cat(k, "round", r, "\n"); print(table(attr = to_code(d[[paste0("attr", r)]]), surv = d[[paste0("surv", r)]], useNA = "ifany")) }

res <- list(); draws <- list(); obs <- list()
for (def in names(defs)) {
  X <- lapply(dat, net_intervals, fail_codes = defs[[def]])
  for (k in names(X)) {
    x <- X[[k]]; x <- x[!is.na(x$code) | x$l > 0, ]; X[[k]] <- x
    # descriptive: share present among present + failed, by round
    d <- dat[[k]]
    for (r in (0:3)[paste0("attr", 0:3) %in% names(d)]) {
      a <- to_code(d[[paste0("attr", r)]])
      obs[[length(obs) + 1]] <- data.frame(def, country = k, round = r,
        months = median(d[[paste0("tdistr", r)]], na.rm = TRUE),
        present = sum(a == 0, na.rm = TRUE), failed = sum(a %in% defs[[def]], na.rm = TRUE))
    }
    p <- fit(x)
    bs <- t(replicate(NB, fit(boot_clus(x))))
    draws[[paste(def, k)]] <- data.frame(def, country = k, lk = bs[, 1], lt = bs[, 2])
    sb <- apply(bs, 1, summ)
    res[[length(res) + 1]] <- data.frame(def, country = k, nets = nrow(x), failed = sum(is.finite(x$r)),
      stat = names(summ(p)), est = summ(p), lo = apply(sb, 1, quantile, 0.025), hi = apply(sb, 1, quantile, 0.975))
    cat(def, k, round(summ(p), 3), "\n")
  }
  # pooled: all nets; bootstrap countries then clusters within country
  allx <- do.call(rbind, lapply(names(X), function(k) transform(X[[k]], clus = paste(k, clus), country = k)))
  p <- fit(allx)
  bs <- t(replicate(NB, { ks <- sample(names(X), replace = TRUE)
    fit(do.call(rbind, lapply(ks, function(k) boot_clus(X[[k]])))) }))
  draws[[paste(def, "pooled")]] <- data.frame(def, country = "pooled", lk = bs[, 1], lt = bs[, 2])
  sb <- apply(bs, 1, summ)
  res[[length(res) + 1]] <- data.frame(def, country = "pooled", nets = nrow(allx), failed = sum(is.finite(allx$r)),
    stat = names(summ(p)), est = summ(p), lo = apply(sb, 1, quantile, 0.025), hi = apply(sb, 1, quantile, 0.975))
  cat(def, "pooled", round(summ(p), 3), "\n")
}
res <- do.call(rbind, res); rownames(res) <- NULL
write.csv(res, file.path(OUT, "survival_fits.csv"), row.names = FALSE)
write.csv(do.call(rbind, draws), file.path(OUT, "survival_draws.csv"), row.names = FALSE)
obs <- do.call(rbind, obs); obs$prop_present <- obs$present / (obs$present + obs$failed)
write.csv(obs, file.path(OUT, "survival_observed.csv"), row.names = FALSE)
