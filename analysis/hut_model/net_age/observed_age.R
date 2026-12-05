# Ages of all nets present in DM households at each round (cohort nets: tdistr; non-cohort nets: netage),
# use last night (uselast), and the cycle-averaged age of nets present and of nets used.
source(file.path(Sys.getenv("HUT_DIR", "analysis/hut_model"), "paths.R"))
OUT <- file.path(HUT_OUT, "net_age")   # outputs (code and the digitised half-lives: HUT/net_age)
source(file.path(HUT, "net_age/read_dm.R"))
root <- "data/raw/durability"   # the IR cube raw data (repository root; not in git)
m <- read.csv(file.path(OUT, "manifest.csv"))
set.seed(2)
yes <- function(x) { x <- trimws(tolower(as.character(x)))
  ifelse(x %in% c("1", "yes"), 1, ifelse(x %in% c("0", "no"), 0, NA)) }
nets <- list(); hh <- list()
for (k in unique(m$country)) for (r in 0:3) {
  f <- function(t) m$file[m$country == k & m$round == r & m$type == t]
  if (!length(f("cnet"))) next
  cn <- read_dm(file.path(root, f("cnet")))
  pres <- if (r == 0) { if ("attr" %in% names(cn)) trimws(as.character(cn$attr)) %in% c("0", "net present") else rep(TRUE, nrow(cn)) } else yes(cn$still) %in% 1
  cn <- cn[pres, ]
  nets[[length(nets) + 1]] <- data.frame(country = k, round = r, clus = cn$clus, type = "cohort",
    age_m = as.numeric(cn$tdistr), used = yes(cn$uselast))
  if (length(f("ncnet"))) {
    nc <- read_dm(file.path(root, f("ncnet")))
    nets[[length(nets) + 1]] <- data.frame(country = k, round = r, clus = nc$clus, type = "noncohort",
      age_m = as.numeric(nc$netage), used = yes(nc$uselast))
  }
  h <- read_dm(file.path(root, f("hh")))
  ok <- if ("hhstatus" %in% names(h)) trimws(as.character(h$hhstatus)) %in% c("1", "interviewed") else rep(TRUE, nrow(h))
  hh[[length(hh) + 1]] <- data.frame(country = k, round = r, clus = h$clus[ok], tdistr = as.numeric(h$tdistr[ok]))
}
nets <- do.call(rbind, nets); hh <- do.call(rbind, hh)
nets$age_m[nets$age_m < 0 | nets$age_m > 240] <- NA
write.csv(nets, file.path(OUT, "observed_nets.csv"), row.names = FALSE)

by_round <- function(nets, hh) {
  out <- NULL
  for (k in unique(nets$country)) for (r in unique(nets$round[nets$country == k])) {
    n <- nets[nets$country == k & nets$round == r, ]; h <- hh[hh$country == k & hh$round == r, ]
    a <- n[!is.na(n$age_m), ]; u <- a[a$used %in% 1, ]
    out <- rbind(out, data.frame(country = k, round = r, months = median(h$tdistr, na.rm = TRUE), hh = nrow(h),
      nets = nrow(n), noncohort = sum(n$type == "noncohort"), age_missing = sum(is.na(n$age_m)),
      use_missing = sum(is.na(n$used)), nets_used = sum(n$used %in% 1),
      used_per_hh = sum(u$used) / nrow(h), present_per_hh = nrow(a) / nrow(h),
      mean_age_present = mean(a$age_m) / 12, mean_age_used = mean(u$age_m) / 12,
      share_used = mean(a$used, na.rm = TRUE),
      share_used_over3y = mean(u$age_m > 36), share_used_noncohort = mean(u$type == "noncohort")))
  }
  out
}
# cycle average over 0-36 months since campaign: each round stands for the months nearest it (Voronoi),
# weighted by the number of nets (present or used) per household at that round
cycle_avg <- function(br) {
  do.call(rbind, lapply(split(br, br$country), function(b) {
    b <- b[order(b$months), ]; t <- pmin(pmax(b$months, 0), 36)
    edges <- c(0, (head(t, -1) + tail(t, -1)) / 2, 36); w <- diff(edges)
    data.frame(country = b$country[1],
      mean_age_present = sum(w * b$present_per_hh * b$mean_age_present) / sum(w * b$present_per_hh),
      mean_age_used = sum(w * b$used_per_hh * b$mean_age_used) / sum(w * b$used_per_hh),
      share_used_over3y = sum(w * b$used_per_hh * b$share_used_over3y) / sum(w * b$used_per_hh))
  }))
}
br <- by_round(nets, hh); write.csv(br, file.path(OUT, "observed_by_round.csv"), row.names = FALSE)
ca <- cycle_avg(br)
NB <- 200
bs <- replicate(NB, {
  idx <- unlist(lapply(split(seq_len(nrow(nets)), nets$country), function(i) {
    cl <- unique(nets$clus[i]); s <- sample(cl, replace = TRUE)
    unlist(lapply(s, function(c) i[nets$clus[i] == c])) }))
  # households resampled with the same clusters
  hidx <- unlist(lapply(unique(nets$country), function(k) {
    i <- which(hh$country == k); cl <- unique(nets$clus[idx][nets$country[idx] == k]); NULL }))
  b <- cycle_avg(by_round(nets[idx, ], hh))
  as.matrix(b[, -1])
}, simplify = "array")
ci <- function(j) apply(bs[, j, ], 1, quantile, c(0.025, 0.975))
for (j in c("mean_age_present", "mean_age_used", "share_used_over3y")) {
  q <- ci(j); ca[[paste0(j, "_lo")]] <- q[1, ]; ca[[paste0(j, "_hi")]] <- q[2, ]
}
pool <- colMeans(ca[, c("mean_age_present", "mean_age_used", "share_used_over3y")])
pb <- apply(bs, c(2, 3), mean)   # equal country weight, within-country sampling only
pc <- replicate(NB, { s <- sample(nrow(ca), replace = TRUE); colMeans(ca[s, c("mean_age_present", "mean_age_used", "share_used_over3y")]) })
ca <- rbind(ca, data.frame(country = "pooled (equal country weight)", t(pool),
  mean_age_present_lo = quantile(pc[1, ], 0.025), mean_age_present_hi = quantile(pc[1, ], 0.975),
  mean_age_used_lo = quantile(pc[2, ], 0.025), mean_age_used_hi = quantile(pc[2, ], 0.975),
  share_used_over3y_lo = quantile(pc[3, ], 0.025), share_used_over3y_hi = quantile(pc[3, ], 0.975)))
write.csv(ca, file.path(OUT, "observed_cycle_avg.csv"), row.names = FALSE)
print(br, digits = 3); print(ca, digits = 3)

# observed density of age among nets used: cycle-weighted, equal country weight, 3-month bins to 10 years
brk <- seq(0, 120, by = 3)
dens <- do.call(rbind, lapply(unique(br$country), function(k) {
  b <- br[br$country == k, ]; b <- b[order(b$months), ]; t <- pmin(pmax(b$months, 0), 36)
  w <- diff(c(0, (head(t, -1) + tail(t, -1)) / 2, 36)) * b$used_per_hh; w <- w / sum(w)
  h <- Reduce(`+`, lapply(seq_len(nrow(b)), function(j) {
    a <- nets$age_m[nets$country == k & nets$round == b$round[j] & nets$used %in% 1 & !is.na(nets$age_m)]
    w[j] * tabulate(findInterval(pmin(a, 119.99), brk), nbins = length(brk) - 1) / length(a) }))
  data.frame(country = k, age_from_y = head(brk, -1) / 12, age_to_y = tail(brk, -1) / 12, share = h)
}))
pooled <- aggregate(share ~ age_from_y + age_to_y, dens, mean); pooled$country <- "pooled"
dens <- rbind(dens, pooled[, names(dens)])
write.csv(dens, file.path(OUT, "observed_age_density_used.csv"), row.names = FALSE)
