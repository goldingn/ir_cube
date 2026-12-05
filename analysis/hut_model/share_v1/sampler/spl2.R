suppressMessages(library(rstan))
for (t in c("b0", "r2")) { a <- as.array(readRDS(sprintf("jobs/%s/fits/f3a_splPDEN_%s.rds", t, t))$fit); n <- function(p) as.numeric(a[, , p])
  anc <- if (t == "r2") n("c_anc_s[1]") else n("c_spl[4]")
  cat(t, ": r(c1, log tau)", round(cor(n("c1_s[1]"), log(n("tau_s[1]"))), 2), " r(sampled anchor coordinate, log tau)",
      round(cor(if (t == "r2") anc else n("c1_s[1]"), log(n("tau_s[1]"))), 2), " c1 q001", round(quantile(n("c1_s[1]"), .001), 2), "\n") }
