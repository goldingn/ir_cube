# share_v1 (#75): Stan data for joint_share.stan. Starts from nearby_v2 stage 2's fit-2 data (data_v6, structure +
# nearby 25 km +-3 y, ell_D = 1, East/West phi), linear k (nb25w3.rds) or log hazard (nb25w3_form3.rds), and adds the
# 24 h / 72 h split options. Writes runpod/data/<model>.rds, model = s<form>_<lin|log>:
#   s0 H / (H + kappa); s1 one share; s2 share by net type; s3 s2 + aged shift; s4a s2 + delta0 by trial;
#   s4b s3 + delta0 by trial; s2u s2 + separate treated-arm delta0_T; s2p s2 with delta0 ~ N+(0, 2). All with temper_untr = 1 (the stepping stones set every temper_* themselves).
source(file.path(Sys.getenv("HUT_DIR", "analysis/hut_model"), "paths.R"))
S2 <- file.path(HUT_OUT, "nearby_v2/stage2/runpod/data")
OUT <- file.path(HUT_OUT, "share_v1/runpod/data")
# (share_form, d0_trial, d0_split, d0_prior). Added after the first round (coordinator): s2u = s2 with a separate
# delta0_T for the treated arms' background; s2p = s2 with delta0 ~ N+(0, 2)
forms <- list(s0 = c(0, 0, 0, 0), s1 = c(1, 0, 0, 0), s2 = c(2, 0, 0, 0), s3 = c(3, 0, 0, 0), s4a = c(2, 1, 0, 0),
              s4b = c(3, 1, 0, 0), s2u = c(2, 0, 1, 0), s2p = c(2, 0, 0, 1))
for (kf in c(lin = "nb25w3", log = "nb25w3_form3")) {
  d <- readRDS(file.path(S2, paste0(kf, ".rds")))
  stopifnot(d$use_e == 0, d$NN > 0, d$pyr_form == if (kf == "nb25w3") 0 else 3)
  for (f in names(forms)) {
    x <- d; x$share_form <- forms[[f]][1]; x$d0_trial <- forms[[f]][2]; x$d0_split <- forms[[f]][3]; x$d0_prior <- forms[[f]][4]; x$temper_untr <- 1
    saveRDS(x, file.path(OUT, paste0(f, "_", if (kf == "nb25w3") "lin" else "log", ".rds")))
  }
}
print(list.files(OUT))
