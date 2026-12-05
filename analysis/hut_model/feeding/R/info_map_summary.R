# Structural analysis, step 1 (#75): summary of info_map.R. At each draw, the expected information of each outcome
# (summed over its groups of arms) about each shared parameter (net, chemistry, resistance, exposure) after that
# outcome's own parameters are left free (Schur complement I_SS - I_SO I_OO^-1 I_OS, S the parameter, O the outcome's
# own parameters; the other shared parameters held fixed), averaged over draws and shown as a conditional SD
# 1 / sqrt(information) on the unconstrained scale (log or logit). Feeding with zeta fixed and with zeta among its own
# parameters. Then, within feeding (own parameters free), the correlation of log zeta with each shared parameter.
#   Rscript analysis/hut_model/feeding/R/info_map_summary.R <fit> [<fit> ...]
suppressMessages(library(tidyverse))
source(file.path(Sys.getenv("HUT_DIR", "analysis/hut_model"), "paths.R"))
fits <- commandArgs(TRUE)
own <- list(Mortality = c("log_psi_kill_E", "alpha", paste0("beta_f", 1:4), paste0("gamma_f", 1:3), "mu_f", "logit_rho_h"),
            Feeding = c("log_psi_feed_WC", "log_psi_feed_E", "alpha_f_WA", "alpha_f_EA", "log_lam_fed", "log_lam_fed_c",
                        "logit_rho_fed_WA", "logit_rho_fed_EA"),
            Entering = c("log_psi_enter_WC", "log_psi_enter_E", "mu_c0", "log_lam_det", "log_lam_det_c", "log_phi_det"))
shared <- c("log_g1", "log_depth", "log_ell_B", "logit_phi_WC", "logit_phi_E", "log_T_pyr", "log_T_PBO", "log_T_chl",
            "log_eta_chl", "mu_x", "log_sd_x_site", "log_sd_x_trial", "log_sd_nu", "log_sd_xi")
schur <- function(I, s, o) I[s, s, drop = FALSE] - I[s, o, drop = FALSE] %*% solve(I[o, o] + diag(1e-9, length(o)), I[o, s, drop = FALSE])
csd <- function(x) ifelse(x > 1e-6, sprintf("%.2f", 1 / sqrt(x)), "none")
for (fit in fits) {
  r <- readRDS(file.path(FEED_OUT, "results", paste0("info_map_", fit, ".rds")))
  per_draw <- map(r$info, function(I) {
    oc <- str_remove(word(dimnames(I)[[3]], 1), ",")
    Io <- map(c(Mortality = "Mortality", Feeding = "Feeding", Entering = "Entering"), ~ apply(I[, , oc == .x, drop = FALSE], 1:2, sum))
    v <- sapply(shared, function(s) c(Mortality = schur(Io$Mortality, s, own$Mortality), `Feeding, zeta fixed` = schur(Io$Feeding, s, own$Feeding),
                                      `Feeding, zeta free` = schur(Io$Feeding, s, c(own$Feeding, "log_zeta")), Entering = schur(Io$Entering, s, own$Entering)))
    Iz <- schur(Io$Feeding, c(shared, "log_zeta"), own$Feeding)
    list(v = v, cz = Iz[shared, "log_zeta"] / sqrt(pmax(diag(Iz)[shared], 1e-12) * Iz["log_zeta", "log_zeta"]))
  })
  v <- Reduce(`+`, map(per_draw, "v")) / length(per_draw)
  tab <- as_tibble(t(apply(v, 2, csd)), rownames = "parameter") %>%
    mutate(`mortality share` = sprintf("%.0f%%", 100 * v[1, ] / colSums(v[c(1, 2, 4), ])))
  cat("\n==", fit, "(", length(r$info), "draws ): conditional SD of each shared parameter from each outcome alone, own parameters free (log/logit scale)\n")
  print(as.data.frame(tab), right = FALSE)
  cat("\nFeeding information, own parameters free: correlation of log zeta with each shared parameter (mean over draws)\n")
  print(round(Reduce(`+`, map(per_draw, "cz")) / length(per_draw), 2))
}
