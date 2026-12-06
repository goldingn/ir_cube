# Default-off behavioural-outcome fields for joint_cond.stan data (feed = deter = exitl = 0: the model as before)
beh_defaults <- function(d) {
  add <- list(feed = 0L, deter = 0L, exitl = 0L, beh_split = 0L, NBK = 0L,
              NF = 0L, a_f = integer(0), blk_f = integer(0), n_f = integer(0), y_f = integer(0), NH = 0L, hut_f = integer(0), fed_pow = 0L, fed_rho_hut = 0L, det_pow = 0L, reg_res = 0L, fun_t = integer(0), lr_int = 1L, phi_dev = 0L, T_half_mu = log(2), T_half_sd = c(1, 1, 1), sg_sd = 1, re_t = 0L, nn = 0L, net_a = integer(0),
              ND = 0L, a_d = integer(0), blk_d = integer(0), y_d = integer(0), off_d = numeric(0),
              NX = 0L, a_x = integer(0), blk_x = integer(0), n_x = integer(0), y_x = integer(0))
  for (v in names(add)) if (is.null(d[[v]])) d[[v]] <- add[[v]]
  d
}
