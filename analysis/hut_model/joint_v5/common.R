# joint_v5: the per-chemical hazard model (2 Dec 2026; doc/supp_hut_trial_model.md on branch epi-impact). Data as
# joint_v4 (data_v5/, built by joint_v4/common.R's stan_data), with the joint_v4 scenario fields left unused.
source(file.path(Sys.getenv("HUT_DIR", "analysis/hut_model"), "paths.R"))
source(file.path(HUT, "joint_v4/common.R"))
V5 <- file.path(HUT, "joint_v5")
# options as key=value: ell_dual (0, the main model: dual-AI pyrethroid level fixed at 1; 1: estimated), drop_pbo
# (1: PBO arms left out), pyr_form (how the pyrethroid hazard depends on k: 0 linear, 1 mixture of susceptible and
# resistant mosquitoes, 2 equal resistance, k entering as -log(1 - k), 3 log hazard linear in probit(k);
# joint_v5.stan), phi_region
# (1: East African sites, in Ethiopia, Tanzania and Uganda, have their own PBO share)
default_opts_v5 <- list(ell_dual = 0, drop_pbo = 0, pyr_form = 0, phi_region = 0)
parse_opts_v5 <- function(args) {
  kv <- str_split_fixed(args, "=", 2)
  modifyList(default_opts_v5, setNames(as.list(as.numeric(kv[, 2])), kv[, 1]))
}
# data version (2 Dec): option data=6 fits joint_v4/data_v6 and adds "_d6" to the run name; without it the data are
# joint_v4/common.R's DATA (data_v5), so data_v5 fits and their names are unchanged. Scripts that read a fit and the
# data together call use_data_of_fit(name) first, which points DATA at the data the fit was made with
data_dir <- function(version) file.path(V4, paste0("data_v", version))
use_data_of_fit <- function(name) DATA <<- data_dir(if (grepl("_d6($|_)", basename(name))) 6 else 5)
run_name_v5 <- function(opts) {
  paste0("v5_ell_dual", opts$ell_dual, if (opts$pyr_form != 0) paste0("_form", opts$pyr_form),
         if (opts$phi_region == 1) "_phi_region", if (opts$drop_pbo == 1) "_drop_pbo",
         if (!is.null(opts$data) && opts$data != 5) paste0("_d", opts$data))
}
stan_data_v5 <- function(opts = default_opts_v5, temper_pyr = 1, temper_pbo = 1, temper_dual = 1) {
  if (!is.null(opts$data)) DATA <<- data_dir(opts$data)
  d <- stan_data(opts = modifyList(default_opts, list(drop_pbo = opts$drop_pbo)), temper_pyr = temper_pyr,
                 temper_pbo = temper_pbo, temper_dual = temper_dual)
  c(d[c("T", "S", "site_t", "P", "year_p", "site_p", "I", "L", "pop_l", "pyr_l", "NB", "lat_b", "N_b", "X_b",
        "rho_b", "A", "type_a", "trial_a", "lat_a", "age_a", "K", "xi_a", "n_a", "has24", "has72", "x24", "x72",
        "temper_pyr", "temper_pbo", "temper_dual")],
    list(ell_dual_free = as.integer(opts$ell_dual), pyr_form = as.integer(opts$pyr_form),
         phi_region = as.integer(opts$phi_region), east_s = east_sites()))
}
# East African sites (Ethiopia, Tanzania, Uganda), in stan_data's site order. The anonymous Churcher compilation sites
# are West and Central African except the two whose huts Churcher et al. 2024 (appendix 1, Fig S7B) plot as East
# African (rows 20 and 22: dual_w14, dual_w16; Nick, 6 Dec 2026); the region matters through the resistance scaling.
EAST_ANON <- c("churcher_dual_20", "churcher_dual_22")
east_sites <- function() {
  sites <- unique(read_csv(file.path(DATA, "trials.csv"), show_col_types = FALSE)$site)
  as.integer(str_detect(sites, "_(Tanzania|Uganda|Ethopia|Ethiopia|Kenya)$") | sites %in% EAST_ANON)
}
