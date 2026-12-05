# feedpw3ro (Nick, 5 Dec 2026 ~20:20 AWST): feedpw3 (final; linear deterrence) + the resistance scaling by outcome and region (reg_res 2):
# R_or(k) = exp(rho_or s(k)), s = log g(k) - log g(1), rho_kill,WC = 1, five log rho_or ~ N(0, 0.5^2); East = east_s.
# Data = feedpw3's with reg_res = 2.   Rscript build_pw3ro.R
source(file.path(Sys.getenv("HUT_DIR", "analysis/hut_model"), "paths.R"))
SV <- file.path(HUT, "share_v1")
source(file.path(HUT, "feeding/R/beh_defaults.R")); source(file.path(SV, "fit_data.R"))
d <- beh_defaults(readRDS(file.path(SV_OUT, "runpod/data/f3a_splPDENL_v7_feedpw3.rds"))); d$reg_res <- 2L
stopifnot(d$pyr_form == 5, d$phi_region == 1, d$det_pow == 0, d$fed_pow == 1, d$NH == 2)
# east_s against the countries named (Ethiopia, Tanzania, Uganda, Kenya)
tr <- read_csv(file.path(fit_data("f3a_splPDENL_v7_feedpw3")$dir, "trials.csv"), show_col_types = FALSE)
st <- tibble(s = d$site_t, site = tr$site) %>% distinct() %>% mutate(east = d$east_s[s],
  east_name = str_detect(site, "_(Tanzania|Uganda|Ethopia|Ethiopia|Kenya)$"))
print(count(st, east, east_name)); stopifnot(all(st$east == st$east_name))
saveRDS(d, file.path(SV_OUT, "runpod/data/f3a_splPDENL_v7_feedpw3ro.rds"))
