# Stage 2 (#75): Stan data for joint_nb.stan on data_v6, main hut model (ell_dual = 0, phi_region = 1, linear k).
# Starts from joint_v5's stan_data_v5 (same trials, sites, populations, latent pairs and arms, so k columns match the
# baseline fit), then adds nearby_v2's bioassay structure: 5 regions by site country (Churcher compilation sites:
# r_s = 0, the mean of the regions), Ethiopia a_s = b_s = 0, Churcher sites b_s = 0, and the nearby IR cube bioassays
# at 25 km +-3 y (nearby_v2/common.R: nearby_for). Writes runpod/data/<fit>.rds for
#   nb0 (no nearby), nb25w3 (nearby), and the same with e (use_e = 1): nb0e, nb25w3e; and nb25w3_form3 (nb25w3 with the
#   log-hazard k form, pyr_form 3, as stage 2's job h3), which share_v1/export_data.R and export_cond.R start from.
# Data: HUT_DATA (paths.R; default joint_v4/data_v6).
source(file.path(Sys.getenv("HUT_DIR", "analysis/hut_model"), "paths.R"))
source(file.path(HUT, "joint_v5/common.R"))
S2 <- file.path(HUT_OUT, "nearby_v2/stage2")   # writes runpod/data (Stan data)
nbv2 <- new.env()
sys.source(file.path(HUT, "nearby_v2/common.R"), envir = nbv2)
opts <- modifyList(default_opts_v5, list(ell_dual = 0, phi_region = 1))
DATA <- HUT_DATA   # used by stan_data_v5 (joint_v4/common.R's DATA)
d <- stan_data_v5(opts)
trials <- read_csv(file.path(DATA, "trials.csv"), show_col_types = FALSE)
sites <- unique(trials$site)                     # stan_data's site order
country <- sub(".*_", "", sites)
region <- unname(nbv2$region_of_country[country])
region[str_detect(sites, "^churcher_")] <- NA
stopifnot(!any(is.na(region) & !str_detect(sites, "^churcher_")))
d$R <- length(nbv2$regions)
d$r_s <- coalesce(match(region, nbv2$regions), 0L)
d$free_a <- as.integer(region != "Ethiopia" | is.na(region))
d$free_b <- as.integer(!is.na(region) & region != "Ethiopia")
d$ref_i <- match("deltamethrin", pyrethroids)    # joint_v4's pyrethroid order
pairs_b <- sort(unique(d$lat_b))
d$e_l <- coalesce(match(seq_len(d$L), pairs_b), 0L); d$NE <- length(pairs_b)
# nearby, 25 km +-3 y; rho per insecticide as the own bioassays
sites_nb <- nbv2$sites_tbl()
stopifnot(all(sites_nb$site %in% sites))
nb <- nbv2$nearby_for(25, 3, sites_nb)
bio <- read_csv(file.path(DATA, "bioassays.csv"), show_col_types = FALSE)
rho_tbl <- bio %>% distinct(insecticide, rho)
stopifnot(!any(duplicated(rho_tbl$insecticide)), all(nb$insecticide %in% rho_tbl$insecticide))
groups <- unique(nb$site_group)
W <- t(sapply(groups, function(g) { s <- str_split(g, ";")[[1]]; w <- numeric(length(sites)); w[match(s, sites)] <- 1 / length(s); w }))
locs <- unique(nb$cell)
near <- list(NN = nrow(nb), NLOC = length(locs), NG = length(groups), W_g = matrix(W, nrow = length(groups)),
             grp_n = match(nb$site_group, groups), loc_n = match(nb$cell, locs),
             pyr_n = match(nb$insecticide, pyrethroids), t_n = (nb$year - 2015) / 10,
             N_n = as.integer(nb$N), X_n = as.integer(nb$N - nb$D),
             rho_n = rho_tbl$rho[match(nb$insecticide, rho_tbl$insecticide)])
none <- list(NN = 0L, NLOC = 0L, NG = 0L, W_g = matrix(0, 0, length(sites)), grp_n = integer(0), loc_n = integer(0),
             pyr_n = integer(0), t_n = numeric(0), N_n = integer(0), X_n = integer(0), rho_n = numeric(0))
dir.create(file.path(S2, "runpod", "data"), showWarnings = FALSE, recursive = TRUE)
for (fit in c("nb0", "nb25w3", "nb0e", "nb25w3e")) {
  x <- modifyList(d, if (grepl("25", fit)) near else none)
  x$use_e <- as.integer(grepl("e$", fit))
  saveRDS(x, file.path(S2, "runpod", "data", paste0(fit, ".rds")))
  if (fit == "nb25w3") saveRDS(modifyList(x, list(pyr_form = 3L)), file.path(S2, "runpod", "data", "nb25w3_form3.rds"))
}
cat("sites", length(sites), "regions", table(d$r_s), "| L", d$L, "NE", d$NE, "| nearby", near$NN, "cells", near$NLOC,
    "groups", near$NG, "\n")
