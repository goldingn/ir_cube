# Stan data of the final fit (FIT) and of the five k-form comparison fits (KFORM_FITS), from the tables of
# build_tables.R and build_nearby.R. Writes <HUT_OUT>/stan_data/<fit>.rds (fields: FIELDS.md) and
# <HUT_OUT>/stan_data/tables/behaviour.csv (one row per feeding or entering observation of the final fit).
#   Rscript analysis/hut_model/data/build_stan_data.R   (from the repository root)
# The k-form fits are mortality only: PBO arms carry no likelihood (temper_pbo 0) and the feeding and entering arrays
# are empty; their k form is k_form, and the prior mean of the spline's c_1 is log 0.1.
source(file.path(Sys.getenv("HUT_DIR", "analysis/hut_model"), "paths.R"))
suppressMessages(library(tidyverse))
TAB <- file.path(HUT_OUT, "stan_data", "tables")
rd <- function(f) read_csv(file.path(TAB, f), show_col_types = FALSE)
trials <- rd("trials.csv"); arms <- rd("arms.csv"); bio <- rd("bioassays.csv"); nb <- rd("nearby.csv")
key <- rd("product_key.csv"); idx <- rd("product_index.csv")
pyrethroids <- c("permethrin", "deltamethrin", "alpha-cypermethrin", "lambda-cyhalothrin")

# ------------------------------------------------------------------------------------------------ hut trials
# populations: trials sharing a bioassay test; latent pairs: (population, pyrethroid) of every treated arm's net and
# every bioassay
sites <- unique(trials$site)
pops <- trials %>% group_by(population) %>% summarise(year = mean(year), site = first(site), .groups = "drop")
pop_of <- function(tr) trials$population[match(tr, trials$trial)]
treated <- arms$type != "untreated"
lat <- bind_rows(arms %>% filter(treated) %>% distinct(population = pop_of(trial), pyrethroid),
                 bio %>% distinct(population = pop_of(trial), pyrethroid = insecticide)) %>%
  distinct() %>% arrange(population, pyrethroid)
lat_id <- function(tr, py) match(paste(pop_of(tr), py), paste(lat$population, lat$pyrethroid))
# bioassay regions by site country (unlocated Churcher compilation sites: none, the mean of the regions); Ethiopia's
# site level and slope fixed at 0, as the Churcher sites' slope
regions <- c("West of Ghana", "East of Ghana", "Cameroon", "East Africa", "Ethiopia")
region_of_country <- c(Cotedivoire = "West of Ghana", BurkinaFaso = "West of Ghana", Benin = "East of Ghana",
                       Togo = "East of Ghana", Nigeria = "East of Ghana", Cameroon = "Cameroon",
                       Tanzania = "East Africa", Uganda = "East Africa", Kenya = "East Africa", Ethopia = "Ethiopia")
region <- unname(region_of_country[sub(".*_", "", sites)])
region[str_detect(sites, "^churcher_")] <- NA
stopifnot(!any(is.na(region) & !str_detect(sites, "^churcher_")))
# East African sites (Ethiopia, Tanzania, Uganda, Kenya), and the two anonymous Churcher compilation sites whose huts
# Churcher et al. 2024 (appendix 1, Fig S7B) plot as East African (rows 20 and 22: dual_w14, dual_w16)
east_s <- as.integer(str_detect(sites, "_(Tanzania|Uganda|Ethopia|Ethiopia|Kenya)$") |
                       sites %in% c("churcher_dual_20", "churcher_dual_22"))
d <- list(
  T = nrow(trials), S = length(sites), site_t = match(trials$site, sites),
  era_t = as.integer(trials$year < 2015),
  fun_t = as.integer(coalesce(trials$dominant_species, "unknown") == "funestus_group"),
  east_s = east_s,
  P = nrow(pops), year_p = (pops$year - 2015) / 10, site_p = match(pops$site, sites),
  I = length(pyrethroids), ref_i = match("deltamethrin", pyrethroids),
  R = length(regions), r_s = coalesce(match(region, regions), 0L),
  free_a = as.integer(region != "Ethiopia" | is.na(region)), free_b = as.integer(!is.na(region) & region != "Ethiopia"),
  L = nrow(lat), pop_l = match(lat$population, pops$population), pyr_l = match(lat$pyrethroid, pyrethroids),
  NB = nrow(bio), lat_b = lat_id(bio$trial, bio$insecticide), N_b = bio$N, X_b = bio$N - bio$D, rho_b = bio$rho)

# ------------------------------------------------------------------------------------------------ nearby bioassays
groups <- unique(nb$site_group)
W <- t(sapply(groups, function(g) { s <- str_split(g, ";")[[1]]; w <- numeric(length(sites)); w[match(s, sites)] <- 1 / length(s); w }))
locs <- unique(nb$cell)
rho_tbl <- bio %>% distinct(insecticide, rho)
stopifnot(!anyDuplicated(rho_tbl$insecticide), all(nb$insecticide %in% rho_tbl$insecticide), all(unlist(str_split(groups, ";")) %in% sites))
d <- c(d, list(
  NN = nrow(nb), NLOC = length(locs), NG = length(groups), W_g = matrix(W, nrow = length(groups)),
  grp_n = match(nb$site_group, groups), loc_n = match(nb$cell, locs), pyr_n = match(nb$insecticide, pyrethroids),
  t_n = (nb$year - 2015) / 10, N_n = as.integer(nb$N), X_n = as.integer(nb$N - nb$D),
  rho_n = rho_tbl$rho[match(nb$insecticide, rho_tbl$insecticide)]))

# ------------------------------------------------------------------------------------------------ hut arms
prod_a <- coalesce(idx$p[match(key$product[match(arms$arm_id, key$arm_id)], idx$product)], 0L)
stopifnot(all((prod_a == 0) == !treated))
d <- c(d, list(
  A = nrow(arms), type_a = match(arms$type, c("untreated", "pyrethroid", "pbo", "dual")) - 1L,
  trial_a = match(arms$trial, trials$trial), lat_a = if_else(treated, lat_id(arms$trial, arms$pyrethroid), 0L),
  age_a = arms$age_years, n_a = arms$n, has24 = as.integer(!is.na(arms$d24)), has72 = as.integer(!is.na(arms$d72)),
  x24 = as.integer(coalesce(arms$n - arms$d24, 0)), x72 = as.integer(coalesce(arms$n - arms$d72, 0)),
  NP = nrow(idx), prod_a = as.integer(prod_a)))
stopifnot(!anyNA(d$lat_a), !anyNA(d$lat_b), all(d$x24[d$has24 & d$has72] >= d$x72[d$has24 & d$has72]))

# ------------------------------------------------------------------------------------------------ k form
# spline k form: 12 cubic B-splines on clamped knots over [0, 1]; prior mean of c_1 (log pyrethroid hazard at k = 0):
# final fit -0.99 + 1.02 qnorm(0.1), the log hazard at k = 0.1 of the log-hazard (probit) k form fitted to the hut
# data (posterior means a = -0.99, b = 1.02); k-form fits log 0.1. Churcher et al. 2024's curves (k_form 3, 4): their medians of the pyrethroid-only
# log-logistic a, b and the dual-AI logistic alpha_1, alpha_2
NBS <- 12L
ch <- read_csv(file.path(HUT, "data/churcher_scenario.csv"), show_col_types = FALSE)
d <- c(d, list(NBS = NBS, knots_s = c(rep(0, 4), seq(0, 1, length.out = NBS - 2)[-c(1, NBS - 2)], rep(1, 4)),
               chf_v = unname(unlist(ch[1, c("churcher_a", "churcher_b", "alpha_1", "alpha_2")]))))

# ------------------------------------------------------------------------------------------------ feeding and entering
# feeding: arms with a blood-fed count and its denominator; entering: arms with the number collected and hut-nights,
# in experiment blocks with at least two such arms (the comparison is within block). Hut design of each feeding
# observation: West African, or East African with Ifakara (all three Ifakara-hut trials are at one site, Lupiro, so a
# separate Ifakara level would be identified by one site and confounded with its site effect)
x <- arms %>% mutate(a = row_number(), b = as.integer(factor(block)))
fe <- x %>% filter(!is.na(fed_total), !is.na(fed_denominator), fed_denominator > 0) %>%
  transmute(quantity = "feeding", a, arm_id, trial, block, b, y = as.integer(fed_total), n = as.integer(fed_denominator),
            off = NA_real_)
de <- x %>% filter(!is.na(n_collected), !is.na(hut_nights), hut_nights > 0) %>%
  group_by(block) %>% filter(n() >= 2) %>% ungroup() %>%
  transmute(quantity = "deterrence", a, arm_id, trial, block, b, y = as.integer(n_collected), n = NA_integer_,
            off = log(hut_nights))
stopifnot(all(fe$y <= fe$n))
hut_lv <- c("West African", "East African")
hut_f <- match(str_replace(trials$hut_design[match(fe$trial, trials$trial)], "^Ifakara$", "East African"), hut_lv)
stopifnot(!anyNA(hut_f))
write_csv(bind_rows(fe, de), file.path(TAB, "behaviour.csv"))
beh <- list(NBK = max(x$b), NF = nrow(fe), a_f = fe$a, blk_f = fe$b, n_f = fe$n, y_f = fe$y,
            NH = length(hut_lv), hut_f = hut_f, ND = nrow(de), a_d = de$a, blk_d = de$b, y_d = de$y, off_d = de$off)
no_beh <- list(NBK = 0L, NF = 0L, a_f = integer(0), blk_f = integer(0), n_f = integer(0), y_f = integer(0),
               NH = 0L, hut_f = integer(0), ND = 0L, a_d = integer(0), blk_d = integer(0), y_d = integer(0),
               off_d = numeric(0))

# ------------------------------------------------------------------------------------------------ the fits
# k_form: 1 spline, 2 linear, 3 Churcher et al. fixed, 4 Churcher et al. refitted, 5 Nash et al. logistic (the order
# of KFORM_FITS)
fit_data <- function(k_form, final) {
  c(d, list(k_form = k_form, c1_mean = if (final) -0.99 + 1.02 * qnorm(0.1) else log(0.1),
            temper_pbo = if (final) 1 else 0, temper = 1), if (final) beh else no_beh)
}
save <- function(x, fit) { f <- file.path(out_dir("stan_data"), paste0(fit, ".rds")); unlink(f); saveRDS(x, f) }   # a link at f is replaced, not written through
save(fit_data(1L, TRUE), FIT)
for (k in seq_along(KFORM_FITS)) save(fit_data(k, FALSE), KFORM_FITS[[k]])
cat("T", d$T, "S", d$S, "P", d$P, "L", d$L, "NB", d$NB, "NN", d$NN, "A", d$A, "| feeding", nrow(fe), "entering", nrow(de),
    "blocks", beh$NBK, "\n")
