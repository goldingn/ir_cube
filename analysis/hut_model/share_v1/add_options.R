# share_v1: the option fields of joint_cond.stan added to every Stan data set in SV_OUT/runpod/data (after export_cond.R),
# all switched off, and the data sets of the current model and its variants. Fields:
#   product_eff, NP, prod_a  product random effect; prod_a indexes products/product_index.csv (0: untreated)
#   pyr_eff, pyr_a           pyrethroid fixed effect; pyr_a 1 alpha-cypermethrin (reference), 2 deltamethrin,
#                            3 permethrin (0: untreated)
#   marg24, NKG, k_g, lw_g, g_start, g_len   24 h-only arms by the exact marginal of the both-counts model (add_marg24.R)
#   dm                       Dirichlet-multinomial counts
#   era_eff, era_t           early-era shifts of the trial exposure and share effects; era_t = 1 for trials before 2015
#   prod_net                 1 (with product_eff): the product effect multiplies the whole net hazard (0: the pyrethroid and
#                            PBO-restored hazards)
# Variants (from f3a_spl, the spline k form): f3a_splP (current base: ell_D free + product effect); f3a_splPY (+ pyrethroid
# effect); f3a_splPD (+ Dirichlet-multinomial); f3a_splPYD (+ both); f3a_splPM (+ exact 24 h marginal); f3a_splPE (+ era
# shifts); f3a_splPDE (+ Dirichlet-multinomial and era shifts); f3a_splPEN, f3a_splPDEN (f3a_splPE, f3a_splPDE with the
# product effect on the whole net hazard).
# Data: HUT_DATA (paths.R; default joint_v4/data_v6).
#   Rscript analysis/hut_model/share_v1/add_options.R
source(file.path(Sys.getenv("HUT_DIR", "analysis/hut_model"), "paths.R"))
suppressMessages(library(tidyverse))
SV <- file.path(HUT, "share_v1")
DATA_DIR <- file.path(SV_OUT, "runpod/data")
arms <- read_csv(file.path(HUT_DATA, "arms.csv"), show_col_types = FALSE)
trials <- read_csv(file.path(HUT_DATA, "trials.csv"), show_col_types = FALSE)
key <- read_csv(file.path(SV, "products/product_key.csv"), show_col_types = FALSE)
idx <- read_csv(file.path(SV, "products/product_index.csv"), show_col_types = FALSE)
prod_a <- coalesce(idx$p[match(key$product[match(arms$arm_id, key$arm_id)], idx$product)], 0L)
pyr_a <- coalesce(match(arms$pyrethroid, c("alpha-cypermethrin", "deltamethrin", "permethrin")), 0L)
stopifnot(all((prod_a == 0) == (arms$type == "untreated")), all((pyr_a == 0) == (arms$type == "untreated")))
marg24 <- new.env(); sys.source(file.path(SV, "marg24_grid.R"), envir = marg24)

for (f in list.files(DATA_DIR, "\\.rds$", full.names = TRUE)) {
  d <- readRDS(f)
  stopifnot(d$A == nrow(arms), all(d$n_a == arms$n))
  d[c("delta_eff", "delta_k")] <- NULL
  d$product_eff <- 0L; d$NP <- nrow(idx); d$prod_a <- as.integer(prod_a)
  d$pyr_eff <- 0L; d$pyr_a <- as.integer(pyr_a)
  d <- marg24$add_grid(d); d$marg24 <- 0L
  d$dm <- 0L
  stopifnot(d$T == nrow(trials))
  d$era_eff <- 0L; d$era_t <- as.integer(trials$year < 2015)
  d$prod_net <- 0L
  d$ell_dual_free <- d$ell_dual_free %||% 0L
  saveRDS(d, f)
}
base <- readRDS(file.path(DATA_DIR, "f3a_spl.rds"))
variants <- list(f3a_splP = list(), f3a_splPY = list(pyr_eff = 1L), f3a_splPD = list(dm = 1L),
                 f3a_splPYD = list(pyr_eff = 1L, dm = 1L), f3a_splPM = list(marg24 = 1L), f3a_splPE = list(era_eff = 1L),
                 f3a_splPDE = list(dm = 1L, era_eff = 1L), f3a_splPEN = list(era_eff = 1L, prod_net = 1L),
                 f3a_splPDEN = list(dm = 1L, era_eff = 1L, prod_net = 1L))
for (v in names(variants)) {
  saveRDS(modifyList(base, c(list(ell_dual_free = 1L, product_eff = 1L), variants[[v]])), file.path(DATA_DIR, paste0(v, ".rds")))
}
cat("option fields added to", length(list.files(DATA_DIR, "\\.rds$")), "data sets; variants:", names(variants), "\n")
