# A fit, its Stan data and the data tables it was built from. Run scripts from the repository root, or set HUT_DIR.
#   read_fit(fit)        the saved fit (HUT_OUT/fits/<fit>.rds): draws, summary, diagnostics
#   read_draws(fit)      its draws, draws in rows; scalars (and one-element vectors) as plain vectors
#   read_stan_data(fit)  its Stan data (HUT_OUT/stan_data/<fit>.rds)
#   fit_data()           the data tables the Stan data are built from (HUT_OUT/stan_data/tables): dir (arms.csv,
#                        trials.csv, bioassays.csv, nearby.csv, behaviour.csv), key and index (paths of the product key
#                        and index), hut (tibble trial, hut_design), species (tibble trial, dominant_species)
# fit is a fit name in paths.R: FIT or one of KFORM_FITS.
source(file.path(Sys.getenv("HUT_DIR", "analysis/hut_model"), "paths.R"))
suppressMessages(library(tidyverse))
read_fit <- function(fit) readRDS(file.path(HUT_OUT, "fits", paste0(fit, ".rds")))
read_draws <- function(fit) map(read_fit(fit)$draws, ~ if (length(dim(.x)) == 1 || (length(dim(.x)) == 2 && ncol(.x) == 1)) as.vector(.x) else .x)
read_stan_data <- function(fit) readRDS(file.path(HUT_OUT, "stan_data", paste0(fit, ".rds")))
fit_data <- function() {
  dir <- file.path(HUT_OUT, "stan_data", "tables")
  trials <- read_csv(file.path(dir, "trials.csv"), show_col_types = FALSE)
  list(dir = dir, key = file.path(dir, "product_key.csv"), index = file.path(dir, "product_index.csv"),
       hut = select(trials, trial, hut_design), species = select(trials, trial, dominant_species))
}
