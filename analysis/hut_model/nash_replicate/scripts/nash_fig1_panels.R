# Runs Nash et al.'s own stacked-outcome code (Mosq-Net-Efficacy "R code/Fig 1 LGH v2.R", from "## Critical is to keep"
# to the end of rand_draws(), with their parameter draws) unmodified except: setwd to this clone; the file name case
# log_logistic_fit.rds -> .RDS (Linux); the PBO benefit fit, distributed only as extracted samples
# (..._LancetGH2024_extracted_samples.RDS), read directly instead of rstan::extract() of the full fit; set.seed(1) (the
# script sets none: data_picker and the beta-binomial refits are random); output to PNG. The script draws
# rand_draws(prod = 2) (pyrethroid-pyrrole) as panel B beside a hut-mortality panel A; here rand_draws() is called for
# prod = 0, 1, 2 (pyrethroid-only, pyrethroid-PBO, pyrethroid-pyrrole), each followed by the script's four text labels at
# the script's coordinates.
#   Rscript nash_fig1_panels.R   writes share_v1/figures/nash_original_fig1_panels.png
source(file.path(Sys.getenv("HUT_DIR", "analysis/hut_model"), "paths.R"))
repo <- file.path(HUT_CHECKS, "nash_replicate/Mosq-Net-Efficacy")
src <- readLines(file.path(repo, "R code/Fig 1 LGH v2.R"))
a <- grep("^## Critical is to keep", src); b <- grep("^rand_draws\\(prod = 2,", src) - 1
code <- src[a:b]
rep1 <- function(pat, new) { j <- grep(pat, code, fixed = TRUE); stopifnot(length(j) == 1); code[j] <<- new }
rep1('setwd("C:/Users/esherrar/Documents/Rprojects/Mosq-Net-Efficacy")', sprintf('setwd("%s")', repo))
rep1('ll_1 = readRDS("stan model outputs/log_logistic_fit.rds")', 'll_1 = readRDS("stan model outputs/log_logistic_fit.RDS")')
rep1('benefitpbo <- readRDS("stan model outputs/ento_pbo_beta_binomial_benefit_inv_link_LancetGH2024.RDS")', '')
rep1('pbo_bene <- rstan::extract(benefitpbo, permuted = TRUE)',
     'pbo_bene <- readRDS("stan model outputs/ento_pbo_beta_binomial_benefit_inv_link_LancetGH2024_extracted_samples.RDS")')
set.seed(1)
eval(parse(text = code))
png(file.path(SV_OUT, "figures/nash_original_fig1_panels.png"),
    width = 15, height = 5.4, units = "in", res = 200)
par(mfrow = c(1, 3)); par(mar = c(5, 6, 3, 3))
for (p in list(list(0, "Pyrethroid-only nets"), list(1, "Pyrethroid-PBO nets"), list(2, "Pyrethroid-pyrrole nets"))) {
  rand_draws(prod = p[[1]], type_of_net = p[[2]])
  text(35,85,"Killed",col="darkblue")
  text(35,35,"Deterred",col="darkgreen")
  text(85,8,"Repelled",col="darkorange")
  text(95,2,"Fed",col="darkred")
}
dev.off()
# check of the axis direction: their panel puts bioassay survival s (row j, test$bioassay_surv) at x = 100 - 100 s
t0 <- resistance_ITN_default_params_2_f(product = 0, data_picker_rand = 45)
print(t0[c(1, 51, 101), c("bioassay_surv", "mort_hut", "det_hut", "suc_hut")])
# their plotted boundaries, recorded from their own polygon() calls (rand_draws() is deterministic given the draws
# above): polygons 2-4 have upper edges 100 - Killed, Fed + Repelled, Fed, against x = rev(my.x100) = survival 0-100
rec <- list(); polygon <- function(x, y, ...) rec[[length(rec) + 1]] <<- list(x = x, y = y)
nash <- do.call(rbind, lapply(list(list(0, "Pyrethroid-only"), list(1, "PBO"), list(2, "Pyrethroid-pyrrole")), function(p) {
  rec <<- list(); pdf(NULL); rand_draws(prod = p[[1]], type_of_net = p[[2]]); dev.off()
  up <- function(r) tail(r$y, 101); s <- tail(rec[[2]]$x, 101)
  data.frame(net = p[[2]], survival = s / 100, Fed = up(rec[[4]]) / 100, Repelled = (up(rec[[3]]) - up(rec[[4]])) / 100,
             Deterred = (up(rec[[2]]) - up(rec[[3]])) / 100, Killed = (100 - up(rec[[2]])) / 100)
}))
rm(polygon)
write.csv(nash, file.path(HUT_CHECKS, "nash_replicate/nash_fig1_stack_medians.csv"), row.names = FALSE)
print(nash[nash$survival %in% c(0, 0.5, 1), ])
