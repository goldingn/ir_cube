# feedsp (Nick, 6 Dec 2026 ~19:00 AWST): feedpow4nx with the resistance scaling by outcome, region and dominant species
# (reg_res 3): additive main effects (feeding, entering, East, An. funestus group) and their two-way interactions as
# random effects with a shared SD. fun_t = 1 for trials whose dominant species is the An. funestus group (trial_species);
# unknown and mixed count as An. gambiae complex (0).
#   Rscript analysis/hut_model/feeding/R/build_sp.R   (from the repository root)
suppressMessages(library(tidyverse))
source(file.path(Sys.getenv("HUT_DIR", "analysis/hut_model"), "paths.R")); source(file.path(HUT, "share_v1", "fit_data.R"))
d <- readRDS(file.path(SV_OUT, "runpod/data/f3a_splPDENL_v7_feedpow4nx.rds"))
stopifnot(d$reg_res == 2, d$K == 0, d$fed_pow == 3, d$det_pow == 2)
fd <- fit_data("f3a_splPDENL_v7_feedpow4nx")
trials <- read_csv(file.path(fd$dir, "trials.csv"), show_col_types = FALSE); stopifnot(nrow(trials) == d$T)
sp <- read_csv(fd$species, show_col_types = FALSE)
d$reg_res <- 3L
d$fun_t <- as.integer(coalesce(sp$dominant_species[match(trials$trial, sp$trial)], "unknown") == "funestus_group")
cat("An. funestus trials:", sum(d$fun_t), "of", d$T, "\n"); print(trials$trial[d$fun_t == 1])
saveRDS(d, file.path(SV_OUT, "runpod/data/f3a_splPDENL_v7_feedsp.rds"))
