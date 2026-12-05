source(file.path(Sys.getenv("HUT_DIR", "analysis/hut_model"), "paths.R"))
source(file.path(HUT, "review_bias/engine.R"))
source(file.path(HUT, "review_bias/decay_variant.R"))
v <- decay_variant(T_pyr = 2.64, abbott = TRUE); sc <- curves_from(v)
sc_e <- curves_from(decay_variant(T_pyr = 2.64))
sc_a <- readRDS(file.path(OUT, "sc_a.rds")); sc0 <- readRDS(file.path(OUT, "sc_base.rds"))
res <- bind_rows(summ("(e)+(f) T_pyr 2.64 + Abbott", sc), summ("(e)+(f) T_pyr 2.64 + Abbott, e* 0.855", sc, 0.855),
                 summ("(e) T_pyr 2.64, e* 0.855", sc_e, 0.855), summ("baseline, e* 0.855 (use concavity)", sc0, 0.855),
                 summ("(a), e* 0.80", sc_a, 0.80))
write_csv(res, file.path(OUT, "scenarios_4.csv")); options(width = 250); print(as.data.frame(res), digits = 3)
