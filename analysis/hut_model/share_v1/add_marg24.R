# share_v1: one Stan data set with the marg24 grid (marg24_grid.R) and marg24 set; add_options.R does this for every
# data set and writes the model variants.
#   Rscript add_marg24.R <out> <in> [marg24 0/1]      e.g. Rscript add_marg24.R f3a_splPM f3a_splP 1
source(file.path(Sys.getenv("HUT_DIR", "analysis/hut_model"), "paths.R"))
suppressMessages(library(tidyverse))
SV <- file.path(HUT, "share_v1")
args <- commandArgs(TRUE); out <- args[1]; inp <- args[2]; on <- as.integer(args[3] %||% "0")
d <- readRDS(file.path(SV_OUT, "runpod/data", paste0(inp, ".rds")))
marg24 <- new.env(); sys.source(file.path(SV, "marg24_grid.R"), envir = marg24)
d <- marg24$add_grid(d)
len <- d$g_len
d$marg24 <- on
saveRDS(d, file.path(SV_OUT, "runpod/data", paste0(out, ".rds")))
cat(out, ": marg24", on, "; 24 h-only arms", sum(len > 0), "; grid points", d$NKG, "\n")
