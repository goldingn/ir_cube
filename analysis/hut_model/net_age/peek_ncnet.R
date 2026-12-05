source(file.path(Sys.getenv("HUT_DIR", "analysis/hut_model"), "paths.R"))
source(file.path(HUT, "net_age/read_dm.R"))
root <- "data/raw/durability"   # the IR cube raw data (repository root; not in git)
fs <- list.files(root, pattern = "ncnet", recursive = TRUE, full.names = TRUE)
for (f in fs) {
  d <- read_dm(f); cat("\n==", sub(root, "", f), nrow(d), "\n")
  for (v in intersect(c("netage","nagem","nagey","tdistr"), names(d))) {cat(v, ": "); print(round(summary(as.numeric(d[[v]])),1))}
  for (v in intersect(c("uselast","cnet","pcnet","ncnet","nagegr","sourcegr","seen"), names(d))) {cat(v, ": "); print(table(d[[v]], useNA="ifany"))}
}
