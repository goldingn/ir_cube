source(file.path(Sys.getenv("HUT_DIR", "analysis/hut_model"), "paths.R"))
source_files <- new.env(); sys.source(file.path(HUT, "net_age/files.R"), source_files); files <- source_files$files; root <- source_files$root
for (k in names(files)) {
  d <- read.csv(file.path(root, files[k]))
  cat("\n=====", k, "\n")
  for (r in 0:3) {
    a <- paste0("attr", r); n <- paste0("netstat", r); s <- paste0("still", r); h <- paste0("hhstat", r); sv <- paste0("surv", r)
    if (!all(c(a,n) %in% names(d))) next
    cat("round", r, " attr x netstat\n"); print(table(d[[a]], d[[n]], useNA="ifany"))
    if (h %in% names(d)) {cat("attr x hhstat\n"); print(table(d[[a]], d[[h]], useNA="ifany"))}
    cat("attr x surv\n"); print(table(d[[a]], d[[sv]], useNA="ifany"))
  }
}
