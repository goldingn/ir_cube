source(file.path(Sys.getenv("HUT_DIR", "analysis/hut_model"), "paths.R"))
OUT <- file.path(HUT_OUT, "net_age")   # outputs (code and the digitised half-lives: HUT/net_age)
source(file.path(HUT, "net_age/read_dm.R"))
root <- "data/raw/durability"   # the IR cube raw data (repository root; not in git)
fs <- list.files(root, recursive = TRUE)
fs <- fs[!grepl("master|Bionet|bio|lost", fs, ignore.case = TRUE)]
ctry <- sub("/.*", "", fs); ctry <- sub(" DM csv [Dd]atasets", "", ctry)
round <- ifelse(grepl("base", fs, ignore.case=TRUE), 0, ifelse(grepl("m12", fs), 1, ifelse(grepl("m24", fs), 2, ifelse(grepl("m36", fs), 3, NA))))
type <- ifelse(grepl("ncnet", fs), "ncnet", ifelse(grepl("_cnet", fs), "cnet", ifelse(grepl("_hh", fs), "hh", ifelse(grepl("_ind", fs), "ind", NA))))
m <- data.frame(country = ctry, round, type, file = fs)
m <- m[!is.na(m$type), ]
print(table(m$country, paste(m$type, m$round)))
write.csv(m, file.path(OUT, "manifest.csv"), row.names = FALSE)
for (i in which(m$type %in% c("cnet","hh"))) {
  d <- read_dm(file.path(root, m$file[i]))
  v <- intersect(c("still","attr","uselast","tdistr","hhstatus","hhstat","netage","cnetid"), names(d))
  cat(m$country[i], m$round[i], m$type[i], nrow(d), ":", paste(v, collapse=" "))
  if ("still" %in% v) cat(" | still:", paste(names(table(d$still)), table(d$still), collapse=" "))
  if ("hhstatus" %in% v) cat(" | hhstatus:", paste(names(table(d$hhstatus)), table(d$hhstatus), collapse=" "))
  cat("\n")
}
