# Reader for the DM csvs: some rows carry an unquoted date "Month D, YYYY" whose comma splits the field;
# rejoin it before parsing. Files in data/raw are only read.
library(data.table)
read_dm <- function(path) {
  x <- readLines(path, warn = FALSE, encoding = "latin1")
  x <- gsub(",([A-Z][a-z]+ [0-9]{1,2}), ([0-9]{4})(?=,|$)", ",\\1 \\2", x, perl = TRUE, useBytes = TRUE)
  d <- fread(text = x, sep = ",", header = TRUE, fill = FALSE, na.strings = c("", "NA", "."))
  stopifnot(ncol(d) == length(strsplit(x[1], ",")[[1]]))
  as.data.frame(d)
}
