args <- commandArgs(trailingOnly = TRUE)
setwd(args[1])
idx <- readRDS("/home/nick/Dropbox/github/ir_cube_epi_impact/data/raw/mint_zenodo_8344312/index.rds")
sel <- subset(idx, currentPrevalence == "40%" & sprayInput == "0%" &
                bitingPeople == "high" & bitingIndoors == "high" &
                levelOfResistance %in% c("0%", "40%"))
unzip("prevalence.zip", files = paste0("prevalence/", sel$index, ".rds"), exdir = ".")
d <- readRDS(paste0("prevalence/", sel$index[1], ".rds"))
str(d)
print(range(d$month))
print(table(d$intervention))
for (i in seq_len(nrow(sel))) {
  d <- readRDS(paste0("prevalence/", sel$index[i], ".rds"))
  cat("\n====", sel$index[i], sel$seasonalityOfTransmission[i], "res", sel$levelOfResistance[i],
      "hist", sel$itnUsage[i], "\n")
  pick <- function(int, u) subset(d, intervention == int & abs(netUse - u) < 1e-9 & irsUse == 0)
  n <- pick("none", 0); l4 <- pick("llin", 0.4); l8 <- pick("llin", 0.8); p8 <- pick("pyrrole-pbo", 0.8)
  m <- n$month
  tab <- data.frame(month = m, none = n$value, llin40 = l4$value[match(m, l4$month)],
                    llin80 = l8$value[match(m, l8$month)], pyr80 = p8$value[match(m, p8$month)])
  # annual means by 12-month block relative to month 0
  tab$block <- floor(tab$month / 12)
  print(aggregate(cbind(none, llin40, llin80, pyr80) ~ block, data = tab, FUN = mean), digits = 3)
  print(tab[tab$month %in% c(seq(min(m), max(m), 6), -1, 0, 1, 2, 11, 12, 13, 23, 24, 25, 35, 36), ], digits = 3, row.names = FALSE)
}
