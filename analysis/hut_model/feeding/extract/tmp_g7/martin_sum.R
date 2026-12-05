source(file.path(Sys.getenv("HUT_DIR", "analysis/hut_model"), "paths.R"))
d <- haven::read_dta(file.path(HUT_OUT, "va/lit/supp/martin2024a/pgph.0002586.s002.dta"))
d <- as.data.frame(lapply(d, function(x) {attributes(x) <- NULL; x}))
d$round <- ifelse(d$huttrialno %in% 1:4, "12m", ifelse(d$huttrialno %in% c(5,6,7,9), "24m", "36m"))
d$arm <- paste(d$nettype, d$netage, sep="_")
out <- list()
for (sp in c("ga","fu")) {
  f <- function(v) d[[sub("^X", sp, v)]]
  tmp <- data.frame(round=d$round, arm=d$arm, sp=sp,
    nights=1, n=f("Xftot"), exit=f("Xfexit"), room=f("Xfroom"), net=f("Xfnet"),
    fed=f("Xfefed"), unfed=f("Xfuf"), fedalive=f("Xfedalive"),
    d0=f("Xdead0"), d24=f("Xdead24"), d48=f("Xdead48"), d72=f("Xdead72"),
    fd0=f("Xfeddead0"), fa0=f("Xfedalive0"), ud0=f("Xufdead0"), ua0=f("Xufalive0"),
    fd24=f("Xfeddead24"), fa24=f("Xfedalive24"), ud24=f("Xufdead24"), ua24=f("Xufalive24"),
    fd72=f("Xfeddead72"), fa72=f("Xfedalive72"), ud72=f("Xufdead72"), ua72=f("Xufalive72"))
  out[[sp]] <- tmp
}
x <- do.call(rbind, out)
a <- aggregate(. ~ round + arm + sp, data=x, FUN=sum, na.action=na.pass)
a <- a[order(a$sp, a$round, a$arm),]
print(a, row.names=FALSE)
write.csv(a, "martin_arm_sums.csv", row.names=FALSE)
