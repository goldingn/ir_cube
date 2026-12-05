root <- "data/raw/durability"   # the IR cube raw data (repository root; not in git)
files <- c(
  BurkinaFaso = "Burkina Faso DM csv datasets/Burkina Faso_cnet_master_m36_anonym.csv",
  Burundi = "Burundi DM csv datasets/Burundi_cnet_master_m36_anonym.csv",
  DRC = "DRC DM csv Datasets/DRC_36m_csv/drc_cnet_master_m36.csv",
  Ghana = "Ghana DM csv datasets/Ghana_cnet_master_m36_anonym.csv",
  Kenya = "Kenya DM csv datasets/Kenya_cnet_master_m36_anonym.csv",
  Liberia = "Liberia DM csv datasets/Liberia_cnet_master_m36_anonym.csv",
  Madagascar = "Madagascar DM csv datasets/Madagascar_cnet_master_m36_anonym.csv",
  Mozambique = "Mozambique DM csv Datasets/Mozambique DM csv Datasets/Moz 36m csv/moz_cnet_master_m36.csv",
  Niger = "Niger DM csv datasets/Niger_cnet_master_m36_anonym.csv",
  Nigeria = "Nigeria DM csv Datasets/Nigeria DM csv Datasets/Nigeria 36m csv/nga_cnet_master_m36.csv",
  Rwanda = "Rwanda DM csv datasets/Rwanda_cnet_master_m36_anonym.csv",
  SierraLeone = "Sierra Leone DM csv datasets/Sierra Leone_cnet_master_m36_anonym.csv",
  Zanzibar = "Zanzibar DM csv datasets/Zanzibar_cnet_master_m36_anonym.csv")
for (k in names(files)) {
  d <- read.csv(file.path(root, files[k]))
  cat("\n=====", k, nrow(d), "\n")
  for (r in 0:3) {
    v <- paste0(c("still","netstat","attr","surv","known","active","hhstat"), r)
    v <- v[v %in% names(d)]
    if (!length(v)) next
    cat("-- round", r, "\n")
    for (x in v) { cat(x, ": "); print(table(d[[x]], useNA="ifany")) }
    t <- paste0("tdistr", r); if (t %in% names(d)) {cat(t, ": "); print(summary(d[[t]]))}
  }
  for (x in intersect(c("surv","fail","survtime","timelost","tdistr_lost","s_all","s_b36"), names(d))) {cat(x, ": "); print(summary(d[[x]]))}
}
