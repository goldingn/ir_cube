# Checks of Churcher et al. 2024's chain from hut outcomes to malariasimulation
# net parameters (Mosq-Net-Efficacy at 057ac81). Read-only; small.
# 1. Which rows the Part 3 deterrence and feeding fits used (by net class).
# 2. Posterior summaries of the Part 3 parameters (c, d, e; a, b) vs Table S2.
# 3. Pyrethroid-pyrrole hut rows: 24 h vs 72 h mortality, feeding, and bounds
#    on the share of 72 h deaths that had blood-fed.

suppressPackageStartupMessages(library(dplyr))
source(file.path(Sys.getenv("HUT_DIR", "analysis/hut_model"), "paths.R"))
repo <- file.path(HUT_CHECKS, "nash_replicate/Mosq-Net-Efficacy")
supp <- file.path(HUT_CHECKS, "churcher_check/papers/churcher2024_supp")

pyr_only <- c("Olyset Net", "Interceptor", "PermaNet 2.0", "PermaNet2", "MiraNet",
              "DuraNet", "Duranet", "Yahe", "MAGNet", "DawaPlus 2.0", "Yorkool",
              "Panda Net 2.0", "PandaNet 2.0", "Royal Sentry")
pbo <- c("Olyset Plus", "OlysetPlus", "PermaNet 3.0", "PermaNet3", "Veeralin",
         "DawaPlus 3.0", "DawaPlus 4.0", "Dawaplus 4.0")
pyrrole <- c("Interceptor G2", "InterceptorG2", "Phantom SC + Fendona SC", "PermaNetP191")
selectiona <- c(pyr_only, pbo, pyrrole)
net_class <- function(x) case_when(x %in% pyr_only ~ "pyrethroid-only",
                                   x %in% pbo ~ "pyrethroid-PBO",
                                   x %in% pyrrole ~ "pyrethroid-pyrrole",
                                   TRUE ~ "other")

# Part 3 filters (R code/Part 3 ..., lines 13-26, 63-80, 297-300)
part3_rows <- function(df) {
  df %>%
    filter(!is.na(N_dead_comb), Totals_known != 0, !is.na(N_total),
           Intervention != "Untreated", Hut != "Ifakara", No_washes == 0,
           Intervention %in% selectiona)
}

pub <- read.csv(file.path(repo, "data/All Hut Studies April 2022 public.csv"))
# mmc2 Data 2: first row is the header of the original sheet
d2raw <- read.csv(file.path(supp, "mmc2_Data_2_Experimental_Hut_studies.csv"),
                  skip = 1, check.names = FALSE)
names(d2raw)[is.na(names(d2raw)) | names(d2raw) == "NA" | names(d2raw) == ""] <-
  paste0("blank", seq_len(sum(is.na(names(d2raw)) | names(d2raw) %in% c("NA", ""))))
num_cols <- c("N_total", "N_fed", "N_exited", "N_24h_mort", "N_72h_mort",
              "N_dead_comb", "N_Control", "No_washes", "Totals_known")
for (v in num_cols) d2raw[[v]] <- suppressWarnings(as.numeric(d2raw[[v]]))
for (v in num_cols) pub[[v]] <- suppressWarnings(as.numeric(pub[[v]]))

cat("== 1. Rows in the Part 3 fits, by net class ==\n")
for (nm in c("public April 2022", "mmc2 Data 2")) {
  df <- if (nm == "public April 2022") pub else d2raw
  r <- part3_rows(df) %>% mutate(class = net_class(Intervention))
  det <- r  # deterrence fit: all rows passing the filter (N_Control used)
  fed <- r %>% filter(!is.na(N_fed), N_total != 0)
  cat("\n", nm, ": total rows", nrow(df), "\n")
  print(table(deterrence_fit = det$class))
  print(table(feeding_fit = fed$class))
  cat("deterrence rows with NA N_Control:", sum(is.na(det$N_Control)), "\n")
}

cat("\n== 2. Part 3 posterior summaries (saved extracts) ==\n")
q <- function(x) round(quantile(x, c(0.05, 0.5, 0.95)), 4)
det <- readRDS(file.path(repo, "stan model outputs/April_2022_ento_deterrence_AllRec_extract.rds"))
fed <- readRDS(file.path(repo, "stan model outputs/April_2022_ento_feeding_0washes_AllRec_extract.rds"))
cat("draws: deterrence", nrow(det), " feeding", nrow(fed), "\n")
for (v in c("c", "d", "e")) cat("deterrence", v, ":", q(det[[v]]), " mean", round(mean(det[[v]]), 4), "\n")
for (v in c("a", "b")) cat("feeding   ", v, ":", q(fed[[v]]), " mean", round(mean(fed[[v]]), 4), "\n")
cat("correlations: cor(c,d)", round(cor(det$c, det$d), 2), " cor(c,e)", round(cor(det$c, det$e), 2),
    " cor(d,e)", round(cor(det$d, det$e), 2), " cor(a,b)", round(cor(fed$a, fed$b), 2), "\n")

# Curves at the medians and their pointwise 5-95% spread, on hut survival s
s <- c(0, 0.1, 0.2, 0.3, 0.5, 0.7, 0.9, 1)
deter_f <- function(s, c, d, e) e * exp(d * (1 - exp(c * s)) / c)
fed_f <- function(s, a, b) 1 - exp(b * (1 - exp(a * s)) / a)
D <- sapply(s, function(si) deter_f(si, det$c, det$d, det$e))
K <- sapply(s, function(si) fed_f(si, fed$a, fed$b))
cat("\nDeterrence P(deterred | hut survival s), median-parameter curve and pointwise 5/50/95% over draws\n")
print(round(rbind(s = s,
                  at_medians = deter_f(s, median(det$c), median(det$d), median(det$e)),
                  q05 = apply(D, 2, quantile, 0.05), q50 = apply(D, 2, median),
                  q95 = apply(D, 2, quantile, 0.95)), 3))
cat("\nFeeding P(fed and alive | entered, s), median-parameter curve and pointwise 5/50/95%\n")
print(round(rbind(s = s,
                  at_medians = fed_f(s, median(fed$a), median(fed$b)),
                  q05 = apply(K, 2, quantile, 0.05), q50 = apply(K, 2, median),
                  q95 = apply(K, 2, quantile, 0.95)), 3))

cat("\n== 3. Pyrethroid-pyrrole rows (mmc2 Data 2, unwashed, all huts) ==\n")
pp <- d2raw %>%
  filter(Intervention %in% pyrrole, No_washes == 0 | is.na(No_washes)) %>%
  transmute(Orig_ID, Author = `Author`, Year = `Year`, Intervention, Hut, No_washes,
            N_total, N_fed, N_24h_mort, N_72h_mort, N_dead_comb,
            fed = N_fed / N_total, m24 = N_24h_mort / N_total,
            m72 = N_72h_mort / N_total, mcomb = N_dead_comb / N_total,
            delayed_share = (N_72h_mort - N_24h_mort) / N_72h_mort,
            fed_dead_min = pmax(0, N_fed + N_72h_mort - N_total) / N_72h_mort,
            fed_dead_max = pmin(N_fed, N_72h_mort) / N_72h_mort,
            fed_dead_indep = fed)  # share of deaths fed if death independent of feeding
print(pp %>% mutate(across(where(is.numeric) & !c(N_total, N_fed, N_24h_mort, N_72h_mort,
                                                   N_dead_comb, No_washes), ~ round(.x, 3))),
      row.names = FALSE)
cat("\nN_dead_comb equals N_72h_mort in", sum(pp$N_dead_comb == pp$N_72h_mort, na.rm = TRUE),
    "of", sum(!is.na(pp$N_72h_mort)), "pyrrole rows with 72 h counts\n")
ok <- pp %>% filter(!is.na(N_24h_mort), !is.na(N_72h_mort), !is.na(N_fed))
cat("Pooled over", nrow(ok), "rows with 24 h, 72 h and fed counts:\n")
with(ok, {
  cat("  mortality 24 h", round(sum(N_24h_mort) / sum(N_total), 3),
      " 72 h", round(sum(N_72h_mort) / sum(N_total), 3),
      " share of 72 h deaths after 24 h", round(sum(N_72h_mort - N_24h_mort) / sum(N_72h_mort), 3), "\n")
  cat("  blood-fed", round(sum(N_fed) / sum(N_total), 3),
      " share of 72 h deaths that fed: min", round(sum(pmax(0, N_fed + N_72h_mort - N_total)) / sum(N_72h_mort), 3),
      " if independent", round(sum(N_fed * N_72h_mort / N_total) / sum(N_72h_mort), 3),
      " max", round(sum(pmin(N_fed, N_72h_mort)) / sum(N_72h_mort), 3), "\n")
})

cat("\nPaired pyrethroid-only rows in the same studies (same R_ID), unwashed:\n")
rid <- unique(d2raw$R_ID[d2raw$Intervention %in% pyrrole])
po <- d2raw %>% filter(R_ID %in% rid, Intervention %in% pyr_only, No_washes == 0 | is.na(No_washes)) %>%
  filter(!is.na(N_24h_mort), !is.na(N_72h_mort), !is.na(N_fed))
with(po, cat("  rows", nrow(po), " mortality 24 h", round(sum(N_24h_mort) / sum(N_total), 3),
             " 72 h", round(sum(N_72h_mort) / sum(N_total), 3),
             " share of 72 h deaths after 24 h", round(sum(N_72h_mort - N_24h_mort) / sum(N_72h_mort), 3),
             " fed", round(sum(N_fed) / sum(N_total), 3), "\n"))
