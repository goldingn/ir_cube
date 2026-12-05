source(file.path(Sys.getenv("HUT_DIR", "analysis/hut_model"), "paths.R"))
# Build group 7 extraction (martin2024a from S1 Data + S2/S3/S4 Tables; sanou2026 from Supp Table 1)
a <- read.csv("martin_arm_sums.csv")
map <- read.csv(file.path(HUT, "feeding/data/arm_paper_map.csv"))
map <- map[map$group == 7, ]

# ---- martin2024a arm mapping: arm_id -> round, S1 Data nettype_netage, species
m <- read.table(text = "
arm_id round arm sp
A37 12m interceptorG2_0 ga
A38 12m interceptorG2_0 fu
A39 24m interceptorG2_0 ga
A40 24m interceptorG2_0 fu
A41 36m interceptorG2_0 ga
A42 36m interceptorG2_0 fu
D35 12m interceptor_0 ga
D36 12m interceptor_0 fu
D37 24m interceptor_0 ga
D38 24m interceptor_0 fu
D39 36m interceptor_0 ga
D40 36m interceptor_0 fu
Q26 12m olysetplus_0 ga
Q25 12m olysetplus_0 fu
Q28 24m olysetplus_0 ga
Q27 24m olysetplus_0 fu
Q30 36m olysetplus_0 ga
Q29 36m olysetplus_0 fu
G9 12m interceptor_12 ga
G10 12m interceptor_12 fu
G11 12m interceptorG2_12 ga
G12 12m interceptorG2_12 fu
G13 24m interceptor_24 ga
G14 24m interceptor_24 fu
G15 24m interceptorG2_24 ga
G16 24m interceptorG2_24 fu
G17 36m interceptor_36 ga
G18 36m interceptor_36 fu
G19 36m interceptorG2_36 ga
G20 36m interceptorG2_36 fu
G32 12m olysetplus_12 ga
G33 12m olysetplus_12 fu
G34 24m olysetplus_24 ga
G35 24m olysetplus_24 fu
G36 36m olysetplus_36 ga
G37 36m olysetplus_36 fu
U65 12m untreated_0 ga
U66 24m untreated_0 ga
U67 36m untreated_0 ga
U68 12m untreated_0 fu
U69 24m untreated_0 fu
U70 36m untreated_0 fu
", header = TRUE, stringsAsFactors = FALSE)
m <- merge(m, a, by = c("round", "arm", "sp"))

# Printed S2 (gambiae) / S3 (funestus) rows for field arms: N, d24, d72, BF n, BF %
# and S4 rows: total caught, % deterrence, % exit (95% CI)
pr <- read.table(text = "
arm sp s_N s_d24 s_d72 s_bf s_bfpct s4_n s4_det s4_exit s4_exitci
interceptor_12 ga 128 16 28 17 13 128 27 82 74-90
interceptorG2_12 ga 155 54 65 29 19 155 12 72 63-82
olysetplus_12 ga 155 35 47 14 9 153 13 79 72-86
interceptor_24 ga 120 11 23 28 23 120 -54 74 65-84
interceptorG2_24 ga 121 22 28 34 28 121 -55 65 55-75
olysetplus_24 ga 97 19 23 20 21 97 -24 75 66-85
interceptor_36 ga 44 5 7 11 25 44 46 73 57-88
interceptorG2_36 ga 55 5 7 7 13 55 32 62 50-74
olysetplus_36 ga 67 7 15 11 16 67 17 85 77-93
interceptor_12 fu 53 7 10 11 21 53 2 89 80-98
interceptorG2_12 fu 38 14 19 4 11 38 30 74 58-89
olysetplus_12 fu 97 15 20 18 19 97 -80 82 73-92
interceptor_24 fu 50 7 11 10 20 50 38 80 69-91
interceptorG2_24 fu 59 10 15 15 25 59 27 73 55-91
olysetplus_24 fu 111 11 26 29 26 111 -37 84 76-91
interceptor_36 fu 47 1 6 6 13 47 10 57 38-77
interceptorG2_36 fu 40 5 11 7 18 40 23 65 44-86
olysetplus_36 fu 56 2 7 11 19 57 -10 79 65-92
", header = TRUE, stringsAsFactors = FALSE)
# S2/S3/S4 '0 month' rows pool the new (t0) nets over the three rounds
p0 <- read.table(text = "
arm sp s_N s_d24 s_d72 s_bf s_bfpct s4_n s4_det s4_exit
interceptor_0 ga 73 5 8 14 19 75 -19 81
interceptorG2_0 ga 66 28 36 16 24 66 -5 67
olysetplus_0 ga 59 26 32 7 12 59 6 71
interceptor_0 fu 38 2 7 9 24 38 7 76
interceptorG2_0 fu 36 19 20 6 17 36 12 61
olysetplus_0 fu 53 14 19 8 15 53 -29 74
", header = TRUE, stringsAsFactors = FALSE)
pool <- aggregate(cbind(n, d24, d72, fed, exit) ~ arm + sp, a[a$arm %in% p0$arm, ], sum)
p0 <- merge(p0, pool, by = c("arm", "sp"))
# S4 untreated rows by time point (subsets of each round; split not reproducible from S1 Data)
s4u <- read.table(text = "
round sp s4u_n s4u_exit s4u_n0 s4u_exit0
12m ga 176 65 63 68
24m ga 78 68 63 68
36m ga 81 57 63 68
12m fu 54 54 41 68
24m fu 81 59 41 68
36m fu 52 69 41 68
", header = TRUE, stringsAsFactors = FALSE)

prod <- c(interceptor = "Interceptor", interceptorG2 = "Interceptor G2", olysetplus = "Olyset Plus", untreated = "Untreated net")
hut_trials <- c("12m" = "huttrialno 1-4 (2020)", "24m" = "huttrialno 5,6,7,9 (2021)", "36m" = "huttrialno 10,11,13,15 (2022)")
spname <- c(ga = "An. gambiae s.l.", fu = "An. funestus s.l.")
s23 <- c(ga = "S2 Table", fu = "S3 Table")

rows <- list()
for (i in seq_len(nrow(m))) {
  r <- m[i, ]; v <- map[map$arm_id == r$arm_id, ]
  nt <- sub("_[0-9]+$", "", r$arm); age <- as.integer(sub(".*_", "", r$arm))
  field <- age > 0; untr <- nt == "untreated"
  status <- if (untr) "untreated" else if (field) paste0("field-collected, ", age, " months") else "new t0 net (six 4x4 cm holes)"
  loc <- paste0("S1 Data (pgph.0002586.s002.dta) summed over ", hut_trials[r$round], ", nettype=", nt, ", netage=", age,
                if (field) paste0("; cross-check ", s23[r$sp], " ", age, " month and S4 Table") else if (!untr) paste0("; ", s23[r$sp], "/S4 Table '0 month' rows pool t0 nets over rounds") else "; S4 Table untreated rows are subsets")
  fedpct <- NA; detp <- NA; exitp <- NA
  qfed <- paste0("S1 Data ", r$sp, "fefed = ", r$fed, " (Total ", ifelse(r$sp == "ga", "gambiae", "funestus"), " fed) of ", r$sp, "ftot = ", r$n,
                 "; fed dead at collection ", r$sp, "feddead0 = ", r$fd0, ", fed alive ", r$sp, "fedalive0 = ", r$fa0)
  qent <- NA; qexit <- paste0("S1 Data ", r$sp, "fexit = ", r$exit, " (window/exit trap), ", r$sp, "froom = ", r$room, ", ", r$sp, "fnet = ", r$net)
  nt_notes <- c(paste0("Trial round ", r$round, " (", hut_trials[r$round], "); ", status, "; ", r$nights, " hut-nights = rows of S1 Data (one net per hut-night)."),
                paste0("Fed dead by 24 h = ", r$fd24, ", by 72 h = ", r$fd72, " (S1 Data); fed + unfed = total (", r$fed, " + ", r$unfed, "); the paper scores unfed/freshly fed/semi-gravid/gravid but S1 Data has only fed/unfed, so which side gravid/semi-gravid fall on is not stated."),
                paste0("Raw fed ", round(100 * r$fed / r$n, 1), "%, exit ", round(100 * r$exit / r$n, 1), "%."))
  if (field) {
    p <- pr[pr$arm == r$arm & pr$sp == r$sp, ]
    fedpct <- p$s_bfpct; detp <- p$s4_det; exitp <- p$s4_exit
    qfed <- paste0(s23[r$sp], " ", age, " month ", prod[nt], ": 'BF (n/N)' ", p$s_bfpct, " [", p$s_bf, "/", p$s_N, "]; ", qfed)
    qent <- paste0("S4 Table ", age, " months ", prod[nt], " (", spname[r$sp], "): Total Caught ", p$s4_n, ", % Deterrence ", p$s4_det, "%")
    qexit <- paste0("S4 Table: % Exit (95%CI) ", p$s4_exit, " (", p$s4_exitci, "); ", qexit)
    dif <- c()
    if (p$s_N != r$n) dif <- c(dif, paste0("N ", p$s_N))
    if (p$s_d24 != r$d24) dif <- c(dif, paste0("d24 ", p$s_d24))
    if (p$s_d72 != r$d72) dif <- c(dif, paste0("d72 ", p$s_d72))
    if (p$s_bf != r$fed) dif <- c(dif, paste0("BF ", p$s_bf))
    if (p$s4_n != r$n) dif <- c(dif, paste0("S4 total ", p$s4_n))
    nt_notes <- c(nt_notes, if (length(dif)) paste0(s23[r$sp], "/S4 print ", paste(dif, collapse = ", "), " vs S1 Data (", r$n, ", ", r$d24, ", ", r$d72, ", BF ", r$fed, "); S1 Data used as it matches data_v7.")
                  else paste0(s23[r$sp], " and S4 Table agree with S1 Data (N, d24, d72, BF)."),
                  paste0("S4 deterrence is relative to the S4 untreated ", age, "-month row (subset of untreated round catch)."))
  } else if (!untr) {
    p <- p0[p0$arm == r$arm & p0$sp == r$sp, ]
    nt_notes <- c(nt_notes, paste0("Per-round t0 values only in S1 Data. ", s23[r$sp], " '0 month' row pools the t0 nets of all three rounds: ",
      "N ", p$s_N, ", d24 ", p$s_d24, ", d72 ", p$s_d72, ", BF ", p$s_bfpct, "% [", p$s_bf, "/", p$s_N, "] (S1 Data pooled: ", p$n, ", ", p$d24, ", ", p$d72, ", BF ", p$fed, "); ",
      "S4 '0 month': total ", p$s4_n, ", deterrence ", p$s4_det, "%, exit ", p$s4_exit, "% (S1 Data pooled exit ", p$exit, "/", p$n, " = ", round(100 * p$exit / p$n), "%)."))
  } else {
    u <- s4u[s4u$round == r$round & s4u$sp == r$sp, ]
    nt_notes <- c(nt_notes, paste0("Untreated net every night of the round. Paper prints no untreated blood-feeding for this species/round (Table 3 gives untreated total BF for both species pooled by time point: 0m 32/104, 12m 73/230, 24m 57/156, 36m 34/133). ",
      "S4 Table splits untreated catches by time point (", spname[r$sp], ": ", r$round, " row total ", u$s4u_n, ", exit ", u$s4u_exit, "%; '0 month' row ", u$s4u_n0, ", exit ", u$s4u_exit0, "%, pooled over rounds); the ", r$round, " row is a subset of the round catch (", r$n, ") and the split is not reproducible from S1 Data, so not used."))
  }
  rows[[i]] <- data.frame(arm_id = r$arm_id, trial = v$trial, paper_id = "martin2024a", location = loc, species = spname[r$sp],
    n_collected = r$n, n_v7_match = ifelse(r$n == v$n, "yes", paste0("no: v7 ", v$n)),
    hut_nights = r$nights, nights_flag = "printed", entry_pct_printed = NA, deterrence_pct_printed = detp,
    fed_alive = r$fa0, fed_dead = r$fd0, fed_total = r$fed, fed_denominator = r$n, fed_pct_printed = fedpct,
    fed_flag = "count", fed_includes_dead = "yes", bfi_pct_printed = NA, pp_pct_printed = NA,
    exited = r$exit, exit_denominator = r$n, exit_pct_printed = exitp, exit_flag = "count",
    exit_definition = "window trap (East African huts without veranda): mosquitoes 'collected ... from the room (floor, walls and ceilings), inside net, and window trap'; exophily = 'proportion of mosquitoes that exited early and were found in window traps'",
    d24_printed = r$d24, d72_printed = r$d72,
    mort_consistency = ifelse(r$d24 == v$d24 & r$d72 == v$d72, "ok", paste0("diff: printed ", r$d24, "/", r$d72, " vs v7 ", v$d24, "/", v$d72)),
    quote_fed = qfed, quote_entry = qent, quote_exit = qexit, notes = paste(nt_notes, collapse = " "), stringsAsFactors = FALSE)
}
mart <- do.call(rbind, rows)

# ---- sanou2026: Supp Table 1 (image, read at 300 dpi; columns sum to printed site totals)
s <- read.table(text = "
arm_id site lab d24 d72 fed exit fu n bf bflo bfhi ex exlo exhi orD orDci
D43 Tengrela IG1_unw 119 165 336 196 958 1098 33.16 25.68 41.61 15.7 11.93 20.39 0.93 0.70-1.22
G21 Tengrela IG1_aged 134 224 382 237 1011 1166 36.07 28.5 44.4 16.38 12.61 21 0.94 0.72-1.24
A45 Tengrela IG2_unw 573 670 590 392 1430 1880 26.95 21.62 33.04 13.98 11.15 17.39 1.05 0.83-1.33
G22 Tengrela IG2_aged 225 346 679 364 1552 1845 41.31 33.07 50.06 15.55 12.1 19.76 1.42 1.08-1.87
U73 Tengrela UT 199 263 1428 525 2636 3004 50.65 45.11 56.16 12.46 10.39 14.88 NA NA
D44 Tiefora IG1_unw 77 115 184 119 356 431 36.48 27.53 46.48 25.25 18.98 32.74 0.67 0.50-0.89
G23 Tiefora IG1_aged 33 88 255 76 391 424 57.08 46.93 66.68 13.13 9.15 18.51 0.72 0.53-0.97
A46 Tiefora IG2_unw 192 263 253 137 330 475 53.15 43.14 62.9 22.88 17.03 30.01 0.75 0.56-1.01
G24 Tiefora IG2_aged 76 146 218 92 367 443 55.59 45.54 65.2 15.38 11.1 20.91 0.6 0.45-0.81
U74 Tiefora UT 93 114 578 202 999 1098 54.73 47.72 61.56 13.7 10.79 17.24 NA NA
", header = TRUE, stringsAsFactors = FALSE)
rounds <- c(UT = "2019 R1, 2020 R1-2, 2021 R1-2", IG1_unw = "2020 R1, 2021 R1", IG1_aged = "2021 R1-2", IG2_unw = "2019, 2020, 2021 R1", IG2_aged = "2021 R1")
rows <- list()
for (i in seq_len(nrow(s))) {
  r <- s[i, ]; v <- map[map$arm_id == r$arm_id, ]
  nts <- paste0(r$site, " ", r$lab, ", pooled 2019-2021 as printed (Supp Table 1 gives site totals only; data_v7 pools the same way). Rounds with this arm (Supp Table 5, not site-specific): ", rounds[r$lab],
    if (r$site == "Tiefora") "; Table 1 marks Tiefora 2019 'nc' (no EHT collection)." else ".",
    " Hut-nights not printed: 36 collection nights per round, arm in one hut 6 nights/week, but huts per arm per round not stated (Supp Table 5 lists only 2-5 of these arms per round for 6 huts; the printed mean ", ifelse(r$site == "Tengrela", "14.7", "5.1"), " An. gambiae s.l. per hut per night implies more hut-nights than one hut per arm).",
    " Table 4 GLMM blood-feeding rate ", r$bf, "% [", r$bflo, "-", r$bfhi, "] (model estimate; raw ", r$fed, "/", r$n, " = ", round(100 * r$fed / r$n, 1), "%).",
    " Supp Table 3 GLMM exophily rate ", r$ex, "% [", r$exlo, "-", r$exhi, "] (raw ", r$exit, "/", r$n, " = ", round(100 * r$exit / r$n, 1), "%).",
    if (!is.na(r$orD)) paste0(" Supp Table 2 deterrence OR vs UT ", r$orD, " [", r$orDci, "] (GLMM; no % deterrence printed).") else "",
    " Fed not split alive/dead. 'Number followed up' = ", r$fu, " (not defined in paper).",
    " Species: Tengrela 90.7% An. coluzzii, Tiefora 67.6% An. gambiae s.s. (PCR subset, Fig 1).")
  rows[[i]] <- data.frame(arm_id = r$arm_id, trial = v$trial, paper_id = "sanou2026", location = "Supplementary Table 1 (image), sanou2026_supp.pdf p1; Table 4 p10 (sanou2026.pdf p12); Supp Tables 2-3 (supp p2-3)",
    species = "An. gambiae s.l.", n_collected = r$n, n_v7_match = ifelse(r$n == v$n, "yes", paste0("no: v7 ", v$n)),
    hut_nights = NA, nights_flag = "not_reported", entry_pct_printed = NA, deterrence_pct_printed = NA,
    fed_alive = NA, fed_dead = NA, fed_total = r$fed, fed_denominator = r$n, fed_pct_printed = NA,
    fed_flag = "count", fed_includes_dead = "yes", bfi_pct_printed = NA, pp_pct_printed = NA,
    exited = r$exit, exit_denominator = r$n, exit_pct_printed = NA, exit_flag = "count",
    exit_definition = "veranda (West African huts): 'Collections were carried out sequentially from inside the nets, then the room area and finally in the veranda'; Supp Table 1 'Number exiting'; induced exophily defined on 'mosquitoes found in exit traps'",
    d24_printed = r$d24, d72_printed = r$d72,
    mort_consistency = ifelse(r$d24 == v$d24 & r$d72 == v$d72, "ok", paste0("diff: printed ", r$d24, "/", r$d72, " vs v7 ", v$d24, "/", v$d72)),
    quote_fed = paste0("Supp Table 1: ", r$site, " ", r$lab, " | Dead_24h ", r$d24, " | Cum_dead_72h ", r$d72, " | Blood fed ", r$fed, " | Number exiting ", r$exit, " | Number followed up ", r$fu, " | Number collected ", r$n,
                       "; blood feeding rate = 'the proportion of blood-fed mosquitoes collected in each arm'"),
    quote_entry = if (is.na(r$orD)) "Supp Table 2: UT is the reference (no row)" else paste0("Supp Table 2: ", r$lab, " ", r$site, " ITNs vs UT Odds.ratio ", r$orD, " [", r$orDci, "]"),
    quote_exit = paste0("Supp Table 1 Number exiting ", r$exit, "; Supp Table 3: ", r$lab, " ", r$site, " Exophily rate ", r$ex, " [", r$exlo, "-", r$exhi, "]"),
    notes = nts, stringsAsFactors = FALSE)
}
san <- do.call(rbind, rows)
out <- rbind(mart, san)
out <- out[match(map$arm_id, out$arm_id), ]
write.csv(out, file.path(HUT, "feeding/extract/group_7_arms.csv"), row.names = FALSE, na = "NA", fileEncoding = "UTF-8")

tr <- data.frame(
  trial = c("dual_w26", "dual_w27", "dual_w30", "dual_w31"),
  paper_id = c("martin2024a", "martin2024a", "sanou2026", "sanou2026"),
  hut_design = c(rep("East African design without veranda (window traps only)", 2), rep("West African design (WHOPES) with veranda", 2)),
  n_huts = 6,
  n_nights = c(432, 432, NA, NA),
  sleepers_per_hut = 1,
  rotation = c(rep("treatments rotated weekly by random Latin square; sleepers rotated between huts nightly; within each treatment the 36 nets (30 field-collected + 6 new t0) rotated nightly; 12 hut trials of 36 nights (4 per year 2020, 2021, 2022)", 2),
               rep("arms rotated weekly by 6x6 Latin square (each arm in a hut 6 nights/week, huts cleaned day 7); sleepers rotated nightly by Latin square; 36 collection nights per round, 2 rounds/year 2019-2021", 2)),
  collection = c(rep("morning aspirator collection from room (floor, walls, ceiling), inside net and window trap; sugar in window traps; cloth sheets on floor", 2),
                 rep("05:00 collection by sleepers from inside net, room, then veranda; compartments and alive/dead kept separately", 2)),
  holding = c(rep("mortality monitored daily up to 72 h (24/48/72 h recorded)", 2), rep("live mosquitoes held 72 h with 10% sugar; Dead_24h and cumulative 72 h dead", 2)),
  species = c("An. gambiae s.l. (female, morphological)", "An. funestus s.l. (female, morphological)", "An. gambiae s.l. (90.7% An. coluzzii)", "An. gambiae s.l. (67.6% An. gambiae s.s., 28% An. coluzzii)"),
  quote = c(rep("'The six experimental huts used for the study were built following an east African design but without veranda. Each EHT study was done over a 6-week period. Sleepers were rotated between huts on successive nights ... treatments were rotated every week following a random Latin square design.'", 2),
            rep("'The trials were conducted as single-blinded studies, each spanning 36 collection nights. ... Each study arm occupied a hut six days per week. The allocation of the arms to huts was randomised on the first day and rotated weekly following a 6 x 6 Latin Square Design'", 2)),
  location = c(rep("Methods 'Experimental hut study' p6; Table 1-2; S1 Data", 2), rep("Methods 'Experimental hut design' and 'Experimental hut trial procedure' p20-21; Supp Tables 1, 5", 2)),
  notes = c(rep("Welamasonga, Magu district, Mwanza, Tanzania. n_nights = 3 rounds x 4 hut trials x 36 nights = 432 (untreated arm has 432 rows in S1 Data; Table 2 prints 863/864/864 hut-nights per year over all 6 huts). Arms in data_v7 are per round (12m = 2020, 24m = 2021, 36m = 2022). t0 nets per round 24 hut-nights, field nets 120 (Olyset Plus 12m 119). One sleeper per hut per night (S1 Data 'sleeper'). Feeding, exit and per-round t0 values come from S1 Data (published dataset); S2/S3/S4 print field-arm values and pooled t0 values.", 2),
            "Tengrela, Burkina Faso. Untreated arm ran in 5 rounds (2019 R1, 2020 R1-2, 2021 R1-2) = 180 collection nights by design; huts per arm per round not stated, so n_nights and hut-nights left NA. All counts pooled 2019-2021 as printed.",
            "Tiefora, Burkina Faso. Table 1 marks 2019 'nc' (no EHT collection), so up to 4 rounds (144 collection nights) by design; huts per arm not stated, n_nights left NA. All counts pooled 2019-2021 as printed."),
  stringsAsFactors = FALSE)
write.csv(tr, file.path(HUT, "feeding/extract/group_7_trials.csv"), row.names = FALSE, na = "NA", fileEncoding = "UTF-8")
