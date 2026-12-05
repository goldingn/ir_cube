import os, csv
OUT = os.path.join(os.environ.get('HUT_DIR', 'analysis/hut_model'), 'feeding/extract') + '/'   # run from the repository root, or set HUT_DIR
COLS = "arm_id,trial,paper_id,location,species,n_collected,n_v7_match,hut_nights,nights_flag,entry_pct_printed,deterrence_pct_printed,fed_alive,fed_dead,fed_total,fed_denominator,fed_pct_printed,fed_flag,fed_includes_dead,bfi_pct_printed,pp_pct_printed,exited,exit_denominator,exit_pct_printed,exit_flag,exit_definition,d24_printed,d72_printed,mort_consistency,quote_fed,quote_entry,quote_exit,notes".split(',')
NA = 'NA'
rows = []
def add(**k):
    r = {c: NA for c in COLS}
    r.update({a: (NA if b is None else b) for a, b in k.items()})
    rows.append(r)

# ---------------- asale2014 (Nash trial 3) ----------------
A = dict(trial='Nash trial 3', paper_id='asale2014', location='Table 2 p6; Results p5 (counts by arm, deterrence, personal protection)',
         species='An. arabiensis (printed: An. gambiae s.l., presumably An. arabiensis)', hut_nights=40, nights_flag='derived_design',
         fed_alive=None, fed_dead=None, fed_flag='count', fed_includes_dead='unclear', exit_flag='count',
         exit_definition="verandah trap: exit rate = Ne,j/Nt,j x 100, 'e' = verandah trap, 't' = hut + verandah")
ASN = ("Hut-nights: one hut per arm (LLIN and untreated net rotated weekly between huts, 3x3 Latin square), "
       "Methods say 'eight weeks or 40 nights' (also says the trial 'lasted for four weeks from July 20th to August 24th, 2011'; inconsistent), "
       "40 taken. Printed % are means (+/- SE) of weekly rates, so differ slightly from count/total. "
       "Feeding = B (blood-fed females) / N (all collected, hut + verandah, dead and alive); paper does not say whether dead fed are included (dead are in N, not excluded). "
       "Paper's 'blood feeding inhibition rate' formula is Bt,j/Nt,j (i.e. a feeding rate), no BFI value printed. Cross-check: Churcher Data 2 row 'Asale et al 2014' matches all counts.")
add(arm_id='P1', **A, n_collected=426, n_v7_match='yes', deterrence_pct_printed=16.6, fed_total=235, fed_denominator=426, fed_pct_printed=55.14,
    pp_pct_printed=21, exited=210, exit_denominator=426, exit_pct_printed=49.4, d24_printed=247, d72_printed=None, mort_consistency='ok',
    quote_fed='Table 2: Hut with LLIN | 235 (55.14 ± 3.9) | 210 (49.4 ± 4.8) | 247 (58.0 ± 7.0)',
    quote_entry="426 (19%) from huts with LLIN ... The deterrence rate of ... a hut with LLIN was ... 16.6%",
    quote_exit='Table 2 Exit rate: Hut with LLIN 210 (49.4 ± 4.8)',
    notes="PermaNet 2.0 (bought locally, six 4x4 cm holes). PP printed as 'personal protection in a hut with LLIN was over 21%' ((301-235)/301 = 21.9%). " + ASN)
add(arm_id='U1', **A, n_collected=511, n_v7_match='yes', fed_total=301, fed_denominator=511, fed_pct_printed=58.90,
    exited=211, exit_denominator=511, exit_pct_printed=41.4, d24_printed=294, mort_consistency='ok',
    quote_fed='Table 2: Hut with untreated net | 301 (58.90 ± 5.7) | 211 (41.4 ± 5.2) | 294 (57.50 ± 6.7)',
    quote_entry='the remaining 511 (23%) from the hut with an untreated net',
    quote_exit='Table 2 Exit rate: Hut with untreated net 211 (41.4 ± 5.2)',
    notes="Untreated net (six 4x4 cm holes). Untreated mortality 57.5% (very high for a control). " + ASN)

# ---------------- corbel2010 (Nash trials 4/5/6) ----------------
CLOC = "Additional file 1 (1475-2875-9-113-S1.DOC, exophily/deterrence), Additional file 2 (S2.DOC, blood feeding, BFI, PP), Additional file 3 (S3.DOC, mortality); 'Total entered'"
CEXIT = "Exophily % = 'proportion of mosquitoes found in the veranda trap' (Results; single veranda trap on back wall, exit traps also collected)"
CN = ("Supplement tables print % only except the Personal protection row, which prints the treated-arm blood-fed count in parentheses, e.g. '91.6 (9)'; "
      "these match round(% x n/100). Control fed count derived from % and confirmed by back-calculating PP (BFC). Exits derived from Exophily % x Total entered. "
      "Mortality: only 'Overall mortality,%' printed; d24_printed is round(% x n/100). Fed % = blood-fed / total entered; mosquitoes 'scored by location as dead or alive and as fed or unfed', so fed includes dead. "
      "Hut-nights: six arms in six huts, nets and volunteers rotated daily by Latin square; one hut per arm per night, so hut-nights = collection nights. All nets holed (6 x 4x4 cm).")
def corbel(site, nights, species, nightsnote):
    return dict(trial={'Malanville':'Nash trial 4','VK':'Nash trial 5','Pitoa':'Nash trial 6'}[site], paper_id='corbel2010',
                location=CLOC, species=species, hut_nights=nights, nights_flag='derived_design', fed_includes_dead='yes', exit_definition=CEXIT)
MAL = corbel('Malanville', 72, 'An. gambiae s.l. (95% An. gambiae s.s. M form, 5% An. arabiensis; Table 1)', '')
VK = corbel('VK', 36, 'An. gambiae s.s. (100%; S/M forms 85/15 Table 1, 80/20 text)', '')
PIT = corbel('Pitoa', 36, 'An. gambiae s.l. (95% An. arabiensis, 5% An. gambiae s.s.; Table 1)', '')
# Malanville
add(arm_id='P2', **MAL, n_collected=243, n_v7_match='yes', deterrence_pct_printed=14.7, fed_total=9, fed_denominator=243, fed_pct_printed=3.7,
    fed_flag='count', bfi_pct_printed=90.1, pp_pct_printed=91.6, exited=149, exit_denominator=243, exit_pct_printed=61.3, exit_flag='derived_pct',
    d24_printed=216, mort_consistency='ok (only % printed: 88.8% x 243 = 215.8 -> 216)',
    quote_fed="S2 Malanville PermaNet2.0 unwash: Blood fed,% 3.7e [1.3-6.0]; BFI 90.1; Personal protection 91.6 (9)",
    quote_entry='S1 Malanville PermaNet2.0 unwash: Total entered 243; Deterred,% 14.7a [10.2-19.2]',
    quote_exit='S1 Malanville PermaNet2.0 unwash: Exophily,% 61.3b,c,d [55.1-67.4]',
    notes='PermaNet 2.0 unwashed. 72 nights (two Latin squares), Jul-Sep 2008. ' + CN)
add(arm_id='Q17', **MAL, n_collected=214, n_v7_match='yes', deterrence_pct_printed=24.9, fed_total=1, fed_denominator=214, fed_pct_printed=0.4,
    fed_flag='count', bfi_pct_printed=98.7, pp_pct_printed=99.1, exited=113, exit_denominator=214, exit_pct_printed=52.8, exit_flag='derived_pct',
    d24_printed=207, mort_consistency='ok (only % printed: 96.7% x 214 = 206.9 -> 207)',
    quote_fed="S2 Malanville PermaNet3.0 unwash: Blood fed,% 0.4d [-0.4-1.3]; BFI 98.7; Personal protection 99.1 (1)",
    quote_entry='S1 Malanville PermaNet3.0 unwash: Total entered 214; Deterred,% 24.9a [19.0-30.8]',
    quote_exit='S1 Malanville PermaNet3.0 unwash: Exophily,% 52.8d [46.1-59.4]',
    notes='PermaNet 3.0 unwashed. 1/214 = 0.47% but printed 0.4 (truncated). 72 nights (two Latin squares). ' + CN)
add(arm_id='U2', **MAL, n_collected=285, n_v7_match='yes', fed_total=107, fed_denominator=285, fed_pct_printed=37.5, fed_flag='derived_pct',
    exited=122, exit_denominator=285, exit_pct_printed=42.8, exit_flag='derived_pct',
    d24_printed=12, mort_consistency='ok (only % printed: 4.2% x 285 = 12.0 -> 12)',
    quote_fed="S2 Malanville Control: Total entered 285; Blood fed,% 37.5a [31.9-43.1]",
    quote_entry='S1 Malanville Control: Total entered 285',
    quote_exit='S1 Malanville Control: Exophily,% 42.8a [37.0-48.5]',
    notes='Untreated net (holed). Fed 107 = round(37.5% x 285); PP of PN2 unwashed 91.6 (9) back-calculates BFC = 107. Compilations N_fed 107, N_exited 122. ' + CN)
# Vallee du Kou
add(arm_id='P3', **VK, n_collected=329, n_v7_match='yes', deterrence_pct_printed=63.8, fed_total=116, fed_denominator=329, fed_pct_printed=35.3,
    fed_flag='count', bfi_pct_printed=53.4, pp_pct_printed=83, exited=265, exit_denominator=329, exit_pct_printed=80.5, exit_flag='derived_pct',
    d24_printed=146, mort_consistency='ok (only % printed: 44.4% x 329 = 146.1 -> 146)',
    quote_fed="S2 Vallee du Kou PermaNet2.0 unwash: Blood fed,% 35.3c [30.3-40.6]; BFI 53.4; Personal protection 83 (116)",
    quote_entry='S1 Vallee du Kou PermaNet2.0 unwash: Total entered 329; Deterred,% 63.8b [58.5-69.1]',
    quote_exit='S1 Vallee du Kou PermaNet2.0 unwash: Exophily,% 80.5b [75.9-84.5]; Induced exophily 71.5',
    notes='PermaNet 2.0 unwashed (100-denier at this site). 36 nights (one Latin square), Sep-Nov 2007. ' + CN)
add(arm_id='Q19', **VK, n_collected=463, n_v7_match='yes', deterrence_pct_printed=49.1, fed_total=96, fed_denominator=463, fed_pct_printed=20.7,
    fed_flag='count', bfi_pct_printed=72.6, pp_pct_printed=86, exited=369, exit_denominator=463, exit_pct_printed=79.7, exit_flag='derived_pct',
    d24_printed=362, mort_consistency='ok (only % printed: 78.2% x 463 = 362.1 -> 362)',
    quote_fed="S2 Vallee du Kou PermaNet3.0 unwash: Blood fed,% 20.7b [17.3-24.7]; BFI 72.6; Personal protection 86 (96)",
    quote_entry='S1 Vallee du Kou PermaNet3.0 unwash: Total entered 463; Deterred,% 49.1c [44.5-53.7]',
    quote_exit='S1 Vallee du Kou PermaNet3.0 unwash: Exophily,% 79.7b [75.8-83.1]; Induced exophily 70.3',
    notes='PermaNet 3.0 unwashed. 36 nights (one Latin square). ' + CN)
add(arm_id='U3', **VK, n_collected=908, n_v7_match='yes', fed_total=687, fed_denominator=908, fed_pct_printed=75.7, fed_flag='derived_pct',
    exited=288, exit_denominator=908, exit_pct_printed=31.7, exit_flag='derived_pct',
    d24_printed=44, mort_consistency='ok (only % printed: 4.9% x 908 = 44.5 -> 44)',
    quote_fed="S2 Vallee du Kou Control: Total entered 908; Blood fed,% 75.7a [72.8-78.3]",
    quote_entry='S1 Vallee du Kou Control: Total entered 908',
    quote_exit='S1 Vallee du Kou Control: Exophily,% 31.7a [28.8-34.8]',
    notes='Untreated net (holed). Fed 687 = round(75.7% x 908); PP of PN2 unwashed 83 (116) back-calculates BFC ~ 682-687. Compilations N_fed 687, N_exited 288. d24: 4.9% x 908 = 44.49, v7 44. ' + CN)
# Pitoa
add(arm_id='P4', **PIT, n_collected=105, n_v7_match='yes', deterrence_pct_printed=73.8, fed_total=16, fed_denominator=105, fed_pct_printed=15.2,
    fed_flag='count', bfi_pct_printed=70.8, pp_pct_printed=92.3, exited=65, exit_denominator=105, exit_pct_printed=61.9, exit_flag='derived_pct',
    d24_printed=87, mort_consistency='ok (only % printed: 82.9% x 105 = 87.0 -> 87)',
    quote_fed="S2 Pitoa PermaNet2.0 unwash: Blood fed,% 15.2e,f [8.4-22.1]; BFI 70.8; Personal protection 92.3 (16)",
    quote_entry='S1 Pitoa PermaNet2.0 unwash: Total entered 105; Deterred,% 73.8b [65.2-82.4]',
    quote_exit='S1 Pitoa PermaNet2.0 unwash: Exophily,% 61.9b [52.6-71.2]; Induced exophily 40.1',
    notes='PermaNet 2.0 unwashed. 36 nights (one Latin square), Jul-Sep 2008. ' + CN)
add(arm_id='Q18', **PIT, n_collected=146, n_v7_match='yes', deterrence_pct_printed=63.6, fed_total=41, fed_denominator=146, fed_pct_printed=28.1,
    fed_flag='count', bfi_pct_printed=46.1, pp_pct_printed=80.4, exited=85, exit_denominator=146, exit_pct_printed=58.2, exit_flag='derived_pct',
    d24_printed=137, mort_consistency='ok (only % printed: 93.8% x 146 = 136.9 -> 137)',
    quote_fed="S2 Pitoa PermaNet3.0 unwash: Blood fed,% 28.1b,d [20.8-35.4]; BFI 46.1; Personal protection 80.4 (41)",
    quote_entry='S1 Pitoa PermaNet3.0 unwash: Total entered 146; Deterred,% 63.6b [55.6-71.6]',
    quote_exit='S1 Pitoa PermaNet3.0 unwash: Exophily,% 58.2b [50.2-66.2]; Induced exophily 34.3',
    notes='PermaNet 3.0 unwashed. 36 nights (one Latin square). ' + CN)
add(arm_id='U4', **PIT, n_collected=401, n_v7_match='yes', fed_total=209, fed_denominator=401, fed_pct_printed=52.1, fed_flag='derived_pct',
    exited=146, exit_denominator=401, exit_pct_printed=36.4, exit_flag='derived_pct',
    d24_printed=52, mort_consistency='ok (only % printed: 12.9% x 401 = 51.7 -> 52)',
    quote_fed="S2 Pitoa Control: Total entered 401; Blood fed,% 52.1a [47.2-57.0]",
    quote_entry='S1 Pitoa Control: Total entered 401',
    quote_exit='S1 Pitoa Control: Exophily,% 36.4a,b [31.7-41.1]',
    notes='Untreated net (holed). Fed 209 = round(52.1% x 401); PP of PN2 unwashed 92.3 (16) back-calculates BFC = 208-209, and text says 52%. compilation N_fed = 109 (Nash A2 and Churcher Data 2; looks like a typo for 209). Compilation N_exited 146. ' + CN)

# ---------------- ketoh2018 (Nash trial 7) ----------------
K = dict(trial='Nash trial 7', paper_id='ketoh2018', location='Table 5 p9 (PP from Results text p8)', species='An. gambiae s.l.',
         hut_nights=98, nights_flag='printed', fed_flag='count', fed_includes_dead='yes', exit_flag='count',
         exit_definition="'Total females inside verandah' (veranda traps); induced exophily defined as 'found in exit traps'")
KN = ("Hut-nights: 7 arms in 7 huts, Latin square by week, '98-night collections per hut' (two Latin squares, Jun-Aug and Oct-Dec 2013); "
      "'Females caught per night' = total/98. Mosquitoes 'scored by location as dead or alive and as fed or unfed'; Blood fed % = total blood fed / total caught, so fed includes dead. "
      "All nets holed (6 x 4x4 cm). Compilations (Churcher Data 2 'Ketoh et al 2018') match all counts.")
add(arm_id='P5', **K, n_collected=389, n_v7_match='yes', deterrence_pct_printed=16.34, fed_total=77, fed_denominator=389, fed_pct_printed=19.79,
    bfi_pct_printed=76.46, pp_pct_printed=80.3, exited=111, exit_denominator=389, exit_pct_printed=28.53, d24_printed=224, mort_consistency='ok',
    quote_fed='Table 5 Yorkool 0x: Total females blood fed 77f; Blood fed (%) 19.79; BFI 76.46',
    quote_entry='Table 5 Yorkool 0x: Total females caught 389a; Females caught per night 3.97; Deterrence (%) 16.34',
    quote_exit='Table 5 Yorkool 0x: Total females inside verandah 111c; Exophily (%) 28.53',
    notes='Yorkool LN unwashed (pyrethroid-only reference). PP: Results text p8 \'Yorkool unwashed and washed, 80.3 and 65/0%\'. ' + KN)
add(arm_id='Q20', **K, n_collected=310, n_v7_match='yes', deterrence_pct_printed=33.33, fed_total=16, fed_denominator=310, fed_pct_printed=5.16,
    bfi_pct_printed=93.86, pp_pct_printed=95.9, exited=174, exit_denominator=310, exit_pct_printed=56.13, d24_printed=257, mort_consistency='ok',
    quote_fed='Table 5 PermaNet 3.0-0 wash: Total females blood fed 16c,e; Blood fed (%) 5.16; BFI 93.86',
    quote_entry='Table 5 PermaNet 3.0-0 wash: Total females caught 310b; Females caught per night 3.16; Deterrence (%) 33.33',
    quote_exit='Table 5 PermaNet 3.0-0 wash: Total females inside verandah 174d; Exophily (%) 56.13',
    notes='PermaNet 3.0 unwashed. ' + KN)
add(arm_id='Q21', **K, n_collected=304, n_v7_match='yes', deterrence_pct_printed=34.62, fed_total=10, fed_denominator=304, fed_pct_printed=3.29,
    bfi_pct_printed=96.09, pp_pct_printed=97.4, exited=178, exit_denominator=304, exit_pct_printed=58.55, d24_printed=215, mort_consistency='ok',
    quote_fed='Table 5 Olyset Plus 0 wash: Total females blood fed 10e; Blood fed (%) 3.29; BFI 96.09',
    quote_entry='Table 5 Olyset Plus 0 wash: Total females caught 304b; Females caught per night 3.10; Deterrence (%) 34.62',
    quote_exit='Table 5 Olyset Plus 0 wash: Total females inside verandah 178d; Exophily (%) 58.55',
    notes='Olyset Plus unwashed. ' + KN)
add(arm_id='U5', **K, n_collected=465, n_v7_match='yes', fed_total=391, fed_denominator=465, fed_pct_printed=84.09,
    exited=61, exit_denominator=465, exit_pct_printed=13.12, d24_printed=9, mort_consistency='ok',
    quote_fed='Table 5 Control: Total females blood fed 391a; Blood fed (%) 84.09',
    quote_entry='Table 5 Control: Total females caught 465a; Females caught per night 4.75',
    quote_exit='Table 5 Control: Total females inside verandah 61a; Exophily (%) 13.12',
    notes='Untreated net (holed). ' + KN)

# ---------------- koudou2011 (Nash trial 8) ----------------
KO = dict(trial='Nash trial 8', paper_id='koudou2011', location='Additional file 1 (1475-2875-10-172-S1.DOC); untreated fed % in Results text p5',
          species='An. gambiae s.s.', hut_nights=60, nights_flag='derived_design', fed_includes_dead='yes', exit_flag='count',
          exit_definition="'Total females veranda'; exiting = (number caught on veranda)/(total number)")
KON = ("NETS NOT HOLED (NMCP request), so blood feeding was very low and the paper did not report feeding by arm ('The blood feeding rate could not be measured as a standard parameter'). "
       "Mosquitoes classified as dead/blood fed, alive/blood fed, dead/unfed, alive/unfed. Hut-nights: 6 arms in 6 huts, Latin square by week, 5 nights/week x 12 weeks = 60 per arm "
       "(360 man-nights printed; 'females caught/night' = total/60). Churcher Data 2 N_fed NA for this trial; N_exited matches.")
add(arm_id='P8', **KO, n_collected=317, n_v7_match='yes', deterrence_pct_printed=60.4, fed_flag='not_reported',
    exited=186, exit_denominator=317, exit_pct_printed=58.7, d24_printed=110, mort_consistency='ok',
    quote_fed="'The blood feeding rate could not be measured as a standard parameter as the number of blood fed An. gambiae s.s collected was too low'",
    quote_entry='S1 PermaNet 2.0 unwashed: Total females caught 317 b; females caught/night 5.3; Deterrence (%) 60.4',
    quote_exit='S1 PermaNet 2.0 unwashed: Total females veranda 186; Exophily (%) 58.7b',
    notes='PermaNet 2.0 unwashed. Text: treated unwashed nets had feeding rates statistically similar to CTN (8.6%) but no per-arm value printed. ' + KON)
add(arm_id='Q22', **KO, n_collected=303, n_v7_match='yes', deterrence_pct_printed=62.1, fed_flag='not_reported',
    exited=154, exit_denominator=303, exit_pct_printed=50.8, d24_printed=166, mort_consistency='ok',
    quote_fed="'The blood feeding rate could not be measured as a standard parameter as the number of blood fed An. gambiae s.s collected was too low'",
    quote_entry='S1 PermaNet 3.0 unwashed: Total females caught 303 b; females caught/night 5.1; Deterrence (%) 62.1',
    quote_exit='S1 PermaNet 3.0 unwashed: Total females veranda 154; Exophily (%) 50.8b',
    notes='PermaNet 3.0 unwashed. ' + KON)
add(arm_id='U6', **KO, n_collected=796, n_v7_match='yes', fed_total=68, fed_denominator=796, fed_pct_printed=8.5, fed_flag='derived_pct',
    exited=271, exit_denominator=796, exit_pct_printed=34.0, d24_printed=54, mort_consistency='ok',
    quote_fed="'The blood feeding rate of the untreated net for An. gambiae s.s was equal to 8.5%.'",
    quote_entry='S1 Untreated net: Total females caught 796 a; females caught/night 13.3',
    quote_exit='S1 Untreated net: Total females veranda 271; Exophily (%) 34.0a',
    notes='Untreated net, intact (not holed). Fed 68 = round(8.5% x 796 = 67.7). ' + KON)

# ---------------- kweka2017 (Nash trial 9) ----------------
KW = dict(trial='Nash trial 9', paper_id='kweka2017', location='Table 1 p6', species='An. gambiae s.l. (identified specimens all An. arabiensis)',
          hut_nights=25, nights_flag='derived_design', fed_flag='count', fed_includes_dead='yes', exit_flag='count',
          exit_definition="'Number of females in exit traps and veranda'")
KWN = ("Hut-nights: 5 arms in 5 East African huts, 5x5 Latin square, 5 nights per hut per rotation = 25 per arm (untreated 75 caught, 3/night). "
       "Mosquitoes 'scored as dead or alive and as fed or unfed'; % blood-fed = B / total caught. Nets holed (6 x 4x4 cm). Very small numbers. Churcher Data 2 'Kweka et al 2017' matches.")
add(arm_id='P10', **KW, n_collected=10, n_v7_match='yes', deterrence_pct_printed=86.7, fed_total=0, fed_denominator=10, fed_pct_printed=0,
    bfi_pct_printed=100, pp_pct_printed=100, exited=9, exit_denominator=10, exit_pct_printed=90.0, d24_printed=6, mort_consistency='ok',
    quote_fed='Table 1 P2.0UN: Number of blood-fed females (B) 0; % blood-fed 0; BFI 100',
    quote_entry='Table 1 P2.0UN: Total number of females caught 10; Females caught/night 0.4; Deterrence (%) 86.7',
    quote_exit='Table 1 P2.0UN: Number of females in exit traps and veranda 9; Exophily (%) 90.0',
    notes='PermaNet 2.0 unwashed. d24 = total dead (immediate 5 + delayed 1). ' + KWN)
add(arm_id='Q23', **KW, n_collected=16, n_v7_match='yes', deterrence_pct_printed=78.7, fed_total=0, fed_denominator=16, fed_pct_printed=0,
    bfi_pct_printed=100, pp_pct_printed=100, exited=13, exit_denominator=16, exit_pct_printed=81.3, d24_printed=8, mort_consistency='ok',
    quote_fed='Table 1 P3.0UN: Number of blood-fed females (B) 0; % blood-fed 0; BFI 100',
    quote_entry='Table 1 P3.0UN: Total number of females caught 16; Females caught/night 0.6; Deterrence (%) 78.7',
    quote_exit='Table 1 P3.0UN: Number of females in exit traps and veranda 13; Exophily (%) 81.3',
    notes='PermaNet 3.0 unwashed. d24 = total dead (immediate 8 + delayed 0). Discussion says P3.0UN deterrence 78.0%. ' + KWN)
add(arm_id='U7', **KW, n_collected=75, n_v7_match='yes', fed_total=3, fed_denominator=75, fed_pct_printed=4,
    exited=7, exit_denominator=75, exit_pct_printed=9.3, d24_printed=1, mort_consistency='ok',
    quote_fed='Table 1 UTN: Number of blood-fed females (B) 3; % blood-fed 4',
    quote_entry='Table 1 UTN: Total number of females caught 75; Females caught/night 3',
    quote_exit='Table 1 UTN: Number of females in exit traps and veranda 7; Exophily (%) 9.3',
    notes='Untreated net (holed). Untreated feeding only 4% and exophily 9.3% (unusually low for An. arabiensis in East African huts). ' + KWN)

# ---------------- malima2013 (Nash trial 10) ----------------
M13 = dict(trial='Nash trial 10', paper_id='malima2013', location='Tables 1-4 p7-9; fed % in Results text p6', hut_nights=60, nights_flag='derived_design',
           fed_flag='count', fed_includes_dead='unclear', exit_flag='count',
           exit_definition="'Total females exiting' = collected from the verandah and window traps (screened verandah counts x2)")
M13N = ("VERANDAH COUNTS DOUBLED: 'Each night's collection inside the two screened veranda traps was multiplied by two and added to the room and window trap collections' "
        "so totals and exits are adjusted, not raw counts. Hut-nights: 5 arms rotated twice through 5 huts, 6 nights per hut; 'Data were collected for 60 nights' (text also says 66 nights); "
        "average catch per night = total/60. Fed % = total blood fed / total caught (78/171 = 45.6%); whether dead fed are included is not stated (gonotrophic status recorded for collected mosquitoes). "
        "Deterrence not printed ('no clear evidence of deterred entry'). Nets holed (6 x 4x4 cm). Churcher Data 2 'Malima et al 2013' matches.")
add(arm_id='P12', **M13, species='An. gambiae (s.l.; s.s. the site vector)', n_collected=134, n_v7_match='yes', fed_total=16, fed_denominator=134, fed_pct_printed=11.9,
    bfi_pct_printed=73.8, pp_pct_printed=79.5, exited=116, exit_denominator=134, exit_pct_printed=86.6, d24_printed=124, mort_consistency='ok',
    quote_fed='Table 2 An. gambiae Interceptor 0 W: Total blood fed 16; % BFI 73.8; % PP 79.5b; text: 2.9 (45.6%/11.9%) times less',
    quote_entry='Table 1 An. gambiae Interceptor 0 W: Total females caught 134; Average catch per night 2.2b',
    quote_exit='Table 4 An. gambiae Interceptor 0 W: Total females exiting 116; % Exiting 86.6',
    notes='Interceptor LN unwashed. ' + M13N)
add(arm_id='P13', **M13, species='An. funestus', n_collected=68, n_v7_match='yes', fed_total=11, fed_denominator=68, fed_pct_printed=16.2,
    bfi_pct_printed=49.6, pp_pct_printed=57.7, exited=65, exit_denominator=68, exit_pct_printed=95.6, d24_printed=56, mort_consistency='ok',
    quote_fed='Table 2 An. funestus Interceptor 0 W: Total blood fed 11; % BFI 49.6; % PP 57.7b; text: 2.0 (32.1%/16.2%) times less',
    quote_entry='Table 1 An. funestus Interceptor 0 W: Total females caught 68; Average catch per night 1.1',
    quote_exit='Table 4 An. funestus Interceptor 0 W: Total females exiting 65; % Exiting 95.6ab',
    notes='Interceptor LN unwashed. ' + M13N)
add(arm_id='U8', **M13, species='An. gambiae (s.l.; s.s. the site vector)', n_collected=171, n_v7_match='yes', fed_total=78, fed_denominator=171, fed_pct_printed=45.6,
    exited=147, exit_denominator=171, exit_pct_printed=86.0, d24_printed=12, mort_consistency='ok',
    quote_fed='Table 2 An. gambiae Untreated net 0 W: Total blood fed 78; text: blood feeding rates ... 45.6% for An. gambiae',
    quote_entry='Table 1 An. gambiae Untreated net 0 W: Total females caught 171; Average catch per night 2.8a',
    quote_exit='Table 4 An. gambiae Untreated net 0 W: Total females exiting 147; % Exiting 86.0',
    notes='Untreated net (holed). ' + M13N)
add(arm_id='U9', **M13, species='An. funestus', n_collected=81, n_v7_match='yes', fed_total=26, fed_denominator=81, fed_pct_printed=32.1,
    exited=70, exit_denominator=81, exit_pct_printed=86.4, d24_printed=11, mort_consistency='ok',
    quote_fed='Table 2 An. funestus Untreated net 0 W: Total blood fed 26; text: 32.1% for An. funestus',
    quote_entry='Table 1 An. funestus Untreated net 0 W: Total females caught 81; Average catch per night 1.3',
    quote_exit='Table 4 An. funestus Untreated net 0 W: Total females exiting 70; % Exiting 86.4a',
    notes='Untreated net (holed). ' + M13N)

# ---------------- malima2008 (Nash trial 11) ----------------
M08 = dict(trial='Nash trial 11', paper_id='malima2008', hut_nights=40, nights_flag='derived_design', fed_flag='derived_pct', fed_includes_dead='unclear',
           exit_flag='derived_pct', exit_definition="'% In veranda and exit traps' (two screened verandah traps, counts x2, plus window exit traps)")
M08N = ("Only % printed for feeding, exiting and mortality; counts = round(% x total caught / 100). VERANDAH COUNTS DOUBLED ('The numbers of mosquitoes in the two verandah traps were multiplied by two'), "
        "so totals/exits are adjusted, not raw counts. Hut-nights: 5 arms rotated twice through 4 huts, 5 consecutive nights per allocation, one arm dropping out of each rotation, = 40 per arm "
        "(printed 'females caught/night' divides by the 60 trial days, e.g. 112/1.9 = 59). Deterrence not estimated by the authors (treatments dropped out in turn). "
        "Whether dead fed mosquitoes are counted is not stated (gonotrophic condition determined on collected mosquitoes). Nets holed (6 x 4 cm). BFI defined as % unfed relative to control; printed BFI = 1 - fed/fed_control. "
        "Churcher Data 2 'Malima et al 2008' N_fed/N_exited equal these derived counts.")
add(arm_id='P14', **M08, location="Table 2 (An. gambiae) 'New Olyset' p4", species='An. gambiae (s.s. predominant at site; no PCR)', n_collected=177, n_v7_match='yes',
    fed_total=28, fed_denominator=177, fed_pct_printed=15.8, bfi_pct_printed=40.9, exited=174, exit_denominator=177, exit_pct_printed=98.3,
    d24_printed=111, mort_consistency='ok (only % printed: 62.7% x 177 = 111.0 -> 111)',
    quote_fed='Table 2 New Olyset: % Blood fed 15.8b (10.4 - 21.2); % Blood feeding inhibition 40.9',
    quote_entry='Table 2 New Olyset: Total females caught 177; Females caught/night 2.9a',
    quote_exit='Table 2 New Olyset: % In veranda and exit traps 98.3b (96.4 - 100.2); % Insecticide induced exophily 81.0',
    notes='New Olyset Net. ' + M08N)
add(arm_id='P16', **M08, location="Table 3 (An. funestus) 'New Olyset' p4", species='An. funestus', n_collected=222, n_v7_match='yes',
    fed_total=36, fed_denominator=222, fed_pct_printed=16.2, bfi_pct_printed=49.9, exited=206, exit_denominator=222, exit_pct_printed=92.8,
    d24_printed=164, mort_consistency='ok (only % printed: 73.9% x 222 = 164.1 -> 164)',
    quote_fed='Table 3 New Olyset: % Blood fed 16.2b (11.4 - 21.1); % Blood feeding inhibition 49.9',
    quote_entry='Table 3 New Olyset: Total females caught 222; Females caught/night 3.7b',
    quote_exit='Table 3 New Olyset: % In veranda and exit traps 92.8ac (89.4 - 96.2); % Insecticide induced exophily 16.3',
    notes='New Olyset Net. ' + M08N)
add(arm_id='U10', **M08, location="Table 2 (An. gambiae) 'Untreated net' p4", species='An. gambiae (s.s. predominant at site; no PCR)', n_collected=112, n_v7_match='yes',
    fed_total=30, fed_denominator=112, fed_pct_printed=26.8, exited=102, exit_denominator=112, exit_pct_printed=91.1,
    d24_printed=4, mort_consistency='ok (only % printed: 3.6% x 112 = 4.0 -> 4)',
    quote_fed='Table 2 Untreated net: % Blood fed 26.8a (18.6 - 35.0)',
    quote_entry='Table 2 Untreated net: Total females caught 112; Females caught/night 1.9a',
    quote_exit='Table 2 Untreated net: % In veranda and exit traps 91.1a (85.8 - 96.4)',
    notes='Untreated net (holed). ' + M08N)
add(arm_id='U11', **M08, location="Table 3 (An. funestus) 'Untreated net' p4", species='An. funestus', n_collected=315, n_v7_match='yes',
    fed_total=102, fed_denominator=315, fed_pct_printed=32.4, exited=288, exit_denominator=315, exit_pct_printed=91.4,
    d24_printed=25, mort_consistency='ok (only % printed: 7.9% x 315 = 24.9 -> 25)',
    quote_fed='Table 3 Untreated net: % Blood fed 32.4a (27.2 - 37.6)',
    quote_entry='Table 3 Untreated net: Total females caught 315; Females caught/night 5.2a',
    quote_exit='Table 3 Untreated net: % In veranda and exit traps 91.4a (88.3 - 94.5)',
    notes='Untreated net (holed). ' + M08N)

# ---------------- mosha2008 (Nash trial 12) ----------------
MO = dict(trial='Nash trial 12', paper_id='mosha2008', location='Table 2 p372 (Trial 2)', species='An. arabiensis', hut_nights=24, nights_flag='derived_design',
          fed_flag='derived_pct', fed_includes_dead='unclear', exit_flag='derived_pct',
          exit_definition="'the number of mosquitoes caught in the verandah and exit traps, as a percentage of the total number caught'")
MON = ("Trial 2 (Sep-Oct 2005, Mabogini, Lower Moshi): Olyset vs untreated bed sheet in 4 verandah-trap huts, 'rotated in each of the four huts twice' (Latin square); two volunteers per hut. "
       "Only % printed; counts = round(% x n/100). Hut-nights: printed total / 'females caught/night' = 195/8.1 = 24 and 196/8.2 = 24; the paper does not say how many of the 4 huts each of the 2 arms occupied per night, "
       "so 24 may be trial nights rather than hut-nights (Nash/Churcher compilations list 12 nights). Deterrence not printed for trial 2 (196 vs 195 caught). PP not printed for trial 2. "
       "BFI defined on unfed mosquitoes but printed value = 1 - 3.7/68.6. Whether dead fed are counted is not stated. Paper is Mosha et al. 2008 Ann Trop Med Parasitol 102:367; Churcher Data 2 labels this trial 'Mosha et al 2009' (code 22): N_fed 134/7, N_exited 138/189 equal these derived counts.")
add(arm_id='P18', **MO, n_collected=196, n_v7_match='yes', fed_total=7, fed_denominator=196, fed_pct_printed=3.7, bfi_pct_printed=94.6,
    exited=189, exit_denominator=196, exit_pct_printed=96.3, d24_printed=23, mort_consistency='ok (only % printed: crude 11.8% x 196 = 23.1 -> 23)',
    quote_fed='Table 2 Olyset nets: Blood feeding (%) 3.7 (1.7-8.0)c; Inhibition of blood feeding (%) 94.6',
    quote_entry='Table 2 Olyset nets: No. of females caught 196; No. of females caught/night 8.2',
    quote_exit='Table 2 Olyset nets: Exophily (%) 96.3 (92.0-98.3)b',
    notes='Olyset Net (holed: six 4-cm holes per Methods for both trials). ' + MON)
add(arm_id='U12', **MO, n_collected=195, n_v7_match='yes', fed_total=134, fed_denominator=195, fed_pct_printed=68.6,
    exited=138, exit_denominator=195, exit_pct_printed=70.7, d24_printed=0, mort_consistency='ok (crude mortality 0.0%)',
    quote_fed='Table 2 Untreated sheet: Blood feeding (%) 68.6 (61.7-74.8)a',
    quote_entry='Table 2 Untreated sheet: No. of females caught 195; No. of females caught/night 8.1',
    quote_exit='Table 2 Untreated sheet: Exophily (%) 70.7 (63.8-76.7)a',
    notes='CONTROL IS AN UNTREATED BED SHEET, NOT A NET (\'compared with an untreated bed sheet\'), so feeding is unprotected-sleeper feeding, not holed-net feeding. ' + MON)

# ---------------- guillet2001 (Nash trial 27) ----------------
G = dict(trial='Nash trial 27', paper_id='guillet2001', location='Table 1 p108 (checked against page image; text layer is OCR)', species='An. gambiae s.s. Savanna (S) form (PCR), kdr',
         hut_nights=42, nights_flag='derived_design', fed_flag='count', fed_includes_dead='yes', exit_flag='count',
         exit_definition="'Exophily† ... †Verandah-trap collection'")
GN = ("Hut-nights: one unreplicated net per arm kept in the same hut throughout (no hut rotation; sleepers rotated nightly); collections 6 nights/week for 7 weeks; Results: '252 hut-nights of sampling (7 weeks x 6 days x 6 huts)' = 42 per arm, "
      "but Table 1 caption says 'totals from 36 hut-nights during 7 weeks'; 42 taken (Churcher Data 2 also 42). Feeding rate defined as 'proportion of blood-fed mosquitoes (alive or dead)'. "
      "Nets not stated to be holed. Churcher Data 2 'Guillet et al 2008' (code 67) matches all counts.")
add(arm_id='P43', **G, n_collected=69, n_v7_match='yes', deterrence_pct_printed=18, fed_total=4, fed_denominator=69, fed_pct_printed=5.8,
    bfi_pct_printed=56, exited=20, exit_denominator=69, exit_pct_printed=29, d24_printed=60, mort_consistency='ok (overall dead 60; immediate 57)',
    quote_fed='Table 1 PermaNet: Blood-fed rate 4 (5.8%) a,b; Reduction 56% a,b',
    quote_entry='Table 1 PermaNet: Total 69 a,b; Deterrency 18% a,b',
    quote_exit='Table 1 PermaNet: Exophily† 20 (29%)',
    notes="PermaNet (deltamethrin 50 mg/m2, first-generation PermaNet). 'Reduction' = reduction in blood-feeding vs untreated (BFI). Overall mortality printed '60 (85.5%)' where % is Abbott-corrected (crude 87.0%). " + GN)
add(arm_id='U24', **G, n_collected=84, n_v7_match='yes', fed_total=11, fed_denominator=84, fed_pct_printed=13.1,
    exited=31, exit_denominator=84, exit_pct_printed=37, d24_printed=8, mort_consistency='ok (overall dead 8; immediate 7)',
    quote_fed='Table 1 Untreated: Blood-fed rate 11 (13.1%) a',
    quote_entry='Table 1 Untreated: Total 84 a,b; Deterrency 0 a',
    quote_exit='Table 1 Untreated: Exophily† 31 (37.%) a',
    notes='Untreated polyester net. ' + GN)

# ---------------- trials ----------------
TC = "trial,paper_id,hut_design,n_huts,n_nights,sleepers_per_hut,rotation,collection,holding,species,quote,location,notes".split(',')
trials = [
 dict(trial='Nash trial 3', paper_id='asale2014', hut_design='Ethiopian local design: one room with window slits (entry only) and a large screened verandah trap on the back wall',
      n_huts=4, n_nights=40, sleepers_per_hut='2 (teams of two)', rotation='LLIN, untreated net and unsprayed hut rotated weekly between huts (3x3 Latin square, week x hut); DDT IRS hut fixed; sleeper teams rotated nightly',
      collection='06:00-07:00 from inside nets, floor, walls, ceiling and verandah trap; dead/alive; unfed/fed/half gravid/gravid', holding='24 h',
      species='An. arabiensis (An. gambiae s.l.)', quote="The trial was conducted for eight weeks or 40 nights.", location='Methods p4',
      notes="Also says 'lasted for four weeks from July 20th, 2011 to August 24th, 2011' (inconsistent with 8 weeks/40 nights). Asendabo, SW Ethiopia. Nets holed 6 x 4x4 cm."),
 dict(trial='Nash trial 4', paper_id='corbel2010', hut_design='West African: 4 entry baffles, single polyethylene/mesh veranda trap on back wall',
      n_huts=6, n_nights=72, sleepers_per_hut='1 (adult volunteer; number per hut not stated)', rotation='nets and volunteers rotated between huts daily, Latin square (two Latin squares)',
      collection='dawn: floor, exit traps, inside net; resting from walls/roof and exit traps; scored dead/alive and fed/unfed by location', holding='24 h (sugar)',
      species='An. gambiae s.l. (95% An. gambiae s.s. M, 5% An. arabiensis)', quote='72 nights collection (two Latin squares) were required in Malanville', location='Results p5; Additional files 1-3',
      notes='Malanville, Benin, Jul-Sep 2008. Six arms; all nets holed 6 x 4x4 cm.'),
 dict(trial='Nash trial 5', paper_id='corbel2010', hut_design='West African: 4 entry baffles, single veranda trap on back wall',
      n_huts=6, n_nights=36, sleepers_per_hut='1 (adult volunteer; number per hut not stated)', rotation='daily Latin square of nets and volunteers (one Latin square)',
      collection='as Malanville', holding='24 h (sugar)', species='An. gambiae s.s. (100%; S and M forms)',
      quote='Thirty-six night collections (one Latin square) were required in Vallée du Kou and Pitoa', location='Results p5; Additional files 1-3',
      notes='Vallee du Kou VK7, Burkina Faso, Sep-Nov 2007.'),
 dict(trial='Nash trial 6', paper_id='corbel2010', hut_design='West African: 4 entry baffles, single veranda trap on back wall',
      n_huts=6, n_nights=36, sleepers_per_hut='1 (adult volunteer; number per hut not stated)', rotation='daily Latin square of nets and volunteers (one Latin square)',
      collection='as Malanville', holding='24 h (sugar)', species='An. gambiae s.l. (95% An. arabiensis)',
      quote='Thirty-six night collections (one Latin square) were required in Vallée du Kou and Pitoa', location='Results p5; Additional files 1-3',
      notes='Pitoa, northern Cameroon, Jul-Sep 2008.'),
 dict(trial='Nash trial 7', paper_id='ketoh2018', hut_design='West African (concrete brick, single verandah trap)', n_huts=7, n_nights=98,
      sleepers_per_hut='1 (adult volunteer under each net)', rotation='treatment arms rotated weekly among huts (Latin square), 7 nets per arm one per night; sleepers rotated randomly nightly; two Latin squares',
      collection='morning: floor, veranda traps, inside net; resting from net, walls, roof, veranda traps; dead/alive, fed/unfed by location', holding='24 h (10% sugar)',
      species='An. gambiae s.l.', quote="corresponding to 98-night collections per hut", location='Methods p4; Table 5 p9',
      notes='Kolokope, Togo, 23 Jun-22 Aug and 20 Oct-19 Dec 2013. Nets holed 6 x 4x4 cm.'),
 dict(trial='Nash trial 8', paper_id='koudou2011', hut_design='West African (window slits, single veranda trap)', n_huts=6, n_nights=60,
      sleepers_per_hut='1 (five adult male volunteers for six huts, as printed)', rotation='arms rotated among huts weekly (Latin square); 5 nets per arm, one per night; sleepers rotated randomly nightly',
      collection='each morning from floor, walls, roof and exit (veranda) traps; dead/blood fed, alive/blood fed, dead/unfed, alive/unfed', holding='24 h (honey)',
      species='An. gambiae s.s.', quote='a total of 7,291 mosquitoes were collected during 360 man-nights by human volunteer sleepers in 6 huts', location='Methods p3-4; Results p4',
      notes='Yaokoffikro, Cote d Ivoire, Apr-Jul 2009; 12 weeks x 5 nights. NETS NOT HOLED; feeding not reported by arm.'),
 dict(trial='Nash trial 9', paper_id='kweka2017', hut_design='East African verandah-trap huts', n_huts=5, n_nights=25,
      sleepers_per_hut='1 (male volunteer)', rotation='5x5 Latin square, 5 nights per hut before rotating; 5 nets per arm; sleepers rotated nightly',
      collection='after dawn from floor, walls, veranda traps and inside nets; dead/alive, fed/unfed', holding='24 h (sugar)',
      species='An. gambiae s.l. (identified as An. arabiensis)', quote='A treatment was assigned to a particular hut for five nights before being rotated to the next hut.', location='Methods p3; Table 1 p6',
      notes='Mabogini, Lower Moshi, Tanzania. Nets holed 6 x 4x4 cm. Very low catches.'),
 dict(trial='Nash trial 10', paper_id='malima2013', hut_design='East African verandah-trap huts (WHO design: 2 cm eave gap, ceiling, two screened and two open verandas, window traps)', n_huts=5, n_nights=60,
      sleepers_per_hut='1 (adult male; five sleepers)', rotation='arms rotated twice through each hut (Latin square), 6 nights per hut; 6 nets per arm one per night; sleepers rotated nightly',
      collection='each morning dead and live from verandahs, room and window traps; screened verandah catch x2', holding='24 h (10% sugar)',
      species='An. gambiae and An. funestus (separate arms in data_v7)', quote='Data were collected for 60 nights.', location='Methods p4',
      notes="Zeneti, Muheza, Tanzania, May-Aug 2006. Results text says '66 nights of the trial'. Verandah counts doubled in all totals."),
 dict(trial='Nash trial 11', paper_id='malima2008', hut_design='East African verandah-trap huts (Smith design; two screened and two open verandahs, window exit traps)', n_huts=4, n_nights=40,
      sleepers_per_hut='2', rotation="5 arms rotated twice through 4 huts (Latin square), 5 nights per allocation, one arm dropping out each rotation; sleepers rotated nightly",
      collection='07:00 from inside net, window (exit) traps, veranda ceiling/walls/floor and room; screened verandah catch x2', holding='24 h (10% glucose)',
      species='An. gambiae and An. funestus (separate arms)', quote='The evaluation was run over 60 days ... rotated through each of the four huts twice using a Latin square design. A treatment was allocated to a hut for five consecutive nights', location='Methods p2',
      notes='Zeneti, Muheza, Tanzania, 20 Jun-3 Sep 2005. n_nights = hut-nights per arm derived (8 allocations x 5 nights); 60 trial days.'),
 dict(trial='Nash trial 12', paper_id='mosha2008', hut_design='East African verandah-trap huts (Smith 1965 design, concrete floor, moat; two open verandahs)', n_huts=4, n_nights=24,
      sleepers_per_hut='2', rotation='treatments plus control rotated in each of the four huts twice (Latin square); volunteers rotated nightly',
      collection='07:00 from inside net, window (exit) traps, verandah ceiling/walls/floor and inside hut', holding='24 h',
      species='An. arabiensis', quote='For both trial 1 and trial 2, the treatments plus control were rotated in each of the four huts twice, according to a Latin-square design.', location='Methods p369; Table 2 p372',
      notes='Trial 2 only (Olyset vs untreated bed sheet), Mabogini, Lower Moshi, Sep-Oct 2005. n_nights 24 derived from total / caught-per-night; huts per arm per night not stated (compilations: 12 nights).'),
 dict(trial='Nash trial 27', paper_id='guillet2001', hut_design='West African verandah-trap huts (entry via eaves, exit into verandah trap)', n_huts=6, n_nights=42,
      sleepers_per_hut='1', rotation='nets fixed in huts (no rotation of nets, to avoid contamination); sleepers changed huts nightly',
      collection='08:00 from hut and verandah trap; alive/dead and unfed/blood-fed', holding='24 h (honey)',
      species='An. gambiae s.s. Savanna form', quote='Mosquitoes collected from 252 hut-nights of sampling (7 weeks x 6 days x 6 huts)', location='Methods p107; Results p108',
      notes="Yaokoffikro, Cote d Ivoire, Jun-Aug 2000. Table 1 caption says 'totals from 36 hut-nights during 7 weeks' (inconsistent with 42)."),
]

with open(OUT + 'group_1_arms.csv', 'w', newline='', encoding='utf-8') as f:
    w = csv.DictWriter(f, fieldnames=COLS, quoting=csv.QUOTE_MINIMAL); w.writeheader(); [w.writerow(r) for r in rows]
with open(OUT + 'group_1_trials.csv', 'w', newline='', encoding='utf-8') as f:
    w = csv.DictWriter(f, fieldnames=TC, quoting=csv.QUOTE_MINIMAL); w.writeheader()
    for t in trials: w.writerow({c: t.get(c, 'NA') for c in TC})
print(len(rows), len(trials))
