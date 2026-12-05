# Builds eht_rows.csv (one row per trial x bioassay insecticide, m < 30%,
# from churcher_check/report_literature.md section 5 and its data/q5_*.csv)
# and sites.csv (one row per row x year x coordinate variant) for irc_check.R.
import csv, os
src = "/tmp/claude-1000/-home-nick-Dropbox-github-ir-cube/3758563e-5d26-42fd-a78a-181608595268/scratchpad/churcher_check/data/"

# stations: lon, lat (decimal degrees) and where they come from
stations = {
 "VK7": (-4.40, 11.40, "Bayili 2017 / Corbel 2010: 4°24'W, 11°24'N (Corbel prints E; W intended)"),
 "VK5": (-4.4167, 11.40, "Ngufor 2014 PLoS One: 4°25'W, 11°24'N"),
 "Kolokope": (1.30, 7.7997, "Ketoh 2018: 07°47'59\"N, 01°18'00\"E"),
 "Cove": (2.30, 7.2333, "N'Guessan 2016: 7°14'N, 2°18'E"),
 "Yaokoffikro": (-5.0167, 7.6833, "Koffi et al. 2012 Parasit Vectors 5:68 prints 5°1'W, 7°11'N for 'a suburban village of Bouaké'; Bouaké is at 7°41'N and Tchicaya et al. 2014 Malar J 13:332 place Yaokoffikro 35 km south of M'Bé (7.97°N), so 7°41'N (typo in 7°11') is used; 7°11'N run as a sensitivity variant"),
 "Yaokoffikro_7deg11": (-5.0167, 7.1833, "Koffi et al. 2012 as printed: 5°1'W, 7°11'N (sensitivity)"),
 "Tengrela": (-4.8244, 10.6522, "Tengréla village 10°39'08\"N, 4°49'28\"W (Wikipedia/GeoNames; matches the 30 Tengrela records in our data, 10.6519, -4.8244)"),
 "GilgelGibe": (37.2664, 7.8056, "Asale 2014: centroid of the printed region 7°42'50\"-7°53'50\"N, 37°11'22\"-37°20'36\"E"),
 "Malanville": (3.38, 11.87, "Pennetier 2013 / Corbel 2010 print '11°87N; 03°38E' [sic]; read as decimal 11.87°N, 3.38°E (Malanville town; matches our data 11.857-11.867, 3.379-3.384)"),
 "Lupiro": (36.670, -8.385, "Okumu et al. 2012 PLoS One 7:e30967 (Ifakara huts): Lupiro village 8.385°S, 36.670°E"),
 "LowerMoshi": (37.3167, -3.3667, "Kitau 2014 / Oxborough 2013: Lower Moshi 3°22'S, 37°19'E"),
}

# rows: (row_id, trial, reference, country, station, insecticide, conc, species,
#        n, n_imputed, died, eht, years_printed or None, est_year, note)
rows = [
 ("T33_delta", "33", "Bayili 2017", "Burkina Faso", "VK7", "Deltamethrin", 0.05, "An. gambiae s.l.", 113, False, 0, "112/519", 2014, None, ""),
 ("T33_perm", "33", "Bayili 2017", "Burkina Faso", "VK7", "Permethrin", 0.75, "An. gambiae s.l.", 114, False, 2, "112/519", 2014, None, ""),
 ("T7_lambda", "7", "Ketoh 2018", "Togo", "Kolokope", "Lambda-cyhalothrin", 0.05, "An. gambiae s.l.", 85, False, 1, "224/389", 2013, None, ""),
 ("T7_perm", "7", "Ketoh 2018", "Togo", "Kolokope", "Permethrin", 0.75, "An. gambiae s.l.", 80, False, 6, "224/389", 2013, None, ""),
 ("T7_delta", "7", "Ketoh 2018", "Togo", "Kolokope", "Deltamethrin", 0.05, "An. gambiae s.l.", 74, False, 11, "224/389", 2013, None, ""),
 ("T17_18_delta", "17/18", "Ngufor 2014 PLoS One", "Burkina Faso", "VK5", "Deltamethrin", 0.05, "An. gambiae s.s.", 100, False, 2, "25/42; 32/72", 2011, None, "two trials share one bioassay"),
 ("T22_delta", "22", "Toé 2018", "Burkina Faso", "VK5", "Deltamethrin", 0.05, "An. gambiae s.l.", 163, False, 4, "454/1458; 424/1457; 384/1075", None, 2014, "three nets share one bioassay"),
 ("T22_perm", "22", "Toé 2018", "Burkina Faso", "VK5", "Permethrin", 0.75, "An. gambiae s.l.", 153, False, 8, "454/1458; 424/1457; 384/1075", None, 2014, "three nets share one bioassay"),
 ("T32_perm", "32", "Darriet 1999", "Côte d'Ivoire", "Yaokoffikro", "Permethrin", 1.0, "An. gambiae s.s.", 50, True, 2, "123/307; 118/211", None, 1997, "permethrin 1% (model: modal dose 0.75%); two CTN arms share one bioassay"),
 ("T13_perm", "13", "N'Guessan 2016", "Benin", "Cove", "Permethrin", 0.75, "An. gambiae s.l.", 50, True, 4, "125/631", None, 2012, ""),
 ("T13_delta", "13", "N'Guessan 2016", "Benin", "Cove", "Deltamethrin", 0.05, "An. gambiae s.l.", 50, True, 6, "125/631", None, 2012, ""),
 ("T37_perm", "37", "Ngufor unpublished", "Benin", "Cove", "Permethrin", 0.75, "An. gambiae s.l.", 100, False, 8, "206/937", None, 2018, "Mosq-Net-Efficacy unpublished row"),
 ("T37_delta", "37", "Ngufor unpublished", "Benin", "Cove", "Deltamethrin", 0.05, "An. gambiae s.l.", 100, False, 12, "206/937", None, 2018, "Mosq-Net-Efficacy unpublished row"),
 ("T15_perm", "15", "Ngufor 2017", "Benin", "Cove", "Permethrin", 0.75, "An. gambiae s.l.", 100, False, 8, "20/175", 2015, None, ""),
 ("T15_delta", "15", "Ngufor 2017", "Benin", "Cove", "Deltamethrin", 0.05, "An. gambiae s.l.", 100, False, 10, "20/175", 2015, None, ""),
 ("T34_perm", "34", "Ngufor 2016 WHOPES", "Benin", "Cove", "Permethrin", 0.75, "An. gambiae s.l.", 50, True, 4, "19/175", None, 2015, "probable duplicate of trial 15"),
 ("T34_delta", "34", "Ngufor 2016 WHOPES", "Benin", "Cove", "Deltamethrin", 0.05, "An. gambiae s.l.", 50, True, 5, "19/175", None, 2015, "probable duplicate of trial 15"),
 ("T8_delta", "8", "Koudou 2011", "Côte d'Ivoire", "Yaokoffikro", "Deltamethrin", 0.05, "An. gambiae s.s.", 50, True, 5, "110/317", 2009, None, "paper 10.6%"),
 ("T16_perm", "16", "Ngufor 2016 STM", "Benin", "Cove", "Permethrin", 0.75, "An. gambiae", 100, False, 10, "1228/3804", None, 2010, ""),
 ("T23_perm", "23", "Toé 2018", "Burkina Faso", "Tengrela", "Permethrin", 0.75, "An. gambiae s.l.", 101, False, 14, "179/922; 94/626; 173/859", None, 2014, "three nets share one bioassay"),
 ("T3_delta", "3", "Asale 2014", "Ethiopia", "GilgelGibe", "Deltamethrin", 0.05, "An. arabiensis", 80, False, 15, "247/426", 2011, None, "East hut; site is a region centroid"),
 ("T21_perm", "21", "Pennetier 2013", "Benin", "Malanville", "Permethrin", 0.75, "An. gambiae s.l.", 100, False, 22, "40/96", 2011, None, ""),
 ("T25_lambda", "25", "Moore 2016 WHOPES", "Tanzania", "Lupiro", "Lambda-cyhalothrin", 0.05, "An. arabiensis", 50, True, 11, "108/1070", None, 2015, "Ifakara hut; in no fit"),
 ("T5_delta", "5", "Corbel 2010", "Burkina Faso", "VK7", "Deltamethrin", 0.05, "An. gambiae s.s.", 100, False, 23, "146/329; 302/1056", 2007, None, "PermaNet 2.0 and CTN arms share one bioassay"),
 ("T1_delta", "1", "Agossa 2014", "Benin", "Malanville", "Deltamethrin", 0.05, "An. gambiae s.s.", 97, False, 23, "304/676", 2012, 2010, "bioassay printed as 2012; Nash Est 2010 run as a variant"),
 ("T9_delta", "9", "Kweka 2017", "Tanzania", "LowerMoshi", "Deltamethrin", 0.05, "An. gambiae s.l.", 100, False, 29, "6/10", None, 2013, "East hut; Mabogini village"),
 ("T9_perm", "9", "Kweka 2017", "Tanzania", "LowerMoshi", "Permethrin", 0.75, "An. gambiae s.l.", 100, False, 29, "6/10", None, 2013, "East hut; Mabogini village"),
 ("K2014_perm", "C2016-2", "Kitau 2014 (Churcher 2016 only)", "Tanzania", "LowerMoshi", "Permethrin", None, "An. arabiensis", 100, False, 17, "90/288", 2012, None, "NOT a discriminating-dose test: 3-min ball bioassay on Olyset netting; not comparable"),
]

eht = []
sites = []
for (rid, trial, ref, country, st, ins, conc, sp, n, imp, died, h, yp, est, note) in rows:
    lon, lat, csrc = stations[st]
    primary = yp if yp is not None else est
    year_source = "printed" if yp is not None else "Nash Est"
    eht.append(dict(row_id=rid, trial=trial, reference=ref, country=country,
                    station=st, insecticide=ins, conc=conc, species=sp, n=n,
                    n_imputed=imp, died=died, m=round(100 * died / n, 1),
                    eht_dead_total=h, year=primary, year_source=year_source,
                    nash_est=est, lon=lon, lat=lat, coord_source=csrc, note=note))
    variants = [(primary, "primary")]
    if yp is None:
        variants += [(est - 1, "Est-1"), (est + 1, "Est+1")]
    elif est is not None and est != yp:
        variants += [(est, "Nash Est")]
    coords = [(st, lon, lat)]
    if st == "Yaokoffikro":
        coords.append(("Yaokoffikro_7deg11",) + stations["Yaokoffikro_7deg11"][:2])
    for (cst, clon, clat) in coords:
        for (y, vlabel) in variants:
            vid = f"{rid}__{y}" + ("" if cst == st else "__7deg11")
            sites.append(dict(id=vid, row_id=rid, variant=vlabel,
                              coord_variant=("printed 7°11'N" if cst != st else "primary"),
                              insecticide=ins, lon=clon, lat=clat, year=y,
                              n=n, died=died))

with open("eht_rows.csv", "w", newline="") as f:
    w = csv.DictWriter(f, fieldnames=list(eht[0].keys()))
    w.writeheader(); w.writerows(eht)
with open("sites.csv", "w", newline="") as f:
    w = csv.DictWriter(f, fieldnames=list(sites[0].keys()))
    w.writeheader(); w.writerows(sites)
print(len(eht), "rows;", len(sites), "site-years")
