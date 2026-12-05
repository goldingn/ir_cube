# One row per distinct trial x bioassay among the 51 rows of the Churcher
# 2024 fit (in_churcher2024_fit TRUE in Mosq-Net-Efficacy's file), with the
# hut arms that share it; sites.csv for irc_check.R (primary year and
# coordinates, plus +-1 year for Nash-estimated years and Yaokoffikro's
# printed 7°11'N).
import csv
src = "/tmp/claude-1000/-home-nick-Dropbox-github-ir-cube/3758563e-5d26-42fd-a78a-181608595268/scratchpad/churcher_check/data/mosqnetefficacy_bioassay_eht_with_churcher2024_fit_flag.csv"

stations = {
 "VK7": (-4.40, 11.40, "Bayili 2017 / Corbel 2010: 4°24'W, 11°24'N"),
 "VK5": (-4.4167, 11.40, "Ngufor 2014 PLoS One: 4°25'W, 11°24'N"),
 "Kolokope": (1.30, 7.7997, "Ketoh 2018: 07°47'59\"N, 01°18'00\"E"),
 "Cove": (2.30, 7.2333, "N'Guessan 2016: 7°14'N, 2°18'E"),
 "Yaokoffikro": (-5.0167, 7.6833, "Koffi 2012 prints 5°1'W, 7°11'N for a suburban village of Bouaké; 7°41'N used (Bouaké 7°41'N; 35 km S of M'Bé, Tchicaya 2014); 7°11'N run as variant"),
 "Yaokoffikro_7deg11": (-5.0167, 7.1833, "Koffi 2012 as printed (variant)"),
 "Tengrela": (-4.8244, 10.6522, "Tengréla 10°39'08\"N, 4°49'28\"W (Wikipedia; = our data's Tengrela records)"),
 "GilgelGibe": (37.2664, 7.8056, "Asale 2014: centroid of printed region"),
 "Malanville": (3.38, 11.87, "'11°87N; 03°38E' [sic] read as 11.87°N, 3.38°E (Corbel 2010, Pennetier 2013)"),
 "Pitoa": (13.5167, 9.35, "Corbel 2010: 9°21N; 13°31E"),
 "Tiassale": (-4.8333, 5.90, "Ngufor 2014 Malar J: 5°54'N; 4°50'W"),
 "Zeneti": (38.65, -5.2167, "Malima 2008/2013, Tungu 2010/2021: Zeneti, Muheza 5°13'S; 38°39'E"),
 "LowerMoshi": (37.3167, -3.3667, "KCMUCo Lower Moshi station 3°22'S; 37°19'E (Kitau 2014, Oxborough 2013); Mosha 2008 (Mabogini) and Kweka 2017 assumed the same station"),
}
site_station = {
 "GGDam_Ethopia": "GilgelGibe", "Malanville_Benin": "Malanville",
 "Pitoa_Cameroon": "Pitoa", "Kolokope_Togo": "Kolokope",
 "Yaokoffikro_Cotedivoire": "Yaokoffikro", "Yaokoffikro_CotedIvoire": "Yaokoffikro",
 "LowerMoshi_Tanzania": "LowerMoshi", "Mabogini_Tanzania": "LowerMoshi",
 "Zeneti_Tanzania": "Zeneti", "Muheza_Tanzania": "Zeneti",
 "Cove_Benin": "Cove", "Tiassale_Cotedivoire": "Tiassale",
 "Tengrela_BurkinaFaso": "Tengrela",
}
# VK: VK7 for trials 5 and 33, VK5 for 17, 18, 22
vk = {5: "VK7", 33: "VK7", 17: "VK5", 18: "VK5", 22: "VK5"}
# trial: (reference, year printed or None, extra years run as variants)
trials = {
 3: ("Asale 2014", 2011, []), 4: ("Corbel 2010", 2008, []),
 5: ("Corbel 2010", 2007, []), 6: ("Corbel 2010", 2008, []),
 7: ("Ketoh 2018", 2013, []), 8: ("Koudou 2011", 2009, []),
 9: ("Kweka 2017", None, []), 10: ("Malima 2013", 2006, []),
 11: ("Malima 2008", 2005, []), 12: ("Mosha 2008", None, []),
 13: ("N'Guessan 2016", None, []), 14: ("Ngufor 2014 Malar J", None, []),
 15: ("Ngufor 2017", 2015, []), 16: ("Ngufor 2016 STM", None, []),
 17: ("Ngufor 2014 PLoS One", 2011, []), 18: ("Ngufor 2014 PLoS One", 2011, []),
 21: ("Pennetier 2013", 2011, []), 22: ("Toé 2018", None, []),
 23: ("Toé 2018", None, []), 24: ("Tungu 2010", 2008, []),
 26: ("Tungu 2016 WHOPES", 2015, [2016]), 27: ("Guillet 2001", None, []),
 33: ("Bayili 2017", 2014, []), 34: ("Ngufor 2016 WHOPES (prob. dup. of 15)", None, []),
 35: ("Rowland unpublished / Tungu 2021", 2015, [2016]),
 36: ("Rowland unpublished", None, []), 37: ("Ngufor unpublished", None, []),
}
type_name = {"deltamethrin": "Deltamethrin", "permethrin": "Permethrin",
             "lambdacyhalothrin": "Lambda-cyhalothrin",
             "alphacypermethrin": "Alpha-cypermethrin",
             "pyrethroid": "Deltamethrin"}

rows = list(csv.DictReader(open(src)))
fit = [r for r in rows if r["in_churcher2024_fit"] == "TRUE"]
assert len(fit) == 51
groups = {}
for r in fit:
    t = int(r["Trial_code"])
    key_trial = "17/18" if t in (17, 18) else str(t)
    key = (key_trial, r["Bioassay_insecticide"], r["Bioassay_N_tested"],
           r["Bioassay_N_dead"], r["Species"])
    groups.setdefault(key, []).append(r)

eht, sites = [], []
for (trial, ins, n, died, species), rs in groups.items():
    t = int(rs[0]["Trial_code"])
    ref, yp, extra = trials[t]
    est = int(rs[0]["Est_Start"])
    st = vk.get(t, site_station.get(rs[0]["Site"]))
    lon, lat, csrc = stations[st]
    abbrev = {"deltamethrin": "delta", "permethrin": "perm",
              "lambdacyhalothrin": "lambda", "alphacypermethrin": "alpha",
              "pyrethroid": "pyr"}[ins]
    sp = "fun" if "funestus" in species else ""
    rid = f"T{trial.replace('/', '_')}_{abbrev}{'_' + sp if sp else ''}"
    primary = yp if yp is not None else est
    flags = []
    if "funestus" in species:
        flags.append("An. funestus: not modelled (IR cube is An. gambiae complex)")
    if ins == "pyrethroid":
        flags.append("bioassay insecticide unspecified ('pyrethroid'); compared with deltamethrin, the PermaNet AI")
    if t == 34:
        flags.append("probable duplicate of trial 15")
    if rs[0]["Bioassay_N_known"] == "0":
        flags.append("n imputed as 50")
    if yp is None:
        flags.append(f"year is Nash's estimate {est}")
    comparable = "funestus" not in species and ins != "pyrethroid"
    eht.append(dict(row_id=rid, trial=trial, reference=ref,
                    country=rs[0]["Country"], station=st,
                    bioassay_insecticide=ins, insecticide=type_name[ins],
                    conc=rs[0]["conc"], species=species, n=int(n),
                    n_imputed=rs[0]["Bioassay_N_known"] == "0", died=int(died),
                    m=round(100 * int(died) / int(n), 1),
                    arms=len(rs),
                    nets="; ".join(sorted(set(x["Net"] for x in rs))),
                    eht_dead_total="; ".join(f'{x["N_dead"]}/{x["N_total"]}' for x in rs),
                    hut=rs[0]["Hut"], year=primary,
                    year_source="printed" if yp is not None else "Nash Est",
                    nash_est=est, comparable=comparable, lon=lon, lat=lat,
                    coord_source=csrc, flags="; ".join(flags)))
    variants = [(primary, "primary")]
    if yp is None:
        variants += [(est - 1, "Est-1"), (est + 1, "Est+1")]
    variants += [(y, "second trial year") for y in extra]
    coords = [(st, lon, lat, "primary")]
    if st == "Yaokoffikro":
        lon2, lat2, _ = stations["Yaokoffikro_7deg11"]
        coords.append(("Yaokoffikro_7deg11", lon2, lat2, "printed 7°11'N"))
    for (cst, clon, clat, clabel) in coords:
        for (y, vlabel) in variants:
            vid = f"{rid}__{y}" + ("" if clabel == "primary" else "__7deg11")
            sites.append(dict(id=vid, row_id=rid, variant=vlabel,
                              coord_variant=clabel,
                              insecticide=type_name[ins], lon=clon, lat=clat,
                              year=y, n=int(n), died=int(died)))

with open("eht_rows.csv", "w", newline="") as f:
    w = csv.DictWriter(f, fieldnames=list(eht[0].keys()))
    w.writeheader(); w.writerows(eht)
with open("sites.csv", "w", newline="") as f:
    w = csv.DictWriter(f, fieldnames=list(sites[0].keys()))
    w.writeheader(); w.writerows(sites)
print(len(eht), "distinct bioassays;", sum(e["comparable"] for e in eht),
      "comparable;", len(sites), "site-years")
