# Hand-entered rows for time_points_primary.csv (phase 1). Values checked against the sources named in `source`.
# fields: trial, arm_id, paper, paper_arm, species, type, product, age_years, washes, n, d_imm, d24, d72, d24_status, source, notes
import os
NR = None
R = []
def add(trial, arm_id, paper, paper_arm, species, type_, product, age, washes, n, dimm, d24, d72, st, source, notes=""):
    R.append(dict(trial=trial, arm_id=arm_id or "", paper=paper, paper_arm=paper_arm, species=species, type=type_,
                  product=product, age_years=age, washes=washes, n=n, d_immediate=dimm, d24=d24, d72=d72,
                  d24_status=st, source=source, notes=notes))

# ---- Nash trial 13: N'Guessan 2016 PLoS One 11:e0165925 (PMC5112870), Cove 2014
s = "N'Guessan 2016 PLoS One: Table 2 (n); S1 Table pone.0165925.s001.xlsx summed by treat code (immdead, totdead)"
nt = ("24 h not reported: Methods hold 72 h only; dataset has immediate (immdead) and total dead only; Table 3 gives "
      "immediate share of all deaths. treat codes: 0 untreated, 1 IG2 15w, 2 IL 15w, 3 IL 20w, 4 IG2 20w, 5 IL 0w, 6 IG2 0w, 7 CFP CTN (by n vs Table 2)")
g = "An. gambiae s.l. females"
add("Nash trial 13","U13","nguessan2016","Untreated net",g,"untreated","untreated",0,0,673,18,NR,32,"not reported",s,
    nt+"; arms.csv d24 19 comes from Nash 2021 database, not printed in the paper (immediate 18)")
add("Nash trial 13","P20","nguessan2016","Interceptor LN 0w",g,"pyrethroid","Interceptor",0,0,631,100,NR,138,"not reported",s,
    nt+"; arms.csv d24 125 comes from Nash 2021/Churcher compilation, not printed in the paper (immediate 100)")
add("Nash trial 13","","nguessan2016","Interceptor LN 15w",g,"pyrethroid","Interceptor",0,15,799,84,NR,122,"not reported",s,nt)
add("Nash trial 13","","nguessan2016","Interceptor LN 20w",g,"pyrethroid","Interceptor",0,20,950,101,NR,145,"not reported",s,nt)
add("Nash trial 13","A2","nguessan2016","Interceptor G2 LN 0w",g,"dual","Interceptor G2",0,0,697,338,NR,467,"not reported",s,nt)
add("Nash trial 13","","nguessan2016","Interceptor G2 LN 15w",g,"dual","Interceptor G2",0,15,616,281,NR,420,"not reported",s,nt)
add("Nash trial 13","","nguessan2016","Interceptor G2 LN 20w",g,"dual","Interceptor G2",0,20,929,379,NR,567,"not reported",s,nt)

# ---- Nash trial 15: Ngufor 2017 Malar J 16:340 (PMC5559808), Cove 2015
s = "Ngufor 2017 Malar J: Table 1 (n), Table 3 (N dead after 24 h / 72 h)"
add("Nash trial 15","U15","ngufor2017","Control (untreated net)",g,"untreated","untreated",0,0,310,NR,8,16,"reported",s)
add("Nash trial 15","P23","ngufor2017","Interceptor LN",g,"pyrethroid","Interceptor",0,0,175,NR,20,45,"reported",s)
add("Nash trial 15","A3","ngufor2017","Interceptor G2 LN",g,"dual","Interceptor G2",0,0,251,NR,137,185,"reported",s,
    "chlorfenapyr IRS arms (alone, + Interceptor LN) not extracted: not net arms")

# ---- Nash trials 26, 35: Tungu 2021 Malar J 20:180 (PMC8033724), Muheza trials 1 and 2
s = "Tungu 2021 Malar J: Table 1 (total caught), Table 2 (total number dead 24, 72 h)"
f = "An. funestus"
for tr, rows in (("Nash trial 26", [("U23","Untreated net","untreated","untreated",0,139,13,29),
                                      ("P42","Interceptor LN 0w","pyrethroid","Interceptor",0,94,14,34),
                                      ("","Interceptor LN 20w","pyrethroid","Interceptor",20,97,14,33),
                                      ("A4","Interceptor G2 0w","dual","Interceptor G2",0,63,30,38),
                                      ("","Interceptor G2 20w","dual","Interceptor G2",20,133,66,92)]),
                 ("Nash trial 35", [("U27","Untreated net","untreated","untreated",0,111,12,14),
                                      ("P48","Interceptor LN 0w","pyrethroid","Interceptor",0,80,10,13),
                                      ("","Interceptor LN 20w","pyrethroid","Interceptor",20,78,13,14),
                                      ("A6","Interceptor G2 0w","dual","Interceptor G2",0,103,31,55),
                                      ("","Interceptor G2 20w","dual","Interceptor G2",20,86,14,42)])):
    for a,lab,ty,pr,w,n,d24,d72 in rows:
        add(tr,a,"tungu2021",("trial 1: " if tr=="Nash trial 26" else "trial 2: ")+lab,f,ty,pr,0,w,n,NR,d24,d72,"reported",s,
            "chlorfenapyr CTN arm not extracted (not a net type in arms.csv)")

# ---- dual_w1: Camara 2018 Parasite 25:42 (PMC6082037), M'be
s = ("Camara 2018 Parasite: Table 3 (n); Fig. 3 bar heights (immediate, 24 h, 72 h %, uncorrected) measured from the "
     "Europe PMC figure image, counts = round(% x n)")
nt = ("APPROXIMATE: no dead counts printed; % read from Fig. 3 (about +-1 point); checks: control 72 h 9.2% vs text 9%; "
      "IG2 corrected 72 h (89.2-9.2)/90.8 = 88% vs Table 3 87%")
for a,lab,ty,pr,w,n,p0,p24,p72 in [("U50","Control","untreated","untreated",0,611,3.6,7.0,9.2),
                                    ("D1","Interceptor unwashed","pyrethroid","Interceptor",0,255,13.5,15.5,19.7),
                                    ("","Interceptor 20 washes","pyrethroid","Interceptor",20,348,12.9,16.6,19.8),
                                    ("A1","Interceptor G2 unwashed","dual","Interceptor G2",0,305,80.6,83.8,89.2),
                                    ("","Interceptor G2 20 washes","dual","Interceptor G2",20,369,73.7,80.1,83.0)]:
    add("dual_w1",a,"camara2018",lab,"An. gambiae s.l. females",ty,pr,0,w,n,round(p0*n/100),round(p24*n/100),round(p72*n/100),
        "figure read",s,nt+f"; read % imm {p0}, 24 h {p24}, 72 h {p72}")

# ---- dual_w3: Syme 2023a Sci Rep 13:12141 (PMC10382523), Cove 2020-21
s = "Syme 2023 Sci Rep: Table 3 (total females caught, total 72 h mortality)"
nt = ("24 h not reported: Methods record delayed mortality every 24 h to 72 h, but Table 3, Fig. 3 and supplement "
      "Table S1 give 72 h only")
for a,lab,ty,pr,w,n,d72 in [("U51","Untreated net","untreated","untreated",0,541,13),
                             ("D8","PermaNet 2.0 unwashed","pyrethroid","PermaNet 2.0",0,490,113),
                             ("","PermaNet 2.0 washed 20x","pyrethroid","PermaNet 2.0",20,903,128),
                             ("Q45","PermaNet 3.0 unwashed","pbo","PermaNet 3.0",0,591,331),
                             ("","PermaNet 3.0 washed 20x","pbo","PermaNet 3.0",20,895,272),
                             ("A8","Interceptor G2 unwashed","dual","Interceptor G2",0,623,520),
                             ("","Interceptor G2 washed 20x","dual","Interceptor G2",20,669,501),
                             ("A9","PermaNet Dual unwashed","dual","PermaNet Dual",0,459,351),
                             ("","PermaNet Dual washed 20x","dual","PermaNet Dual",20,796,600)]:
    add("dual_w3",a,"syme2023a",lab,g,ty,pr,0,w,n,NR,NR,d72,"not reported",s,nt)

# ---- dual_w10, dual_w19: Sovegnon 2024 Malar J 23:209 (PMC11238393), Za-Kpota 2021
s = ("Sovegnon 2024 Malar J: Figshare dataset 10.6084/m9.figshare.26014042.v2 sheet 'EHT data' (one row per mosquito): "
     "n = rows, d72 = mortality.72hrs, d24 = longevity <= 1, immediate = longevity 0")
nt = ("d24 DERIVED from the published per-mosquito dataset: longevity = days alive after collection (Fig. 3 caption: day 0 = "
      "collection day), so dead by 24 h = longevity 0 or 1; the paper prints 72 h only. LRS season = trial 1, SRS = trial 2. "
      "Royal Guard arm not extracted")
for tr,a,lab,ty,pr,age,n,d0,d24,d72 in [
    ("dual_w10","U52","LRS UTN","untreated","untreated",0,325,2,2,167),
    ("dual_w10","D15","LRS IG1","pyrethroid","Interceptor",0,170,19,35,101),
    ("dual_w10","G25","LRS IG1.Aged","pyrethroid","Interceptor",2,235,20,35,164),
    ("dual_w10","A16","LRS IG2","dual","Interceptor G2",0,251,107,167,234),
    ("dual_w19","U53","SRS UTN","untreated","untreated",0,92,6,11,18),
    ("dual_w19","D24","SRS P2","pyrethroid","PermaNet 2.0",0,91,20,30,51),
    ("dual_w19","Q44","SRS P3","pbo","PermaNet 3.0",0,77,24,48,57),
    ("dual_w19","G38","SRS P3.Aged","pbo","PermaNet 3.0",2,122,38,70,92),
    ("dual_w19","A26","SRS IG2","dual","Interceptor G2",0,103,41,83,85),
    ("dual_w19","G26","SRS IG2.Aged","dual","Interceptor G2",2,108,39,62,82)]:
    extra = "; untreated 72 h mortality 51% (167/325)" if a=="U52" else ""
    add(tr,a,"sovegnon2024",lab,g,ty,pr,age,0,n,d0,d24,d72,"derived from dataset",s,nt+extra)

# ---- dual_w20: Agbevo 2024 Malar J 23:384 (PMC11656845) pooled new + aged; Fagbohoun 2026 PLOS GPH (6 m trial); Syme 2023b trial 1
s = "Agbevo 2024 Malar J: Additional file 1 Table S1 (N collected, N 24 h mortality, N 72 h mortality)"
for a,lab,ty,pr,age,n,d24,d72 in [("U54","Untreated net","untreated","untreated",0,3060,28,32),
    ("D25","Interceptor new","pyrethroid","Interceptor",0,1991,246,294),("G1","Interceptor 12 m","pyrethroid","Interceptor",1,774,112,130),
    ("G3","Interceptor 24 m","pyrethroid","Interceptor",2,797,103,134),("G5","Interceptor 36 m","pyrethroid","Interceptor",3,599,52,66),
    ("Q2","PermaNet 3.0 new","pbo","PermaNet 3.0",0,1708,579,627),("G29","PermaNet 3.0 12 m","pbo","PermaNet 3.0",1,795,149,162),
    ("G30","PermaNet 3.0 24 m","pbo","PermaNet 3.0",2,1127,156,179),("G31","PermaNet 3.0 36 m","pbo","PermaNet 3.0",3,682,84,125),
    ("A27","Interceptor G2 new","dual","Interceptor G2",0,2123,1113,1227),("G2","Interceptor G2 12 m","dual","Interceptor G2",1,627,207,228),
    ("G4","Interceptor G2 24 m","dual","Interceptor G2",2,858,255,269),("G6","Interceptor G2 36 m","dual","Interceptor G2",3,728,130,147)]:
    add("dual_w20",a,"agbevo2024",lab,g,ty,pr,age,0,n,NR,d24,d72,"reported",s,
        "new and untreated arms pooled over the three rounds 2021-2023; Royal Guard arms not extracted")
s = "Fagbohoun 2026 PLOS Glob Public Health 10.1371/journal.pgph.0005306: S2 Table (pgph.0005306.s002.docx, headed Table S1)"
nt = "24 h not reported: Methods 'Delayed mortality was recorded after 72 hours'; S2 Table and Fig. 4 give 72 h only"
for tr,rnd,rows in (("dual_w20","6 m trial",[("U55","Untreated net","untreated","untreated",0,241,4),("","MAGNet new","pyrethroid","MAGNet",0,257,37),
                       ("D27","Interceptor new","pyrethroid","Interceptor",0,118,21),("A29","Interceptor G2 new","dual","Interceptor G2",0,166,112),
                       ("G7","Interceptor G2 Mozambique 6 m","dual","Interceptor G2",0.5,141,78)]),
                    ("dual_w21","24 m trial",[("U57","Untreated net","untreated","untreated",0,268,2),("","MAGNet new","pyrethroid","MAGNet",0,648,125),
                       ("D28","Interceptor new","pyrethroid","Interceptor",0,200,38),("A30","Interceptor G2 new","dual","Interceptor G2",0,73,43),
                       ("G8","Interceptor G2 Mozambique 24 m","dual","Interceptor G2",2,214,83)])):
    for a,lab,ty,pr,age,n,d72 in rows:
        add(tr,a,"fagbohoun2026",rnd+": "+lab,g,ty,pr,age,0,n,NR,NR,d72,"not reported",s,
            nt+("; MAGNet arm not in arms.csv" if pr=="MAGNet" else ""))
s = "Syme 2023 Malar J 22:213 (PMC10362717): Table 3 trial 1 single nets (N, N dead 72 h)"
nt = ("24 h not reported: Methods record delayed mortality every 24 h to 72 h, Table 3 gives 72 h only; supplement has "
      "bioassays/tunnel tests only. Double-net combination arms not extracted")
for a,lab,ty,pr,n,d72 in [("U56","Untreated net","untreated","untreated",835,6),("D45","Interceptor","pyrethroid","Interceptor",352,79),
                           ("Q46","DuraNet Plus","pbo","DuraNet Plus",644,241),("A47","Interceptor G2","dual","Interceptor G2",309,253)]:
    add("dual_w20",a,"syme2023b","trial 1: "+lab,g,ty,pr,0,0,n,NR,NR,d72,"not reported",s,nt)

# ---- dual_w21: Syme 2025 Parasit Vectors 18 (PMC12010526) + Fagbohoun 24 m (above)
s = "Syme 2025 Parasit Vectors: Table 3 (N collected, N dead 72 h)"
nt = ("24 h not reported: Methods record delayed mortality every 24 h to 72 h with 72 h as endpoint; Table 3 gives 72 h only; "
      "supplement Tables S1-S5 are bioassays/chemistry. Royal Guard arms not extracted")
for a,lab,ty,pr,age,w,n,d72 in [("U58","Untreated net","untreated","untreated",0,0,882,9),
    ("D46","Interceptor new","pyrethroid","Interceptor",0,0,753,74),("","Interceptor washed 20x","pyrethroid","Interceptor",0,20,1522,148),
    ("G27","Interceptor field-aged 3 y","pyrethroid","Interceptor",3,0,706,75),
    ("Q47","PermaNet 3.0 new","pbo","PermaNet 3.0",0,0,504,163),("","PermaNet 3.0 washed 20x","pbo","PermaNet 3.0",0,20,1292,153),
    ("G39","PermaNet 3.0 field-aged 3 y","pbo","PermaNet 3.0",3,0,823,146),
    ("A48","Interceptor G2 new","dual","Interceptor G2",0,0,828,510),("","Interceptor G2 washed 20x","dual","Interceptor G2",0,20,1141,621),
    ("G28","Interceptor G2 field-aged 3 y","dual","Interceptor G2",3,0,850,163)]:
    add("dual_w21",a,"syme2025",lab,g,ty,pr,age,w,n,NR,NR,d72,"not reported",s,nt)

# ---- dual_w22, dual_w23: Kibondo 2022 Parasit Vectors 15:124 (PMC8996609)
s = "Kibondo 2022 Parasit Vectors: Additional file 3 (MOESM3 xlsx) sheet 'Hut', An. arabiensis, summed by nettype at timeperiod 24 and 72"
nt = "n = 72-h rows' total"
for a,lab,ty,pr,w,n,d24,d72,n24 in [("U59","Control","untreated","untreated",0,612,36,80,610),
    ("D29","Unw Inter","pyrethroid","Interceptor",0,620,129,219,621),("","Washed Inter","pyrethroid","Interceptor",20,1934,464,671,1935),
    ("A31","Unw InterG2","dual","Interceptor G2",0,690,314,359,690),("","Washed IntrG2","dual","Interceptor G2",20,1599,628,802,1599)]:
    add("dual_w22",a,"kibondo2022","main trial: "+lab,"An. arabiensis",ty,pr,0,w,n,NR,d24,d72,"reported",s,
        nt+(f"; 24-h rows total {n24}" if n24!=n else ""))
s = "Kibondo 2022 Parasit Vectors: Additional file 3 sheets 'Hut Design_5Nights-Clothcovered' / 'Hut Design_25 Nights' (72 h columns only)"
nt = ("24 h not reported: hut-design experiments 'held for 72 h' (Methods) and the dataset sheets carry 72 h columns only. "
      "exit-trap huts, summed by hut_type x specie x nettype (tot72hr, dead72)")
for tr,exp,sp,rows in (("dual_w22","design 1 exit-trap huts","An. arabiensis",[("U60","Control","untreated","untreated",0,48,1),("D30","Interceptor","pyrethroid","Interceptor",0,61,8),
                         ("","Interceptor 20x","pyrethroid","Interceptor",20,107,10),("A32","Interceptor G2","dual","Interceptor G2",0,20,6),("","Interceptor G2 20x","dual","Interceptor G2",20,58,19)]),
                       ("dual_w22","design 2 exit-trap huts","An. arabiensis",[("U61","Control","untreated","untreated",0,469,195),("D31","Interceptor","pyrethroid","Interceptor",0,523,274),
                         ("","Interceptor 20x","pyrethroid","Interceptor",20,452,227),("A33","Interceptor G2","dual","Interceptor G2",0,390,272),("","Interceptor G2 20x","dual","Interceptor G2",20,637,366)]),
                       ("dual_w23","design 2 exit-trap huts","An. funestus",[("U62","Control","untreated","untreated",0,22,6),("D32","Interceptor","pyrethroid","Interceptor",0,12,2),
                         ("","Interceptor 20x","pyrethroid","Interceptor",20,21,3),("A34","Interceptor G2","dual","Interceptor G2",0,12,6),("","Interceptor G2 20x","dual","Interceptor G2",20,7,1)])):
    for a,lab,ty,pr,w,n,d72 in rows:
        add(tr,a,"kibondo2022",exp+": "+lab,sp,ty,pr,0,w,n,NR,NR,d72,"not reported",s,nt)

# ---- dual_w24, dual_w25: Lissenden 2025 Malar J (PMC11792574)
s = "Lissenden 2025 Malar J: Additional file 2 (MOESM2 csv, per night) summed by study x ITNAI, treatment 'fully treated'/'untreated' (dead_0, dead_24, dead_72, total)"
nt = "roof-only, sides-only and combined-roof arms not extracted (partly treated nets)"
for tr,st,rows in (("dual_w24","CSRS IG2",[("U63","untreated","untreated","untreated",2538,0,0,2),("D33","Interceptor LN","pyrethroid","Interceptor",804,234,263,304),
                                            ("A35","Interceptor G2","dual","Interceptor G2",650,523,556,576)]),
                   ("dual_w25","NIMR IG2",[("U64","untreated","untreated","untreated",2331,39,51,63),("D34","Interceptor LN","pyrethroid","Interceptor",1218,53,71,89),
                                            ("A36","Interceptor G2","dual","Interceptor G2",1202,106,149,191)])):
    for a,lab,ty,pr,n,d0,d24,d72 in rows:
        add(tr,a,"lissenden2025",st+": "+lab,"An. gambiae (dataset label)",ty,pr,0,0,n,d0,d24,d72,"reported",s,nt)

# ---- dual_w26, dual_w27: Martin 2024 PLOS GPH (pgph.0002586), Welamasonga
s = ("Martin 2024 PLOS Glob Public Health: S1 Data (pgph.0002586.s002.dta) summed by round (huttrialno 1-4 = 12 m, 5,6,7,9 = 24 m, "
     "10,11,13,15 = 36 m), nettype and netage; dead columns cumulative (gadead0/24/72, fudead0/24/72)")
nt = "std_interceptor = new Interceptor positive control (not in arms.csv); Royal Guard arms not extracted"
import csv
ms = list(csv.DictReader(open(os.path.join(os.environ.get("HUT_DIR", "analysis/hut_model"), 'time_points/work/martin_sums.csv'))))
ids = {("gambiae","12m","untreated",0):"U65",("gambiae","24m","untreated",0):"U66",("gambiae","36m","untreated",0):"U67",
       ("funestus","12m","untreated",0):"U68",("funestus","24m","untreated",0):"U69",("funestus","36m","untreated",0):"U70",
       ("gambiae","12m","interceptor",0):"D35",("gambiae","24m","interceptor",0):"D37",("gambiae","36m","interceptor",0):"D39",
       ("funestus","12m","interceptor",0):"D36",("funestus","24m","interceptor",0):"D38",("funestus","36m","interceptor",0):"D40",
       ("gambiae","12m","interceptorG2",0):"A37",("gambiae","24m","interceptorG2",0):"A39",("gambiae","36m","interceptorG2",0):"A41",
       ("funestus","12m","interceptorG2",0):"A38",("funestus","24m","interceptorG2",0):"A40",("funestus","36m","interceptorG2",0):"A42",
       ("gambiae","12m","olysetplus",0):"Q26",("gambiae","24m","olysetplus",0):"Q28",("gambiae","36m","olysetplus",0):"Q30",
       ("funestus","12m","olysetplus",0):"Q25",("funestus","24m","olysetplus",0):"Q27",("funestus","36m","olysetplus",0):"Q29",
       ("gambiae","12m","interceptor",12):"G9",("gambiae","24m","interceptor",24):"G13",("gambiae","36m","interceptor",36):"G17",
       ("funestus","12m","interceptor",12):"G10",("funestus","24m","interceptor",24):"G14",("funestus","36m","interceptor",36):"G18",
       ("gambiae","12m","interceptorG2",12):"G11",("gambiae","24m","interceptorG2",24):"G15",("gambiae","36m","interceptorG2",36):"G19",
       ("funestus","12m","interceptorG2",12):"G12",("funestus","24m","interceptorG2",24):"G16",("funestus","36m","interceptorG2",36):"G20",
       ("gambiae","12m","olysetplus",12):"G32",("gambiae","24m","olysetplus",24):"G34",("gambiae","36m","olysetplus",36):"G36",
       ("funestus","12m","olysetplus",12):"G33",("funestus","24m","olysetplus",24):"G35",("funestus","36m","olysetplus",36):"G37"}
tmap = {"untreated":("untreated","untreated"),"interceptor":("pyrethroid","Interceptor"),"std_interceptor":("pyrethroid","Interceptor"),
        "interceptorG2":("dual","Interceptor G2"),"olysetplus":("pbo","Olyset Plus")}
for sp,trial,pre in (("gambiae","dual_w26","ga"),("funestus","dual_w27","fu")):
    for r in ms:
        if r["nettype"]=="royalguard": continue
        age = int(r["netage"]); key=(sp,r["round"],r["nettype"],age)
        ty,pr = tmap[r["nettype"]]
        lab = f"{r['round']} round: {r['nettype']} netage {age}" + (" (t0 net)" if age==0 and r["nettype"] in ("interceptor","interceptorG2","olysetplus") else "")
        add(trial, ids.get(key,""), "martin2024a", lab, "An. "+sp+" s.l. females", ty, pr, age/12, 0, int(r[pre+"_n"]),
            int(r[pre+"_d0"]), int(r[pre+"_d24"]), int(r[pre+"_d72"]), "reported", s, nt if r["nettype"]=="std_interceptor" else "")

# ---- dual_w28, dual_w29: Oruni 2026 Sci Rep (s41598-025-34493), Mayuge 2023
s = "Oruni 2026 Sci Rep: Table 1 (holding time per arm), Tables 2 (An. funestus) and 3 (An. gambiae): total caught, overall and immediate mortality %"
nt = ("counts DERIVED = round(% x n); each arm scored at one holding time only (Table 1): Interceptor, PermaNet 3.0, Olyset Plus 24 h, "
      "IG2 72 h, control '24 h-72 h' (time of its printed mortality not stated). Royal Guard not extracted")
for tr,sp,rows in (("dual_w28","An. funestus s.l. females",[("U71","Control","untreated","untreated",343,6.4,None,13.4,"ctl"),
                       ("D41","Interceptor","pyrethroid","Interceptor",211,15.6,25.6,None,""),("A43","Interceptor G2","dual","Interceptor G2",177,57.6,None,70.6,""),
                       ("Q38","PermaNet 3.0","pbo","PermaNet 3.0",187,21.9,31.0,None,""),("Q39","Olyset Plus","pbo","Olyset Plus",166,30.7,36.1,None,"")]),
                   ("dual_w29","An. gambiae s.l. females",[("U72","Control","untreated","untreated",86,16.3,None,23.3,"ctl"),
                       ("D42","Interceptor","pyrethroid","Interceptor",44,18.2,25.0,None,""),("A44","Interceptor G2","dual","Interceptor G2",38,52.6,None,63.2,""),
                       ("Q40","PermaNet 3.0","pbo","PermaNet 3.0",44,50.0,61.4,None,""),("Q41","Olyset Plus","pbo","Olyset Plus",40,45.0,50.0,None,"")])):
    for a,lab,ty,pr,n,pim,p24,p72,c in rows:
        dd = lambda p: None if p is None else round(p*n/100)
        st = "reported (24 h only)" if p24 is not None else "not reported"
        extra = "; control overall mortality entered as 72 h (as arms.csv); its time point is not stated" if c else ""
        add(tr,a,"oruni2026",lab,sp,ty,pr,0,0,n,dd(pim),dd(p24),dd(p72),st,s,nt+extra+(f"; 72 h not reported for this arm" if p72 is None else ""))

# ---- dual_w30, dual_w31: Sanou 2026 preprint (Research Square; Europe PMC PPR1172284)
s = "Sanou 2026 (preprint, Europe PMC PPR1172284): Supplementary Table 1 (Dead_24h, Cum_dead_72h, Number collected), image in supplement PDF read visually"
nt = ("pooled 2019-2021 by site; Dead_24h defined as 'count of dead within 24 h post collection' (whether it includes "
      "immediate deaths is not stated; assumed cumulative). Royal Guard arms not extracted")
for tr,site,rows in (("dual_w30","Tengrela",[("U73","UT","untreated","untreated",0,0,3004,199,263),("D43","IG1_unw","pyrethroid","Interceptor",0,0,1098,119,165),
                        ("G21","IG1_aged","pyrethroid","Interceptor",2,0,1166,134,224),("A45","IG2_unw","dual","Interceptor G2",0,0,1880,573,670),
                        ("","IG2_w","dual","Interceptor G2",0,20,1090,195,220),("G22","IG2_aged","dual","Interceptor G2",2,0,1845,225,346)]),
                     ("dual_w31","Tiefora",[("U74","UT","untreated","untreated",0,0,1098,93,114),("D44","IG1_unw","pyrethroid","Interceptor",0,0,431,77,115),
                        ("G23","IG1_aged","pyrethroid","Interceptor",2,0,424,33,88),("A46","IG2_unw","dual","Interceptor G2",0,0,475,192,263),
                        ("","IG2_w","dual","Interceptor G2",0,20,298,124,143),("G24","IG2_aged","dual","Interceptor G2",2,0,443,76,146)])):
    for a,lab,ty,pr,age,w,n,d24,d72 in rows:
        add(tr,a,"sanou2026",site+": "+lab,"An. gambiae s.l.",ty,pr,age,w,n,NR,d24,d72,"reported",s,nt)

# ---- dual_w32: Tchouakui 2023 Infect Dis Poverty 12:81 (PMC10463949), Elende
s = "Tchouakui 2023 Infect Dis Poverty: Additional file 2 Table S1 (Females caught, Immediate Mortality, Overall Mortality 72h)"
nt = ("24 h not reported: Fig. 6 caption says 24 h and 72 h but plots immediate and overall (72 h) only; Table S1 has immediate "
      "and 72 h only. Royal Guard arms not extracted")
for a,lab,ty,pr,w,n,d0,d72 in [("U75","Control 1","untreated","untreated",0,213,6,13),("D47","RS 0W","pyrethroid","Royal Sentry",0,253,19,46),
    ("","RS 20W","pyrethroid","Royal Sentry",20,248,35,54),("Q48","P3.0 0W","pbo","PermaNet 3.0",0,104,43,56),("","P3.0 20W","pbo","PermaNet 3.0",20,106,40,50),
    ("A49","IG2 0W","dual","Interceptor G2",0,221,87,194),("","IG2 20W","dual","Interceptor G2",20,187,76,104)]:
    add("dual_w32",a,"tchouakui2023",lab,"An. funestus s.l. females",ty,pr,0,w,n,d0,NR,d72,"not reported",s,nt)

# ---- dual_w33: Zahouli 2023 Malar J 22:36 (PMC9893697), Tiassale
s = "Zahouli 2023 Malar J: Table 1 (total caught; dead morning; total dead after 24 h; total dead after 72 h)"
for a,lab,ty,pr,w,n,d0,d24,d72 in [("U76","Untreated net","untreated","untreated",0,519,1,2,3),
    ("A50","PermaNet Dual (A) unwashed","dual","PermaNet Dual",0,421,372,386,392),("A51","PermaNet Dual (B) unwashed","dual","PermaNet Dual",0,381,338,349,351),
    ("","PermaNet Dual (B) washed","dual","PermaNet Dual",20,612,509,542,544),("Q58","PermaNet 3.0 unwashed","pbo","PermaNet 3.0",0,326,153,163,164),
    ("","PermaNet 3.0 washed","pbo","PermaNet 3.0",20,558,157,179,189),("D48","PermaNet 2.0 unwashed","pyrethroid","PermaNet 2.0",0,381,56,69,72),
    ("","PermaNet 2.0 washed","pyrethroid","PermaNet 2.0",20,669,133,157,167)]:
    add("dual_w33",a,"zahouli2023",lab,g,ty,pr,0,w,n,d0,d24,d72,"reported",s)
