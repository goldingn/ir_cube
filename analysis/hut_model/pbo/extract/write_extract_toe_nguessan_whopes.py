# Write the PBO extraction CSVs for toe2018, nguessan2010 and the three WHOPES reports.
import csv, os

OUT = os.path.join(os.environ.get("HUT_DIR", "analysis/hut_model"), "pbo/extract")
ARM_COLS = ("key,first_author,pub_year,doi,trial_id,country,site,latitude,longitude,coord_source,"
            "trial_start,trial_end,hut_design,host,species,net_label,net_product,net_class,pyrethroid,"
            "insecticides,pbo_panels,wash_status,n_washes_or_months,n_total,n_dead_24h,n_dead_72h,"
            "mort_24h_pct,mort_72h_pct,counts_source,counts_exact,notes").split(",")
BIO_COLS = ("key,trial_id,site,latitude,longitude,collect_start,collect_end,species,stage_generation,test,"
            "insecticide,concentration,dose_multiplier,synergist,n_tested,n_dead,pct_mortality,"
            "mortality_time_h,counts_source,counts_exact,notes").split(",")


def write(name, cols, rows):
    with open(os.path.join(OUT, name), "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=cols, quoting=csv.QUOTE_MINIMAL, lineterminator="\n")
        w.writeheader()
        for r in rows:
            missing = set(cols) - set(r)
            extra = set(r) - set(cols)
            assert not extra, (name, extra)
            w.writerow({c: (("" if c in ("latitude", "longitude", "coord_source") else "NA") if r.get(c) is None else r.get(c)) for c in cols})


def arm(base, **kw):
    r = dict(base)
    r.update(kw)
    for c in ARM_COLS:
        r.setdefault(c, None)
    return r


def bio(base, **kw):
    r = dict(base)
    r.update(kw)
    for c in BIO_COLS:
        r.setdefault(c, None)
    return r


def derive(pct, n):
    return int(round(pct * n / 100.0 + 1e-9))


# ---------------------------------------------------------------- toe2018
toe_common = dict(key="toe2018", first_author="Toe", pub_year=2018, doi="10.1111/mve.12316",
                  country="Burkina Faso", coord_source="paper", trial_start="2014-09", trial_end="2014-10",
                  hut_design="West African", host="human",
                  species="An. gambiae s.l. (An. coluzzii the only species identified by PCR, 80 specimens)",
                  wash_status="unwashed", n_washes_or_months="0")
toe_note = ("Mosquitoes counted: all female An. gambiae s.l. collected each morning from under the net, inside the hut "
            "and the exit veranda; live ones held 24 h; analysis mortality = immediate + 24 h delayed (72 h not reported). "
            "6 huts per station, 6 arms (untreated net not extracted); male volunteer sleepers under the nets 20:00-05:00, "
            "6 nights a week, Latin-square rotation of sleepers, nets and huts; 36 days, 8 Sep-22 Oct 2014; nets unwashed, "
            "6 holes of 4 x 4 cm. Per-arm dead counts are only in Table S2/S3 (Wiley Supporting Information), NOT OBTAINED "
            "(Wiley site refused scripted access); the main text gives only both-site pooled model values (mortality 9.5% "
            "untreated to 46.1% PermaNet 3.0, Table S4; mortality OR vs same-maker non-PBO net 2.45 PermaNet 3.0, 2.1 "
            "Olyset Plus). n_total is copied from the Cochrane review (Toe 2018 listed there as 'published and "
            "unpublished data'). Paper read from the open CC-BY copy at edoc.unibas.ch (lit/toe2018).")
cochrane_src = ("n_total cited: Gleave et al. 2021 Cochrane Database Syst Rev CD012776 (PMC8142305) Table 7 "
                "'Total number in ITN hut'; dead counts in Toe 2018 Table S2 (not obtained)")
sites = {
    "VK5": dict(trial_id="toe2018_VK5_2014",
                site="Vallee du Kou 5 (VK5), near Bobo-Dioulasso (IRSS/Centre MURAZ station)",
                latitude=11.65, longitude=-4.6833),
    "Tengrela": dict(trial_id="toe2018_Tengrela_2014",
                     site="Tengrela, near Banfora (CNRFP station), about 120 km from VK5",
                     latitude=10.6667, longitude=-4.8333),
}
coord_note = {
    "VK5": " Coordinates converted from printed 11 deg 39' N, 04 deg 41' W; other reports put Vallee du Kou at about "
           "11 deg 24' N, so the printed latitude may be a typo.",
    "Tengrela": " Coordinates converted from printed 10 deg 40' N, 04 deg 50' W.",
}
nets = [
    ("Olyset Net", "Olyset Net", "pyrethroid-only", "permethrin",
     "permethrin 8.6 x 10^-4 kg/m2 incorporated into polyethylene (Table 1, as printed)", ""),
    ("Olyset Plus", "Olyset Plus", "pyrethroid-PBO", "permethrin",
     "permethrin 8.6 x 10^-4 kg/m2 + PBO 4.3 x 10^-4 kg/m2 incorporated into polyethylene (Table 1)", "all"),
    ("PermaNet 2.0", "PermaNet 2.0", "pyrethroid-only", "deltamethrin",
     "deltamethrin 5.5 x 10^-5 kg/m2 coated on polyester (Table 1)", ""),
    ("PermaNet 3.0", "PermaNet 3.0", "pyrethroid-PBO", "deltamethrin",
     "deltamethrin 2.8 g/kg coated on polyester with strengthened border (side panels); deltamethrin 4.0 g/kg + "
     "PBO 25 g/kg (roof) (Table 1)", "roof only"),
    ("Dawa Plus 2.0", "DawaPlus 2.0", "pyrethroid-only", "deltamethrin",
     "deltamethrin 8.0 x 10^-5 kg/m2 coated on polyester (Table 1)", ""),
]
toe_n = {("VK5", "Olyset Net"): 1458, ("VK5", "Olyset Plus"): 1278, ("VK5", "PermaNet 2.0"): 1075,
         ("VK5", "PermaNet 3.0"): 657, ("Tengrela", "Olyset Net"): 923, ("Tengrela", "Olyset Plus"): 695,
         ("Tengrela", "PermaNet 2.0"): 858, ("Tengrela", "PermaNet 3.0"): 794}
toe_overlap = {
    ("VK5", "Olyset Net"): "Overlap: n = BRIEF/Nash VK 2014 Olyset 1458/454 (same arm); Churcher et al. 2016 eLife "
                           "Fig. 2 source data 2 (M1) row 15 also prints 1458/454.",
    ("VK5", "Olyset Plus"): "Overlap: n = Churcher 2024 sheet row 23 (1278/685).",
    ("VK5", "PermaNet 2.0"): "Overlap: n = BRIEF/Nash VK 2014 PermaNet 2.0 1075/384 (same arm); Churcher 2016 M1 row 16 "
                             "also prints 1075/384.",
    ("VK5", "PermaNet 3.0"): "Overlap: n = Churcher 2024 sheet row 24 (657/414).",
    ("VK5", "DawaPlus 2.0"): "n not printed in any open source read; probably the BRIEF/Nash VK 2014 DawaPlus 2.0 arm "
                             "(1457/424).",
    ("Tengrela", "Olyset Net"): "Overlap: probably the BRIEF/Nash Tengrela 2014 Olyset arm, but n differs by 1 (923 here "
                                "vs 922/179 in Nash and Churcher 2024 row 25); Churcher 2016 M1 row 13 prints 923/179.",
    ("Tengrela", "Olyset Plus"): "Overlap: n = Churcher 2024 sheet row 25 (695/196).",
    ("Tengrela", "PermaNet 2.0"): "Overlap: probably the BRIEF/Nash Tengrela 2014 PermaNet 2.0 arm, but 858 here vs "
                                  "859/173 in Nash and Churcher 2024 row 26; Churcher 2016 M1 row 14 prints 858/165.",
    ("Tengrela", "PermaNet 3.0"): "n 794 here vs 795/371 in Churcher 2024 row 26.",
    ("Tengrela", "DawaPlus 2.0"): "n not printed in any open source read; probably the BRIEF/Nash Tengrela 2014 DawaPlus "
                                  "2.0 arm (626/94).",
}
toe_rows = []
for s in ("VK5", "Tengrela"):
    for label, prod, cls, pyr, ins, panels in nets:
        n = toe_n.get((s, prod))
        toe_rows.append(arm(toe_common, **sites[s], net_label=label, net_product=prod, net_class=cls,
                            pyrethroid=pyr, insecticides=ins, pbo_panels=panels, n_total=n,
                            counts_source=cochrane_src if n else "not printed in the open sources read (Table S2)",
                            counts_exact="TRUE" if n else None,
                            notes=toe_note + coord_note[s] + " " + toe_overlap[(s, prod)]))
write("toe2018_arms.csv", ARM_COLS, toe_rows)

tb = dict(key="toe2018", collect_start="2014-10", collect_end="2014-10",
          species="An. gambiae s.l. (An. coluzzii)",
          stage_generation="F0 adults reared from larval collections, non-blood-fed, 3-5 days old",
          test="WHO tube", dose_multiplier=1, mortality_time_h=24,
          counts_source="Results text (n and %), Fig. 1", counts_exact="FALSE")
tb_note = ("n_dead derived = round(% x n / 100) from the % and n printed in Results. Batches of about 25 females; "
           "1 h exposure; papers from Universiti Sains Malaysia. Collection month from Fig. 1 caption (October 2014).")
pbo_note = (" PBO arm: 1 h on 4% PBO papers (prepared at LSTM), then 1 h on the insecticide papers; the PBO-then-"
            "untreated-paper control mortality is not reported.")
toe_bio = [
    ("VK5", "deltamethrin", "0.05%", "", 163, 2.5,
     " Churcher et al. 2016 eLife Fig. 2 source data 2 row 16 prints 4 dead of 163."),
    ("VK5", "deltamethrin", "0.05%", "PBO 4%", 158, 45, ""),
    ("VK5", "permethrin", "0.75%", "", 153, 5,
     " Churcher 2016 source data 2 row 15 prints 8 dead of 153 (5.2%)."),
    ("VK5", "permethrin", "0.75%", "PBO 4%", 156, 26, ""),
    ("Tengrela", "deltamethrin", "0.05%", "", 85, 34,
     " SOURCE CONFLICT: Results text and Fig. 1 give 34% (n = 85) but the Discussion says 33% in 2014; Churcher 2016 "
     "source data 2 row 14 prints 28 dead of 85 (32.9%)."),
    ("Tengrela", "deltamethrin", "0.05%", "PBO 4%", 84, 63, ""),
    ("Tengrela", "permethrin", "0.75%", "", 101, 14,
     " Discussion says 13%; Churcher 2016 source data 2 row 13 prints 14 dead of 101 (13.9%)."),
    ("Tengrela", "permethrin", "0.75%", "PBO 4%", 104, 42, ""),
]
toe_bio_rows = []
for s, ins, conc, syn, n, pct, extra in toe_bio:
    st = sites[s]
    toe_bio_rows.append(bio(tb, trial_id=st["trial_id"], site=st["site"], latitude=st["latitude"],
                            longitude=st["longitude"], insecticide=ins, concentration=conc, synergist=syn,
                            n_tested=n, n_dead=derive(pct, n), pct_mortality=pct,
                            notes=tb_note + (pbo_note if syn else "") + extra))
write("toe2018_bioassays.csv", BIO_COLS, toe_bio_rows)

# ---------------------------------------------------------------- nguessan2010
ng_common = dict(key="nguessan2010", first_author="N'Guessan", pub_year=2010, doi="10.1016/j.trstmh.2010.08.008",
                 trial_id="nguessan2010_Akron_2008", country="Benin", site="Akron, southern Benin",
                 trial_start="2008-10", trial_end="2009-01", hut_design="West African", host="human",
                 species="An. gambiae s.l. (printed 'A. gambiae'; Churcher 2024 and Nash 2021 label it An. coluzzii)")
ng_note = ("PAYWALLED PAPER NOT READ (no open copy: LSHTM Research Online eprint 2507 has no full text; not in Europe "
           "PMC). Sources: open PubMed/Europe PMC abstract (PMID 20956008; mortality %) and Gleave et al. 2021 Cochrane "
           "review (PMC8142305) Table 7 (n per arm; untreated hut 185) and Characteristics of included studies "
           "(dates Oct 2008-Jan 2009, standard West African huts, sleepers rotated by Latin square, huts cleaned). "
           "HOLDING TIME NOT STATED in these sources (Nash 2021 Database A2 lists the deaths as 24 h). Abstract: unwashed "
           "and 20x washed PermaNet 3.0 and PermaNet 2.0, Olyset Net, and a conventional deltamethrin net washed 3 times "
           "(CTN and untreated arms not extracted); An. gambiae and Cx. quinquefasciatus highly pyrethroid resistant "
           "(kdr and P450). Not one of the BRIEF overlap rows.")
ng_src = ("n: cited Gleave 2021 Cochrane Table 7; %: N'Guessan 2010 abstract (PubMed 20956008); "
          "dead derived = round(% x n / 100)")
pn3_ins = "deltamethrin on side panels; deltamethrin + PBO on the top panel (abstract; doses not printed in open sources)"
ng_rows = [
    arm(ng_common, net_label="PermaNet 2.0", net_product="PermaNet 2.0", net_class="pyrethroid-only",
        pyrethroid="deltamethrin", insecticides="deltamethrin (dose not printed in open sources)", pbo_panels="",
        wash_status="unwashed", n_washes_or_months="0", n_total=114, n_dead_24h=derive(44, 114), mort_24h_pct=44,
        counts_source=ng_src, counts_exact="FALSE",
        notes=ng_note + " Matches Churcher 2024 row 19 (114/50) and Nash 2021 A2 (114/50, 43.9%). Cochrane "
                        "deterrence 38%."),
    arm(ng_common, net_label="PermaNet 2.0 washed 20 times", net_product="PermaNet 2.0", net_class="pyrethroid-only",
        pyrethroid="deltamethrin", insecticides="deltamethrin (dose not printed in open sources)", pbo_panels="",
        wash_status="washed", n_washes_or_months="20 washes", n_total=174, n_dead_24h=derive(29, 174), mort_24h_pct=29,
        counts_source=ng_src, counts_exact="FALSE",
        notes=ng_note + " n = 174 here (Cochrane) and in Nash 2021 A2 (174/50, 28.7%); Churcher 2024 row 20 has "
                        "103/50 (48.5%), which does not fit the abstract's 29%: Churcher's 103 looks like a transcription "
                        "error for 174."),
    arm(ng_common, net_label="PermaNet 3.0", net_product="PermaNet 3.0", net_class="pyrethroid-PBO",
        pyrethroid="deltamethrin", insecticides=pn3_ins, pbo_panels="roof only",
        wash_status="unwashed", n_washes_or_months="0", n_total=128, n_dead_24h=derive(52, 128), mort_24h_pct=52,
        counts_source=ng_src, counts_exact="FALSE",
        notes=ng_note + " Abstract: P = 0.036 vs unwashed PermaNet 2.0. Matches Churcher 2024 row 19 (128/67) and "
                        "Nash 2021 A2. Cochrane deterrence 31%."),
    arm(ng_common, net_label="PermaNet 3.0 washed 20 times", net_product="PermaNet 3.0", net_class="pyrethroid-PBO",
        pyrethroid="deltamethrin", insecticides=pn3_ins, pbo_panels="roof only",
        wash_status="washed", n_washes_or_months="20 washes", n_total=155, n_dead_24h=derive(31, 155), mort_24h_pct=31,
        counts_source=ng_src, counts_exact="FALSE",
        notes=ng_note + " Matches Churcher 2024 row 20 (155/48) and Nash 2021 A2."),
    arm(ng_common, net_label="Olyset Net", net_product="Olyset Net", net_class="pyrethroid-only",
        pyrethroid="permethrin", insecticides="permethrin (dose not printed in open sources)", pbo_panels="",
        wash_status="unwashed", n_washes_or_months="0", n_total=None,
        counts_source="not printed in the open sources (abstract names the arm only)", counts_exact=None,
        notes=ng_note + " Wash status from Nash 2021 Database A2 (abstract ambiguous); Nash A2 trial 23 gives 197 "
                        "collected / 53 dead (26.9%), not independent of Churcher. Abstract: 27% blood-feeding "
                        "inhibition."),
]
write("nguessan2010_arms.csv", ARM_COLS, ng_rows)
write("nguessan2010_bioassays.csv", BIO_COLS, [])

# ---------------------------------------------------------------- whopes2012olysetplus
w12 = dict(key="whopes2012olysetplus", first_author="WHO (15th WHOPES Working Group)", pub_year=2012,
           doi="hdl:10665/75304 (WHO/HTM/NTD/WHOPES/2012.5; ISBN 9789241504089)", host="human",
           hut_design="not stated (designs 'followed WHOPES guidelines')")
w12_note = ("Per-arm numbers collected and dead NOT printed; only % mortality (Table 5, uncorrected; corrected % equal "
            "or close). HOLDING TIME NOT STATED (outcome: 'proportion of mosquitoes killed'). Design at all three sites: "
            "6 arms (Olyset Plus 0 and 20 washes, Olyset Net 0 and 20 washes, permethrin CTN washed to just before "
            "exhaustion, untreated net; CTN and untreated not extracted), weekly arm rotation and daily sleeper rotation "
            "(Latin square), 6 nets per arm each used one night a week, 12 weeks (two Latin squares), nets holed (6 holes "
            "4 x 4 cm), WHO phase II washing, regeneration 2 d Olyset Plus and 7 d Olyset Net.")
op_ins = ("permethrin 20 g/kg (2% w/w, ~800 mg/m2) + PBO 10 g/kg (1% w/w, ~400 mg/m2) incorporated into 150-denier "
          "polyethylene (product description)")
on_ins = "permethrin, target 20 +/- 3 g AI/kg (incorporated)"
w12_trials = [
    dict(t=dict(trial_id="whopes2012olysetplus_Muheza_2012", country="Tanzania",
                site="Muheza district (Tungu PK et al. 2012b, unpublished report to WHOPES)",
                trial_start="2012-03", trial_end="2012-06", species="An. gambiae s.s."),
         pct=(98, 90, 100, 74),
         note=(" 68 An. gambiae collected in the control hut; untreated mortality 9%. Population permethrin "
               "susceptible. SOURCE CONFLICT: the text says Olyset Plus and Olyset Net killed 100% and 98% at 0 washes, "
               "Table 5 gives Olyset Plus 98 and Olyset Net 100; text gives Olyset Net washed 20x 75% (Table 74) and "
               "CTN 78% (Table 79). Text: only the unwashed Olyset Net deterred significantly (81%). CTN dose was 1/5 "
               "of target. Hut design not described here (Muheza huts are East African veranda-trap huts in other "
               "reports). Not published elsewhere as far as found. Churcher 2024 rows 39-40 (13/13, 44/43, 43/32, "
               "52/47) agree with these %s.")),
    dict(t=dict(trial_id="whopes2012olysetplus_Malanville_2011", country="Benin",
                site="Malanville, northern Benin (Bouraima A et al. 2012, unpublished report to WHOPES)",
                trial_start="2011-09", trial_end="2011-12",
                species="An. gambiae s.l. (main vector An. gambiae s.s. M form)"),
         pct=(81, 67, 42, 36),
         note=(" 69 An. gambiae collected in the control huts; untreated mortality 0%. Same trial as Pennetier et al. "
               "2013 PLoS One 8:e75134 (open, PMC3792972). Overlap: Olyset Net unwashed 42% fits the BRIEF row "
               "Malanville 2011 Olyset 96/40 (41.7%); Cochrane 2021 Table 7 n: Olyset Plus 67 (0 w) / 101 (20 w), "
               "Olyset Net 96 / 124.")),
    dict(t=dict(trial_id="whopes2012olysetplus_Odisha_2011", country="India",
                site="Odisha, East-Central India (Gunasekaran K et al. 2012, unpublished report to WHOPES)",
                trial_start="2011-11", trial_end="2012-02", species="An. fluviatilis"),
         pct=(100, 97, 100, 96),
         note=(" 303 An. fluviatilis in the control hut; untreated mortality 2%; pyrethroid-susceptible vector. "
               "Published as Gunasekaran et al. 2016 Malar J 15:375 (open, PMC4955161). Non-African.")),
]
w12_rows = []
for tr in w12_trials:
    for (label, prod, cls, pyr, ins, panels, ws, nw), p in zip(
            [("Olyset Plus unwashed", "Olyset Plus", "pyrethroid-PBO", "permethrin", op_ins, "all", "unwashed", "0"),
             ("Olyset Plus 20 washes", "Olyset Plus", "pyrethroid-PBO", "permethrin", op_ins, "all", "washed",
              "20 washes"),
             ("Olyset Net unwashed", "Olyset Net", "pyrethroid-only", "permethrin", on_ins, "", "unwashed", "0"),
             ("Olyset Net washed 20 times", "Olyset Net", "pyrethroid-only", "permethrin", on_ins, "", "washed",
              "20 washes")], tr["pct"]):
        w12_rows.append(arm(w12, **tr["t"], net_label=label, net_product=prod, net_class=cls, pyrethroid=pyr,
                            insecticides=ins, pbo_panels=panels, wash_status=ws, n_washes_or_months=nw,
                            mort_24h_pct=p, counts_source="Table 5 (% mortality)", counts_exact=None,
                            notes=w12_note + tr["note"]))
write("whopes2012olysetplus_arms.csv", ARM_COLS, w12_rows)
write("whopes2012olysetplus_bioassays.csv", BIO_COLS, [
    bio(dict(key="whopes2012olysetplus"), trial_id="whopes2012olysetplus_Malanville_2011",
        site="Malanville, northern Benin", species="An. gambiae s.s. M form (as printed)", test="WHO tube",
        insecticide="permethrin", dose_multiplier=1, pct_mortality=22, mortality_time_h=None,
        counts_source="Section 2.3.2 text", counts_exact=None,
        notes=("Printed: 'showing permethrin resistance (22% mortality to permethrin in WHO cylinder assays)'. "
               "Concentration, n, generation, holding time and dates not printed (dose_multiplier 1 assumed from "
               "'WHO cylinder assays' being a diagnostic-dose test). Resistance mechanisms: enhanced P450 and 1014F "
               "kdr frequency 0.5 in 2010. Muheza (permethrin susceptible) and Odisha (susceptible) have no numbers.")),
])

# ---------------------------------------------------------------- whopes2017dawaplus
w17 = dict(key="whopes2017dawaplus", first_author="WHO (20th WHOPES Working Group)", pub_year=2017,
           doi="hdl:10665/258921 (WHO/HTM/NTD/WHOPES/2017.04)")
w17_note = ("Per-arm numbers collected and dead NOT printed; only % mortality with 95% CI (Table 3.4: immediate + "
            "delayed within 24 h). Nets holed (6 holes 4 x 4 cm), washed per WHOPES protocol (Savon de Marseille), "
            "regeneration 1 d. Untreated arm not extracted.")
dp2_ins_vk = "deltamethrin 80 mg/m2 'incorporated' in polyester (as printed in the arm list); target 2.0 g/kg (Table 3.5a)"
dp3_ins = ("roof: 130-denier polyethylene with deltamethrin 3 g AI/kg (120 mg/m2) + PBO 11 g/kg (440 mg/m2); "
           "side panels: 100-denier polyester coated with deltamethrin 2.5 g AI/kg (100 mg/m2)")
dp4_ins = "130-denier polyethylene with deltamethrin 3 g AI/kg (120 mg/m2) + PBO 11 g/kg (440 mg/m2), all panels"
w17_trials = [
    dict(t=dict(trial_id="whopes2017dawaplus_VK", country="Burkina Faso",
                site="Vallee du Kou (Bayili K et al. 2017b, unpublished report to WHOPES)",
                hut_design="West African", host="human", species="An. coluzzii (all specimens genotyped)"),
         comp=("DawaPlus 2.0", "DawaPlus 2.0", dp2_ins_vk),
         pct=(15.0, 16.7, 21.7, 17.5, 43.1, 15.4),
         n=(1548, 2155, 1365, 1981, 846, 1646),
         note=(" Trial dates not printed (Cochrane 2021 and Bayili 2019: Aug-Oct 2016). 7 huts, 3 nets per arm, adult "
               "male sleepers 20:00-07:00, 9 weeks (Latin square + 2 weeks); 11 389 An. gambiae s.l. in all huts over "
               "63 nights, 1848 in the control hut (29.3/night); untreated mortality 11.2%. Resistance '< 5% "
               "mortality' in WHO tube assays (insecticide not stated); kdr 0.8-0.95. Published as Bayili et al. 2019 "
               "PLoS One 14:e0226191 (open; exact counts in its S1 File). Cochrane 2021 Table 7 n for this arm: {n}. "
               "Churcher 2024 'Bayili K et al 2017' rows 29-32 use n = 146 for every arm with dead = round(% x 146) "
               "from these %s.")),
    dict(t=dict(trial_id="whopes2017dawaplus_Malkangiri", country="India",
                site="Malkangiri district, Odisha State (Gunasekaran K et al. 2017, unpublished report to WHOPES)",
                hut_design=("other: local house design (brick, cement plaster, thatched roof under metal sheeting), "
                            "single room, nylon-mesh veranda trap on east side, 4 eave windows with 1 cm louvres"),
                host="human", species="An. culicifacies s.l."),
         comp=("DawaPlus 2.0", "DawaPlus 2.0", "deltamethrin, target 2.0 g/kg (Table 3.5a)"),
         pct=(17.6, 25.8, 50.0, 31.6, 41.7, 33.3),
         n=None,
         note=(" Dates not printed. 7 huts, 6 nets per arm, 6 nights a week, 7 weeks; seven husband-and-wife sleeper "
               "pairs, 19:00-05:30. SOURCE CONFLICT: Table 3.4 gives 810 An. culicifacies collected, the text says 816 "
               "mosquitoes of all species with 45.8% An. culicifacies. Untreated mortality 0%; no significant "
               "differences between arms. Probably published as Malar J 2020 doi 10.1186/s12936-020-3119-x "
               "(DawaPlus 3.0/4.0 vs An. culicifacies, India; not read). Non-African.")),
    dict(t=dict(trial_id="whopes2017dawaplus_Muheza", country="Tanzania",
                site="Zenet (Zeneti) village, Muheza district (Tungu P et al. 2017b, unpublished report to WHOPES)",
                latitude=-5.2167, longitude=38.65, coord_source="paper",
                hut_design="East African", host="human", species="An. funestus"),
         comp=("Panda Net 2.0", "Panda Net 2.0", "deltamethrin incorporated (Panda Net 2.0 LN); target 1.8 g/kg (Table 3.5a)"),
         pct=(18.1, 13.3, 26.4, 19.2, 24.7, 23.2),
         n=None,
         note=(" Coordinates converted from printed 5 13S, 38 39E. 'Standard traditional East African veranda trap hut "
               "design'; volunteers 19:00-05:30; 63 nights, 3 nets per arm. SOURCE CONFLICT: text says six huts but "
               "seven arms and '3 nets x 3 nights x 7 huts'. Table 3.4 gives '(733)' An. funestus collected (whether "
               "all huts or control is not stated); untreated mortality 5.8%. Resistance: F1 An. funestus 52.6% "
               "mortality to permethrin. The pyrethroid-only comparator is Panda Net 2.0, not DawaPlus 2.0. Dates not "
               "printed. Not published elsewhere as far as found; Cochrane 2021 lists Tungu 2017 as data not shared. "
               "Churcher 2024 'Tungu P et al 2017' rows 33-36 call the comparator DawaPlus 2.0, the huts West, and use "
               "n = 146 with dead = round(% x 146) from these %s.")),
]
w17_rows = []
for tr in w17_trials:
    clab, cprod, cins = tr["comp"]
    arms = [(clab + " unwashed", cprod, "pyrethroid-only", cins, "", "unwashed", "0"),
            (clab + " washed 20 times", cprod, "pyrethroid-only", cins, "", "washed", "20 washes"),
            ("DawaPlus 3.0 unwashed", "DawaPlus 3.0", "pyrethroid-PBO", dp3_ins, "roof only", "unwashed", "0"),
            ("DawaPlus 3.0 washed 20 times", "DawaPlus 3.0", "pyrethroid-PBO", dp3_ins, "roof only", "washed",
             "20 washes"),
            ("DawaPlus 4.0 unwashed", "DawaPlus 4.0", "pyrethroid-PBO", dp4_ins, "all", "unwashed", "0"),
            ("DawaPlus 4.0 washed 20 times", "DawaPlus 4.0", "pyrethroid-PBO", dp4_ins, "all", "washed", "20 washes")]
    for i, ((label, prod, cls, ins, panels, ws, nw), p) in enumerate(zip(arms, tr["pct"])):
        note = tr["note"].replace("{n}", str(tr["n"][i])) if tr["n"] else tr["note"]
        w17_rows.append(arm(w17, **tr["t"], net_label=label, net_product=prod, net_class=cls,
                            pyrethroid="deltamethrin", insecticides=ins, pbo_panels=panels, wash_status=ws,
                            n_washes_or_months=nw, mort_24h_pct=p, counts_source="Table 3.4 (% mortality)",
                            counts_exact=None, notes=w17_note + note))
write("whopes2017dawaplus_arms.csv", ARM_COLS, w17_rows)
mz = dict(key="whopes2017dawaplus", trial_id="whopes2017dawaplus_Muheza",
          site="Zenet village and huts with untreated nets, Muheza district", latitude=-5.2167, longitude=38.65,
          stage_generation="F1", counts_source="Section 3.2.2 Muheza text")
write("whopes2017dawaplus_bioassays.csv", BIO_COLS, [
    bio(mz, species="An. funestus", test="WHO tube", insecticide="permethrin", dose_multiplier=None,
        pct_mortality=52.6, mortality_time_h=None, counts_exact=None,
        notes=("Printed: 'WHO susceptibility tests with permethrin papers on F1 of the An. funestus collected from the "
               "village and from experimental huts with untreated nets recorded mortality rates of 52.6%'. "
               "Concentration, n, dates and holding time not printed.")),
    bio(mz, species="An. gambiae s.l.", test="WHO tube", insecticide=None, dose_multiplier=None,
        pct_mortality=43, mortality_time_h=None, counts_exact=None,
        notes=("Printed: 'Susceptibility tests on F1 of the few An. gambiae collected from untreated huts and village "
               "recorded knockdown of 30% and mortality of 43%'. Insecticide not stated (the sentence follows the "
               "permethrin tests); concentration, n and dates not printed.")),
    bio(mz, species="An. gambiae s.l.", test="WHO tube", insecticide="alpha-cypermethrin", concentration="0.05%",
        dose_multiplier=1, n_tested=243, n_dead=128, pct_mortality=52.7, mortality_time_h=None,
        counts_exact="TRUE",
        notes=("Printed: 'Earlier in 2016, tests with 0.05% alpha-cypermethrin impregnated papers produced 52.7% "
               "(128/243) mortality in F1 of wild An. gambiae'. Month not printed; holding time not stated.")),
    bio(dict(key="whopes2017dawaplus"), trial_id="whopes2017dawaplus_Malkangiri", site="Malkangiri district, Odisha",
        species="An. culicifacies s.l.", test="WHO tube", insecticide=None, pct_mortality=80,
        counts_source="Tables 3.3-3.4 'status of pyrethroid resistance' column and footnote", counts_exact=None,
        notes=("Printed '80% mortality' (footnote: WHO tube assays); insecticide, concentration, n and dates not "
               "printed. Text cites Sahu SS et al. 2015 Indian J Med Res 142:59-63: An. culicifacies resistant to "
               "deltamethrin, corrected mortality 72-84%. Vallee du Kou has only '< 5% mortality' (no number; see "
               "Bayili 2019 for its bioassays).")),
])

# ---------------------------------------------------------------- whopes2015veeralin
w19 = dict(key="whopes2015veeralin", first_author="WHO (19th WHOPES Working Group)", pub_year=2016,
           doi="hdl:10665/205588 (WHO/HTM/NTD/WHOPES/2016.2; ISBN 9789241510400)", host="human")
w19_note = ("Per-arm numbers collected and dead NOT printed; only % mortality (immediate + delayed within 24 h). "
            "Report of the 19th WHOPES WG meeting, 8-11 Feb 2016. Untreated arms not extracted.")
vee_ins = ("alpha-cypermethrin 6.0 g AI/kg (216 mg/m2) + PBO 2.2 g/kg (79.2 mg/m2) incorporated into 130-denier "
           "monofilament yarn")
mag_ins = "alpha-cypermethrin incorporated, target 5.8 g AI/kg (Table 2.2)"
w19_rows = []
mbe = dict(trial_id="whopes2015veeralin_Mbe_WHOPES", country="Cote d'Ivoire",
           site="M'be, central Cote d'Ivoire (N'Guessan R et al. 2016, unpublished report to WHOPES)",
           hut_design="West African", species="An. gambiae s.s. (An. coluzzii predominant at the site)")
mbe_note = (" 6 huts, 3 nets per arm each used 2 consecutive nights, sleepers rotated nightly, arms weekly, 6 weeks; "
            "volunteers 18:00-06:00; nets holed (6 holes). 1054 An. gambiae in the control huts (29.2/night); untreated "
            "mortality 2.2%. Dates not printed. CTN arm (alpha-cypermethrin 25 mg/m2 washed once; 7.8%) not extracted. "
            "Published as Oumbouke et al. 2019 Parasit Vectors 12:544 (open, PMC6858630): Table 1 n = MAGNet 506 (0 w) "
            "/ 519 (20 w), Veeralin 366 / 377; mortality 29, 17.3, 51 (50.8 here), 38.2%. Churcher 2024 rows 37-38 "
            "(506/147, 366/186, 519/90, 377/144) agree with these %s.")
for label, prod, cls, ins, panels, ws, nw, p in [
        ("Veeralin LN unwashed", "Veeralin", "pyrethroid-PBO", vee_ins, "all", "unwashed", "0", 50.8),
        ("Veeralin LN washed 20 times", "Veeralin", "pyrethroid-PBO", vee_ins, "all", "washed", "20 washes", 38.2),
        ("MAGNet LN unwashed", "MAGNet", "pyrethroid-only", mag_ins, "", "unwashed", "0", 29.0),
        ("MAGNet LN washed 20 times", "MAGNet", "pyrethroid-only", mag_ins, "", "washed", "20 washes", 17.3)]:
    w19_rows.append(arm(w19, **mbe, net_label=label, net_product=prod, net_class=cls, pyrethroid="alpha-cypermethrin",
                        insecticides=ins, pbo_panels=panels, wash_status=ws, n_washes_or_months=nw, mort_24h_pct=p,
                        counts_source="Table 2.5 (% mortality)", counts_exact=None, notes=w19_note + mbe_note))
ws_t = dict(trial_id="whopes2015veeralin_Mbe_washseries", country="Cote d'Ivoire",
            site="M'be, central Cote d'Ivoire (N'Guessan R et al. 2015, non-WHOPES-supervised wash-resistance study)",
            hut_design="West African", species="An. coluzzii")
ws_note = (" Veeralin-only wash series (no pyrethroid-only arm): 6 huts, 6 arms (Veeralin 0, 5, 10, 15, 20 washes; "
           "untreated polyester net), 3 nets per arm each 2 consecutive nights, sleepers nightly and arms weekly, 6 "
           "weeks; washed per WHO phase II (Savon de Marseille, 5 d between washes). About 46 mosquitoes per night in "
           "the untreated hut; untreated mortality 2.1%. Dates not printed. Not published elsewhere as far as found.")
for nw, p in [("0", 53.7), ("5 washes", 40.7), ("10 washes", 35.0), ("15 washes", 41.2), ("20 washes", 34.5)]:
    w19_rows.append(arm(w19, **ws_t, net_label="Veeralin LN " + ("unwashed" if nw == "0" else "washed " + nw.replace(" washes", " times")),
                        net_product="Veeralin", net_class="pyrethroid-PBO", pyrethroid="alpha-cypermethrin",
                        insecticides=vee_ins, pbo_panels="all", wash_status="unwashed" if nw == "0" else "washed",
                        n_washes_or_months=nw, mort_24h_pct=p, counts_source="Table 2.1 (% mortality)",
                        counts_exact=None, notes=w19_note + ws_note))
ms = dict(trial_id="whopes2015veeralin_MaeSot", country="Thailand",
          site="Mae Sot district, western Thailand (Duchon S et al. 2016, unpublished report to WHOPES)",
          hut_design="other: West African style built from local materials (5 huts, 8 window slits, screened veranda)",
          species=("Anopheles spp. (control huts: An. hyrcanus group 40%, An. minimus group 25%, An. maculatus group "
                   "21%, other 14%)"))
ms_note = (" 5 huts, 5 nets per arm rotated nightly, volunteers 18:00-06:00, 25 weeks (five Latin squares). Only 39 "
           "Anopheles collected in the control huts over the trial; untreated mortality 13%; no mosquito fed in any "
           "arm. Vectors pyrethroid susceptible. Dates not printed. Non-African; not published elsewhere as far as found.")
for label, prod, cls, ins, panels, ws, nw, p in [
        ("Veeralin LN unwashed", "Veeralin", "pyrethroid-PBO", vee_ins, "all", "unwashed", "0", 84),
        ("Veeralin LN washed 20 times", "Veeralin", "pyrethroid-PBO", vee_ins, "all", "washed", "20 washes", 97),
        ("MAGNet LN unwashed", "MAGNet", "pyrethroid-only", mag_ins, "", "unwashed", "0", 93),
        ("MAGNet LN washed 20 times", "MAGNet", "pyrethroid-only", mag_ins, "", "washed", "20 washes", 90)]:
    w19_rows.append(arm(w19, **ms, net_label=label, net_product=prod, net_class=cls, pyrethroid="alpha-cypermethrin",
                        insecticides=ins, pbo_panels=panels, wash_status=ws, n_washes_or_months=nw, mort_24h_pct=p,
                        counts_source="Table 2.5 (% mortality)", counts_exact=None, notes=w19_note + ms_note))
ifk = dict(trial_id="whopes2015veeralin_Ifakara", country="Tanzania",
           site="Lupira village near Ifakara, Kilombero valley (Moore SJ et al. 2016, unpublished report to WHOPES)",
           hut_design="Ifakara")
ifk_note = (" Ifakara experimental huts (mud walls, eaves with baffles and eave/window exit traps); 5 nets per arm, "
            "each one night per rotation; sleepers 19:00-06:00 rotated nightly, arms weekly; 25 nights (one Latin "
            "square). Dates not printed. Semi-field chamber releases and Ifakara tunnel tests (lab-strain releases) "
            "not extracted. Not published elsewhere as far as found (Cochrane 2021: 'published and unpublished "
            "data').")
ifk_ar = (" An. arabiensis: 810 in the control huts; untreated mortality 5.9%. Cochrane 2021 Table 7 n: Veeralin 722 "
          "(0 w) / 727 (20 w), MAGNet 1070 / 773; these n x Table 2.5 % give whole numbers dead (115, 84, 108, 107), "
          "so they fit, but the dead counts are not printed.")
ifk_fu = (" An. funestus: 170 in the control huts; untreated mortality 4.4%. Cochrane 2021 Table 7 n: Veeralin 89 / 85, "
          "MAGNet 114 / 103; these n do not reproduce the Table 2.5 % exactly (e.g. 5.9% of 89 is not a whole number), so "
          "no dead counts can be derived. SOURCE CONFLICT: text says only the unwashed MAGNet LN killed significantly "
          "more An. funestus than the control, Table 2.5 gives all arms the same letter.")
for sp, pcts, extra in [("An. arabiensis", (15.9, 11.6, 10.1, 13.8), ifk_ar),
                        ("An. funestus", (5.9, 5.4, 8.7, 7.0), ifk_fu)]:
    for (label, prod, cls, ins, panels, ws, nw), p in zip(
            [("Veeralin LN unwashed", "Veeralin", "pyrethroid-PBO", vee_ins, "all", "unwashed", "0"),
             ("Veeralin LN washed 20 times", "Veeralin", "pyrethroid-PBO", vee_ins, "all", "washed", "20 washes"),
             ("MAGNet LN unwashed", "MAGNet", "pyrethroid-only", mag_ins, "", "unwashed", "0"),
             ("MAGNet LN washed 20 times", "MAGNet", "pyrethroid-only", mag_ins, "", "washed", "20 washes")], pcts):
        w19_rows.append(arm(w19, **ifk, species=sp, net_label=label, net_product=prod, net_class=cls,
                            pyrethroid="alpha-cypermethrin", insecticides=ins, pbo_panels=panels, wash_status=ws,
                            n_washes_or_months=nw, mort_24h_pct=p, counts_source="Table 2.5 (% mortality)",
                            counts_exact=None, notes=w19_note + ifk_note + extra))
write("whopes2015veeralin_arms.csv", ARM_COLS, w19_rows)
ib = dict(key="whopes2015veeralin", trial_id="whopes2015veeralin_Ifakara", site="Ifakara study area (Lupira)",
          species="An. arabiensis", test=None, counts_source="Section 2.3.2 Ifakara text", counts_exact=None,
          notes=("Printed: 'Anopheles arabiensis was demonstrated to be resistant to lambda-cyhalothrin (22% "
                 "mortality), permethrin (38% mortality) and deltamethrin (90% mortality) but susceptible to DDT, "
                 "dieldrin, bendiocarb, pirimiphos-methyl, fenitrothion and malathion'. Test, concentration, n, "
                 "generation and dates not printed."))
write("whopes2015veeralin_bioassays.csv", BIO_COLS, [
    bio(ib, insecticide="lambda-cyhalothrin", pct_mortality=22),
    bio(ib, insecticide="permethrin", pct_mortality=38),
    bio(ib, insecticide="deltamethrin", pct_mortality=90),
    bio(dict(key="whopes2015veeralin"), trial_id="whopes2015veeralin_MaeSot", site="Mae Sot district",
        species="An. maculatus group", test="WHO tube", insecticide="alpha-cypermethrin", pct_mortality=95,
        counts_source="Section 2.3.2 Mae Sot text", counts_exact=None,
        notes=("Printed: 'WHO susceptibility tests on An. minimus and An. maculatus group mosquitoes indicated full "
               "susceptibility to deltamethrin. An. minimus was fully susceptible to alpha-cypermethrin while "
               "resistance was suspected in An. maculatus group mosquitoes (mortality = 95%)'. No n, concentration "
               "or dates. M'be: no bioassay numbers (kdr L1014F frequency 33% earlier, later up to 94%).")),
])
print("done")
