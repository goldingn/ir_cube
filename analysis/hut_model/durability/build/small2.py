from w import write
# nematchoua2026
key = "nematchoua2026"
rows = []
for p, cl, n, (fN, fkd, fmo, frg), (kN, kkd, kmo, krg) in [
    ("Olyset Plus", "pyrethroid-PBO", 9, (450, 0, 4, "0-8"), (450, 81.1, 82.22, "30-96")),
    ("DuraNet Plus", "pyrethroid-PBO", 7, (350, 1.7, 2.86, "0-8"), (350, 93.4, 95.43, "90-100")),
    ("PermaNet 2.0", "pyrethroid-only", 4, (200, 4, 3, "0-6"), (200, 72, 76, "56-90"))]:
    rows.append(dict(net_product=p, net_class=cl, component="pyrethroid", criterion="mean cone 24 h mortality (%), WHO status per brand (optimal: KD60 >=95% and mortality >=80%)", test_strain="An. gambiae Kisumu (susceptible), tested on cut pieces at IITA Benin", months=18, n_nets=n, mean_mortality_pct=kmo, source_location="Table 5", exact="TRUE", notes=f"{kN} mosquitoes; KD60 {kkd}%; net-level range {krg}%; single time point, all brands from the same camp and campaign (Jan 2023); per-net pass shares not printed"))
    rows.append(dict(net_product=p, net_class=cl, component=("whole net" if cl == "pyrethroid-PBO" else "pyrethroid"), criterion="mean cone 24 h mortality (%), on hung nets in households", test_strain="field-collected An. gambiae s.l. (86.9% An. gambiae, 13.1% An. coluzzii; resistance mechanism not characterised)", months=18, n_nets=n, mean_mortality_pct=fmo, source_location="Table 5", exact="TRUE", notes=f"{fN} mosquitoes; KD60 {fkd}%; range {frg}%; all brands 'ineffective'"))
write(key, "bioefficacy", rows, dict(country="Cameroon", study_design="cross-sectional survey 18 months after Jan 2023 campaign, Gado-Badzere refugee camp (East region); 30 nets (10 IG2, 9 Olyset Plus, 7 DuraNet Plus, 4 PermaNet 2.0) tested"))
# kiam2026
key = "kiam2026"
rows = []
for p, cl, n, nexp, ndead, kd, mo, age, site in [("Olyset Plus", "pyrethroid-PBO", 55, 5489, 5191, 92.2, 94.6, None, "Bertoua (2019 campaign; sampled Dec 2020)"),
                                                ("Olyset Net", "pyrethroid-only", 23, 2289, 1715, 81.7, 74.9, 48, "Eyang (2015 campaign, 'in use for 4 years'; sampled Sept 2020)"),
                                                ("PermaNet 2.0", "pyrethroid-only", 4, 398, 352, 94.2, 88.4, 48, "Eyang (2015 campaign)")]:
    rows.append(dict(net_product=p, net_class=cl, component="pyrethroid", criterion="pooled cone 24 h mortality (%) per brand (dead/tested); status per brand", test_strain="An. gambiae s.s. Kisumu (susceptible)", months=age, n_nets=n, mean_mortality_pct=mo, source_location="Table 4", exact="TRUE", notes=f"{ndead}/{nexp} dead; KD60 {kd}%; {site}; sites and net ages differ between brands; months blank for Olyset Plus because months since the 2019 campaign are not stated; resistant-strain results by brand in Fig. 3 / abstract only (Olyset Plus 31.8% vs Olyset Net 7.1%, PermaNet 2.0 18.6%, field mosquitoes)"))
write(key, "bioefficacy", rows, dict(country="Cameroon", study_design="cross-sectional household survey, two sites with different net brands and ages"))
# awolola2014
key = "awolola2014"
rows = []
for p, cl in [("PermaNet 3.0", "pyrethroid-PBO"), ("PermaNet 2.0", "pyrethroid-only")]:
    for m in (0, 3, 6, 9, 12):
        rows.append(dict(net_product=p, net_class=cl, component="pyrethroid", criterion="cone 24 h mortality (4 sides + roof, 5 mosq per panel, 25 per net); 'optimal (100%) bio-efficacy'", test_strain="An. gambiae s.s. Kisumu (susceptible)", months=m, n_nets=None, mean_mortality_pct=100, source_location="Results text ('efficacy remained the same (100%)'); Abstract; Fig. 2", exact="TRUE", notes="same household nets retested quarterly; 35 households selected per arm for bioassay (number of nets tested per round not printed); abstract: 'persistent optimal (100%) bio-efficacy for both net types'; PermaNet 3.0 village Irolu, PermaNet 2.0 village Ijesa (different villages)"))
write(key, "bioefficacy", rows, dict(country="Nigeria", study_design="village-level comparison, Remo North LGA, Ogun State, 2012-2013; one village per net type"))
rows = []
for p, cl, comp, what, tgt, v6, v12 in [("PermaNet 3.0", "pyrethroid-PBO", "pyrethroid", "deltamethrin sides", 2.8, "2.39 +/- 0.28", "2.67 +/- 0.81"),
                                        ("PermaNet 3.0", "pyrethroid-PBO", "pyrethroid", "deltamethrin roof", 4.0, "3.71 +/- 0.26", "3.63 +/- 0.20"),
                                        ("PermaNet 3.0", "pyrethroid-PBO", "PBO", "PBO roof", 25.0, "12.0 +/- 2.28", "12.8 +/- 4.34"),
                                        ("PermaNet 2.0", "pyrethroid-only", "pyrethroid", "deltamethrin sides", 1.8, "1.60 +/- 0.6", "1.26 +/- 0.42")]:
    for m, v in [(6, v6), (12, v12)]:
        val = float(v.split()[0])
        rows.append(dict(net_product=p, net_class=cl, component=comp, months=m, n_nets=5, statistic="mean +/- (SD presumed)", value=val, unit="g/kg", pct_of_baseline=round(100*val/tgt, 1), source_location="Table 3", exact="FALSE", notes=f"{what}; printed {v}; initial TARGET dose {tgt} g/kg (new nets not analysed); pct_of_baseline derived vs TARGET dose, not measured baseline; CIPAC, ISO lab Vietnam"))
write(key, "content", rows, dict(country="Nigeria"))
