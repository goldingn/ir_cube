from w import write
key = "oyweri2025"
des = "repeated cross-sectional survey after Dec 2021 ICEMR distribution, Muhoroni Sub-County (Kisumu County); 3 villages per net type; 6 nets per type withdrawn every 3 months (2 per wall type) and replaced"
cls = {"PermaNet 3.0": "pyrethroid-PBO", "PermaNet 2.0": "pyrethroid-only"}
K = "An. gambiae s.s. Kisumu (susceptible); WHO cone 3 min, 5 pieces (roof + 4 sides) x 4 cones x 5 mosq = 100 per net"
B = "An. gambiae s.s. Bungoma (pyrethroid-resistant colony, western Kenya; PBO-synergism not reported in this paper)"
src = "Abstract; Results 'Net bioefficacy result' text; Figs 4-5 (figure values not digitised)"
vals = [  # product, strain, outcome, [(months, value, note)]
 ("PermaNet 2.0", "K", "mort", [(0, 97.6, "new"), (3, 74.7, "text: maximum mortality at 3 months"), (18, 18.4, "")]),
 ("PermaNet 3.0", "K", "mort", [(0, 98.6, "abstract 98.6%; Results text says 98.1% (new, unused)"), (3, 83.8, "text: maximum mortality at 3 months"), (18, 18.5, "")]),
 ("PermaNet 2.0", "K", "kd", [(0, 98, ""), (6, 45.5, ""), (18, 9.8, "")]),
 ("PermaNet 3.0", "K", "kd", [(0, 96.9, ""), (6, 58.5, ""), (12, 71, ""), (18, 14.8, "")]),
 ("PermaNet 2.0", "B", "mort", [(0, 36.9, "new"), (18, 6.8, "abstract; Results: 3-18 m range 2.3-11.6%")]),
 ("PermaNet 3.0", "B", "mort", [(0, 55.6, "new"), (18, 11.8, "abstract; Results: 3-18 m range 2.8-11.8%")]),
 ("PermaNet 2.0", "B", "kd", [(0, 31.4, ""), (6, 2.2, ""), (18, 5.4, "")]),
 ("PermaNet 3.0", "B", "kd", [(0, 48.1, ""), (6, 13.6, ""), (12, 37.6, ""), (18, 6.7, "")]),
]
rows = []
for p, s, o, L in vals:
    for m, v, nt in L:
        comp = "pyrethroid" if (s == "K" or p == "PermaNet 2.0") else "whole net"
        rows.append(dict(net_product=p, net_class=cls[p], component=comp,
            criterion=("mean cone 24 h mortality (%)" if o == "mort" else "mean cone KD60 (%) [value in notes]") + "; whole net (roof + sides pooled); no per-net pass shares printed",
            test_strain=K if s == "K" else B, months=m, n_nets=(6 if m > 0 else None), n_meet=None, pct_meet=None,
            mean_mortality_pct=(v if o == "mort" else None), source_location=src, exact="TRUE",
            notes=(f"KD60 = {v}%; " if o == "kd" else "") + (nt + "; " if nt else "") + ("n nets: 6 per type per round by design (Methods); " if m > 0 else "0 m = new unused nets; ") + "PermaNet 3.0 PBO on roof only; per-piece raw counts (KD60, dead 24 h) are in S3 File pone.0330177.s003.xlsx (saved in lit/oyweri2025) - per-net WHO pass shares could be computed from it but are NOT printed; 12-month PermaNet 2.0 bioassays missing (mosquito supply)"))
write(key, "bioefficacy", rows, dict(country="Kenya", study_design=des))
write(key, "estimates", [
 dict(net_product="PermaNet 2.0", component="physical", quantity="share of surveyed nets torn (pHI category) at 18 months", value=45.2, unit="%", definition="61/135 nets; 'good' 28.9%", source_location="Abstract; Conclusion", notes="PHYSICAL"),
 dict(net_product="PermaNet 3.0", component="physical", quantity="share of surveyed nets torn (pHI category) at 18 months", value=21.8, unit="%", definition="31/142 nets; 'good' 59.2%", source_location="Abstract; Conclusion", notes="PHYSICAL")])
