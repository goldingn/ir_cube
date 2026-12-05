from w import write
key = "fagbohoun2026"
des = "New Nets Project durability (Mozambique 2020 campaign); ONE PRODUCT GROUP PER DISTRICT: pyrethroid-only nets (MAGNet, DuraNet, Olyset Net pooled) Gurue; Olyset Plus Changara; Royal Guard Mandimba; Interceptor G2 Guro; nets withdrawn from neighbours of cohort households at 6, 12, 24 m; lab tests at CREC/LSHTM Benin; baseline = new unused nets"
K = "An. gambiae s.s. KISUMU (susceptible); WHO cone 3 min, 5 pieces per net"
A = "An. coluzzii AKRON (L1014F kdr + Ace-1R + overexpressed P450s; permethrin mortality 19% -> 77% with 4% PBO pre-exposure: PBO-sensitive metabolic resistance)"
crit_c = "WHO: cone KD60 >=95% or 24 h mortality >=80%; cone-failing pieces tested in tunnel (guinea pig, 9 holes, 100 mosq): mortality >=80% or BFI >=90%"
rows = []
py = [(0, 38, 38, 88.7, 95.5), (6, 30, 30, 87.1, 87.3), (12, 30, 30, 98.3, 99.9), (24, 30, 30, 99.4, 98.9)]
nb = {0: "baseline new nets (brands not itemised)", 6: "MAGNet 16, DuraNet 5, Olyset Net 9", 12: "MAGNet 22, DuraNet 1, Olyset Net 7", 24: "MAGNet 19, DuraNet 4, Olyset Net 7"}
for m, n, k, mo, kd in py:
    rows.append(dict(net_product="pyrethroid-only pooled (MAGNet, DuraNet, Olyset Net)", net_class="pyrethroid-only", component="pyrethroid", criterion=crit_c, test_strain=K, months=m, n_nets=n, n_meet=k, pct_meet=round(100*k/n,1), mean_mortality_pct=mo, source_location="Table 2 (N ITNs passing; cone % dead); brands per Table 1", exact="TRUE", notes=f"nets: {nb[m]}; cone KD60 {kd}%; tunnel needed for 7 pieces at 6 m and 1 at 24 m; Gurue district; mixture of alpha-cypermethrin (MAGNet, DuraNet) and permethrin (Olyset Net) nets"))
op = [(0, 22, 22, 99.4, 100), (6, 30, 30, 71.4, 92.3), (12, 30, 30, 76.3, 94.7), (24, 30, 30, 59.1, 90.8)]
for m, n, k, mo, kd in op:
    rows.append(dict(net_product="Olyset Plus", net_class="pyrethroid-PBO", component="pyrethroid", criterion=crit_c, test_strain=K, months=m, n_nets=n, n_meet=k, pct_meet=round(100*k/n,1), mean_mortality_pct=mo, source_location="Table 3 (N ITNs passing; cone % dead)", exact="TRUE", notes=f"authors' 'permethrin component'; cone KD60 {kd}%; cone-failing pieces tunnel-tested: 9, 6, 14 pieces at 6, 12, 24 m (tunnel mortality >=96.7%); Changara district"))
pbo = [(0, 16, 16, 98.5, 98.8), (6, 30, 22, 81.4, 74.8), (12, 30, 16, 76.5, 81), (24, 30, 14, 50.9, 80.6)]
for m, n, k, mo, bfi in pbo:
    rows.append(dict(net_product="Olyset Plus", net_class="pyrethroid-PBO", component="PBO", criterion="tunnel (all nets, 1 piece per net, guinea pig, 9 holes): 24 h mortality >=80% or BFI >=90%", test_strain=A, months=m, n_nets=n, n_meet=k, pct_meet=round(100*k/n,1), mean_mortality_pct=mo, source_location="Table 4 (N ITNs passing; % dead)", exact="TRUE", notes=f"authors' 'PBO component' (strictly permethrin+PBO vs a PBO-sensitive resistant strain; permethrin alone kills few AKRON); BFI {bfi}%; text/Fig 3/abstract give 73%, 50%, 40% at 6/12/24 m, Table 4 counts give 73.3%, 53.3%, 46.7%; NO pyrethroid-only net tested against AKRON (no same-strain comparator)"))
write(key, "bioefficacy", rows, dict(country="Mozambique", study_design=des))
rows = []
for p, cl, comp, what, vals in [("Olyset Plus", "pyrethroid-PBO", "PBO", "PBO", [(12, 48), (24, 8)]),
                                ("Olyset Plus", "pyrethroid-PBO", "pyrethroid", "permethrin", [(12, 73), (24, 48)]),
                                ("MAGNet", "pyrethroid-only", "pyrethroid", "alpha-cypermethrin", [(12, 73), (24, 56)]),
                                ("Olyset Net", "pyrethroid-only", "pyrethroid", "permethrin", [(24, ">=80")]),
                                ("DuraNet", "pyrethroid-only", "pyrethroid", "alpha-cypermethrin", [(24, ">=80")])]:
    for m, v in vals:
        nn = {"Olyset Plus": 30, "MAGNet": {12: 22, 24: 19}[m] if p == "MAGNet" else None, "Olyset Net": 7, "DuraNet": 4}[p]
        rows.append(dict(net_product=p, net_class=cl, component=comp, months=m, n_nets=nn, statistic="% of baseline retained", value=v, unit="% of baseline", pct_of_baseline=v, source_location="Results 'Chemical analysis results' text; Fig 6 (bars not digitised)", exact="TRUE", notes=f"{what}; GC-FID at CRA-W, pieces pooled per net; n nets = whole nets withdrawn per Table 1; absolute g/kg not printed"))
write(key, "content", rows, dict(country="Mozambique"))
