from w import write
key = "martin2024b"
des = "prospective durability cohort nested in Misungwi cRCT (Tanzania), nets distributed Jan 2019; 30 nets per type sampled at 6-30 m, 50 at 36 m; lab cone/tunnel tests at PAMVERC Mwanza (Kisumu) and KCMUCo Moshi (Muleba-Kis)"
K = "An. gambiae s.s. Kisumu (pyrethroid-susceptible)"
R = "An. gambiae s.s. Muleba-Kis (pyrethroid-resistant: kdr-East L1014S + mixed-function-oxidase (P450) metabolic resistance; larval selection with alpha-cypermethrin 0.08 ug/ml; permethrin LD50 rose 31->96 ug/ml from year 1 to 3 while alpha-cypermethrin LD50 fell 12.4->5.9)"
S3 = "Additional file S1 (mmc1.pdf) Supplementary Table S3"
cls = {"Olyset Plus": "pyrethroid-PBO", "Interceptor": "pyrethroid-only"}
# Table S3 cone (Kisumu): months, N nets, N pieces, N exposed, N KD, N dead, N passed cone
cone = {"Interceptor": [(0,30,150,2868,2834,2749,30),(12,30,120,2347,1589,1224,3),(24,30,120,2349,911,596,0),(36,50,200,7242,1554,873,0)],
        "Olyset Plus": [(0,30,150,2841,2841,2817,30),(12,30,120,2302,1612,1275,3),(24,30,120,2374,936,669,0),(36,50,200,3896,587,494,0)]}
pctdead = {"Interceptor": [96,52,25,12], "Olyset Plus": [99,55,28,13]}
# tunnel (Kisumu, nets failing cone): N ITNs, N exposed, N dead, N passed tunnel, % passage printed
tun = {"Interceptor": [(0,15,939,640,None,"NA"),(12,27,2398,1770,27,100),(24,30,2608,1560,30,100),(36,50,4496,2963,50,100)],
       "Olyset Plus": [(0,None,None,None,None,"NA"),(12,27,2495,1908,27,95),(24,30,2809,1809,30,100),(36,50,4649,3194,50,100)]}
rows = []
for p in ["Olyset Plus", "Interceptor"]:
    for i, (m, n, npc, nexp, nkd, nd, npass) in enumerate(cone[p]):
        rows.append(dict(net_product=p, net_class=cls[p], component="pyrethroid", criterion="cone only: KD60 >=95% or 24 h mortality >=80%", test_strain=K, months=m, n_nets=n, n_meet=npass, pct_meet=round(100*npass/n,1), mean_mortality_pct=pctdead[p][i],
            source_location=S3 + " cone block (N ITNs tested; N passed cone; % dead)", exact="TRUE",
            notes=f"{npc} pieces; {nexp} mosquitoes exposed, {nkd} KD60, {nd} dead at 24 h (exact counts printed); pct_meet computed from printed counts" + ("; Kisumu = permethrin effect (PBO not separable but susceptible strain)" if p=="Olyset Plus" else "")))
        tm, tn, texp, tdead, tpass, tpct = tun[p][i]
        if m > 0:
            ov = npass + tpass
            rows.append(dict(net_product=p, net_class=cls[p], component="pyrethroid", criterion="WHO overall: cone (KD60 >=95% or 24 h mort >=80%) or, for cone-failing nets, tunnel (guinea pig, 9 holes; 24 h mort >=80% or BFI >=90%)", test_strain=K, months=m, n_nets=n, n_meet=ov, pct_meet=round(100*ov/n,1), mean_mortality_pct=round(100*tdead/texp,1),
                source_location=S3 + " (N passed cone + N passed Tunnel)", exact="FALSE",
                notes=f"n_meet = N passed cone ({npass}) + N passed tunnel ({tpass}) (sum derived); tunnel: {tn} nets, {texp} exposed, {tdead} dead at 24 h; mean_mortality_pct here = tunnel 24 h mortality (dead/exposed); printed tunnel % passage = {tpct}" + ("; INCONSISTENCY: Table S3 prints 27 passed but % passage 95" if (p=="Olyset Plus" and m==12) else "") + "; main text (Results) instead says tunnel pass at 36 m = 88% Interceptor, 100% Olyset Plus, not matching Table S3; most nets passed via BFI (75%) rather than mortality (10%)"))
# resistant strain, Table S5: cone and tunnel 24 h mortality, OP vs Interceptor
S5 = "Additional file S1 Supplementary Table S5 (and Fig. 3)"
res = [(0,67,7,84,26),(12,7,2,46,40),(24,5,1,44,21),(30,2,0,44,53),(36,6,2,33,17)]
for (m, coP, coI, tuP, tuI) in res:
    for p, co, tu in [("Olyset Plus", coP, tuP), ("Interceptor", coI, tuI)]:
        comp = "whole net" if p == "Olyset Plus" else "pyrethroid"
        nt = "permethrin+PBO together (P450-resistant strain); " if p=="Olyset Plus" else "alpha-cypermethrin vs resistant strain; "
        rows.append(dict(net_product=p, net_class=cls[p], component=comp, criterion="cone 24 h mortality (% of mosquitoes), no pass criterion", test_strain=R, months=m, n_nets=None, n_meet=None, pct_meet=None, mean_mortality_pct=co, source_location=S5 + " cone", exact="TRUE", notes=nt + "n nets/mosquitoes per time point not printed for the resistant strain (sampling design: 30 nets per type at 0-30 m, 50 at 36 m); 30 m tested because annual time point failed; text: Olyset Plus cone KD60 96% vs 17% Interceptor when new"))
        rows.append(dict(net_product=p, net_class=cls[p], component=comp, criterion="tunnel 24 h mortality (% of mosquitoes), no pass criterion", test_strain=R, months=m, n_nets=None, n_meet=None, pct_meet=None, mean_mortality_pct=tu, source_location=S5 + " tunnel", exact="TRUE", notes=nt + "most Olyset Plus nets after 0 m tested in tunnel; resistance of colony changed over the 3 years (see test_strain)"))
write(key, "bioefficacy", rows, dict(country="Tanzania", study_design=des))
