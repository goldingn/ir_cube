from w import write
key = "mosha2022"
src = "Appendix (mmc1.pdf) table S5, p 9; n = 30 nets per group (main text Results)"
rows = []
for p, cl, comp, what, vals in [("Interceptor", "pyrethroid-only", "pyrethroid", "alpha-cypermethrin (spec 5.0 g/kg; polyester, coated)", [(4.7, 0.4), (2.3, 1.3), (1.6, 1.2)]),
                                ("Olyset Plus", "pyrethroid-PBO", "pyrethroid", "permethrin (spec 20 g/kg; polyethylene, incorporated)", [(19.4, 0.4), (12.9, 3.2), (10.5, 3.3)]),
                                ("Olyset Plus", "pyrethroid-PBO", "PBO", "PBO (spec 10 g/kg)", [(9.6, 0.3), (4.0, 1.4), (2.9, 1.7)])]:
    for m, (v, sd) in zip((0, 12, 24), vals):
        rows.append(dict(net_product=p, net_class=cl, component=comp, months=m, n_nets=30, statistic="mean (SD)", value=v, unit="g/kg", pct_of_baseline=round(100*v/vals[0][0], 1), source_location=src, exact="FALSE" if m else "TRUE", notes=f"{what}; SD {sd}; pct_of_baseline derived vs new nets (t0); main text: PBO retention 30% at 24 m; Misungwi cRCT (Jan 2019 distribution); n per time point stated once ('30 nets per group')"))
write(key, "content", rows, dict(country="Tanzania"))
write(key, "estimates", [
 dict(net_product="Olyset Plus", component="physical", quantity="share of inspected study nets torn (hole area >=790 cm2) at 12/24 m", value="28.6/43.1", unit="%", definition="appendix S4; n inspected 245/188", source_location="Appendix table S4", notes="PHYSICAL; Interceptor 13.3/28.4% (n 286/303)"),
 dict(net_product="Olyset Plus", component="whole net (epidemiological)", quantity="duration of superior malaria-prevalence effect vs Interceptor", value=12, unit="months", definition="cRCT: PBO LLIN superior at 12 m, not at 24 m", source_location="Discussion", notes="epidemiological, not bioefficacy; low PBO-net use (~30% at 24 m)")])
