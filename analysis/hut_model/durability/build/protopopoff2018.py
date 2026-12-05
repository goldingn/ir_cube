from w import write
key = "protopopoff2018"
src = "Results text (net use paragraph); Discussion"
rows = []
for p, cl, comp, what, vals in [("Olyset Net", "pyrethroid-only", "pyrethroid", "permethrin", [(0, 21.4), (12, 21.5), (21, 16.7)]),
                                ("Olyset Plus", "pyrethroid-PBO", "pyrethroid", "permethrin", [(0, 20.9), (12, 14.7), (21, 12.2)]),
                                ("Olyset Plus", "pyrethroid-PBO", "PBO", "PBO", [(0, 9.5), (12, 2.9), (21, 1.6)])]:
    for m, v in vals:
        rows.append(dict(net_product=p, net_class=cl, component=comp, months=m, n_nets=None, statistic="mean (presumed; 'concentration')", value=v, unit="g/kg", pct_of_baseline=round(100*v/vals[0][1], 1), source_location=src, exact="FALSE" if m else "TRUE", notes=f"{what}; HPLC at yearly intervals; n nets not printed (Lukole 2022, same Muleba trial, used 10 per type); pct_of_baseline derived; Discussion: 83% PBO loss at 21 m, permethrin loss over 2 y 42% Olyset Plus vs 22% Olyset Net; overlaps lukole2022 (its 21 m PBO = 1.4)"))
write(key, "content", rows, dict(country="Tanzania"))
