from w import write
key = "mosha2024"
src = "Appendix (mmc1.pdf) table S7, p 8"
rows = []
for p, cl, comp, what, new, v36 in [("Interceptor", "pyrethroid-only", "pyrethroid", "alpha-cypermethrin (spec 5.0 g/kg)", (4.7, 0.4), (0.8, 0.8)),
                                    ("Olyset Plus", "pyrethroid-PBO", "pyrethroid", "permethrin (spec 20 g/kg)", (19.4, 0.4), (8.3, 2.8)),
                                    ("Olyset Plus", "pyrethroid-PBO", "PBO", "PBO (spec 10 g/kg)", (9.6, 0.3), (0.7, 0.8))]:
    rows.append(dict(net_product=p, net_class=cl, component=comp, months=0, n_nets=None, statistic="mean (SD)", value=new[0], unit="g/kg", pct_of_baseline=100, source_location=src, exact="TRUE", notes=f"{what}; SD {new[1]}; new nets (same values as Mosha 2022 appendix S5)"))
    rows.append(dict(net_product=p, net_class=cl, component=comp, months=36, n_nets=None, statistic="mean (SD)", value=v36[0], unit="g/kg", pct_of_baseline=round(100*v36[0]/new[0], 1), source_location=src, exact="FALSE", notes=f"{what}; SD {v36[1]}; column header printed '36 months (t24)'; pct_of_baseline derived; n nets not printed in appendix (main article not read: Lancet site blocked automated download though CC-BY); 12 and 24 m values in mosha2022"))
write(key, "content", rows, dict(country="Tanzania"))
