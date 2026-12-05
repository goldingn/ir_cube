# ARCHIVED SNAPSHOT (copied 5 Dec 2026 from the working folder ~/ir_cube_checks/2026-11-30_epi_impact; not rerun since).
# Paths below are the working-folder originals; to rerun, repoint them with analysis/hut_model/paths.R (HUT, HUT_OUT).
# helper: write per-source CSVs with the brief's column sets
import csv, os
D = "/home/nick/ir_cube_checks/2026-11-30_epi_impact/dual_ai/durability/data"
COLS = {
 "bioefficacy": "key,country,study_design,net_product,net_class,component,criterion,test_strain,months,n_nets,n_meet,pct_meet,mean_mortality_pct,source_location,exact,notes".split(","),
 "content": "key,country,net_product,net_class,component,months,n_nets,statistic,value,unit,pct_of_baseline,source_location,exact,notes".split(","),
 "hut": "key,country,site,net_product,net_class,months,species,n_total,n_dead,holding_h,source_location,exact,notes".split(","),
 "estimates": "key,net_product,component,quantity,value,lower,upper,unit,definition,source_location,notes".split(","),
}
def write(key, kind, rows, common=None):
    common = common or {}
    path = os.path.join(D, f"{key}_{kind}.csv")
    with open(path, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=COLS[kind])
        w.writeheader()
        for r in rows:
            rr = {"key": key, **common, **r}
            bad = set(rr) - set(COLS[kind])
            if bad: raise ValueError(f"unknown columns {bad}")
            w.writerow({c: ("" if rr.get(c) is None else rr.get(c)) for c in COLS[kind]})
    print(path, len(rows))
