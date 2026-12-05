#!/usr/bin/env python3
# ARCHIVED SNAPSHOT (copied 5 Dec 2026 from the working folder ~/ir_cube_checks/2026-11-30_epi_impact; not rerun since).
# Paths below are the working-folder originals; to rerun, repoint them with analysis/hut_model/paths.R (HUT, HUT_OUT).
"""Run a Europe PMC search, page through all results, save JSON, print count.

Usage: epmc_query.py <label> <query>
"""
import json
import sys
import time
import urllib.parse
import urllib.request
from datetime import datetime, timezone, timedelta

BASE = "https://www.ebi.ac.uk/europepmc/webservices/rest/search"
OUTDIR = "/home/nick/ir_cube_checks/2026-11-30_epi_impact/dual_ai/hut_genotypes/work/search/queries"

label, query = sys.argv[1], sys.argv[2]
results = []
cursor = "*"
hit_count = None
while True:
    params = {
        "query": query,
        "format": "json",
        "pageSize": "1000",
        "resultType": "lite",
        "cursorMark": cursor,
    }
    url = BASE + "?" + urllib.parse.urlencode(params)
    with urllib.request.urlopen(url, timeout=120) as r:
        d = json.load(r)
    hit_count = d.get("hitCount")
    page = d.get("resultList", {}).get("result", [])
    results.extend(page)
    nxt = d.get("nextCursorMark")
    if not page or nxt is None or nxt == cursor:
        break
    cursor = nxt
    time.sleep(0.5)

awst = datetime.now(timezone(timedelta(hours=8))).strftime("%Y-%m-%d %H:%M AWST")
out = {"label": label, "query": query, "run": awst, "hitCount": hit_count,
       "results": results}
with open(f"{OUTDIR}/{label}.json", "w") as f:
    json.dump(out, f, indent=1)
print(f"{label}\t{hit_count}\t{len(results)}\t{awst}")
