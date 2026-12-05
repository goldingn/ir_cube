#!/usr/bin/env python3
# ARCHIVED SNAPSHOT (copied 5 Dec 2026 from the working folder ~/ir_cube_checks/2026-11-30_epi_impact; not rerun since).
# Paths below are the working-folder originals; to rerun, repoint them with analysis/hut_model/paths.R (HUT, HUT_OUT).
"""Fetch PMC full-text XML from NCBI efetch in batches; split into one file per article."""
import re
import time
import urllib.request
import urllib.parse
import os

D = "/home/nick/ir_cube_checks/2026-11-30_epi_impact/dual_ai/hut_genotypes/work/search"
ids = [l.strip() for l in open(f"{D}/pmcids.txt") if l.strip()]
todo = [i for i in ids if not os.path.exists(f"{D}/xml/{i}.xml") or os.path.getsize(f"{D}/xml/{i}.xml") < 2000]
print(len(todo), "to fetch")
B = 40
for s in range(0, len(todo), B):
    batch = todo[s:s + B]
    q = ",".join(i.replace("PMC", "") for i in batch)
    url = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?" + urllib.parse.urlencode({"db": "pmc", "id": q, "retmode": "xml"})
    for attempt in range(3):
        try:
            with urllib.request.urlopen(url, timeout=180) as r:
                txt = r.read().decode("utf-8", "replace")
            break
        except Exception as e:
            print("retry", e)
            time.sleep(5)
    arts = re.findall(r"<article\b.*?</article>", txt, flags=re.S)
    n = 0
    for a in arts:
        m = re.search(r'<article-id pub-id-type="(?:pmc|pmcid)">(?:PMC)?(\d+)</article-id>', a)
        if not m:
            m = re.search(r'<article-id pub-id-type="pmcaid">(\d+)</article-id>', a)
        if not m:
            continue
        with open(f"{D}/xml/PMC{m.group(1)}.xml", "w") as f:
            f.write(a)
        n += 1
    print(s, len(batch), n, flush=True)
    time.sleep(0.5)
