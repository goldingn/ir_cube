#!/usr/bin/env python3
# ARCHIVED SNAPSHOT (copied 5 Dec 2026 from the working folder ~/ir_cube_checks/2026-11-30_epi_impact; not rerun since).
# Paths below are the working-folder originals; to rerun, repoint them with analysis/hut_model/paths.R (HUT, HUT_OUT).
"""Screen full-text XML for hut-collected mosquitoes genotyped by outcome.

For each article: counts of hut terms and genotyping terms; sentences that
mention a genotyping term AND an outcome term (dead/alive/survivor/fed) AND
appear in a paragraph mentioning huts; table/figure captions with genotype +
outcome terms. Writes screen_fulltext.tsv and per-article evidence snippets.
"""
import re
import glob
import html
import json
import os

D = "/home/nick/ir_cube_checks/2026-11-30_epi_impact/dual_ai/hut_genotypes/work/search"

GENO = re.compile(r"genotyp|\bkdr\b|L1014[FS]|L995[FS]|1014[FS]|N1575Y|N1570Y|V402L|I1527T|CYP6P9|6\.5\s?kb|4\.3\s?kb|"
                  r"Cyp6aa1|CYP6AA1|Cyp9k1|CYP9K1|GSTe2|L119F|ace-?1|G119S|G280S|\bRdl\b|A296G|structural variant|"
                  r"allel(e|ic) frequenc|amplicon|whole[- ]genome|TaqMan|PCR-RFLP|AS-PCR|HOLA|CYP6P4|I236M|G454A", re.I)
OUTC = re.compile(r"\bdead\b|\balive\b|surviv|\blive\b|\bkilled\b|blood[- ]?fed|\bunfed\b|\bfed\b|veranda|exit trap|"
                  r"\bdied\b|mortality", re.I)
HUT = re.compile(r"\bhuts?\b", re.I)


def text_of(x):
    x = re.sub(r"<[^>]+>", " ", x)
    return re.sub(r"\s+", " ", html.unescape(x)).strip()


rows = []
ev = {}
for f in sorted(glob.glob(f"{D}/xml/PMC*.xml")):
    pmcid = os.path.basename(f)[:-4]
    x = open(f, encoding="utf-8", errors="replace").read()
    body_m = re.search(r"<body\b.*?</body>", x, flags=re.S)
    has_body = bool(body_m)
    title = text_of(re.search(r"<article-title\b.*?</article-title>", x, flags=re.S).group(0)) if re.search(r"<article-title\b", x) else ""
    year = ""
    m = re.search(r"<pub-date[^>]*>.*?<year>(\d{4})</year>", x, flags=re.S)
    if m:
        year = m.group(1)
    paras = re.findall(r"<p\b.*?</p>", x, flags=re.S)
    n_hut = len(HUT.findall(text_of(x)))
    n_geno = len(GENO.findall(text_of(x)))
    hits = []
    for p in paras:
        t = text_of(p)
        if not HUT.search(t):
            continue
        for s in re.split(r"(?<=[.;])\s+(?=[A-Z(])", t):
            if GENO.search(s) and OUTC.search(s):
                hits.append(s[:400])
    caps = []
    for c in re.findall(r"<(?:table-wrap|fig)\b.*?</(?:table-wrap|fig)>", x, flags=re.S):
        cap = re.search(r"<caption\b.*?</caption>", c, flags=re.S)
        lab = re.search(r"<label>(.*?)</label>", c, flags=re.S)
        ct = text_of(cap.group(0)) if cap else ""
        if GENO.search(ct) and OUTC.search(ct):
            caps.append(((text_of(lab.group(1)) if lab else "") + ": " + ct)[:400])
    supp = [text_of(s)[:200] for s in re.findall(r"<supplementary-material\b.*?</supplementary-material>", x, flags=re.S)]
    score = len(hits) + 3 * len(caps)
    rows.append([pmcid, year, str(has_body), str(n_hut), str(n_geno), str(len(hits)), str(len(caps)), str(score), title[:200]])
    ev[pmcid] = {"title": title, "year": year, "hits": hits, "caps": caps, "supp": supp}

rows.sort(key=lambda r: -int(r[7]))
with open(f"{D}/screen_fulltext.tsv", "w") as fo:
    fo.write("pmcid\tyear\thas_body\tn_hut\tn_geno\tn_hut_para_geno_outcome_sentences\tn_geno_outcome_captions\tscore\ttitle\n")
    for r in rows:
        fo.write("\t".join(r) + "\n")
json.dump(ev, open(f"{D}/screen_evidence.json", "w"), indent=1)
print(sum(1 for r in rows if r[2] == "True"), "with body of", len(rows))
print(sum(1 for r in rows if int(r[7]) > 0), "with score>0")
