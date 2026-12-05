# Europe PMC search, all pages, to TSV: year, pmcid, doi, OA flag, authors, title, (abstract in json)
import sys, json, urllib.request, urllib.parse, time
q = sys.argv[1]; out = sys.argv[2]
base = "https://www.ebi.ac.uk/europepmc/webservices/rest/search"
cursor = "*"; res = []
while True:
    url = base + "?" + urllib.parse.urlencode({"query": q, "format": "json", "pageSize": 1000, "cursorMark": cursor, "resultType": "core"})
    for attempt in range(3):
        try:
            d = json.load(urllib.request.urlopen(url, timeout=120)); break
        except Exception as e:
            print("retry", e, file=sys.stderr); time.sleep(5)
    r = d.get("resultList", {}).get("result", [])
    res += r
    nc = d.get("nextCursorMark")
    print(d.get("hitCount"), len(res), file=sys.stderr)
    if not r or nc == cursor: break
    cursor = nc
json.dump(res, open(out + ".json", "w"))
with open(out + ".tsv", "w") as f:
    for x in res:
        f.write("\t".join([str(x.get("pubYear", "")), x.get("pmcid", "-"), x.get("doi", "-"), x.get("source","")+":"+x.get("id",""), x.get("isOpenAccess", ""), (x.get("authorString", "") or "")[:40], (x.get("title", "") or "").replace("\t", " "), (x.get("journalInfo",{}) or {}).get("journal",{}).get("medlineAbbreviation","") or x.get("bookOrReportDetails",{}).get("publisher","") ]) + "\n")
