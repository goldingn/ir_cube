import json, sys, urllib.request, urllib.parse
q = sys.argv[1]; out = sys.argv[2]
url = "https://www.ebi.ac.uk/europepmc/webservices/rest/search?" + urllib.parse.urlencode({"query": q, "format": "json", "pageSize": 200, "resultType": "lite"})
d = json.load(urllib.request.urlopen(url))
rows = []
for r in d["resultList"]["result"]:
    if r.get("pmcid"):
        rows.append((r.get("pubYear"), r["pmcid"], r.get("authorString","")[:40], r.get("title","")[:120]))
rows.sort()
with open(out, "w") as f:
    for row in rows: f.write("\t".join(row) + "\n")
print(d["hitCount"], len(rows))
