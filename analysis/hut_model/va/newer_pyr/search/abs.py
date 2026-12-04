# print Europe PMC abstract for a query
import sys, json, urllib.request, urllib.parse
for q in sys.argv[1:]:
    url = "https://www.ebi.ac.uk/europepmc/webservices/rest/search?" + urllib.parse.urlencode({"query": q, "format": "json", "resultType": "core", "pageSize": 3})
    try:
        d = json.load(urllib.request.urlopen(url, timeout=90))
    except Exception as e:
        print("ERR", q, e); continue
    for r in d["resultList"]["result"][:2]:
        print("==", q, "|", r.get("pubYear"), r.get("doi"), r.get("pmid"), r.get("pmcid"), r.get("isOpenAccess"))
        print("TITLE:", r.get("title"))
        print("ABS:", (r.get("abstractText") or "")[:3000])
