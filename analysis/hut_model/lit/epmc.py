import json, sys, urllib.request, urllib.parse
q = sys.argv[1]
n = int(sys.argv[2]) if len(sys.argv) > 2 else 5
url = "https://www.ebi.ac.uk/europepmc/webservices/rest/search?" + urllib.parse.urlencode({"query": q, "resultType": "core", "format": "json", "pageSize": n})
d = json.load(urllib.request.urlopen(url))
for r in d['resultList']['result']:
    print("==", r.get('title'))
    print("  ", r.get('authorString','')[:200], "|", r.get('journalInfo',{}).get('journal',{}).get('title'), r.get('pubYear'), "| doi:", r.get('doi'), "| pmcid:", r.get('pmcid'), "| pmid:", r.get('pmid'))
    if len(sys.argv) > 3:
        print("  ABS:", r.get('abstractText'))
