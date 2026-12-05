q() { curl -s "https://www.ebi.ac.uk/europepmc/webservices/rest/search?query=$(python3 -c "import urllib.parse,sys;print(urllib.parse.quote(sys.argv[1]))" "$1")&format=json&pageSize=${2:-8}&resultType=lite" | python3 -c "
import json,sys
d=json.load(sys.stdin)
print('hits',d.get('hitCount'))
for r in d['resultList']['result']:
  print(' ',r.get('id'),r.get('source'),r.get('pmcid',''),r.get('doi',''),r.get('pubYear'),'|',r.get('authorString','')[:50],'|',r.get('title','')[:110],'|',r.get('journalTitle',''))
"; }
