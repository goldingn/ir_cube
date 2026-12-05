import re, sys, html, time, urllib.request, os
hits=[l.rstrip("\n").split("\t") for l in open(sys.argv[1])]
out=sys.argv[2]; n=0
for year,pmc,au,ti in hits:
    fn=os.path.join(out,pmc+".txt")
    if os.path.exists(fn) and os.path.getsize(fn)>2000: continue
    try:
        x=urllib.request.urlopen("https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=pmc&id=%s"%pmc[3:],timeout=60).read().decode("utf8","ignore")
    except Exception as e:
        x=""
    x=re.sub(r"<ref-list.*?</ref-list>"," ",x,flags=re.S)
    t=html.unescape(re.sub(r"<[^>]+>"," ",x)); t=" ".join(t.split())
    open(fn,"w").write(t); n+=1; time.sleep(0.4)
print('fetched',n)
