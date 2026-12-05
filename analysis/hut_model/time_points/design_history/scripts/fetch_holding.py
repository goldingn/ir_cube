import re, sys, html, time, urllib.request, os, json
hits = [l.rstrip("\n").split("\t") for l in open(sys.argv[1])]
outdir = sys.argv[2]; os.makedirs(outdir, exist_ok=True)
pat = re.compile(r"(held|holding|kept|maintained|transferred)[^.]{0,200}(\d+\s*(h|hours|hrs)\b|overnight|°C|delayed)|delayed mortality[^.]{0,200}(\d+\s*(h|hours))|(\d+\s*(h|hours))[^.]{0,80}(after|post)[- ]?(collection|exposure)", re.I)
res = {}
for year, pmc, au, ti in hits:
    fn = os.path.join(outdir, pmc + ".txt")
    if not os.path.exists(fn):
        try:
            x = urllib.request.urlopen("https://www.ebi.ac.uk/europepmc/webservices/rest/%s/fullTextXML" % pmc).read().decode("utf8", "ignore")
        except Exception as e:
            x = ""
        x = re.sub(r"<ref-list.*?</ref-list>", " ", x, flags=re.S)
        t = html.unescape(re.sub(r"<[^>]+>", " ", x)); t = " ".join(t.split())
        open(fn, "w").write(t); time.sleep(0.3)
    t = open(fn).read()
    sents = re.split(r"(?<=[.!?])\s+(?=[A-Z])", t)
    hit = [s for s in sents if pat.search(s) and len(s) < 600]
    res[pmc] = dict(year=year, au=au, ti=ti, n=len(t), sents=hit[:8])
json.dump(res, open(sys.argv[3], "w"), indent=1)
