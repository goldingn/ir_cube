import re, sys, json
hits = [l.rstrip("\n").split("\t") for l in open(sys.argv[1])]
pat = re.compile(r"(held|holding|kept|maintained|placed)\b[^.]{0,250}(\d+\s*(h|hr|hrs|hours)\b|overnight|°C|delayed)|delayed mortality|mortality[^.]{0,60}(\d+\s*(h|hours))|(48|72)\s*(h|hours)", re.I)
for year, pmc, au, ti in hits:
    try: t = open("sample/txt/%s.txt" % pmc).read()
    except FileNotFoundError: t = ""
    sents = re.split(r"(?<=[.!?])\s+(?=[A-Z])", t)
    hit = [s for s in sents if pat.search(s) and len(s) < 500]
    print("\n##", year, pmc, au, "|", ti[:90], "| chars", len(t))
    for s in hit[:6]: print("  -", s)
