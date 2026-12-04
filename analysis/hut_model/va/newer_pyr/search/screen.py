# Print screening snippets for each full text: title, products, bioassay sentences, release terms
import sys, re, glob, os
prods = ["Interceptor G2","Interceptor®","Interceptor","PermaNet 2.0","PermaNet® 2.0","PermaNet 3.0","PermaNet® 3.0","PermaNet Dual","Olyset Net","Olyset® Net","Olyset Plus","Olyset Duo","Olyset","MAGNet","MagNet","DuraNet","Yorkool","LifeNet","MiraNet","Royal Sentry","Royal Guard","SafeNet","Panda","Yahe","Netprotect","DawaPlus","Veeralin","Vector Guard","ICON","Tsara","pyrethroid-only","pyrethroid only","standard pyrethroid","alpha-cypermethrin","alphacypermethrin","deltamethrin","permethrin"]
bio = re.compile(r"(WHO (susceptibility|tube|insecticide susceptibility|cylinder|bioassay)|susceptibility (test|bioassay|assay)|CDC bottle|bottle (bio)?assay|discriminating (dose|concentration)|diagnostic (dose|concentration)|resistance intensity|intensity bioassay|0\.05 ?% deltamethrin|deltamethrin 0\.05|0\.75 ?% permethrin|permethrin 0\.75|alpha-?cypermethrin 0\.05|0\.05 ?% alpha|impregnated papers?|treated papers?)", re.I)
rel = re.compile(r"(release[ds]?\b|release-recapture|mark[- ]release|laboratory[- ]reared|insectary[- ]reared|Kisumu strain|FANG|FUMOZ|hybrid strain|reciprocal cross|F1 hybrid|free[- ]flying|wild[- ]free|natural populations? of)", re.I)
for f in sys.argv[1:]:
    t = open(f, errors="ignore").read()
    title = re.search(r"TITLE: (.*)", t); title = title.group(1)[:150] if title else os.path.basename(f)
    print("=" * 100); print(os.path.basename(f), "|", title)
    found = [p for p in prods if p.lower() in t.lower()]
    print("PRODUCTS:", ", ".join(found))
    sents = re.split(r"(?<=[.!?])\s+", t)
    bs = [s for s in sents if bio.search(s)]
    print("BIOASSAY sentences: %d" % len(bs))
    for s in bs[:6]: print("  -", s[:300])
    rs = sorted(set(m.group(0).lower() for m in rel.finditer(t)))
    print("RELEASE/WILD terms:", rs)
    m = re.search(r"(Côte d.Ivoire|Benin|Burkina Faso|Tanzania|Cameroon|Kenya|Ethiopia|Togo|Ghana|Uganda|Mozambique|Madagascar|Mali|Nigeria|Senegal|Gambia|India|Malawi|Zambia|Sudan)", t)
    print("FIRST COUNTRY:", m.group(0) if m else None)
