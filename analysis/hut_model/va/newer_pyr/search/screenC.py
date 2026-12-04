import sys, re, os
bio = re.compile(r"(WHO (susceptibility|tube|insecticide susceptibility|cylinder|test kit|kit|bioassay|resistance)|susceptibility (test|bioassay|assay)|CDC bottle|bottle (bio)?assay|discriminating (dose|concentration)|diagnostic (dose|concentration)|resistance intensity|0\.05 ?% (deltamethrin|lambda)|deltamethrin 0\.05|0\.75 ?% permethrin|1 ?% permethrin|permethrin 0\.75|impregnated papers?|treated papers?|resistance status|mortality rate[s]? (of|in) (the )?(wild|field|F1|adult))", re.I)
rel = re.compile(r"(released?\b|releases|release-recapture|mark[- ]release|laboratory[- ]reared|insectary[- ]reared|Kisumu|free[- ]flying|wild|natural populations?)", re.I)
for f in sys.argv[1:]:
    t = open(f, errors="ignore").read()
    title = re.search(r"TITLE: (.*)", t); title = title.group(1)[:200] if title else ""
    ab = re.search(r"ABSTRACT: (.*)", t); ab = ab.group(1)[:1500] if ab else ""
    print("=" * 100); print(os.path.basename(f), "|", title); print("ABS:", ab)
    sents = re.split(r"(?<=[.!?])\s+", t)
    bs = [s for s in sents if bio.search(s)]
    print("BIOASSAY sentences: %d" % len(bs))
    for s in bs[:8]: print("  -", s[:350].replace("\n"," "))
    rs = {}
    for m in rel.finditer(t): rs[m.group(0).lower()] = rs.get(m.group(0).lower(),0)+1
    print("RELEASE/WILD terms:", rs)
