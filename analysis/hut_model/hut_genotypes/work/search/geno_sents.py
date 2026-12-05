import re,html,sys
GENO = re.compile(r"genotyp|\bkdr\b|L1014[FS]|1014[FS]|N1575Y|V402L|I1527T|CYP6P9|6\.5\s?kb|4\.3\s?kb|Cyp9k1|CYP9K1|GSTe2|L119F|ace-?1|G119S|\bRdl\b|allel|amplicon|whole[- ]genome|TaqMan|CYP6P4|I236M|G454A", re.I)
def t(x): return re.sub(r'\s+',' ',html.unescape(re.sub(r'<[^>]+>',' ',x)))
n=int(sys.argv[1])
for p in sys.argv[2:]:
    x=open(f'xml/{p}.xml').read()
    doi=re.search(r'pub-id-type="doi">([^<]+)',x)
    ti=t(re.search(r'<article-title\b.*?</article-title>',x,re.S).group(0))
    print('#####',p,doi.group(1) if doi else '',ti[:120])
    T=t(re.search(r'<body.*</body>',x,re.S).group(0)) if '<body' in x else t(x)
    k=0
    for s in re.split(r'(?<=[.;])\s+(?=[A-Z(])',T):
        if GENO.search(s):
            print('  -',s[:250]); k+=1
            if k>=n: break
