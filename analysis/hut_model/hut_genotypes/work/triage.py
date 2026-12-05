import sys,re
g=re.compile(r'genotyp|kdr|L1014|L995|CYP6P9|ace-?1|G119S|allel|N1575Y|GSTe2|L119F|Cyp9k1|6\.5 ?kb|4\.3 ?kb|whole.genome',re.I)
o=re.compile(r'\b(live|alive|dead|surviv\w*|unfed|blood.?fed|veranda\w*|exit\w*)\b',re.I)
for f in sys.argv[1:]:
    t=re.sub(r'\s+',' ',open(f,errors='ignore').read())
    n=0
    for m in g.finditer(t):
        seg=t[max(0,m.start()-150):m.end()+150]
        if o.search(seg) and re.search(r'hut',t[max(0,m.start()-600):m.end()+600],re.I): n+=1
    title=re.search(r'TITLE: (.{0,110})',t)
    print(n, f, title.group(1) if title else t[:110])
