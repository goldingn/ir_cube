import sys,re
pat=re.compile(r'genotyp|kdr|L1014|L995|CYP6P9|ace-1|G119S|allele|TaqMan|N1575Y|GSTe2|L119F|Cyp9k1|CYP9K1|6\.5 ?kb|4\.3 ?kb|whole.genome|amplicon',re.I)
ctx=re.compile(r'\b(live|alive|dead|surviv\w*|unfed|blood.?fed|veranda|exit|room|hut)\b',re.I)
w=int(sys.argv[2]) if len(sys.argv)>2 else 250
t=open(sys.argv[1],errors='ignore').read()
t=re.sub(r'\s+',' ',t)
last=-1
for m in pat.finditer(t):
    if m.start()<last: continue
    s=max(0,m.start()-w); e=min(len(t),m.end()+w)
    seg=t[s:e]
    if len(ctx.findall(seg))>=1 and re.search(r'hut|dead|alive|live|surviv',seg,re.I):
        print('...'+seg+'...\n'); last=e
