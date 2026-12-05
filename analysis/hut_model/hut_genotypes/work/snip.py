import sys,re
pat=re.compile(sys.argv[2] if len(sys.argv)>2 else r'genotyp|kdr|L1014|L995|CYP6P9|ace-1|G119S|allele|TaqMan|N1575Y|GSTe2|L119F',re.I)
w=int(sys.argv[3]) if len(sys.argv)>3 else 300
t=open(sys.argv[1],errors='ignore').read()
t=re.sub(r'\s+',' ',t)
last=-1
for m in pat.finditer(t):
    if m.start()<last: continue
    s=max(0,m.start()-w); e=min(len(t),m.end()+w)
    print('...'+t[s:e]+'...\n')
    last=e
