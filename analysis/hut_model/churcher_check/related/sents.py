import sys,re
f=sys.argv[1]; pat=re.compile(sys.argv[2],re.I)
t=open(f).read()
# split into sections
parts=re.split(r'\n## ',t)
for p in parts:
    head=p.split('\n',1)[0][:70]
    for s in re.split(r'(?<=[.!?])\s+',p):
        if pat.search(s) and len(s)<1500:
            print('[%s] %s'%(head, s.strip().replace('\n',' ')))
