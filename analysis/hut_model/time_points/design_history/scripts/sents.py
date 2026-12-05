import re,sys
t=open(sys.argv[1]).read()
s=re.split(r'(?<=[.!?])\s+',t)
pat=re.compile(sys.argv[2],re.I)
for x in s:
    if pat.search(x) and len(x)<800: print('-',' '.join(x.split()))
