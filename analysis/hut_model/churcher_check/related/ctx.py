import sys,re
f=sys.argv[1]; t=open(f).read()
for key in sys.argv[2:]:
    for m in re.finditer(re.escape(key),t):
        a=max(0,m.start()-int(700)); b=min(len(t),m.end()+700)
        # find last section heading before
        h=[x for x in re.finditer(r'\n## ([^\n]+)',t[:m.start()])]
        print('>>> [%s] section: %s'%(key, h[-1].group(1)[:80] if h else '?'))
        print(t[a:b].replace('\n',' ')); print()
