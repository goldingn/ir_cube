import sys,re
t=open(sys.argv[1],errors='ignore').read()
t=re.sub(r'[ \t]+',' ',t)
pats=[r'\b(19|20)\d\d\b.{0,40}(to|and|until|–|-).{0,30}\b(19|20)\d\d\b|(January|February|March|April|May|June|July|August|September|October|November|December)[^.]{0,40}(19|20)\d\d',
      r'\d+°\s?\d*[′\']?\s?[NS]|\d+\.\d+°\s?[NSEW]|latitude',
      r'WHO (susceptibility|tube|cylinder|bioassay|test)|CDC bottle|diagnostic (dose|concentration)|discriminating (dose|concentration)|susceptibility test']
for p in pats:
    seen=0
    for m in re.finditer(p,t):
        s=max(0,m.start()-200); e=min(len(t),m.end()+300)
        print('['+p[:15]+']',t[s:e].replace('\n',' '),'\n'); seen+=1
        if seen>=int(sys.argv[2] if len(sys.argv)>2 else 4): break
