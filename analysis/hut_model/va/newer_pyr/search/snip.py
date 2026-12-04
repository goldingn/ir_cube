# print abstract and paragraphs matching keywords, trimmed
import sys, re
f = sys.argv[1]; maxp = int(sys.argv[2]) if len(sys.argv) > 2 else 400
t = open(f, errors="ignore").read()
lines = t.split("\n")
kw = re.compile(r"(susceptib|tube|bottle|discriminat|diagnostic|intensity|releas|treatment arms|following treatments|were tested|were compared|study period|was conducted (from|between|in)|carried out (from|between)|hut station|latitude|°N|°S|Kisumu|F0|F1|larvae collected)", re.I)
for l in lines:
    if l.startswith(("TITLE","ID doi","PUBDATE","AUTHORS")): print(l[:200])
    elif l.startswith("ABSTRACT"): print(l[:1500])
for l in lines:
    if l.startswith(("TITLE","ID ","PUBDATE","AUTHORS","ABSTRACT")): continue
    if l.startswith("## "): continue
    if kw.search(l) and not l.startswith("TABLE"):
        print("*", l[:maxp])
    elif l.startswith("TABLE") and re.search(r"(susceptib|bioassay|mortality|treatment)", l, re.I):
        print(l[:250])
