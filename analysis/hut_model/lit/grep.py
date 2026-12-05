# print context windows around regex matches in a saved text
import sys, re
t = open(sys.argv[1]).read()
pat = sys.argv[2]
w = int(sys.argv[3]) if len(sys.argv) > 3 else 300
mx = int(sys.argv[4]) if len(sys.argv) > 4 else 10
for i, m in enumerate(re.finditer(pat, t, flags=re.I)):
    if i >= mx: break
    s = max(0, m.start()-w); e = min(len(t), m.end()+w)
    print("...", t[s:e], "...\n")
