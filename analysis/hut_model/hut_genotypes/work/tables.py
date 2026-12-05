import sys,re
t=open(sys.argv[1],errors='ignore').read()
pat=sys.argv[2] if len(sys.argv)>2 else '.'
for m in re.finditer(r'TABLE (Table [^\n]*)\n?(.*?)(?=\n## |\nTABLE |\nFIGURE |\Z)',t,re.S):
    block=m.group(0)
    if re.search(pat,block,re.I):
        print(block[:6000]); print('-----')
