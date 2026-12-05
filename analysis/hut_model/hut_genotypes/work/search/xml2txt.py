import re,html,sys
def t(x): return re.sub(r'[ \t]+',' ',html.unescape(re.sub(r'<[^>]+>',' ',x)))
x=open(sys.argv[1]).read()
x=re.sub(r'</(p|title|caption|tr|table-wrap|fig|sec|abstract|ref)>',r'\n',x)
x=re.sub(r'</t[dh]>',' | ',x)
open(sys.argv[2],'w').write(re.sub(r'\n\s*\n+','\n\n',t(x)))
