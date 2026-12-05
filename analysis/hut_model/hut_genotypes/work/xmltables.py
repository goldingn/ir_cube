import sys,re,html
x=open(sys.argv[1],errors='ignore').read()
pat=sys.argv[2] if len(sys.argv)>2 else '.'
for tw in re.findall(r'<table-wrap[ >].*?</table-wrap>',x,re.S):
    lab=re.search(r'<label>(.*?)</label>',tw,re.S); cap=re.search(r'<caption>(.*?)</caption>',tw,re.S)
    head=(lab.group(1) if lab else '')+' '+re.sub(r'<[^>]+>','',cap.group(1) if cap else '')
    if not re.search(pat,head+tw,re.I): continue
    print('####',re.sub(r'\s+',' ',head).strip())
    for tr in re.findall(r'<tr[ >].*?</tr>',tw,re.S):
        cells=re.findall(r'<t[dh][^>]*>(.*?)</t[dh]>',tr,re.S)
        cells=[re.sub(r'\s+',' ',html.unescape(re.sub(r'<[^>]+>','',c))).strip() for c in cells]
        print(' | '.join(cells))
    fn=re.findall(r'<table-wrap-foot>(.*?)</table-wrap-foot>',tw,re.S)
    if fn: print('FOOT:',re.sub(r'\s+',' ',re.sub(r'<[^>]+>','',fn[0]))[:600])
    print()
