import sys,re,zipfile
z=zipfile.ZipFile(sys.argv[1])
ss=[]
if 'xl/sharedStrings.xml' in z.namelist():
    s=z.read('xl/sharedStrings.xml').decode('utf8','ignore')
    for si in re.findall(r'<si>(.*?)</si>',s,re.S):
        ss.append(''.join(re.findall(r'<t[^>]*>(.*?)</t>',si,re.S)))
wb=z.read('xl/workbook.xml').decode()
rels=z.read('xl/_rels/workbook.xml.rels').decode()
rmap=dict(re.findall(r'Id="(rId\d+)"[^>]*Target="([^"]+)"',rels))
rmap.update({a:b for b,a in re.findall(r'Target="([^"]+)"[^>]*Id="(rId\d+)"',rels)})
for name,rid in re.findall(r'<sheet name="([^"]+)"[^>]*r:id="(rId\d+)"',wb):
    if len(sys.argv)>2 and not re.search(sys.argv[2],name): continue
    tgt=rmap[rid]; tgt=tgt if tgt.startswith('xl/') else 'xl/'+tgt.lstrip('/')
    x=z.read(tgt).decode('utf8','ignore')
    print('=== SHEET',name)
    for row in re.findall(r'<row[^>]*>(.*?)</row>',x,re.S):
        cells=[]
        for c in re.finditer(r'<c r="([A-Z]+)\d+"([^>]*?)(?:/>|>(.*?)</c>)',row,re.S):
            ref,attrs,inner=c.groups(); inner=inner or ''
            v=re.search(r'<v>(.*?)</v>',inner); 
            if 't="s"' in attrs and v: val=ss[int(v.group(1))]
            elif 't="inlineStr"' in attrs: val=''.join(re.findall(r'<t[^>]*>(.*?)</t>',inner))
            else: val=v.group(1) if v else ''
            if val!='': cells.append(f'{ref}:{val}')
        if cells: print(' | '.join(cells))
