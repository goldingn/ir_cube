import re, sys, os, csv, collections
hits=[l.rstrip("\n").split("\t") for l in open(sys.argv[1])]
d=sys.argv[2]
P={
 'GLP': r'good laboratory practi|\bGLP\b',
 'hold_temp_spec': r'(held|kept|maintained|holding|stored)[^.]{0,150}\d\d\s*(±|\+/-|±)?\s*\d?\s*°\s?C|(\d\d)\s*°\s?C[^.]{0,120}(holding|held|insectary|24 h|delayed)',
 'data_logger': r'data[- ]?logger|hygrometer|thermo-?hygro',
 'sugar_in_traps': r'(sugar|glucose)[^.]{0,120}(veranda|exit trap|window trap|trap)|(veranda|exit trap|window trap)[^.]{0,120}(sugar|glucose)',
 'wall_cone_contam': r'(cone|contact) (bio)?assays?[^.]{0,150}(wall|hut)[^.]{0,150}(contaminat|residu)|contaminat[^.]{0,150}(cone|bioassay)',
 'hut_cleaned': r'(huts?|walls?)[^.]{0,80}(were|was|are|being)[^.]{0,30}(clean|scrub|wash|replaster|re-plaster|refurbish|repaint|decontaminat)|(clean|scrub|replaster|refurbish|decontaminat)[^.]{0,60}(huts|walls)',
 'separate_aspirators': r'separate aspirator|aspirators? (were|was)? ?(labelled|dedicated|specific)|dedicated aspirator',
 'prokopack_or_battery': r'prokopack|battery[- ]?(powered|operated)? aspirator|mechanical aspirator',
 'sleepers_collect': r'(sleepers|volunteers)[^.]{0,60}(collected|captured|aspirated) (the )?mosquito',
 'scavenging': r'scaveng',
 'control_mort_limit': r'control mortality[^.]{0,80}(exceed|>|above|less than|<|not more than|below)\s*\d+\s*%|(exceed|>|above)\s*\d+\s*%[^.]{0,60}control mortality',
 'intensity_assay': r'intensity (bio)?assay|5\s*[x×]\s*(and|,)?\s*10\s*[x×]|5 ?× ?and ?10 ?×|resistance intensity',
 'PCR_species': r'\bPCR\b',
 'moribund': r'moribund',
 'tub_cool_box': r'cool ?box|cooler box',
 'ant_moat': r'\bants?\b|moat|water[- ]filled (channel|gutter)',
}
bins=[(2004,2010),(2011,2013),(2014,2016),(2017,2020),(2021,2026)]
rows=[]
for y,pmc,au,ti in hits:
    t=open(os.path.join(d,pmc+'.txt')).read()
    nw=len(t.split())
    r={'year':y,'pmc':pmc,'au':au[:25],'words':nw}
    for k,p in P.items():
        m=re.search(p,t,re.I)
        r[k]=int(bool(m))
        r[k+'_ex']=t[max(0,m.start()-150):m.end()+150] if m else ''
    rows.append(r)
with open(sys.argv[3],'w',newline='') as f:
    w=csv.DictWriter(f,fieldnames=list(rows[0].keys()),delimiter='\t'); w.writeheader(); w.writerows(rows)
print('words<3000 (abstract only?):',sum(r['words']<3000 for r in rows))
rows=[r for r in rows if r['words']>=3000]
print('%-22s'%'flag'+''.join('%12s'%('%d-%d'%b) for b in bins))
print('%-22s'%'n papers'+''.join('%12d'%sum(b[0]<=int(r['year'])<=b[1] for r in rows) for b in bins))
for k in P:
    out=[]
    for b in bins:
        s=[r[k] for r in rows if b[0]<=int(r['year'])<=b[1]]
        out.append('%11.0f%%'%(100*sum(s)/len(s)) if s else '%12s'%'-')
    print('%-22s'%k+''.join(out))
