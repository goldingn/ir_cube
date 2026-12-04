"""Sweep all IR cube modelled pyrethroid bioassays (joint_v4_nearby/ircube_pyrethroid_bioassays_raw.rds, exported to
ircube_all.csv with rid = row number, the rid of nearby/records.csv) against every own-bioassay source paper.
Step 1 candidates only (python3 -I sweep.py <ircube_all.csv> <out.csv>); classification is done by hand in classify.py."""
import csv, json, re, sys, unicodedata, collections
DA = '/home/nick/ir_cube_checks/2026-11-30_epi_impact/dual_ai'
src, out = sys.argv[1], sys.argv[2]
def norm(s):
    s = unicodedata.normalize('NFKD', s or '').encode('ascii', 'ignore').decode().lower()
    return re.sub(r'[^a-z0-9]+', ' ', s).strip()
def surname_key(s):
    return re.sub(r'[^a-z]', '', norm(s))
# own papers
papers = {p['id']: p for p in json.load(open(DA + '/review_artifact/src/data.json'))['papers']}
extra = {  # cited sources not in the review page, and their DOIs/titles from Europe PMC
 'oruni2024': dict(authors='Oruni A', year='2024', doi='10.1038/s41598-024-83689-6',
     title='Temporal evolution of insecticide resistance and bionomics in Anopheles funestus, a key malaria vector in Uganda'),
 'djegbe2011': dict(authors='Djegbe I', year='2011', doi='10.1186/1475-2875-10-261',
     title='Dynamics of insecticide resistance in malaria vectors in Benin: first evidence of the presence of L1014S kdr mutation in Anopheles gambiae from West Africa'),
}
audit = list(csv.DictReader(open(DA + '/bioassay_audit/audit.csv')))
own_ids = sorted({a['paper_id'] for a in audit} | {'djegbe2011'}) # pennetier2013's 22% is Djegbe 2011's test
own = {}
for i in own_ids:
    p = dict(papers.get(i, {})); p.update(extra.get(i, {}))
    au = (p.get('authors') or '').split(',')[0].strip()
    sur = au.rsplit(' ', 1)[0] if ' ' in au else au           # "Djoko Tagne CS" -> "Djoko Tagne"
    yr = re.sub(r'\D', '', str(p.get('year') or ''))[:4]
    own[i] = dict(sur=surname_key(sur), year=yr, doi=(p.get('doi') or '').lower(), title=norm(p.get('title') or ''))
own['sanou2026']['alt_year'] = '2025'   # preprint year
# own rows (v6 incl. the 2 Mosha rows dropped in v7), with original values from test_id
v6 = list(csv.DictReader(open(DA + '/joint_v4/data_v6/bioassays.csv')))
trials = {r['trial']: r for r in csv.DictReader(open(DA + '/joint_v4/data_v6/trials.csv'))}
CTRY = {'Benin': 'Benin', 'BurkinaFaso': 'Burkina Faso', 'Cotedivoire': 'Côte d’Ivoire', 'Cameroon': 'Cameroon',
        'Tanzania': 'Tanzania', 'Togo': 'Togo', 'Ethopia': 'Ethiopia', 'Nigeria': 'Nigeria', 'Uganda': 'Uganda'}
ownrows = []
for r in v6:
    vals = {(int(r['N']), int(r['D']))}
    for tid in r['test_id'].split('+'):
        m = re.search(r'-(\d+)-(\d+)(-dig\d+)?$', tid)
        if m: vals.add((int(m.group(1)), int(m.group(2))))
    site = trials[r['trial']]['site']
    ownrows.append(dict(r, site=site, country=CTRY[site.split('_')[-1]], year=trials[r['trial']]['year'], vals=vals))
# citation table
cit = {}
for c in csv.DictReader(open('/home/nick/Dropbox/github/ir_cube/review/bioassay_citations.csv', encoding='utf-8-sig')):
    cit[(c['database'], c['citation'])] = c
ir = list(csv.DictReader(open(src)))
hits = []
for x in ir:
    c = cit.get((x['database'], x['citation'])) or {}
    doi = (c.get('doi') or '').lower()
    m = re.search(r'10\.\d{4,9}/[^\s;,"]+', (x['citation'] or '') + ' ' + (x['link'] or ''))
    if not doi and m: doi = m.group(0).lower().rstrip('.')
    title_c = norm(c.get('title') or '')
    text = norm(x['citation'])
    sm = re.match(r'^\s*([^0-9,]*?)\s*((?:19|20)\d{2})', norm(x['study']) + ' ')
    s_sur, s_year = (surname_key(sm.group(1)), sm.group(2)) if sm else ('', '')
    first = surname_key(c.get('first_author') or '')
    unresolvable = not (doi or c.get('pmid') or title_c) or not sm
    for pid, o in own.items():
        routes = []
        if o['doi'] and doi and o['doi'] == doi: routes.append('doi')
        if o['title'] and (o['title'][:60] in text or (title_c and o['title'][:60] == title_c[:60])): routes.append('title')
        yrs = {o['year'], o.get('alt_year')}
        if o['sur'] and s_year in yrs and (s_sur == o['sur'] or first == o['sur'] or s_sur.startswith(o['sur'])):
            routes.append('author_year')
        if routes:
            hits.append(dict(rid=x['rid'], own_paper=pid, route=';'.join(routes), unresolvable=unresolvable))
    if unresolvable:
        for o in ownrows:
            if o['country'] != x['country'] or o['insecticide'] != x['insecticide']: continue
            N, D = int(x['N']), int(x['D'])
            if any(N == vn and abs(D - vd) <= 2 for vn, vd in o['vals']):
                hits.append(dict(rid=x['rid'], own_paper=o['paper_id'], route='counts:' + o['test_id'], unresolvable=True))
byrid = {x['rid']: x for x in ir}
with open(out, 'w', newline='') as f:
    w = csv.writer(f)
    w.writerow(['rid', 'own_paper', 'route', 'unresolvable', 'database', 'record_id', 'study', 'site', 'country', 'year',
                'insecticide', 'N', 'D', 'citation'])
    for h in hits:
        x = byrid[h['rid']]
        w.writerow([h['rid'], h['own_paper'], h['route'], h['unresolvable'], x['database'], x['record_id'], x['study'],
                    x['site'], x['country'], x['year'], x['insecticide'], x['N'], x['D'], x['citation'][:200]])
print(len(hits), 'hits;', len({h['rid'] for h in hits}), 'records;', collections.Counter(h['own_paper'] for h in hits))
