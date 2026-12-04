"""Classify the sweep candidates (candidates.csv from sweep.py) by hand and add their nearby status.
Writes ../nearby_duplicates.csv. Run: python3 -I classify.py  (from this folder)."""
import csv, math, os
HERE = os.path.dirname(os.path.abspath(__file__)); DA = os.path.dirname(os.path.dirname(HERE))
NB = DA + '/joint_v4_nearby'
ir = {r['rid']: r for r in csv.DictReader(open(HERE + '/ircube_all.csv'))}
cand = list(csv.DictReader(open(HERE + '/candidates.csv')))
in_records = {r['rid'] for r in csv.DictReader(open(NB + '/nearby/records.csv'))}
om = {}
for r in csv.DictReader(open(NB + '/nearby/own_matches.csv')):
    om.setdefault(r['rid'], []).append(f"{r['decision']} ({r['trial']} {r['insecticide']}: {r['reason']})")
sites = [r for r in csv.DictReader(open(NB + '/sites.csv')) if r['latitude'] not in ('', 'NA')]
trials = list(csv.DictReader(open(DA + '/joint_v4/data_v6/trials.csv')))
pops = {}
for t in trials: pops.setdefault(t['population'], []).append(t)
popyear = [(v[0]['site'], sum(float(t['year']) for t in v) / len(v)) for v in pops.values()]
def km(a, b, c, d):
    r = math.pi / 180
    h = math.sin((c - a) * r / 2) ** 2 + math.cos(a * r) * math.cos(c * r) * math.sin((d - b) * r / 2) ** 2
    return 2 * 6371 * math.asin(min(1, math.sqrt(h)))
def nearby_25_3(x):
    """nearby_v2 rule (chosen 25 km, +-3 y): nearest located site within 25 km (ties: all), kept if within 3 years of
    some hut population at that site. Returns (site(s), km, attached?)"""
    ds = sorted((km(float(x['latitude']), float(x['longitude']), float(s['latitude']), float(s['longitude'])), s['site'])
                for s in sites)
    near = [s for d, s in ds if d <= 25 and abs(d - ds[0][0]) < 1e-9]
    if not near: return ds[0][1], round(ds[0][0], 1), False
    ok = any(abs(y - float(x['year'])) <= 3 for s, y in popyear if s in near)
    return ';'.join(near), round(ds[0][0], 1), ok

C, S, O, D, N = 'copy', 'same paper, same population, other test', 'same paper, other population', 'different study', 'not this paper'
H = {  # (rid, own_paper): (class, own row(s) or population, evidence)
 ('518', 'mosha2008'): (C, 'Nash trial 12 permethrin 100/96 (dropped in v7: hut survivors)', 'DOI match; Mabogini 2005 permethrin 100/96 = own row; abstract: survivors from the hut verandahs'),
 ('519', 'mosha2008'): (C, 'Nash trial 12 deltamethrin 100/100 (dropped in v7: hut survivors)', 'DOI match; Mabogini 2005 deltamethrin 100/100 = own row; survivors from the hut verandahs'),
 ('586', 'corbel2010'): (C, 'Nash trial 5 deltamethrin 100/23', "title match; VK7 2008 100/23 = Corbel 2010 Table 1 'Vallee du kou' 23%"),
 ('3863', 'corbel2010'): (C, 'Nash trial 4 deltamethrin 100/85', "title match; Malanville 100/85 = Corbel 2010 Table 1 'Malanville' 85% (tested just before the Jul-Sep 2008 trial); IR cube year 2005 is wrong"),
 ('696', 'ngufor2014b'): (C, 'Nash trial 17 deltamethrin 100/2', 'DOI match; VK5 2011 100/2 = Ngufor 2014b Table 1 (2%)'),
 ('696', 'ngufor2014a'): (N, '', 'title-prefix collision: both Ngufor 2014 papers start "Combining organophosphate treated wall linings"; this record is 2014b (VK5)'),
 ('4194', 'ngufor2016stm'): (D, 'Nash trial 16', "author+year only: record is Ngufor 2016 'Chlorfenapyr ... for indoor residual spraying' (PLoS One), not the Olyset Duo paper; Cove 2015 deltamethrin 102/9"),
 ('4195', 'ngufor2016stm'): (D, 'Nash trial 16 permethrin 100/10', "author+year only: Ngufor 2016 chlorfenapyr IRS paper, Cove 2015 permethrin 104/5 (own 100/10 from Nash; Olyset Duo paper)"),
 ('4310', 'ngufor2017'): (C, 'Nash trial 15 permethrin 106/8', 'DOI match; same counts'),
 ('4311', 'ngufor2017'): (C, 'Nash trial 15 deltamethrin 103/10', 'DOI match; same counts'),
 ('7383', 'ngufor2017'): (D, 'Nash trial 15', "author+year only: Ngufor 2017b clothianidin IRS paper (PLoS One), Cove 2013 104/8"),
 ('4493', 'ngufor2022'): (C, 'ngufor2022_cove_2017 permethrin 104/20', 'DOI match; same counts'),
 ('4494', 'ngufor2022'): (C, 'ngufor2022_cove_2017 deltamethrin 91/38', 'DOI match; same counts'),
 ('4495', 'ngufor2022'): (C, 'ngufor2022_cove_2017 alpha-cypermethrin 102/0', 'DOI match; same counts'),
 ('4596', 'bayili2019'): (C, 'bayili2019_VK_2016 permethrin 109/8', 'DOI match; same counts'),
 ('4597', 'bayili2019'): (C, 'bayili2019_VK_2016 deltamethrin 98/6', 'DOI match; same counts'),
 ('4663', 'oumbouke2019a'): (C, 'dual_w1 alpha-cypermethrin 104/33', "DOI match (Vector Atlas 'oumbouke 2018'); same counts; record placed at 7.51N 4.29W, ~110 km from the M'be station"),
 ('4667', 'syme2021'): (C, 'syme2021_cove_2018 alpha-cypermethrin 102/11', 'DOI match; same counts'),
 ('4668', 'syme2021'): (C, 'syme2021_cove_2018 permethrin 105/21', 'DOI match; same counts'),
 ('4696', 'koudou2011'): (C, 'Nash trial 8 permethrin 80/35', 'DOI match; Yaokoffikro 2009 permethrin 43.9%'),
 ('4700', 'malima2013'): (C, 'Nash trial 10 alpha-cypermethrin 351/351', 'DOI match; same counts'),
 ('4892', 'hughes2020'): (C, 'hughes2020_Tengrela_2017wild deltamethrin 149/3', 'DOI match; same counts'),
 ('4917', 'asale2014'): (C, 'Nash trial 3 deltamethrin 80/15', 'DOI match; same counts'),
 ('4918', 'asale2014'): (C, 'Nash trial 3 lambda-cyhalothrin 80/29', 'DOI match; same counts'),
 ('5864', 'syme2023b'): (C, 'dual_w20 deltamethrin 96/10', 'DOI match; Cove 2022 96/7 = Table S3 trial-2 deltamethrin (own uses uncorrected 10 dead; 7 is close to the corrected 7.5%)'),
 ('6669', 'toe2018'): (C, 'Nash trial 22 deltamethrin 163/4', 'DOI match; same counts'),
 ('6670', 'toe2018'): (C, 'Nash trial 22 permethrin 153/8', 'DOI match; same counts'),
 ('6671', 'toe2018'): (C, 'Nash trial 23 deltamethrin 85/29', 'DOI match; same counts'),
 ('6672', 'toe2018'): (C, 'Nash trial 23 permethrin 101/14', 'DOI match; same counts'),
 ('7634', 'kweka2017'): (D, 'Nash trial 9', "author+year only: Kweka 2017a durable wall lining paper, Mwera 2012"),
 ('7635', 'kweka2017'): (D, 'Nash trial 9', "author+year only: Kweka 2017a durable wall lining paper, Mwera 2012"),
 ('10281', 'kweka2017'): (C, 'Nash trial 9 deltamethrin (own 50/14; earlier value 100/29)', "DOI/PMC match (PMC5242039); Lower Moshi deltamethrin 100/29 = Nash's earlier row (28.8%, N not printed); IR cube year 2017 is the publication year"),
 ('10282', 'kweka2017'): (C, 'Nash trial 9 permethrin (own 50/15; earlier value 100/29)', "DOI/PMC match; Lower Moshi permethrin 100/29 = Nash's earlier row (29.0%); IR cube year 2017 is the publication year"),
 ('7938', 'nounagnon2025'): (C, 'nounagnon2025_cove_2022 alpha-cypermethrin 99/4', 'DOI match; same counts'),
 ('7939', 'nounagnon2025'): (C, 'nounagnon2025_cove_2022 permethrin 94/2', 'DOI match; same counts'),
 ('8808', 'oruni2024'): (D, 'dual_w28', "author+year only: Oruni 2024 Wellcome Open Res colony paper, Busia 2018"),
 ('10165', 'tungu2010'): (C, 'Nash trial 24 deltamethrin 50/50', "DOI/PMC match; Zeneti deltamethrin 100/100: the paper states a test but prints no result; both values are imputed from 'susceptible'"),
 ('10166', 'malima2008'): (C, 'Nash trial 11 permethrin 164/164', 'DOI match; same counts'),
 ('10167', 'malima2008'): (C, 'Nash trial 11 deltamethrin 166/166', 'DOI match; same counts'),
 ('10200', 'mosha2008'): (D, 'Nash trial 12', "author+year only: Mosha 2008a chlorfenapyr hut trial (TMIH, doi 10.1111/j.1365-3156.2008.02058.x), Mabogini 2006 deltamethrin 100/100; paywalled, linked PDF unreachable, so whether its mosquitoes were also hut survivors is UNVERIFIED"),
 ('10638', 'ketoh2018'): (C, 'Nash trial 7 deltamethrin 74/11', 'DOI match; same counts'),
 ('10639', 'ketoh2018'): (C, 'Nash trial 7 permethrin 80/6', 'DOI match; same counts'),
 ('10640', 'ketoh2018'): (C, 'Nash trial 7 lambda-cyhalothrin 85/1', 'DOI match; same counts'),
 ('10652', 'menze2018'): (S, 'pbo_menze2020_mibellon_2016 (own rows are An. funestus)', 'DOI match; Mibellon 2017 permethrin 100/0 is Menze 2018 An. gambiae s.s. (Fig. 2); own rows are the An. funestus tests; other species'),
 ('10653', 'menze2018'): (S, 'pbo_menze2020_mibellon_2016 (own rows are An. funestus)', 'DOI match; Mibellon 2017 deltamethrin 100/2 is Menze 2018 An. gambiae s.s.; other species'),
 ('9857', 'adeogun2012'): (S, 'pbo_adeogun2012_NewBussa', "author+year 'Adeogun et al. 2012', New Bussa 2012 deltamethrin 118/118; paper not obtained; probably the trial population's other tests"),
 ('9858', 'adeogun2012'): (S, 'pbo_adeogun2012_NewBussa', "author+year, New Bussa 2012 permethrin 102/102; second permethrin test of the same paper (own is 140/106)"),
 ('9871', 'adeogun2012'): (C, 'pbo_adeogun2012_NewBussa permethrin 140/106', "author+year; same counts as the own row (Churcher 2016 source data: 'Adeogun et al. 2012b')"),
 ('9879', 'adeogun2012'): (S, 'pbo_adeogun2012_NewBussa', "author+year, New Bussa 2012 deltamethrin 132/105; paper not obtained; probably the trial population's other tests"),
}
for rid in ['8382', '8383', '8384', '8385', '8386', '8387']:
    x = ir[rid]
    H[(rid, 'sovegnon2024')] = (C, f"dual_w10 {x['insecticide']} (species row of the pooled own row)",
        f"DOI match; Za-Kpota 2021 {x['N']}/{x['D']} = a Sovegnon Table 2 species row pooled into the own row" +
        (' (own dataset 46/13; IR cube 46/11)' if rid == '8385' else ''))
for rid in ['9224', '9225', '9227', '9228', '9230', '9236', '9237', '9238', '9240', '9241', '9242', '9243', '9244', '9245', '9246']:
    H[(rid, 'djegbe2011')] = (O, 'Nash trial 21 cites Djegbe 2011', f"DOI match; {ir[rid]['site']} is another Djegbe 2011 monitoring site, not Malanville")
for rid in ['9232', '9239', '9249', '9250', '9251']:
    H[(rid, 'djegbe2011')] = (S, 'Nash trial 21 (Malanville; own permethrin 2010 22%)', f"DOI match; Malanville {ir[rid]['year']} {ir[rid]['insecticide']} {ir[rid]['N']}/{ir[rid]['D']}: same paper and population, other insecticide or year")
H[('9229', 'djegbe2011')] = (S, 'Nash trial 21 permethrin 50/11 (22%, 2010, cited from Djegbe 2011)',
    "DOI match; Malanville 2010 permethrin 100/29: same paper, population, insecticide and year as the 22% Pennetier 2013 cites; Djegbe prints these only in figures (two rounds a year), so it is the other 2010 round or the same test read differently: cannot tell")
H[('7975', 'sanou2026')] = (C, 'dual_w30 Tengrela 2021 deltamethrin (digitised 4.35%)', "counts route, study 'NA'; already removed by hand in own_matches (Tapsoba/Sanou series)")
H[('7979', 'ngufor2014b')] = (N, 'Nash trial 17', "counts only (100/3 vs 100/2); Tengrela 2021, not VK5 2011; removed by hand in own_matches as a Sanou 2026 copy, which stands")

rows = []
for c in cand:
    key = (c['rid'], c['own_paper'])
    if key in H: cls, ownrow, ev = H[key]
    elif c['route'].startswith('counts:'):
        own_id = c['route'].split(':', 1)[1]
        cls, ownrow = D, own_id
        ev = f"counts only ({c['N']}/{c['D']}); study '{c['study']}' unresolvable; {c['site']} {c['year']} is another place and/or year than the own test"
    else:
        raise SystemExit(f'unclassified {key} {c["route"]}')
    if c['own_paper'] == 'sanou2026' and c['rid'] == '7975' and key in [(r['rid'], r['own_paper']) for r in rows]: continue
    x = ir[c['rid']]
    site, dkm, att = nearby_25_3(x)
    removed = any(d.startswith('removed') for d in om.get(c['rid'], []))
    status = 'in records.csv' if c['rid'] in in_records else ('removed in build_nearby' if removed else 'beyond 200 km of every site')
    in_use = (c['rid'] in in_records) and att
    if cls == C:
        change = 'remove (copy of an own test)' if in_use else ('none (already out of the 25 km ±3 y set)' if c['rid'] in in_records else 'none (already removed)')
    elif cls == S:
        change = 'decide: same population as the trial (own-paper test)' if in_use else ('none in use (outside 25 km ±3 y)' if c['rid'] in in_records else 'currently removed; decide whether to restore')
    else:
        change = 'currently removed; restore? (different study)' if status == 'removed in build_nearby' and cls == D else 'none'
    rows.append(dict(rid=c['rid'], database=x['database'], record_id=x['record_id'], study=x['study'],
        ircube_site=x['site'], country=x['country'], year=x['year'], insecticide=x['insecticide'], N=x['N'], D=x['D'],
        own_paper=c['own_paper'], route=c['route'].split(':')[0], classification=cls, own_row=ownrow, evidence=ev,
        nearest_site=site, km=dkm, nearby_status=status, prior_decision=' | '.join(om.get(c['rid'], [])),
        in_nearby_25km_3y=in_use, change=change))
# 7975 matched 4 Sanou own rows: keep one row
seen, out = set(), []
for r in rows:
    k = (r['rid'], r['own_paper'], r['classification'])
    if k in seen: continue
    seen.add(k); out.append(r)
with open(os.path.dirname(HERE) + '/nearby_duplicates.csv', 'w', newline='') as f:
    w = csv.DictWriter(f, fieldnames=list(out[0])); w.writeheader(); w.writerows(out)
import collections
print(len(out), collections.Counter(r['classification'] for r in out))
for r in out:
    if r['change'] not in ('none', 'none (already removed)', 'none (already out of the 25 km ±3 y set)'):
        print(r['rid'], r['study'], r['ircube_site'], r['year'], r['insecticide'], r['N'], r['D'], '|', r['classification'], '|', r['nearest_site'], r['km'], '|', r['change'])
