# Merge extract/group_<k>_arms.csv (k = 1..7) + group 0 (unpublished: all NA) into data/arms_outcomes.csv and
# data/trials_outcomes.csv; data/arms_feeding.csv = the feeding columns only. Checks keys against data_v7.
import csv, glob, os
FD = os.path.join(os.environ.get('HUT_DIR', 'analysis/hut_model'), 'feeding')   # run from the repository root, or set HUT_DIR
V7 = os.path.join(os.environ.get('HUT_DIR', 'analysis/hut_model'), 'bioassay_audit/data_v7/arms.csv')
cols = ('arm_id,trial,paper_id,location,species,n_collected,n_v7_match,hut_nights,nights_flag,entry_pct_printed,'
        'deterrence_pct_printed,fed_alive,fed_dead,fed_total,fed_denominator,fed_pct_printed,fed_flag,fed_includes_dead,'
        'bfi_pct_printed,pp_pct_printed,exited,exit_denominator,exit_pct_printed,exit_flag,exit_definition,d24_printed,'
        'd72_printed,mort_consistency,quote_fed,quote_entry,quote_exit,notes').split(',')
v7 = list(csv.DictReader(open(V7)))
amap = {r['arm_id']: r for r in csv.DictReader(open(f'{FD}/data/arm_paper_map.csv'))}
rows = {}
for f in sorted(glob.glob(f'{FD}/extract/group_[1-7]_arms.csv')):
    for r in csv.DictReader(open(f, encoding='utf-8')):
        assert r['arm_id'] not in rows, r['arm_id']
        r = {c: r.get(c, 'NA') for c in cols}; r['group'] = os.path.basename(f).split('_')[1]
        rows[r['arm_id']] = r
for a in v7:
    if amap[a['arm_id']]['group'] == '0':
        r = {c: 'NA' for c in cols}
        r.update(arm_id=a['arm_id'], trial=a['trial'], paper_id=amap[a['arm_id']]['paper_ids'], fed_flag='not_reported',
                 exit_flag='not_reported', nights_flag='not_reported', mort_consistency='not checked (no source)',
                 n_v7_match='NA', group='0',
                 notes='Unpublished trial: only mortality is public (Churcher 2024 Fig. 1A circles / Nash trial 37 via Churcher 2024); no other outcome available')
        rows[r['arm_id']] = r
# DECISION 4 (NOTES.md): A29/A30 outcome columns swapped together, as Nick's 4 Dec decision on Fagbohoun 2026 S2
if rows['A29']['n_collected'] == '166':
    keep = ('arm_id', 'trial', 'group')
    a29, a30 = rows['A29'], rows['A30']
    rows['A29'] = {c: (a29[c] if c in keep else a30[c]) for c in a29}
    rows['A30'] = {c: (a30[c] if c in keep else a29[c]) for c in a30}
    for k in ('A29', 'A30'):
        rows[k]['n_v7_match'] = 'yes'; rows[k]['mort_consistency'] = 'ok (after swapping S2 columns as Nick 4 Dec)'
        rows[k]['notes'] = 'S2 new Interceptor G2 columns swapped (Nick 4 Dec decision, data_v7 changes.csv); outcome columns taken from the other S2 column. ' + rows[k]['notes']
# DECISION 5: Q51 compilation N_exited equals its N_24h_mort (copy error)
rows['Q51']['exited'] = 'NA'; rows['Q51']['exit_flag'] = 'not_reported'
rows['Q51']['notes'] = 'exited set NA: compilation N_exited (685) equals N_24h_mort, probable copy error. ' + rows['Q51']['notes']
missing = [a['arm_id'] for a in v7 if a['arm_id'] not in rows]
extra = [k for k in rows if k not in {a['arm_id'] for a in v7}]
print('arms', len(rows), 'missing', missing, 'extra', extra)
for k, r in rows.items():
    for c in cols:
        if r[c] in ('', None): r[c] = 'NA'
out = [rows[a['arm_id']] for a in v7 if a['arm_id'] in rows]
w = csv.DictWriter(open(f'{FD}/data/arms_outcomes.csv', 'w', newline=''), fieldnames=cols + ['group']); w.writeheader(); w.writerows(out)
fc = ['arm_id', 'trial', 'paper_id', 'location', 'species', 'fed_alive', 'fed_dead', 'fed_total', 'fed_denominator',
      'fed_pct_printed', 'fed_flag', 'fed_includes_dead', 'quote_fed', 'notes']
w = csv.DictWriter(open(f'{FD}/data/arms_feeding.csv', 'w', newline=''), fieldnames=fc, extrasaction='ignore'); w.writeheader(); w.writerows(out)
tr = []
for f in sorted(glob.glob(f'{FD}/extract/group_[1-7]_trials.csv')):
    tr += list(csv.DictReader(open(f, encoding='utf-8')))
tc = 'trial,paper_id,hut_design,n_huts,n_nights,sleepers_per_hut,rotation,collection,holding,species,quote,location,notes'.split(',')
w = csv.DictWriter(open(f'{FD}/data/trials_outcomes.csv', 'w', newline=''), fieldnames=tc, extrasaction='ignore'); w.writeheader(); w.writerows(tr)
print('trial rows', len(tr))
