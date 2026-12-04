import csv, sys, statistics as S
sys.path.insert(0, '/home/nick/ir_cube_checks/2026-11-30_epi_impact/dual_ai/time_points/scripts')
from rows import R
base = '/home/nick/ir_cube_checks/2026-11-30_epi_impact/dual_ai/'
arms = {a['arm_id']: a for a in csv.DictReader(open(base + 'joint_v4/data_v5/arms.csv'))}
out = base + 'time_points/'
# checks against arms.csv
diffs = []
for r in R:
    a = arms.get(r['arm_id'])
    r['armscsv_n'] = a['n'] if a else ''
    r['armscsv_d24'] = a['d24'] if a else ''
    r['armscsv_d72'] = a['d72'] if a else ''
    if a:
        assert a['trial'] == r['trial'], (r['arm_id'], a['trial'], r['trial'])
        assert a['type'] == r['type'], (r['arm_id'], a['type'], r['type'])
        assert float(a['age_years']) == float(r['age_years']), r['arm_id']
        for k, v in (('n', r['n']), ('d24', r['d24']), ('d72', r['d72'])):
            if a[k] != 'NA' and v is not None and int(a[k]) != int(v):
                diffs.append((r['trial'], r['arm_id'], k, a[k], v, r['d24_status']))
    r['derived'] = r['d24_status'] in ('derived from dataset', 'figure read') or r['paper'] == 'oruni2026'
    r['new_d24'] = bool(a) and a['d24'] == 'NA' and r['d24'] is not None
cols = ['trial','arm_id','paper','paper_arm','species','type','product','age_years','washes','n','d_immediate','d24','d72',
        'd24_status','derived','new_d24','armscsv_n','armscsv_d24','armscsv_d72','source','notes']
with open(out + 'time_points_primary.csv', 'w', newline='') as fh:
    w = csv.DictWriter(fh, cols); w.writeheader()
    for r in R: w.writerow({k: ('NA' if r[k] is None else r[k]) for k in cols})
with open(out + 'd72_disagreements.csv', 'w', newline='') as fh:
    w = csv.writer(fh); w.writerow(['trial','arm_id','field','arms_csv','this_extraction','d24_status']); w.writerows(diffs)
# coverage
target = [a for a in arms.values() if a['type']=='dual' and float(a['age_years'])==0 and a['d24']=='NA' and a['d72']!='NA']
ids = {r['arm_id']: r for r in R if r['arm_id']}
tt = {}
for a in target:
    if a['arm_id'] not in ids: continue
    tt.setdefault(a['trial'], []).append(ids[a['arm_id']])
print('target dual arms covered', sum(len(v) for v in tt.values()), 'trials', len(tt))
both = [r for v in tt.values() for r in v if r['d24'] is not None and r['d72'] is not None]
print('target dual arms now with both:', len(both), 'trials:', len({r['trial'] for r in both}))
for st in sorted({r['d24_status'] for v in tt.values() for r in v}):
    print('  ', st, sum(r['d24_status']==st for v in tt.values() for r in v))
print('trials (target) by status:')
for t, v in sorted(tt.items()):
    print('  ', t, v[0]['paper'], [(r['arm_id'], r['d24_status']) for r in v])
print('diffs:'); [print('  ', d) for d in diffs]
# rise by type
def summ(rows, label):
    out = []
    for ty in ('untreated','pyrethroid','pbo','dual'):
        x = [r for r in rows if r['type']==ty and r['d24'] is not None and r['d72'] is not None]
        if not x: continue
        rise = [(r['d72']-r['d24'])/r['n'] for r in x]
        surv = [(r['d72']-r['d24'])/(r['n']-r['d24']) for r in x if r['n']>r['d24']]
        pool = sum(r['d72']-r['d24'] for r in x)/sum(r['n'] for r in x)
        pools = sum(r['d72']-r['d24'] for r in x)/sum(r['n']-r['d24'] for r in x)
        out.append((label, ty, len(x), len({r['trial'] for r in x}), S.median(rise), min(rise), max(rise), pool, S.median(surv), min(surv), max(surv), pools))
    return out
res = []
new = [r for r in R if r['washes']==0 and r['age_years']==0]
aged = [r for r in R if r['washes']==0 and r['age_years']>0 and r['d24_status']!='figure read']
washed = [r for r in R if r['washes']>0 and r['d24_status']!='figure read']
res += summ([r for r in new if r['d24_status']!='figure read'], 'new unwashed, excl. figure-read')
res += summ([r for r in new if r['d24_status']!='figure read' and r['n']>=50], 'new unwashed, n>=50, excl. figure-read')
res += summ(aged, 'field-aged'); res += summ(washed, 'washed 20x')
with open(out + 'rise_24_72_by_type.csv', 'w', newline='') as fh:
    w = csv.writer(fh)
    w.writerow(['arms','type','n_arms','n_trials','rise_median','rise_min','rise_max','rise_pooled','surv_median','surv_min','surv_max','surv_pooled'])
    for r in res: w.writerow([r[0], r[1], r[2], r[3]] + ['%.3f' % v for v in r[4:]])
for r in res: print(r[0], '|', r[1], r[2], r[3], ' rise med %.3f [%.3f, %.3f] pooled %.3f | surv med %.3f [%.3f, %.3f] pooled %.3f' % r[4:])
print('rows', len(R))
