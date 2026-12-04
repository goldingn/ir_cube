# Phase 2: Churcher 2024 compilation trials (sites churcher_*). Writes time_points_churcher.csv, bioassays_churcher.csv
# and the combined (phase 1 + 2) rise summary.
import os
import csv, statistics as S
base = os.environ.get("HUT_DIR", "analysis/hut_model") + "/"
T = base + 'time_points/'
arms = list(csv.DictReader(open(base + 'joint_v4/data_v5/arms.csv')))
trials = {t['trial']: t for t in csv.DictReader(open(base + 'joint_v4/data_v5/trials.csv'))}
chu = {c['row']: c for c in csv.DictReader(open(base + 'churcher2024_dual_ai_data_both_arms.csv'))}
UNP = ("Churcher 2024 Lancet Glob Health appendix 2 (mmc2.xlsx, data_pyrrole_impact_analysis tab): "
       "'UNPUBLISHED DATA AVAILABLE ON REQUEST, SUBJECT TO PERMISSIONS FROM DATA OWNERS'; values digitised from Churcher Fig. 1A")
NOMATCH = ("no published source found: no match in the 85 published dual-AI comparisons (va/dual_ai_eht_comparisons.csv, "
           "VA search to 2026) or in any pyrethroid/dual pair of phase 1's papers (incl. aged, washed, 24 h comparator), "
           "nor in Martin 2024a hut-trial subsets; 24 h and 72 h counts not reported in any published source")
mt = list(csv.DictReader(open(T + 'work/martin_by_huttrial.csv')))
def msum(nt, age, sp):
    n = d24 = d72 = 0
    for r in mt:
        if r['huttrialno'] in ('1', '2', '3') and r['nt'] == nt and r['netage'] == age:
            n += int(r[sp + 'n']); d24 += int(r[sp + '24']); d72 += int(r[sp + '72'])
    return n, d24, d72
MS = ("Martin 2024 PLOS Glob Public Health (pgph.0002586) S1 Data .dta, huttrialno 1-3 (first three hut trials of the "
      "12-month round), summed by nettype x netage (gadead24/72, fudead24/72); work/martin_by_huttrial.csv")
out = []
for a in arms:
    t = trials[a['trial']]
    if not t['site'].startswith('churcher'): continue
    row = t['site'].split('_')[-1]
    rows = [row] + (['24'] if row == '23' else [])
    c = chu[row]
    base_row = dict(trial=a['trial'], churcher_row='/'.join(rows), arm_id=a['arm_id'], type=a['type'], product=a['product'],
                    age_years=a['age_years'], washes=0, species='not stated', n=a['n'], d24='NA', d72=a['d72'],
                    d24_status='not reported', derived=True, source_paper='', phase1_trial='', source=UNP, notes='')
    if row == '21':
        sp, ph = 'ga', 'dual_w26'
    elif row == '19':
        sp, ph = 'fu', 'dual_w27'
    else:
        sp = None
    if sp is None:
        base_row['notes'] = NOMATCH + f"; Churcher n_pyr derivation: {c['n_pyr_source']}"
        out.append(base_row); continue
    # rows 21 and 19: Martin 2024a trials 1-3
    nt = 'interceptorG2' if a['type'] == 'dual' else 'interceptor'
    n, d24, d72 = msum(nt, '0', sp[0])
    exact = row == '21'
    base_row.update(source_paper='martin2024a', phase1_trial=ph, species='An. gambiae s.l. females' if sp == 'ga' else 'An. funestus s.l. females',
                    n=n, d24=d24, d72=d72, d24_status='reported', derived=False, source=MS,
                    notes=(("EXACT match: Churcher row 21 = 3/17 (Interceptor) and 7/18 (IG2), Martin trials 1-3 An. gambiae give 3/17 and 7/18. "
                            if exact else
                            "PROBABLE match: Churcher row 19 pyrethroid x = 0.5 (n 10 estimated as 'multiple of 2'), dual ~5/8; Martin trials 1-3 "
                            "An. funestus give 2/4 and 5/9 (same three trials as row 21's exact match). ")
                           + f"arms.csv n/d72 {a['n']}/{a['d72']} are Churcher's digitised values. DUPLICATE: these mosquitoes are also in phase-1 trial {ph} "
                           "(Martin 2024a 12 m round, all four hut trials)."))
    out.append(base_row)
# extra Martin arms for dual_w13/dual_w15 (every arm in those three trials)
labels = {'untreated': ('untreated', 'untreated'), 'std_interceptor': ('pyrethroid', 'Interceptor (new, positive control)'),
          'olysetplus': ('pbo', 'Olyset Plus'), 'interceptor': ('pyrethroid', 'Interceptor'), 'interceptorG2': ('dual', 'Interceptor G2')}
for tr, sp, ph in (('dual_w15', 'g', 'dual_w26'), ('dual_w13', 'f', 'dual_w27')):
    for (nt, age) in (('untreated', '0'), ('std_interceptor', '0'), ('olysetplus', '0'), ('interceptor', '12'), ('interceptorG2', '12'), ('olysetplus', '12')):
        n, d24, d72 = msum(nt, age, sp)
        ty, pr = labels[nt]
        out.append(dict(trial=tr, churcher_row='21' if tr == 'dual_w15' else '19', arm_id='', type=ty, product=pr, age_years=int(age) / 12,
                        washes=0, species='An. gambiae s.l. females' if sp == 'g' else 'An. funestus s.l. females', n=n, d24=d24, d72=d72,
                        d24_status='reported', derived=False, source_paper='martin2024a', phase1_trial=ph, source=MS,
                        notes='arm not in Churcher row or arms.csv; same hut trials as the matched row; Royal Guard not extracted'))
cols = ['trial', 'churcher_row', 'arm_id', 'source_paper', 'phase1_trial', 'species', 'type', 'product', 'age_years', 'washes', 'n', 'd24', 'd72',
        'd24_status', 'derived', 'source', 'notes']
with open(T + 'time_points_churcher.csv', 'w', newline='') as fh:
    w = csv.DictWriter(fh, cols); w.writeheader(); w.writerows(out)
with open(T + 'bioassays_churcher.csv', 'w', newline='') as fh:
    w = csv.writer(fh)
    w.writerow(['trial', 'source_paper', 'test', 'insecticide', 'concentration', 'species', 'N', 'dead', 'pct', 'source', 'notes'])
    for tr, ph in (('dual_w15', 'dual_w26'), ('dual_w13', 'dual_w27')):
        w.writerow([tr, 'martin2024a', 'none (WHO tube) reported', '', '', '', 'NA', 'NA', 'NA',
                    'Martin 2024a Methods (Experimental hut study site) and va/extract/martin2024a_bioassays.csv',
                    f'only CDC bottle tests (alpha-cypermethrin 69%, permethrin 25%, n not printed; chlorfenapyr) reported; '
                    f'the same tests were dropped from {ph} in data_v5 (rule 3, bottle test)'])
print('churcher rows', len(out))
# combined rise summary, both phases
p1 = list(csv.DictReader(open(T + 'time_points_primary.csv')))
allr = []
for r in p1:
    if r['d24'] == 'NA' or r['d72'] == 'NA' or r['d24_status'] == 'figure read': continue
    allr.append(dict(phase=1, trial=r['trial'], type=r['type'], age=float(r['age_years']), washes=int(r['washes']), n=int(r['n']), d24=int(r['d24']), d72=int(r['d72'])))
for r in out:
    if r['d24'] == 'NA': continue
    if r['phase1_trial']: continue   # same mosquitoes as phase-1 Martin rows: not double counted
    allr.append(dict(phase=2, trial=r['trial'], type=r['type'], age=float(r['age_years']), washes=0, n=int(r['n']), d24=int(r['d24']), d72=int(r['d72'])))
def summ(rows, label):
    res = []
    for ty in ('untreated', 'pyrethroid', 'pbo', 'dual'):
        x = [r for r in rows if r['type'] == ty]
        if not x: continue
        rise = [(r['d72'] - r['d24']) / r['n'] for r in x]
        surv = [(r['d72'] - r['d24']) / (r['n'] - r['d24']) for r in x if r['n'] > r['d24']]
        res.append([label, ty, len(x), len({r['trial'] for r in x}), S.median(rise), min(rise), max(rise),
                    sum(r['d72'] - r['d24'] for r in x) / sum(r['n'] for r in x), S.median(surv), min(surv), max(surv),
                    sum(r['d72'] - r['d24'] for r in x) / sum(r['n'] - r['d24'] for r in x)])
    return res
res = summ([r for r in allr if r['age'] == 0 and r['washes'] == 0], 'new unwashed')
res += summ([r for r in allr if r['age'] == 0 and r['washes'] == 0 and r['n'] >= 50], 'new unwashed, n>=50')
res += summ([r for r in allr if r['age'] > 0], 'field-aged')
res += summ([r for r in allr if r['washes'] > 0], 'washed 20x')
res += summ(allr, 'all arms')
with open(T + 'rise_24_72_by_type_combined.csv', 'w', newline='') as fh:
    w = csv.writer(fh)
    w.writerow(['arms', 'type', 'n_arms', 'n_trials', 'rise_median', 'rise_min', 'rise_max', 'rise_pooled', 'surv_median', 'surv_min', 'surv_max', 'surv_pooled'])
    for r in res: w.writerow(r[:4] + ['%.3f' % v for v in r[4:]])
for r in res: print(r[0], '|', r[1], r[2], r[3], ' rise %.3f [%.3f, %.3f] pooled %.3f | surv %.3f [%.3f, %.3f] pooled %.3f' % tuple(r[4:]))
