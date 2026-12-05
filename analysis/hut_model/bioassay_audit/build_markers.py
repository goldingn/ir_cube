"""Resistance-marker frequencies reported in the papers behind data_v7 (5 Dec 2026). Context data only: nothing reads
this into the hut model. Writes data_v7/markers.csv; columns, rules and the sample_selection values are documented in
data_v7/README.txt ('Resistance markers (5 Dec 2026)').
Every value is from the paper named in paper_id (PDFs in ../review_artifact/pdf/), read 5 Dec 2026. Frequencies are of the
resistant allele, as a proportion of alleles. Where the paper prints only genotype counts or genotype percentages, the
frequency is computed here as (2 RR + RS) / (2 N) or RR% + RS%/2 (freq_how says which).
Run: python3 -I build_markers.py (from this folder)."""
import csv, os, collections
HERE = os.path.dirname(os.path.abspath(__file__))
V7 = os.path.join(HERE, 'data_v7')
TRIALS = list(csv.DictReader(open(os.path.join(V7, 'trials.csv'))))
SITE_TRIALS = collections.defaultdict(list)
for t in TRIALS:
    SITE_TRIALS[t['site']].append(t['trial'])

COLS = ['marker_id', 'paper_id', 'paper_trials', 'site', 'site_trials', 'collection_year', 'species', 'marker_class',
        'marker', 'allele', 'freq', 'freq_printed', 'freq_how', 'n_genotyped', 'genotypes', 'sample_selection',
        'sample_type', 'exposure', 'arm_id', 'outcome_group', 'exposure_n_total', 'exposure_n_dead',
        'exposure_pct_dead_printed', 'exposure_totals_source', 'in_pooled_row', 'flags', 'location', 'quote', 'note']

MK = {  # marker -> (class, resistant allele)
    'Vgsc L1014F': ('target_site', '1014F'), 'Vgsc L1014S': ('target_site', '1014S'),
    'Vgsc N1575Y': ('target_site', '1575Y'), 'Ace-1 G119S': ('target_site', '119S'),
    'Ace-1 N485I': ('target_site', '485I'), 'Rdl A296S': ('target_site', '296S'),
    'GSTe2 L119F': ('metabolic', '119F'), 'CYP6P9a': ('metabolic', 'CYP6P9a_R'), 'CYP6P9b': ('metabolic', 'CYP6P9b_R'),
    'CYP9K1 G454A': ('metabolic', '454A'), '4.3kb SV': ('metabolic', '4.3kb SV present'),
    '6.5kb SV': ('metabolic', '6.5kb SV present'),
}
ROWS = []
COUNT = collections.Counter()


def r4(x):
    return '' if x is None else ('%.4f' % x).rstrip('0').rstrip('.') if x not in (0, 1) else str(int(x))


def add(paper, **k):
    COUNT[paper] += 1
    row = {c: '' for c in COLS}
    row['marker_id'] = 'GM-%s-%d' % (paper, COUNT[paper])
    row['paper_id'] = paper
    cls, allele = MK[k['marker']]
    row['marker_class'], row['allele'] = cls, allele
    row['site_trials'] = '; '.join(SITE_TRIALS[k['site']])
    assert row['site_trials'], k['site']
    for c, v in k.items():
        assert c in COLS, c
        row[c] = '' if v is None else (r4(v) if c == 'freq' and isinstance(v, float) else str(v))
    for c in ('n_genotyped', 'exposure_n_total', 'exposure_n_dead', 'freq'):
        if row[c] == '':
            row[c] = 'NA'
    ROWS.append(row)
    return row['marker_id']


def fc(rr, rs, ss):  # frequency from genotype counts
    n = rr + rs + ss
    return (2 * rr + rs) / (2 * n), n


def fp(rr, rs):  # frequency from genotype percentages
    return (rr + rs / 2) / 100


def gstr(rr, rs, ss, pct=False, lab=('RR', 'RS', 'SS')):
    u = '%' if pct else ''
    return '; '.join('%s %s%s' % (l, ('%g' % v), u) for l, v in zip(lab, (rr, rs, ss)) if v is not None)


# ---------------------------------------------------------------- Corbel 2010 (Nash trials 4, 5, 6)
CQ = ("Table 1: 'Kdr frequency' column; Results: 'The kdr mutation was present at very high frequency (>80%) in both "
      "molecular M & S forms in Vallee du Kou whereas it was only 16% in the M form in Malanville. In Pitoa, the kdr "
      "mutation was almost absent (<5%)'")
CS = ("Methods: four batches of 25 unfed females exposed to deltamethrin 0.05% for 1 h, held 24 h, 'then stored at 4C for "
      "further molecular studies. A sub-sample of 30 mosquitoes per locality was identified to sibling species ... The "
      "method of Martinez-Torrez et al [14] was used for the molecular detection of the L1014F kdr mutation'")
for site, trial, yr, sp, fr, frp, pct, extra in [
        ('Malanville_Benin', 'Nash trial 4', '2008 (tested just before the Jul-Sep 2008 trial)', 'An. coluzzii (M form; Malanville sample 95% An. gambiae s.s., 100% M, 5% An. arabiensis)', 0.16, '16%', 85, ''),
        ('Pitoa_Cameroon', 'Nash trial 6', '2008 (tested just before the Jul-Sep 2008 trial)', 'An. gambiae s.l. (Pitoa sample 95% An. arabiensis, 5% An. gambiae s.s. S form)', None, '<5%', 70, 'bound_only'),
        ('VDK_BurkinaFaso', 'Nash trial 5', '2007 (tested just before the Sep-Nov 2007 trial)', 'An. coluzzii (M form; 15-20% of the VK sample)', None, '>80%', 23, 'bound_only'),
        ('VDK_BurkinaFaso', 'Nash trial 5', '2007 (tested just before the Sep-Nov 2007 trial)', 'An. gambiae s.s. (S form; 80-85% of the VK sample)', None, '>80%', 23, 'bound_only')]:
    add('corbel2010', paper_trials='Nash trial 4; Nash trial 5; Nash trial 6', site=site, collection_year=yr,
        species=sp, marker='Vgsc L1014F', freq=fr, freq_printed=frp, freq_how='printed', n_genotyped=None,
        sample_selection='bioassay_unsplit', sample_type='adult females (origin, wild or reared, not stated) from the pre-trial WHO tube test',
        exposure='deltamethrin 0.05%, WHO tube, 1 h', outcome_group='alive and dead together (subsample; not split by outcome)',
        exposure_n_total=100, exposure_pct_dead_printed=pct,
        exposure_totals_source="Methods '4 batches of 25'; Table 1 'Mortality %%' (same test as data_v7 bioassay %s)" % {
            'Nash trial 4': 'BA-Nash_trial_4-del-100-85', 'Nash trial 6': 'BA-Nash_trial_6-del-100-70',
            'Nash trial 5': 'BA-Nash_trial_5-del-100-23'}[trial],
        flags='; '.join(f for f in ['sampling_unclear', 'N_not_printed', extra] if f),
        location='Table 1 (p. 6); Results p. 6; Methods p. 4', quote=CQ,
        note='Sub-sample of the tested mosquitoes; whether alive and dead were sampled in proportion is not stated. '
             '30 per locality were typed to species; the number genotyped for kdr is not printed. ' + CS)

# ---------------------------------------------------------------- Ketoh 2018 (Nash trial 7)
for sp, (rr, rs, ss), fr in [('An. coluzzii', (83, 1, 49), 0.62), ('An. gambiae s.s.', (131, 1, 5), 0.96)]:
    add('ketoh2018', paper_trials='Nash trial 7', site='Kolokope_Togo', collection_year='not printed (larvae from the site; trial Jun-Dec 2013)',
        species=sp, marker='Vgsc L1014F', freq=fr, freq_printed=str(fr), freq_how='printed', n_genotyped=rr + rs + ss,
        genotypes=gstr(rr, rs, ss), sample_selection='bioassay_unsplit',
        sample_type='larvae collected around the village, reared; adults from the WHO susceptibility tests (controls included)',
        exposure='WHO tube tests of 9 insecticides (incl. permethrin 0.75%, deltamethrin 0.05%, lambda-cyhalothrin 0.05%), PBO synergist tests and untreated controls, pooled',
        outcome_group="alive and dead together ('randomly selected from the susceptibility testing')",
        exposure_totals_source='not applicable: pooled over many tests', location='Table 2 (p. 7); Results p. 6; Methods p. 3',
        quote="Methods: 'Following the susceptibility tests, all mosquitoes (including controls) were kept at -20C ... "
              "Anopheles specimens were randomly selected from the susceptibility testing'; Table 2: '%s ... RR %d RS %d SS %d "
              "... %s'" % (sp, rr, rs, ss, fr),
        note='Random selection across tested mosquitoes of all tests; genotype frequency is not changed by exposure itself, '
             'only by selecting on outcome, which the paper says it did not do.')

# ---------------------------------------------------------------- Toe 2018 (Nash trials 22, 23)
for site, lab, trial, (a1, b1, c1, f1), (a2, b2, c2, f2) in [
        ('Tengrela_BurkinaFaso', 'Tengrela', 'Nash trial 23', (2, 25, 53, 0.819), (57, 19, 4, 0.169)),
        ('VDK_BurkinaFaso', 'VK5', 'Nash trial 22', (0, 18, 60, 0.885), (49, 22, 6, 0.221))]:
    for mk, (s_, h_, r_, f_), labs, cell in [('Vgsc L1014F', (a1, b1, c1, f1), ('FF', 'LF', 'LL'), '1014F mutation: Total n %d, LL %d, LF %d, FF %d, f(1014F) %s'),
                                             ('Vgsc N1575Y', (a2, b2, c2, f2), ('YY', 'NY', 'NN'), '1575Y mutation: Total n %d, NN %d, NY %d, YY %d, f(1575Y) %s')]:
        add('toe2018', paper_trials='Nash trial 22; Nash trial 23', site=site, collection_year='October 2014',
            species='An. coluzzii', marker=mk, freq=f_, freq_printed=str(f_), freq_how='printed', n_genotyped=s_ + h_ + r_,
            genotypes=gstr(r_, h_, s_, lab=labs), sample_selection='random_larvae',
            sample_type='larvae collected at the site, reared to adults',
            outcome_group='not applicable', flags='sampling_unclear',
            location='Table 2 (p. 411); Results p. 410', quote='Table 2, %s: ' % lab + cell % (s_ + h_ + r_, s_, h_, r_, f_),
            note="'Anopheles coluzzii was the only species ... identified by PCR of a subset of 80 specimens from Tengrela and "
                 "VK5'; the paper does not say whether the genotyped adults had been through the WHO tube tests (if so, "
                 "whether alive and dead were sampled in proportion). 1014S not genotyped (not found there before).")

# ---------------------------------------------------------------- Ngufor 2014a (Tiassale; Nash trial 14 = combined trial)
# Table 4 printed (freq, n) live/dead; Table 5 '% alive (live/total)' per genotype; Tables 2-3 hut totals.
T4A = {  # (trial, treatment): kdr (live f, n, dead f, n), ace (live f, n, dead f, n) or None
    ('single', 'Pyrethroid WL'): ((0.87, 75, 0.89, 38), None),
    ('single', 'P-methyl WL (walls only)'): ((0.81, 16, 0.83, 32), (0.44, 25, 0.38, 73)),
    ('single', 'P-methyl NWH (walls only)'): ((0.81, 16, 0.88, 16), (0.45, 33, 0.43, 34)),
    ('single', 'P-methyl WL (walls and ceiling)'): ((0.91, 16, 0.89, 22), (0.46, 24, 0.33, 32)),
    ('single', 'P-methyl NWH (walls and ceiling)'): ((0.75, 12, 0.83, 20), (0.52, 25, 0.44, 45)),
    ('combined', 'Control (untreated net)'): ((0.91, 76, 0.91, 16), (0.48, 77, 0.40, 15)),
    ('combined', 'LLIN'): ((0.88, 41, 0.86, 62), None),
    ('combined', 'P-methyl WL'): ((0.88, 24, 0.79, 24), (0.52, 24, 0.50, 24)),
    ('combined', 'P-methyl NWH'): ((0.79, 24, 0.83, 20), (0.48, 24, 0.45, 21)),
    ('combined', 'P-methyl WL + LLIN'): ((0.95, 11, 0.89, 41), (0.50, 11, 0.43, 42)),
    ('combined', 'P-methyl NWH + LLIN'): ((0.84, 19, 0.81, 18), (0.55, 19, 0.39, 18)),
}
T5A = {  # kdr (SS live,total, RS, RR), ace (SS, RS, RR)
    ('single', 'Pyrethroid WL'): (((1, 3), (16, 22), (57, 88)), None),
    ('single', 'P-methyl WL (walls only)'): (((0, 3), (6, 11), (10, 34)), ((3, 20), (22, 78), (0, 0))),
    ('single', 'P-methyl NWH (walls only)'): (((3, 4), (0, 2), (13, 26)), ((3, 12), (30, 51), (0, 4))),
    ('single', 'P-methyl WL (walls and ceiling)'): (((0, 2), (3, 4), (13, 32)), ((2, 13), (22, 43), (0, 0))),
    ('single', 'P-methyl NWH (walls and ceiling)'): (((0, 1), (6, 11), (6, 20)), ((0, 9), (24, 56), (1, 4))),
    ('combined', 'Control (untreated net)'): (((2, 2), (10, 13), (64, 77)), ((7, 10), (66, 78), (4, 4))),
    ('combined', 'LLIN'): (((0, 2), (10, 23), (31, 78)), None),
    ('combined', 'P-methyl WL'): (((0, 2), (6, 12), (18, 34)), ((1, 6), (23, 33), (2, 5))),
    ('combined', 'P-methyl NWH'): (((0, 1), (10, 15), (14, 28)), ((3, 7), (19, 34), (2, 4))),
    ('combined', 'P-methyl WL + LLIN'): (((0, 2), (1, 5), (10, 44)), ((2, 10), (7, 39), (2, 4))),
    ('combined', 'P-methyl NWH + LLIN'): (((0, 2), (6, 9), (13, 26)), ((1, 6), (15, 27), (3, 4))),
}
TOTA = {('single', 'Pyrethroid WL'): (114, 37), ('single', 'P-methyl WL (walls only)'): (98, 65),
        ('single', 'P-methyl NWH (walls only)'): (70, 34), ('single', 'P-methyl WL (walls and ceiling)'): (54, 30),
        ('single', 'P-methyl NWH (walls and ceiling)'): (77, 53), ('combined', 'Control (untreated net)'): (130, 20),
        ('combined', 'LLIN'): (108, 68), ('combined', 'P-methyl WL'): (94, 57), ('combined', 'P-methyl NWH'): (126, 67),
        ('combined', 'P-methyl WL + LLIN'): (53, 38), ('combined', 'P-methyl NWH + LLIN'): (46, 28)}
ARMA = {('combined', 'Control (untreated net)'): 'U14', ('combined', 'LLIN'): 'P22'}


def hut_rows(paper, trials_lab, site, year, species, T4, T5, TOT, ARM, tabtot, loc, extra_note, kdr_only_live=()):
    pooled = {}
    for key, (kdr, ace) in T4.items():
        trial, trt = key
        g5 = T5[key]
        for mi, (mk, pr) in enumerate([('Vgsc L1014F', kdr), ('Ace-1 G119S', ace)]):
            if pr is None:
                continue
            gl = g5[mi]
            for oi, (outc, f_, n_) in enumerate([('alive', pr[0], pr[1]), ('dead', pr[2], pr[3])]):
                if f_ is None:
                    continue
                ss, rs, rr = [(g[0] if outc == 'alive' else g[1] - g[0]) for g in gl]
                fcnt, ncnt = fc(rr, rs, ss)
                untreated = key in ARM and ARM[key].startswith('U')
                notes = []
                if ncnt != n_ or abs(round(fcnt, 2) - f_) > 0.011:
                    notes.append('Genotype counts from the %% alive (live/total) table give n %d, frequency %.3f; the '
                                 'frequency table prints %s (n %d).' % (ncnt, fcnt, f_, n_))
                tt = TOT.get(key)
                rid = add(paper, paper_trials=trials_lab, site=site, collection_year=year, species=species, marker=mk,
                          freq=f_, freq_printed=str(f_), freq_how='printed', n_genotyped=n_,
                          genotypes=gstr(rr, rs, ss) + ' (from the genotype table)',
                          sample_selection='hut_%s' % outc,
                          sample_type='adults collected in the experimental hut (all compartments)',
                          exposure='%s hut: %s' % ('single intervention trial' if trial == 'single' else 'combined intervention trial', trt),
                          arm_id=ARM.get(key, ''), outcome_group=outc,
                          exposure_n_total=tt[0] if tt else None, exposure_n_dead=tt[1] if tt else None,
                          exposure_totals_source=tabtot[trial] if tt else '',
                          flags='untreated_arm' if untreated else '',
                          location=loc, quote="%s, %s: %s allele frequency (n) %s %s (%d)" % (
                              loc.split(';')[0], trt, 'kdr' if mi == 0 else 'ace-1R', outc.capitalize() if outc == 'dead' else 'Live', f_, n_),
                          note=' '.join(notes + [extra_note(trial, key, mi, outc)]).strip())
                if untreated:
                    pooled.setdefault((key, mk), []).append((rid, rr, rs, ss))
    return pooled


TABA = {'single': "Table 2 'Total females caught', 'Total dead'", 'combined': "Table 3 'Total females caught', 'Total dead'"}
pa = hut_rows('ngufor2014a', 'Nash trial 14', 'Tiassale_Cotedivoire', 'not printed (trial year 2012 in trials.csv)',
              'An. gambiae s.s. (molecular form not printed)', T4A, T5A, TOTA, ARMA, TABA,
              'Table 4 (p. 8); Table 5 (p. 8); Methods p. 4',
              lambda trial, key, mi, outc: ('Single intervention trial (wall treatments only; not in data_v7). ' if trial == 'single' else '')
              + 'Mosquitoes genotyped: samples from each hut treatment through the trials, live and dead.')
for (key, mk), parts in pa.items():
    rr = sum(p[1] for p in parts); rs = sum(p[2] for p in parts); ss = sum(p[3] for p in parts)
    f_, n_ = fc(rr, rs, ss)
    rid = add('ngufor2014a', paper_trials='Nash trial 14', site='Tiassale_Cotedivoire',
              collection_year='not printed (trial year 2012 in trials.csv)', species='An. gambiae s.s. (molecular form not printed)',
              marker=mk, freq=f_, freq_printed='', freq_how='from_genotype_counts', n_genotyped=n_, genotypes=gstr(rr, rs, ss),
              sample_selection='random_adult', sample_type='adults collected in the untreated-net hut, live and dead pooled',
              exposure='combined intervention trial hut: Control (untreated net)', arm_id='U14', outcome_group='alive and dead pooled',
              exposure_n_total=130, exposure_n_dead=20, exposure_totals_source=TABA['combined'],
              flags='pooled_from_split_rows', location='Table 5 (p. 8)',
              quote="Table 5, Control (untreated net): %s" % ('kdr: SS 100 (2/2), RS 77 (10/13), RR 83 (64/77)' if mk == 'Vgsc L1014F'
                                                               else 'ace 1R: SS 70 (7/10), RS 85 (66/78), RR 100 (4/4)'),
              note='Pooled here from the live and dead rows %s (each genotyped mosquito once): an unselected sample of the '
                   'untreated hut. Do not add it to those rows.' % ', '.join(p[0] for p in parts))
    for p in parts:
        next(r for r in ROWS if r['marker_id'] == p[0])['in_pooled_row'] = rid

# ---------------------------------------------------------------- Ngufor 2014b (VK5; Nash trial 17 = first combined trial)
T4B = {
    ('single', 'Control (untreated DL)'): ((0.95, 140, None, None), (0.01, 97, None, None)),
    ('single', 'Pyrethroid DL'): ((0.91, 51, 0.90, 51), None),
    ('single', 'P-methyl DL (walls only)'): ((1.0, 9, 0.97, 58), (0.05, 21, 0.00, 28)),
    ('single', 'P-methyl NWH (walls only)'): ((1.0, 18, 0.95, 58), (0.00, 36, 0.00, 60)),
    ('single', 'P-methyl DL (walls and ceiling)'): ((1.0, 18, 0.94, 61), (0.07, 28, 0.00, 64)),
    ('single', 'P-methyl NWH (walls and ceiling)'): ((1.0, 3, 0.96, 68), (0.05, 29, 0.00, 66)),
    ('combined', 'Control (untreated DL)'): ((0.87, 63, None, None), (0.04, 81, None, None)),
    ('combined', 'LLIN'): ((0.83, 9, 0.85, 27), None),
    ('combined', 'P-methyl DL'): ((None, None, 0.82, 31), (None, None, 0.02, 34)),
    ('combined', 'P-methyl NWH'): ((None, None, 0.84, 19), (None, None, 0.02, 31)),
    ('combined', 'P-methyl DL+LLIN'): ((None, None, 0.87, 23), (None, None, 0.00, 42)),
    ('combined', 'P-methyl NWH+LLIN'): ((None, None, 0.94, 25), (None, None, 0.07, 40)),
}
T5B = {  # Table 7: (live, total) for SS, RS, RR
    ('single', 'Control (untreated DL)'): (((0, 0), (11, 11), (129, 129)), ((96, 96), (1, 1), (0, 0))),
    ('single', 'Pyrethroid DL'): (((0, 0), (7, 15), (44, 85)), None),
    ('single', 'P-methyl DL (walls only)'): (((0, 0), (0, 4), (9, 63)), ((19, 47), (2, 2), (0, 0))),
    ('single', 'P-methyl NWH (walls only)'): (((0, 0), (0, 6), (18, 70)), ((36, 96), (0, 0), (0, 0))),
    ('single', 'P-methyl DL (walls and ceiling)'): (((0, 0), (0, 7), (18, 82)), ((24, 88), (4, 4), (0, 0))),
    ('single', 'P-methyl NWH (walls and ceiling)'): (((0, 0), (0, 6), (3, 62)), ((26, 92), (3, 3), (0, 0))),
    ('combined', 'Control (untreated DL)'): (((2, 2), (13, 13), (48, 48)), ((75, 75), (6, 6), (0, 0))),
    ('combined', 'LLIN'): (((0, 1), (3, 9), (6, 26)), None),
    ('combined', 'P-methyl DL'): (((0, 3), (0, 5), (0, 23)), ((0, 33), (0, 1), (0, 0))),
    ('combined', 'P-methyl NWH'): (((0, 2), (0, 2), (0, 15)), ((0, 30), (0, 1), (0, 0))),
    ('combined', 'P-methyl DL+LLIN'): (((0, 1), (0, 4), (0, 18)), ((0, 42), (0, 0), (0, 0))),
    ('combined', 'P-methyl NWH+LLIN'): (((0, 0), (0, 3), (0, 22)), ((0, 35), (0, 5), (0, 0))),
}
TOTB = {('single', 'Control (untreated DL)'): (995, 81), ('single', 'Pyrethroid DL'): (464, 236),
        ('single', 'P-methyl DL (walls only)'): (523, 471), ('single', 'P-methyl NWH (walls only)'): (841, 764),
        ('single', 'P-methyl DL (walls and ceiling)'): (615, 554), ('single', 'P-methyl NWH (walls and ceiling)'): (490, 479),
        ('combined', 'Control (untreated DL)'): (81, 12), ('combined', 'LLIN'): (42, 25), ('combined', 'P-methyl DL'): (68, 68),
        ('combined', 'P-methyl NWH'): (45, 38), ('combined', 'P-methyl DL+LLIN'): (38, 45), ('combined', 'P-methyl NWH+LLIN'): (46, 46)}
ARMB = {('combined', 'Control (untreated DL)'): 'U17', ('combined', 'LLIN'): 'P26'}
TABB = {'single': "Table 3 'Total females caught', 'Total dead'", 'combined': "Table 4 (first combined trial) 'Total females caught', 'Total dead'"}


def nb_note(trial, key, mi, outc):
    s = ''
    if trial == 'single':
        s += 'Single intervention trial (wall treatments only; not in data_v7). '
    if 'Control' in key[1]:
        s += ('Untreated hut: Table 7 lists every genotyped control mosquito as alive, though the hut had %d dead of %d '
              '(Table %s); the dead were not genotyped, so this is the live part of an untreated-hut sample. ' % (
                  TOTB[key][1], TOTB[key][0], '3' if trial == 'single' else '4'))
        if trial == 'combined':
            s += "Table 6 labels the control 'untreated DL'; Table 4's control for this trial is an untreated net (U17). "
    if key == ('combined', 'P-methyl DL+LLIN'):
        s += 'Table 4 prints 45 dead of 38 caught for this arm (as printed). '
    if key == ('combined', 'P-methyl NWH'):
        s += "Table 4 prints 38 dead of 45 caught, but Tables 6-7 say no live mosquitoes were collected in this arm. "
    if trial == 'single':
        s += ("Single trial: genotyped mosquitoes 'systematically selected from the alive and dead collections ... to cover "
              "the entire period of the trial and to include equal numbers of bloodfed and unfed mosquitoes'.")
    else:
        s += "Combined trial: 'we analysed all samples collected'."
    return s


hut_rows('ngufor2014b', 'Nash trial 17; Nash trial 18', 'VDK_BurkinaFaso', 'Aug-Nov 2011 (trials)',
         'An. gambiae s.s. (98% M form of 559 typed)', T4B, T5B, TOTB, ARMB, TABB,
         'Table 6 (p. 8); Table 7 (p. 9); Results p. 4', nb_note)
for r in ROWS:
    if r['paper_id'] == 'ngufor2014b':
        fl = ['untreated_arm'] if 'Control' in r['exposure'] else []
        if r['exposure'].startswith('single'):
            fl.append('fed_unfed_balanced')
        r['flags'] = '; '.join(fl)

# ---------------------------------------------------------------- Adeogun 2012
add('adeogun2012', paper_trials='pbo_adeogun2012_NewBussa', site='NewBussa_Nigeria', collection_year='not printed (trial year 2010, imputed, in trials.csv)',
    species='An. gambiae s.s.', marker='Vgsc L1014F', freq=0.45, freq_printed='45%', freq_how='printed', n_genotyped=None,
    sample_selection='bioassay_alive', sample_type='larvae collected around the field site, reared; survivors of the WHO tube tests',
    exposure='permethrin 0.75% and/or deltamethrin 0.05%, WHO tube (which test the survivors came from is not stated)',
    outcome_group='alive', exposure_totals_source=("Table 1, An. gambiae s.s.: permethrin 140 tested, 106 dead; deltamethrin 132 "
                                                   "tested, 105 dead (data_v7 pools these with An. arabiensis); the survivors' test not stated, so no single total"),
    flags='N_not_printed', location='Methods p. 34; Results p. 35',
    quote="Methods: 'A population of Anopheles gambiae that survived the insecticide exposure was divided into two: a subset "
          "was analysed for the presence of the kdr mutation'; Results: 'The kdr frequency was 45% in the resistant A. gambiae population.'",
    note='Selected sample (bioassay survivors). Mutation named only as kdr (Martinez-Torres method, i.e. L1014F).')

# ---------------------------------------------------------------- Sanou 2026 (dual_w30 Tengrela, dual_w31 Tiefora)
S1 = [  # year, site, species, n, freq %, CI
    ('2019', 'Tengrela', 'An. coluzzii', 16, '50', '33.34 - 66.66'), ('2019', 'Tengrela', 'An. gambiae s.s.', 5, '90', '53.28 - 98.61'),
    ('2020', 'Tengrela', 'An. arabiensis', 1, '100', ''), ('2020', 'Tengrela', 'An. coluzzii', 92, '25.86', '19.9 - 32.88'),
    ('2020', 'Tengrela', 'An. gambiae s.s.', 8, '64.29', '37.63 - 84.3'), ('2020', 'Tiefora', 'An. arabiensis', 32, '70.59', '53.44 - 83.39'),
    ('2020', 'Tiefora', 'An. coluzzii', 32, '68', '53.98 - 79.38'), ('2020', 'Tiefora', 'An. gambiae s.s.', 95, '49.12', '40.08 - 58.23'),
    ('2021', 'Tengrela', 'An. arabiensis', 5, '20', '5.04 - 54.07'), ('2021', 'Tengrela', 'An. coluzzii', 97, '43.18', '36.06 - 50.6'),
    ('2021', 'Tengrela', 'An. gambiae s.s.', 8, '100', ''), ('2021', 'Tiefora', 'An. arabiensis', 26, '42.5', '28.31 - 58.04'),
    ('2021', 'Tiefora', 'An. coluzzii', 25, '52', '38.35 - 65.36'), ('2021', 'Tiefora', 'An. gambiae s.s.', 13, '88.89', '64.78 - 97.21')]
for yr, vil, sp, n_, f_, ci in S1:
    add('sanou2026', paper_trials='dual_w30; dual_w31', site='%s_BurkinaFaso' % vil, collection_year=yr, species=sp,
        marker='Vgsc L1014F', freq=float(f_) / 100, freq_printed='%s%s' % (f_, ' [%s]' % ci if ci else ''), freq_how='printed',
        n_genotyped=n_, sample_selection='bioassay_unsplit',
        sample_type='larvae collected at the hut site, reared; adults from the WHO tube / bottle tests',
        exposure='alpha-cypermethrin 0.05%, deltamethrin 0.05% (WHO tube), chlorfenapyr 100 ug/bottle (2021-22) and controls, pooled',
        outcome_group='not stated (subsample of exposed mosquitoes)',
        exposure_totals_source='not printed (Fig. 2 gives % mortality only)', flags='sampling_unclear',
        location='Table 1 (p. 6 of the preprint)',
        quote="Table 1: %s, %s, %s: n_samples %d, Freq(995F) %s%s. Footnote: 'Freq(995F) = knockdown resistance 995F allele "
              "frequency in mosquitoes exposed during bioassays over the experimental hut trials periods'" % (yr, vil, sp, n_, f_, ' [%s]' % ci if ci else ''),
        note="Allele printed as L995F (An. gambiae numbering of L1014F). n = number of that species among the PCR-typed "
             "subsample. The paper does not say how the subsample was drawn from alive and dead bioassay mosquitoes. "
             "Table 1 also lists Tengrela 2019 An. arabiensis n 0 (no data) and Tiefora 2019 'nc' (no collection).")
S2 = [('An. arabiensis', 'Tengrela', 9, '49.48', '27.59 - 71.57'), ('An. coluzzii', 'Tengrela', 797, '52.84', '49.85 - 55.82'),
      ('An. gambiae s.s.', 'Tengrela', 63, '78.33', '71.76 - 83.72'), ('An. arabiensis', 'Tiefora', 31, '63.10', '51.62 - 73.26'),
      ('An. coluzzii', 'Tiefora', 147, '57.79', '52.23 - 63.17'), ('An. gambiae s.s.', 'Tiefora', 338, '79.81', '76.54 - 82.73')]
for sp, vil, n_, f_, ci in S2:
    add('sanou2026', paper_trials='dual_w30; dual_w31', site='%s_BurkinaFaso' % vil, collection_year='2019-2021 (trials, pooled)', species=sp,
        marker='Vgsc L1014F', freq=float(f_) / 100, freq_printed='%s [%s]' % (f_, ci), freq_how='printed', n_genotyped=n_,
        sample_selection='hut_pooled_arms', sample_type='adults collected in the experimental huts, live and dead',
        exposure='all hut arms pooled: untreated net, Interceptor G1, Interceptor G2 (unwashed, washed, field-aged), Royal Guard (unwashed, washed)',
        arm_id='', outcome_group="alive and dead together ('a subset (including both live and dead)')",
        exposure_totals_source='per-arm collected and dead in Supplementary Table 1 (an image; not read); how the subset was drawn is not stated',
        flags='sampling_unclear', location='Table 2 (p. 7 of the preprint); Methods p. 21',
        quote="Table 2: %s, %s, Number tested %d, freq(995F) %s [%s]. Methods: 'At the end of the trial, a subset (including "
              "both live and dead) of the An. gambiae s.l. specimens from the experimental hut underwent molecular analysis'" % (sp, vil, n_, f_, ci),
        note='Allele printed as L995F. Pooled over all arms (most treated) and years; treated arms remove susceptible '
             'mosquitoes from entering/feeding and kill some, so this is not a random sample.')

# ---------------------------------------------------------------- Menze 2018 (Mibellon, Jan 2017)
add('menze2018', paper_trials='pbo_menze2020_mibellon_2016', site='Mibellon_Cameroon', collection_year='January 2017',
    species='An. funestus s.s.', marker='GSTe2 L119F', freq=0.281, freq_printed='28.1% (Abstract); 28% (Results)', freq_how='printed',
    n_genotyped=110, genotypes='RR 7; RS 48; SS 55', sample_selection='random_adult',
    sample_type='F0 blood-fed females resting indoors (Prokopack aspirator, houses)', outcome_group='not applicable',
    location='Results p. 6; Abstract; Methods p. 3',
    quote="'From 110 F0 females collected from the field 7 were homozygous resistant (RR) (6.3%), 48 were heterozygous (RS) "
          "(43.2%) and 55 were homozygous susceptible (SS) (49.5%). Overall, the frequency of the 119F resistant allele was 28'")
MZ18 = [
    ('An. funestus s.s.', 'Rdl A296S', 0.097, '9.7%', 92, 'RR 3; RS 12; SS 75',
     "'Out of the 92 samples genotyped, 3 were RR (3.2%), 12 were RS (13.1%) and 75 were SS (83.7%) with frequency of resistant allele of only 9.7%'",
     'The genotype counts printed sum to 90, not 92. '),
    ('An. gambiae s.s.', 'Vgsc L1014F', 0.639, '63.9%', 72, 'RR 22; RS 48; SS 2',
     "'Out of 72 samples genotyped, 22 were RR (30.5%) 48 were RS (66.6%) and 2 were SS (2.7%) with frequency of the resistant allele 1014F of 63.9%'", ''),
    ('An. gambiae s.s.', 'Vgsc L1014S', 0.0197, '1.97%', 76, 'RS 3; SS 73',
     "'Out of the 76 samples genotyped for the L1014S marker, 3 were RS (3.9%) and 73 were SS (96.1%), thus a very low frequency of 1.97%'", ''),
    ('An. gambiae s.s.', 'Ace-1 G119S', 0.0, '0 (all SS)', 50, 'SS 50',
     "'Out of 50 samples genotyped, neither RR nor RS were detected as all the samples were found to be SS.'", '')]
for sp, mk, f_, fpr, n_, g, q, nt in MZ18:
    add('menze2018', paper_trials='pbo_menze2020_mibellon_2016', site='Mibellon_Cameroon', collection_year='January 2017',
        species=sp, marker=mk, freq=f_, freq_printed=fpr, freq_how='printed', n_genotyped=n_, genotypes=g,
        sample_selection='random_adult', sample_type='field-collected indoor-resting females (F0) or their F1 progeny: not stated',
        outcome_group='not applicable', flags='sampling_unclear', location='Results p. 6',
        quote=q, note=nt + "The paper says only that the marker was genotyped in 'Mibellon mosquitoes'; F1 adults were used in "
                           "WHO tube and cone tests, and whether any genotyped mosquitoes came from those tests is not stated.")

# ---------------------------------------------------------------- Menze 2020 (Mibellon hut trial 10 Jul - 16 Oct 2016)
MZ20H = [  # net, arm, alive (n, RR, RS, SS), dead (n, RR, RS, SS), totals
    ('Olyset Plus', 'Q31', (110, 7, 37, 56), (26, 11, 35, 54), (199, 50)),
    ('PermaNet 2.0', 'B24', (89, 7, 38, 55), (24, 4, 38, 58), (237, 29)),
    ('PermaNet 3.0', 'Q32', (None, 11, 33, 56), (None, 4, 36, 60), (153, 46))]
for net, arm, al, de, tot in MZ20H:
    for outc, (n_, rr, rs, ss) in (('alive', al), ('dead', de)):
        add('menze2020', paper_trials='pbo_menze2020_mibellon_2016', site='Mibellon_Cameroon', collection_year='Jul-Oct 2016 (trial)',
            species='An. funestus s.s.', marker='GSTe2 L119F', freq=fp(rr, rs), freq_how='read_from_figure (genotype % bars)',
            n_genotyped=n_, genotypes=gstr(rr, rs, ss, pct=True) + ' (read from figure)', sample_selection='hut_%s' % outc,
            sample_type='adults collected in the experimental hut', exposure='hut: %s' % net, arm_id=arm, outcome_group=outc,
            exposure_n_total=tot[0], exposure_n_dead=tot[1], exposure_totals_source="Table 2 'Females caught' and mortality (as data_v7 %s)" % arm,
            flags='read_from_figure' + ('' if n_ else '; N_not_printed'), location='Supplementary Figure S1 (supp p. 2); Results p. 10',
            quote="Fig. S1 %s, All-%s bar: RR about %d%%, RS about %d%%, SS about %d%%%s" % (
                net, outc.capitalize(), rr, rs, ss, {'Olyset Plus': "; text: 'Olyset Plus (26 dead and 110 alive)'",
                                                     'PermaNet 2.0': "; text: '(24 dead and 89 alive mosquitoes)'", 'PermaNet 3.0': ''}[net]),
            note='Frequency = RR% + RS%/2 from bar heights read to about 2 points. Olyset (5 dead) not analysed. The same hut '
                 'mosquitoes are also split by blood-feeding (Fig. 3) and by room vs veranda (Fig. 4); those splits are not recorded.')
MZ20C = [  # exposure, kind, outcome, n, RR, RS, SS, note
    ('WHO cone 3 min: Olyset Plus', 'dead', 40, 17, 43, 40), ('WHO cone 3 min: Olyset Plus', 'alive', 40, 12, 45, 43),
    ('WHO cone 3 min: PermaNet 2.0', 'dead', 34, 9, 23, 68), ('WHO cone 3 min: PermaNet 2.0', 'alive', 46, 13, 39, 48),
    ('WHO cone 3 min: PermaNet 3.0 side panel', 'dead', None, 0, 26, 74), ('WHO cone 3 min: PermaNet 3.0 side panel', 'alive', None, 18, 38, 44),
    ('deltamethrin 0.05% WHO tube: dead after 30 min exposure', 'dead', None, 13, 26, 61), ('deltamethrin 0.05% WHO tube: alive after 90 min exposure', 'alive', None, 40, 20, 40),
    ('permethrin 0.75% WHO tube: dead after 30 min exposure', 'dead', None, 16, 38, 46), ('permethrin 0.75% WHO tube: alive after 90 min exposure', 'alive', None, 43, 32, 25),
    ('DDT 4% WHO tube: dead after 30 min exposure', 'dead', None, 10, 20, 70), ('DDT 4% WHO tube: alive after 90 min exposure', 'alive', None, 65, 28, 7)]
for ex, outc, n_, rr, rs, ss in MZ20C:
    tube = 'tube' in ex
    add('menze2020', paper_trials='pbo_menze2020_mibellon_2016', site='Mibellon_Cameroon', collection_year='not printed (F1 of Mibellon collections; trial 2016)',
        species='An. funestus s.s.', marker='GSTe2 L119F', freq=fp(rr, rs), freq_how='read_from_figure (genotype % bars)',
        n_genotyped=n_, genotypes=gstr(rr, rs, ss, pct=True) + ' (read from figure)', sample_selection='bioassay_%s' % outc,
        sample_type='F1 progeny of field-collected females', exposure=ex, outcome_group=outc,
        exposure_totals_source=('not applicable: alive and dead come from different exposure times (30 vs 90 min), 4 x 25 per test, mortality not printed'
                                if tube else 'not printed (cone tests: five batches of 10 per net)'),
        flags='read_from_figure' + ('' if n_ else '; N_not_printed'), location='Figure 5 (p. 14); Methods p. 5; Results p. 13',
        quote="Fig. 5 %s, %s bar: RR about %d%%, RS about %d%%, SS about %d%%%s" % (
            ex.split(':')[-1].strip() if not tube else ex.split(' WHO')[0], outc.capitalize(), rr, rs, ss,
            {('WHO cone 3 min: Olyset Plus'): "; text: '(40 dead vs. 40 alive mosquitoes)'",
             ('WHO cone 3 min: PermaNet 2.0'): "; text: '(34 dead and 46 alive)'"}.get(ex, '')),
        note='Frequency = RR% + RS%/2 from bar heights read to about 2 points.' + (
            " Tube tests made to produce 'highly resistant (alive after 90 min exposure) and highly susceptible (dead after 30 min)' mosquitoes." if tube else ''))

# ---------------------------------------------------------------- Tchouakui 2023 (Elende, Dec 2021 - Jan 2022; dual_w32)
TC = [('Interceptor G2', 'A49', (45, 18, 80, 2), (82, 27, 62, 11)), ('Royal Guard', '', (76, 37, 45, 18), (43, 33, 51, 16)),
      ('PermaNet 3.0', 'Q48', (42, 33, 48, 19), (43, 23, 56, 21)), ('Royal Sentry', 'D47', (69, 32, 48, 20), (36, 42, 47, 11))]
for net, arm, al, de in TC:
    for outc, (n_, rr, rs, ss) in (('alive', al), ('dead', de)):
        add('tchouakui2023', paper_trials='dual_w32', site='Elende_Cameroon', collection_year='Dec 2021 - Jan 2022 (trial)',
            species='An. funestus s.l.', marker='GSTe2 L119F', freq=fp(rr, rs), freq_how='read_from_figure (genotype % bars)',
            n_genotyped=n_, genotypes=gstr(rr, rs, ss, pct=True) + ' (read from figure)', sample_selection='hut_%s' % outc,
            sample_type='F0 adults collected in the room of the experimental hut', exposure='hut: %s' % net, arm_id=arm,
            outcome_group=outc, exposure_totals_source='not printed for the room alone (the genotyped subset); arm totals over all compartments are in data_v7 arms.csv' + (' (%s)' % arm if arm else ''),
            flags='read_from_figure', location='Fig. 7 (p. 9); Results p. 9',
            quote="Fig. 7 %s, %s (n = %d): RR about %d%%, RS about %d%%, SS about %d%%; text: 'the distribution of the L119F-GSTe2 "
                  "genotypes was assessed only among mosquitoes collected in the room'" % (net, outc.capitalize(), n_, rr, rs, ss),
            note='Frequency = RR% + RS%/2 from bar heights read to about 2 points. Room-collected only. The same hut mosquitoes '
                 'are also split by blood-feeding (Fig. 8) and compartment (Fig. 9); not recorded.' + (
                     ' Royal Guard is not a data_v7 arm.' if not arm else ''))

# ---------------------------------------------------------------- Djokotagne 2025 (CYP9K1 G454A, An. funestus)
DJ_R = [('Elende_Cameroon', '2019', 0.285, '28.5% (RR 8%)', 50), ('Elende_Cameroon', '2021', 0.35, '35% (RR 15%)', 50),
        ('Elende_Cameroon', '2023', 0.53, '53% (RR 27%)', 50),
        ('Mibellon_Cameroon', '2014 (Results; the Methods list Mibellon 2016, 2018 and 2021)', 0.28, '28% (RR 10%)', 40),
        ('Mibellon_Cameroon', '2018', 0.62, '62% (RR 25%)', 40), ('Mibellon_Cameroon', '2021', 0.94, '94% (RR 90%)', 40)]
for site, yr, f_, fpr, n_ in DJ_R:
    add('djokotagne2025', paper_trials='dual_w32', site=site, collection_year=yr, species='An. funestus s.s.', marker='CYP9K1 G454A',
        freq=f_, freq_printed=fpr, freq_how='printed', n_genotyped=n_, sample_selection='random_adult',
        sample_type="field An. funestus 'previously collected at different time points' (earlier studies; collection method not stated here)",
        outcome_group='not applicable', flags='sampling_unclear', location='Results p. 10 (Fig. 5e-h); Methods p. 6',
        quote="'the frequencies of both the RR genotype and the R allele increased in mosquito samples from Mibellon district (n = 40) "
              "between 2014 (10 and 28%), 2018 (25 and 62%), and 2021 (90 and 94%) ... and in Elende district (n = 50) between 2019 "
              "(8 and 28.5%), 2021 (15 and 35%), and 2023 (27 and 53%)'",
        note="n printed once per district (assumed per time point). CYP9K1 G454A is a metabolic (P450) marker. Uganda "
             "(2010, 2016, 2021) and Tanzania (2014, 2018) values are printed without a locality and are not recorded.")
add('djokotagne2025', paper_trials='dual_w32', site='Mayuge_Uganda', collection_year='2021 (as printed; the Methods give Mayuge collections of September 2020)',
    species='An. funestus s.s.', marker='CYP9K1 G454A', freq=1.0, freq_printed='RR fixed (100%)', freq_how='printed', n_genotyped=None,
    sample_selection='random_adult', sample_type='F0 field females (Mayuge); collection method not stated here',
    outcome_group='not applicable', flags='sampling_unclear; N_not_printed', location='Results p. 8',
    quote="'Applying this AS-PCR assay to field An. funestus mosquitoes (Mayuge F0 2021) revealed that the 454A/A-CYP9K1 (RR) "
          "mutant-type genotype was fixed (100% frequency)'")
DJ_S = [  # exposure, kind, alive (RR, RS, SS), dead (RR, RS, SS), pct dead printed, totals source, S freq printed
    ('alpha-cypermethrin 0.05%, WHO tube, 1 h', 'bioassay', (5, 28, 7), (2, 12, 18), '34.4',
     'same test as data_v7 BA-dual_w32-alp-50-17: N not printed (4 replicates of 20-25); 34.4% mortality printed', '71.4% S allele in dead'),
    ('deltamethrin 0.05%, WHO tube, 1 h', 'bioassay', (6, 24, 7), (1, 19, 17), '70.21',
     'same test as data_v7 BA-dual_w32-del-50-35: N not printed (4 replicates of 20-25); 70.21% mortality printed', '72% S allele in dead'),
    ('permethrin 0.75%, WHO tube, 1 h', 'bioassay', (5, 20, 7), (1, 14, 17), '59.55',
     'same test as data_v7 BA-dual_w32-per-50-30: N not printed (4 replicates of 20-25); 59.55% mortality printed', '75% S allele in dead'),
    ('WHO cone: Royal Sentry', 'cone', (8, 21, 7), (1, 14, 20), '13.56', 'N not printed; % mortality printed (list order, see note)', '77% S allele in dead'),
    ('WHO cone: Olyset', 'cone', (5, 17, 8), (1, 8, 23), '18.33', 'N not printed; % mortality printed (list order, see note)', '84% S allele in dead'),
    ('hut: Royal Sentry (Djokotagne 2025 hut trial, Elende 2022)', 'hut', (7, 23, 20), (2, 23, 24), '', 'hut collected and dead not printed', '73% S allele in dead'),
    ('hut: PermaNet 3.0 (Djokotagne 2025 hut trial, Elende 2022)', 'hut', (5, 55, 13), (5, 25, 20), '', 'hut collected and dead not printed', '65% S allele in dead')]
for ex, kind, al, de, pct, tsrc, sprt in DJ_S:
    for outc, (rr, rs, ss) in (('alive', al), ('dead', de)):
        f_, n_ = fc(rr, rs, ss)
        hut = kind == 'hut'
        add('djokotagne2025', paper_trials='dual_w32', site='Elende_Cameroon', collection_year='2022',
            species='An. funestus s.s.', marker='CYP9K1 G454A', freq=f_, freq_printed=sprt if outc == 'dead' else '',
            freq_how='from_genotype_counts', n_genotyped=n_, genotypes=gstr(rr, rs, ss),
            sample_selection=('hut_%s' if hut else 'bioassay_%s') % outc,
            sample_type='F0 free-flying adults collected in the hut (veranda, net, room)' if hut else 'F1 progeny of field-collected Elende females',
            exposure=ex, arm_id='', outcome_group=outc, exposure_pct_dead_printed=pct, exposure_totals_source=tsrc,
            flags='', location='Results p. 9 (Figs. 3i-k, 4, Supplementary Fig. 5)',
            quote={'alpha': "'Higher frequencies of RR (5/40) and RS (28/40) genotypes were recorded in field mosquito samples that survived 1-h alphacypermethrin exposure ... The alphacypermethrin-dead mosquitoes were predominantly SS (18/32) and RS (12/32), with only 2 mosquitoes being RR ... (71.4%) of the susceptible (S) allele'",
                   'delta': "'survived 1-h deltamethrin exposure harbored higher proportions of RR (6/37) and RS (24/37) genotypes, while deltamethrin-dead mosquitoes were predominantly SS (17/37) and RS (19/37) with a single RR sample'",
                   'perme': "'survived permethrin, with higher proportions of RR (5/32) and RS (20/32) genotypes compared to dead mosquitoes, from which 17/32 and 14/32 harbored the SS and RS genotypes'",
                   'WHO c': ("'tested with a Royal sentry net revealed high proportions of RR (8/36) and RS (21/36) genotypes in the mosquitoes which survived exposure, while only 7/36 harbored the SS genotype. The dead mosquitoes after were predominantly SS (20/35) and RS (14/35) with a single RR genotype'"
                             if 'Sentry' in ex else "'with the Olyset, where RR (5/30) and RS (17/30) genotypes were more prevalent in surviving mosquitoes ... Dead samples were primarily SS (23/32) and RS (8/32) with only one RR'"),
                   'hut: ': ("'most of the RR (7/50) genotype was found in mosquitoes alive in huts treated with Royal sentry ... 23/50 and 20/50 were RS and SS genotypes, respectively. Dead mosquitoes collected in huts treated with Royal sentry were predominantly SS (24/49) and RS (23/49), with 2/49 RR samples'"
                             if 'Sentry' in ex else "'A high proportion of RS (55/73) mosquitoes were alive after exposure to huts where volunteers slept in PBO-containing net (PermaNet 3.0), with the rest being RR (5/73) and SS [13/73 ...]. Dead mosquitoes from huts treated with this net were predominantly SS (20/50) and RS (25/50), with 5 RR'")}[ex[:5]],
            note=('Hut trial of Djokotagne 2025 (untreated, Royal Sentry, PermaNet 3.0; Fig. 4 caption: Elende 2022 F0). Not matched '
                  'to dual_w32 arms (Tchouakui 2023 trial Dec 2021 - Jan 2022): same site and nets, but whether it is the same trial is not stated.' if hut else
                  ('Cone mortality printed as a list: 8.3%, 10.53%, 13.56%, 18.33%, 10.23% for PermaNet 3.0 side, PermaNet 2.0, '
                   'Royal sentry, Olyset, DuraNet (read in that order).' if kind == 'cone' else
                   'Frequency computed from the printed genotype counts.' + (' The printed 71.4% S allele in the dead does not match the counts (75%).' if 'alpha' in ex and outc == 'dead' else ''))))

# ---------------------------------------------------------------- Oruni 2024 (Mayuge, F0 indoor resting, Fig. 6)
PER_O = ['October 2021', 'March 2022', 'November 2022', 'May 2023', 'November 2023']
PER_N = PER_O[1:]
FIG6 = {  # marker: {group: [(SS, RS, RR) per period]}
    'Ace-1 N485I': {'ov': [(100, 0, 0), (100, 0, 0), (100, 0, 0), (86.84, 13.16, 0), (100, 0, 0)],
                    'non': [(100, 0, 0), (100, 0, 0), (94.87, 5.13, 0), (93.75, 6.25, 0)]},
    'CYP9K1 G454A': {'ov': [(0, 0, 100), (0, 0, 100), (0, 4.88, 95.12), (0, 0, 100), (0, 0, 100)],
                     'non': [(0, 0, 100), (0, 20, 80), (0, 0, 100), (0, 0, 100)]},
    '4.3kb SV': {'ov': [(0, 0, 100), (0, 0, 100), (3.85, 0, 96.15), (15.38, 15.38, 69.23), (0, 0, 100)],
                 'non': [(6.67, 6.67, 86.67), (6.67, 8.33, 75), (4.76, 4.76, 90.48), (0, 0, 100)]},
    'CYP6P9b': {'ov': [(95, 5, 0), (100, 0, 0), (100, 0, 0), (97.67, 2.33, 0), (100, 0, 0)],
                'non': [(100, 0, 0), (86.67, 6.67, 6.67), (97.62, 2.38, 0), (100, 0, 0)]},
    'CYP6P9a': {'ov': [(95, 5, 0), (100, 0, 0), (93.33, 6.67, 0), (88.89, 6.67, 4.44), (96, 4, 0)],
                'non': [(100, 0, 0), None, (84.62, 5.13, 10.26), (98.11, 1.89, 0)]},
    'GSTe2 L119F': {'ov': [(73.68, 24.56, 1.75), (82.86, 17.14, 0), (57.5, 40, 2.5), (75, 22.73, 2.27), (83.33, 14.81, 1.85)],
                    'non': [(85, 15, 0), (67.57, 24.32, 8.11), (81.08, 18.92, 0), (85.42, 12.5, 2.08)]},
    'Rdl A296S': {'ov': [(100, 0, 0), (100, 0, 0), (100, 0, 0), (78.57, 21.43, 0), (78.26, 17.39, 4.35)],
                  'non': [(100, 0, 0), (100, 0, 0), (87.5, 12.5, 0), (100, 0, 0)]},
}
LAB_O = {'Ace-1 N485I': 'N485I-Ace1', 'CYP9K1 G454A': 'G454A-Cyp9k1', '4.3kb SV': '4.3kb-SV', 'CYP6P9b': 'Cyp6P9b',
         'CYP6P9a': 'Cyp6P9a', 'GSTe2 L119F': 'L119F-Gste2', 'Rdl A296S': 'A296S-RDL'}
for mk, groups in FIG6.items():
    for grp, vals in groups.items():
        for per, v in zip(PER_O if grp == 'ov' else PER_N, vals):
            if v is None:
                continue
            ss, rs, rr = v
            glab = 'oviposited' if grp == 'ov' else 'non-oviposited'
            add('oruni2024', paper_trials='dual_w28', site='Mayuge_Uganda', collection_year=per, species='An. funestus s.l.',
                marker=mk, freq=fp(rr, rs), freq_how='from_genotype_percent (printed in figure cells)', n_genotyped=None,
                genotypes=gstr(rr, rs, ss, pct=True), sample_selection='random_adult',
                sample_type='F0 blood-fed females resting indoors (Prokopack, 50 randomly selected households), %s after forced egg-laying' % glab,
                outcome_group='%s females (split by egg-laying, not by insecticide)' % glab, flags='read_from_figure; N_not_printed',
                location='Fig. 6 (p. 8); Methods p. 3',
                quote="Fig. 6, An. funestus s.l %s, %s: %s (SS) %g%%, (RS) %g%%, (RR) %g%%" % (glab, per, LAB_O[mk], ss, rs, rr),
                note="Genotype percentages printed in the figure cells; frequency = RR% + RS%/2. 'we sampled 30-40 mosquitoes from "
                     "the 524 mosquitoes to assess the frequency of resistance makers' (number per group and time not printed).")
add('oruni2024', paper_trials='dual_w28', site='Mayuge_Uganda', collection_year='October 2021 - November 2023', species='An. funestus s.l.',
    marker='6.5kb SV', freq=0.0, freq_printed='not detected', freq_how='printed', n_genotyped=None, sample_selection='random_adult',
    sample_type='F0 blood-fed females resting indoors (Prokopack, 50 randomly selected households)', outcome_group='not applicable',
    flags='N_not_printed', location='Results p. 7',
    quote="'We did not detect the 6.5kb-SV marker in any of the samples using the current method.'")

with open(os.path.join(V7, 'markers.csv'), 'w', newline='') as f:
    w = csv.DictWriter(f, fieldnames=COLS)
    w.writeheader()
    w.writerows(ROWS)
print(len(ROWS), 'rows;', dict(COUNT))
print(collections.Counter(r['sample_selection'] for r in ROWS))
