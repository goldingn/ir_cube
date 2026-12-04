"""Bioassay audit (3 Dec 2026): is each bioassay's tested sample conditioned on another test/exposure?
Writes audit.csv and data_v7/ (copy of joint_v4/data_v6 with remove_conditioned rows dropped), then (4 Dec 2026, Nick)
imputes the number tested of every data_v7 bioassay whose source prints no N (impute_n.R: the IR cube's
infer_sample_size()), recorded in data_v7/changes.csv. data_v7/README.txt and data_v7/nearby_exclusions.csv are written
by hand and kept.
Run: python3 -I build_audit.py  (from this folder; needs Rscript and the repository's R/functions.R)."""
import csv, io, os, re, shutil, collections, subprocess
HERE = os.path.dirname(os.path.abspath(__file__))
DA = os.path.dirname(HERE)
V6 = os.path.join(DA, 'joint_v4', 'data_v6')
V7 = os.path.join(HERE, 'data_v7')
ALL = list(csv.DictReader(open(os.path.join(DA, 'bioassays_all', 'data_bioassays_all.csv'))))
DIG = list(csv.DictReader(open(os.path.join(DA, 'bioassays_all', 'digitised', 'digitised.csv'))))
TRIALS = {r['trial']: r for r in csv.DictReader(open(os.path.join(V6, 'trials.csv')))}

# paper_id -> (verdict, quote, location, reason)
P = {
 'mosha2008': ('remove_conditioned',
   "Susceptibility tests on the Dondotha strain and on '24-h survivors' of An. arabiensis, collected from the verandah traps of huts in which untreated nets and permethrin-treated nets had been tested",
   "Methods 'Study Design' (p. 368); Results 'WHO susceptibility tests' (p. 370: 96.0% (N=100), 100% (N=100)); full text (PDF supplied by Nick) read 4 Dec 2026, confirming the abstract",
   "Tested mosquitoes were the 24-h survivors of the trial 1 hut collections (huts with untreated and permethrin-treated nets), i.e. selected by surviving net exposure and the 24 h holding."),
 'malima2013': ('unverified',
   "Confirmation of the resistance status of the wild adult mosquitoes was established during the trial by testing with alpha-cypermethrin 0.05% papers in WHO test kits",
   "Methods, study site paragraph (p. 3)",
   "Wild adults tested during the trial; where they were caught (trial huts or elsewhere) is not stated. N = 351 An. gambiae is large relative to the hut catch."),
 'malima2008': ('unverified',
   "Samples of adult An. gambiae and An. funestus collected from the experimental hut site were tested for resistance status",
   "Methods 'Resistance tests'; Table 1 title 'wild Anopheles from Zeneti village'",
   "Wild adults from the hut site; not stated whether caught in the trial huts (treated arms) or elsewhere."),
 'nguessan2016': ('keep',
   "Cylinder tests with WHO test papers were used to assess the frequency of pyrethroid resistance of mosquitoes, reared from sites near the huts",
   "Methods 'Insecticide resistance tests'; Results: 'colonized from rice fields near the experimental huts'",
   "Reared from field (larval) sites; no conditioning stated."),
 'ngufor2014a': ('keep', "WHO susceptibility tests were performed on samples of adult An. gambiae that had emerged from larvae collected from the experimental hut site",
   "Methods 'Susceptibility tests'", "Reared from larvae."),
 'ngufor2017': ('keep', "mosquitoes that emerged from larvae collected from breeding sites at the experimental hut station were tested in WHO cylinder bioassays",
   "Methods (p. 3)", "Reared from larvae."),
 'ngufor2016stm': ('keep', "we tested mosquitoes collected as larvae from breeding sites close to the experimental huts in WHO resistance kits lined with 0.75% permethrin-treated papers",
   "Results (p. 3); Methods 'Susceptibility tests' (p. 10); full text (PDF supplied by Nick) read 4 Dec 2026", "Reared from larvae."),
 'ngufor2014b': ('keep', "samples of adult An. gambiae which emerged from larvae collected from the experimental hut site (Valley du Kou 5) were tested in WHO test kits",
   "Methods 'Susceptibility tests'", "Reared from larvae."),
 'pennetier2013': ('keep', "larvae of An. gambiae mosquito were collected twice per year ... from a wide range of breeding sites",
   "Cited source Djegbe 2011 (PMC3179749) Methods; Pennetier 2013 Methods cites it ('22% mortality ... in 2010 [30]')",
   "Cited source tested larva-reared adults."),
 'toe2018': ('keep', "Anopheles gambiae s.l. larvae were collected in Tengrela and VK5 and reared to adults in local insectaries",
   "Methods (p. 2)", "Reared from larvae."),
 'tungu2010': ('unverified', "WHO resistance tests with deltamethrin 0.05% test papers on adults collected from huts at the start of the trial",
   "Results 'Resistance status' (p. 6); full-text check 4 Dec 2026",
   "Adults collected from the trial huts at the start of the trial; whether from huts with treated or untreated nets is not stated (5 of the 6 arms were treated)."),
 'tungu2021': ('keep', "WHO susceptibility tests ... were conducted against F1 progeny of mosquitoes collected from huts containing untreated nets before and during the trial",
   "Results 'Resistance status'",
   "Parents caught in untreated-net huts (no insecticide exposure); not conditioned on a treated net."),
 'asale2014': ('keep', "Anopheline mosquito larvae were collected by dipping from a range of breeding sites ... Mosquito larvae were reared to adults",
   "Methods 'Insecticide bioassays'", "Reared from larvae."),
 'bayili2017': ('unverified', "", "Bayili 2017 prints no WHO tube result (cone/tunnel only); values from Nash 2021 compilation, original source not found",
   "Source of the tested mosquitoes unknown."),
 'unpub_pyr': ('unverified', "", "No paper; Nash 2021 compilation only", "Methods not obtainable."),
 'corbel2010': ('keep', "just prior to the trials, resistance of An. gambiae s.l. to pyrethroids was checked using WHO cylinder test [36]. Four batches of 25 unfed females, aged 2-5 days",
   "Methods 'Determination of the pyrethroid resistance status'",
   "Origin not stated in words, but known age 2-5 days implies insectary-reared adults; tested before the trial, so not hut survivors."),
 'ketoh2018': ('keep', "Anopheles gambiae s.l. mosquito larvae were collected in the surroundings of the village and reared to adults at the field site laboratory",
   "Methods 'WHO susceptibility Test'", "Reared from larvae."),
 'koudou2011': ('keep', "WHO susceptibility tests were performed on 3-5 day old unfed wild-caught pyrethroid-resistant females reared from larval collections",
   "Methods (p. 3)", "Reared from larvae."),
 'kweka2017': ('unverified', "For the wild-caught adult female An. gambiae mosquitoes exposed to deltamethrin-treated WHO kit, the mortality rate was found to be 28.8%",
   "Results 'Deltamethrin-/Permethrin-susceptibility test using wild and laboratory-reared mosquito populations'",
   "Wild-caught adults; where caught (trial huts or elsewhere) not stated."),
 'agbevo2025': ('keep', "reared from larvae collected near the experimental huts. For each insecticide treatment, approximately 100 female mosquitoes were tested",
   "Materials and methods (p. 3)", "Reared from larvae (F1 per Results)."),
 'bayili2019': ('keep', "mortality of adult An. gambiae s.l. that emerged from the field-collected An. gambiae s.l. larvae was tested according to the WHO",
   "Methods; Table 1 title '(emerged from field-collected larvae)'", "Reared from larvae."),
 'oumbouke2019a': ('keep', "Two to three-day old adult female mosquitoes, emerged from larvae collected at M'be field station and reared in the insectary",
   "Methods 'Susceptibility tests'", "Reared from larvae."),
 'oumbouke2019b': ('keep', "WHO susceptibility tests were performed using 2-3 day-old adult female mosquitoes, collected as larvae from the M'be field station",
   "Methods (p. 3)", "Reared from larvae."),
 'sovegnon2024': ('keep', "Anopheles gambiae s.l. larvae and pupae were collected from breeding sites near the experimental hut station at Za-Kpota in July and September 2021",
   "Methods 'Insecticide susceptibility'", "Reared from larvae/pupae."),
 'syme2023b': ('unverified', "WHO susceptibility bioassays [23] were performed during each trial using F1 progeny of Anopheles gambiae sensu lato (s.l.) collected from the experimental hut site",
   "Methods 'Susceptibility bioassays'",
   "Life stage collected not stated (F1 of adults or of larvae); no exposure stated. Same group's Syme 2025/Ngufor 2017 at Cove state larval collections."),
 'syme2025': ('keep', "first filial (F1) progeny of mosquitoes collected as larvae near the experimental hut site in Cove",
   "Methods (strains)", "Reared from larvae."),
 'kibondo2022': ('unverified', "resistance to alphacypermethrin was recorded (57% mortality at 1 x WHO discriminating concentration) at the time of testing",
   "Methods 'Study area'", "Tested mosquitoes not described."),
 'djokotagne2025': ('unverified', "WHO tube bioassays were conducted using mosquitoes which were collected from Elende in 2022 ... 4 replicates of 20-25 F1 female mosquitoes",
   "Genetics 2025 (PMC11708915) Methods 'Correlation using field mosquito strains'; parents 'collected and reared as previously described (Morgan et al. 2010)'",
   "F1 of field-collected females; where parents were caught (houses or the Elende trial huts, same year) not stated."),
 'hughes2020': ('keep', "two field populations, collected as larvae from Tengrela and Yendere ... To establish the resistance status of larval-reared field populations, WHO susceptibility tube bioassays",
   "Methods (p. 3)", "Reared from larvae."),
 'kweka2019': ('keep', "Wild mosquitoes used in this test were F1 adults An. funestus and An. gambiae collected from the untreated experimental huts during and just after this trial",
   "Methods 'WHO insecticide susceptibility tests'",
   "Parents caught in untreated-net huts (no insecticide exposure); not conditioned on a treated net."),
 'ngufor2022': ('keep', "adult mosquitoes that emerged from larvae collected from breeding sites close to experimental huts were tested in WHO cylinder bioassays",
   "Methods (p. 4)", "Reared from larvae."),
 'nounagnon2025': ('keep', "2- to 5-day-old, unfed adult F1 female mosquitoes reared from larvae collected around the experimental huts",
   "Methods; Table 1 title", "Reared from larvae."),
 'adeogun2012': ('keep', "Prior to the commencement of the experimental hut evaluation, Anopheles and Culex larvae were collected around the field site and reared to adulthood",
   "Methods 'Insecticide susceptibility test' (p. 34); Table 1 (p. 35); full text (PDF supplied by Nick) read 4 Dec 2026", "Reared from larvae, tested before the hut trial."),
 'alou2026': ('keep', "A subset of An. gambiae s.l. collected at the larval stage and reared until adults emerged were tested",
   "Supplementary File 1 'Insecticide susceptibility test'", "Reared from larvae."),
 'menze2018': ('keep', "Indoor resting blood-fed Anopheles mosquitoes were collected from houses at Mibellon in 2017 and forced to lay eggs to generate F1 adult mosquitoes",
   "Abstract, Methods", "F1 of females from houses (not trial huts); no conditioning."),
 'syme2021': ('unverified', "Adult F1 progeny of field-collected An. gambiae s.l. were exposed to filter papers treated with discriminating doses",
   "Methods 'Susceptibility bioassays'",
   "Life stage and place of collection not stated; no exposure stated."),
 'agbevo2024': ('keep', "Mosquitoes used for the bioassays were collected as larvae from breeding sites near the experimental huts and subsequently reared to adulthood",
   "Methods (p. 6)", "Reared from larvae."),
 'sanou2026': ('keep', "Bioassay mosquitoes were collected as larvae and reared to adults in the insectary prior to insecticide testing",
   "Figure 1 caption; Supplement methods 'larvae were collected from various breeding sites'", "Reared from larvae."),
 'oruni2024': ('keep', "the aim was to collect alive blood-fed indoor resting female mosquitoes ... From the emerged adult F1s, 3- to 5-day-old female mosquitoes were used for WHO tube assays",
   "Sci Rep 2024 (PMC11685729) Methods", "F1 of indoor-resting females from village houses; no conditioning."),
}

def src_rows(source):
    out = []
    for m in re.finditer(r'(bioassays_all|digitised) row (\d+)', source):
        out.append((ALL if m.group(1) == 'bioassays_all' else DIG)[int(m.group(2)) - 1])
    return out

b6 = list(csv.DictReader(open(os.path.join(V6, 'bioassays.csv'))))
assert len(b6) == 92
assert set(r['paper_id'] for r in b6) <= set(P), set(r['paper_id'] for r in b6) - set(P)
audit = []
for r in b6:
    sr = src_rows(r['source'])
    sp = ' + '.join(dict.fromkeys(x['species'] for x in sr)) or 'unknown'
    if 'v5_species_pooled' in r['flags']:
        sp = 'pooled: ' + sp
    v, q, loc, why = P[r['paper_id']]
    audit.append(dict(test_id=r['test_id'], trial=r['trial'], site=TRIALS[r['trial']]['site'],
        insecticide=r['insecticide'], N=r['N'], D=r['D'], paper_id=r['paper_id'],
        species_bioassays=sp, mosquito_source_quote=q, quote_location=loc, verdict=v, reason=why))
with open(os.path.join(HERE, 'audit.csv'), 'w', newline='') as f:
    w = csv.DictWriter(f, fieldnames=list(audit[0])); w.writeheader(); w.writerows(audit)

# data_v7: identical copy, bioassays.csv minus remove_conditioned rows (README.txt, nearby_exclusions.csv kept)
os.makedirs(V7, exist_ok=True)
for fn in os.listdir(V6):
    shutil.copyfile(os.path.join(V6, fn), os.path.join(V7, fn))
drop = {a['test_id'] for a in audit if a['verdict'] == 'remove_conditioned'}
with open(os.path.join(V6, 'bioassays.csv'), newline='') as f:
    lines = f.read().splitlines(keepends=True)
hdr = next(csv.reader([lines[0]])); ti = hdr.index('test_id')
kept = [lines[0]] + [l for l in lines[1:] if next(csv.reader([l]))[ti] not in drop]
open(os.path.join(V7, 'bioassays.csv'), 'w', newline='').write(''.join(kept))
assert len(kept) - 1 == 92 - len(drop)
pops = {t: r['population'] for t, r in TRIALS.items()}
with_v6 = {r['trial'] for r in b6}
with_v7 = {r['trial'] for r in csv.DictReader(open(os.path.join(V7, 'bioassays.csv')))}
print('dropped', sorted(drop))
print('populations losing all own bioassays:', sorted(with_v6 - with_v7))
print(collections.Counter(a['verdict'] for a in audit))

# N imputation (4 Dec 2026, Nick): a test whose source prints the % but not the number tested (extraction or digitised
# flag N_not_printed, a stated range included; for a digitised test the % read from the figure) gets N = infer_sample_size(%) (R/functions.R, as the IR cube data preparation)
# and D = round(N x % / 100), flag N_imputed; its obsolete N tags (derived_D, N_default_50, v5_N_range_lower_bound: the
# N = 50 default and data_v5 rule 4, both removed) give way to N_not_printed. Each change is a row of changes.csv
# (arm_id = the test_id, field 'N/D'). Only the lines of the changed rows are rewritten.
FUN = os.path.join(DA, '..', '..', 'R', 'functions.R')
IMP = os.path.join(HERE, 'n_imputed.csv')
subprocess.run(['Rscript', os.path.join(HERE, 'impute_n.R'), FUN, os.path.join(V7, 'bioassays.csv'),
                os.path.join(DA, 'bioassays_all', 'data_bioassays_all.csv'),
                os.path.join(DA, 'bioassays_all', 'digitised', 'digitised.csv'), IMP], check=True)
imp = {r['test_id']: r for r in csv.DictReader(open(IMP))}
with open(os.path.join(V7, 'bioassays.csv'), newline='') as f:
    lines = f.read().splitlines(keepends=True)
hdr = next(csv.reader([lines[0]]))
OBSOLETE = {'derived_D', 'N_default_50', 'v5_N_range_lower_bound', 'not_in_source', 'v5_current_value_kept'}
out, chg = [lines[0]], []
for l in lines[1:]:
    r = dict(zip(hdr, next(csv.reader([l]))))
    m = imp.get(r['test_id'])
    if m is None:
        out.append(l); continue
    assert (r['N'], r['D']) == (m['N_old'], m['D_old']), r['test_id']
    kept = 'v5_current_value_kept' in r['flags']  # Nash trial 24: data_v5 rule 2 kept Nash's 50/50, the result found 4 Dec
    if kept:
        r['source'] = f"{m['from']}: {r['paper_id']}"
    tags = [t for t in r['flags'].split(';') if t and t not in OBSOLETE]
    r['flags'] = ';'.join((['N_not_printed'] if 'N_not_printed' not in tags else []) + tags + ['N_imputed'])
    r['N'], r['D'] = m['N_new'], m['D_new']
    buf = io.StringIO(); csv.writer(buf, lineterminator='\n').writerow([r[k] for k in hdr])
    out.append(buf.getvalue())
    chg.append(dict(arm_id=r['test_id'], field='N/D', old=f"{m['N_old']}/{m['D_old']}", new=f"{m['N_new']}/{m['D_new']}",
                    source=f"Nick 4 Dec: N not printed ({m['pct_printed']}% {'read from the figure' if m['from'].startswith('digitised') else 'printed'}, {m['from']}); N = infer_sample_size("
                           f"{m['pct_printed']}) (R/functions.R, as the IR cube data preparation), D = round(N x % / 100); "
                           + ("data_v6 had Nash's imputed 50/50, kept by data_v5 rule 2 while no result had been located; full-text check 4 Dec 2026"
                              if kept else "data_v6 had the N = 50 default or data_v5 rule 4 (both removed)")))
assert len(chg) == len(imp), (len(chg), len(imp))
open(os.path.join(V7, 'bioassays.csv'), 'w', newline='').write(''.join(out))
with open(os.path.join(V7, 'changes.csv'), 'a', newline='') as f:
    w = csv.DictWriter(f, fieldnames=['arm_id', 'field', 'old', 'new', 'source'], lineterminator='\n'); w.writerows(chg)
os.remove(IMP)
print('N imputed:', len(chg))
for c in chg:
    print('  ', c['arm_id'], c['old'], '->', c['new'])

# Nick's decisions on the full-text check (4 Dec 2026, afternoon): fulltext_decisions/ holds every change with its quote
# and location (set.csv: values of trials and arms; new_trials.csv, new_arms.csv: rows added; new_bioassays.csv: tests
# added or pooled from the extraction rows, bioassays_all/data_bioassays_all.csv rows 91-96). New rows are appended at
# the end of each file so existing rows keep their order. Each change is a row of changes.csv (arm_id = the arm, trial or
# test id; field 'row' for an added row, 'N/D (pooled)' for a pooled test).
FD = os.path.join(HERE, 'fulltext_decisions')
def rd_csv(p):
    with open(p, newline='') as f:
        return list(csv.reader(f))
def wr_csv(p, rows):
    buf = io.StringIO(); csv.writer(buf, lineterminator='\n').writerows(rows)
    open(p, 'w', newline='').write(buf.getvalue())
def src(r):
    return f"{r['decision']}: '{r['quote']}' ({r['location']})"
chg = []
tab = {t: rd_csv(os.path.join(V7, t + '.csv')) for t in ('trials', 'arms', 'bioassays')}
for r in csv.DictReader(open(os.path.join(FD, 'set.csv'))):
    rows = tab[r['table']]; hdr = rows[0]; kcol = hdr.index({'trials': 'trial', 'arms': 'arm_id', 'bioassays': 'test_id'}[r['table']]); fcol = hdr.index(r['field'])
    hit = [x for x in rows[1:] if x[kcol] == r['key']]
    assert len(hit) == 1 and hit[0][fcol] == r['old'], (r['key'], r['field'], hit)
    hit[0][fcol] = r['new']
    chg.append(dict(arm_id=r['key'], field=r['field'], old=r['old'], new=r['new'], source=src(r)))
for t, fn in (('trials', 'new_trials.csv'), ('arms', 'new_arms.csv')):
    rows = tab[t]; hdr = rows[0]
    for r in csv.DictReader(open(os.path.join(FD, fn))):
        key = r['trial' if t == 'trials' else 'arm_id']
        assert key not in {x[0] for x in rows[1:]}, key
        rows.append([r[c] for c in hdr])
        desc = (f"{r['site']} {r['year']}" if t == 'trials' else f"{r['type']} {r['product']} n {r['n']}, d24 {r['d24']}, d72 {r['d72']}")
        chg.append(dict(arm_id=key, field='row', old='', new='added: ' + desc, source=src(r)))
# bioassays: rho per insecticide as the existing rows; N, D = the sum of the extraction rows
rows = tab['bioassays']; hdr = rows[0]; H = {c: i for i, c in enumerate(hdr)}
rho = {x[H['insecticide']]: x[H['rho']] for x in rows[1:]}
for r in csv.DictReader(open(os.path.join(FD, 'new_bioassays.csv'))):
    ks = [int(k) for k in r['extraction_rows'].split('+')]
    ex = [ALL[k - 1] for k in ks]
    assert all(e['trial'] == r['trial'] and e['insecticide'] == r['insecticide'] for e in ex), r['test_id']
    N = sum(int(e['N']) for e in ex); Dd = sum(int(e['D']) for e in ex)
    flags = ';'.join(dict.fromkeys(t for e in ex for t in e['flags'].split(';') if t and t not in ('new_pyrethroid', 'new_row'))
                     ) + (';species_pooled_4dec' if len(ks) > 1 else '')
    new = [r['trial'], r['insecticide'], str(N), str(Dd), ' + '.join(f'bioassays_all row {k}' for k in ks) + f": {ex[0]['paper_id']}",
           rho[r['insecticide']], r['test_id'], ex[0]['paper_id'], flags]
    if r['replaces']:
        hit = [x for x in rows[1:] if x[H['test_id']] == r['replaces']]
        assert len(hit) == 1, r['replaces']
        old = f"{hit[0][H['N']]}/{hit[0][H['D']]}"
        hit[0][:] = new
        chg.append(dict(arm_id=r['test_id'], field='N/D (pooled)', old=old, new=f'{N}/{Dd}', source=src(r)))
    else:
        rows.append(new)
        chg.append(dict(arm_id=r['test_id'], field='row', old='', new=f"added: {r['insecticide']} {N}/{Dd}", source=src(r)))
for t, rows in tab.items():
    wr_csv(os.path.join(V7, t + '.csv'), rows)
with open(os.path.join(V7, 'changes.csv'), 'a', newline='') as f:
    w = csv.DictWriter(f, fieldnames=['arm_id', 'field', 'old', 'new', 'source'], lineterminator='\n'); w.writerows(chg)
print('full-text decisions:', len(chg), 'changes')
# audit rows for the tests added on 4 Dec (same per-paper verdicts)
have = {a['test_id'] for a in audit}
sites7 = {t['trial']: t['site'] for t in csv.DictReader(open(os.path.join(V7, 'trials.csv')))}
for r in csv.DictReader(open(os.path.join(V7, 'bioassays.csv'))):
    if r['test_id'] in have: continue
    sr = src_rows(r['source'])
    v, q, loc, why = P[r['paper_id']]
    audit.append(dict(test_id=r['test_id'], trial=r['trial'], site=sites7[r['trial']], insecticide=r['insecticide'], N=r['N'], D=r['D'], paper_id=r['paper_id'],
                      species_bioassays=' + '.join(dict.fromkeys(x['species'] for x in sr)), mosquito_source_quote=q,
                      quote_location=loc, verdict=v, reason=why))
with open(os.path.join(HERE, 'audit.csv'), 'w', newline='') as f:
    w = csv.DictWriter(f, fieldnames=list(audit[0])); w.writeheader(); w.writerows(audit)
print('audit rows:', len(audit))
