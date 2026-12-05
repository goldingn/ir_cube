"""Build hut_genotypes.csv from values transcribed from the papers.

One row per study x arm x hut collection group x marker.
Counts are as printed; where a paper prints live/total per genotype, the dead
count is total - live (stated in notes). Percentages are copied as printed.
"""
import csv, os

OUT = os.path.join(os.path.dirname(__file__), '..', 'hut_genotypes.csv')

COLS = ['study_id', 'citation', 'doi', 'pmcid', 'country', 'site', 'latitude', 'longitude',
        'trial_years', 'species', 'mosquito_source', 'arm', 'arm_type', 'all_genotyped_arms',
        'collection_group', 'marker', 'n_group', 'n_unit', 'SS', 'RS', 'RR',
        'pct_SS', 'pct_RS', 'pct_RR', 'R_allele_freq', 'printed_values', 'value_source',
        'exact_or_figure', 'data_v5_trial', 'bioassays_same_study', 'bioassay_genotyped',
        'sequencing_data', 'notes']

rows = []


def add(study, **kw):
    r = {c: '' for c in COLS}
    r.update(study)
    r.update(kw)
    for k in kw:
        assert k in COLS, k
    rows.append(r)


# ---------------------------------------------------------------------------
# Kolaczinski et al. 2000, Bull Entomol Res 90:125-132
S = dict(study_id='kolaczinski2000',
         citation='Kolaczinski JH, Fanello C, Herve JP, Conway DJ, Carnevale P, Curtis CF. 2000. Bull Entomol Res 90:125-132',
         doi='10.1017/S0007485300000237', pmcid='', country="Cote d'Ivoire",
         site='Yaokoffikro (Institut Pierre Richet huts), near Bouake', trial_years='',
         species='An. gambiae s.s.', mosquito_source='wild free-flying',
         all_genotyped_arms='alpha-cypermethrin 20 mg/m2 (dipped, holed); etofenprox 200 mg/m2 (dipped, holed); carbosulfan 200 mg/m2 (dipped, holed); untreated controls I and II',
         marker='kdr L1014F (PCR-SSOP)', n_unit='mosquitoes',
         value_source='Table 3 (genotype counts); Table 4 (kdr allele frequency)', exact_or_figure='exact (table)',
         data_v5_trial='no',
         bioassays_same_study='none on the wild population; net pieces bioassayed with susceptible Kisumu only',
         bioassay_genotyped='no',
         sequencing_data='none')
K = [('etofenprox 200 mg/m2 (conventionally treated, holed)', 'pyrethroid-only net', 'alive', 92, 13, 4, '0.90', 109),
     ('etofenprox 200 mg/m2 (conventionally treated, holed)', 'pyrethroid-only net', 'dead', 17, 7, 3, '0.76', 27),
     ('alpha-cypermethrin 20 mg/m2 (conventionally treated, holed)', 'pyrethroid-only net', 'alive', 245, 28, 10, '0.92', 283),
     ('alpha-cypermethrin 20 mg/m2 (conventionally treated, holed)', 'pyrethroid-only net', 'dead', 49, 11, 7, '0.81', 67),
     ('carbosulfan 200 mg/m2 (holed)', 'non-pyrethroid net (carbamate)', 'alive', 6, None, 1, '0.86', 7),
     ('carbosulfan 200 mg/m2 (holed)', 'non-pyrethroid net (carbamate)', 'dead', 19, 4, 2, '0.84', 25),
     ('untreated controls I and II (pooled)', 'untreated net', 'alive', 105, 17, 10, '0.86', 132),
     ('untreated controls I and II (pooled)', 'untreated net', 'dead', 52, 17, 2, '0.85', 71)]
for arm, typ, grp, rr, rs, ss, f, n in K:
    add(S, arm=arm, arm_type=typ, collection_group=grp + ' (all hut collections, nets freshly treated)',
        n_group=n, RR=rr, RS='' if rs is None else rs, SS=ss, R_allele_freq=f,
        printed_values=f'kdr/kdr {rr}, kdr/kds {"-" if rs is None else rs}, kds/kds {ss}; kdr freq {f} (n {n})',
        notes=('Carbosulfan live kdr/kds printed as "-" (taken as 0 in n). ' if rs is None else '') +
              'Pirimiphos-methyl arm not genotyped. Trial year not printed (results first reported by Fanello et al. 1999). kdr freq live vs dead: P=0.008 etofenprox, P=0.0009 alpha-cypermethrin.')

# ---------------------------------------------------------------------------
# Corbel et al. 2004 Malar J 3:22
S = dict(study_id='corbel2004',
         citation='Corbel V, Chandre F, Brengues C, Akogbeto M, Lardeux F, Hougard JM, Guillet P. 2004. Malar J 3:22',
         doi='10.1186/1475-2875-3-22', pmcid='PMC471558', country='Benin',
         site='CREC experimental huts, Cotonou', trial_years='June-July (year not printed)',
         species='An. gambiae s.s. (M form)', mosquito_source='wild free-flying',
         all_genotyped_arms='untreated net; permethrin-treated holed nets at 50, 100, 250, 500, 1000 mg/m2',
         marker='kdr L1014F', n_unit='mosquitoes',
         exact_or_figure='exact (table; genotype % and N only, counts not printed)',
         data_v5_trial='no',
         bioassays_same_study='lab tunnel tests (permethrin netting 100/250/500 mg/m2) with known-genotype lab strains: Kisumu (SS), VKPR (RR), F1 hybrids (RS); mortality in Fig. 2 only; no WHO tube test on the wild population',
         bioassay_genotyped='tunnel-test mosquitoes are lab strains of known kdr genotype (SS/RS/RR); wild bioassay survivors not genotyped',
         sequencing_data='none')
doses = ['untreated control', 'permethrin 50 mg/m2', 'permethrin 100 mg/m2', 'permethrin 250 mg/m2',
         'permethrin 500 mg/m2', 'permethrin 1000 mg/m2']
T5 = {'dead': [('67.3', 78, 47.4, 39.8, 12.8), ('73.7', 19, 52.6, 42.1, 5.3), ('71.1', 19, 52.6, 36.8, 10.5),
               ('73.1', 13, 46.2, 53.8, 0.0), ('72.5', 20, 45.0, 55.0, 0.0), ('72.2', 18, 44.4, 55.6, 0.0)],
      'alive': [('69.0', 203, 45.3, 47.3, 7.4), ('74.6', 57, 56.1, 36.8, 7.1), ('74.1', 54, 51.9, 44.4, 3.7),
                ('61.9', 42, 40.5, 42.9, 16.6), ('83.9', 28, 71.4, 25.0, 3.6), ('77.8', 18, 61.1, 33.3, 5.6)]}
T4 = {'blood-fed': [('68.3', 178, 45.0, 46.6, 8.4), ('80.5', 41, 63.4, 34.2, 2.4), ('73.1', 26, 50.0, 46.2, 3.8),
                    ('67.3', 26, 46.2, 42.3, 11.5), ('84.2', 19, 73.7, 21.0, 5.3), ('78.6', 7, 57.1, 42.9, 0.0)],
      'unfed': [('68.9', 103, 47.6, 42.7, 9.7), ('67.1', 35, 45.7, 42.9, 11.4), ('73.9', 46, 54.3, 39.1, 6.6),
                ('62.1', 29, 37.9, 48.3, 13.8), ('73.3', 30, 50.0, 46.7, 3.3), ('74.1', 29, 51.7, 44.8, 3.5)]}
T3 = {'veranda trap (exiting)': [('68.8', 24, 41.6, 54.2, 4.2), ('70.7', 29, 48.3, 44.8, 6.9), ('75.0', 22, 54.5, 40.9, 4.6),
                                 ('69.0', 29, 48.3, 41.4, 10.3), ('73.2', 28, 50.0, 46.4, 3.6), ('76.0', 33, 54.5, 42.5, 3.0)]}
T2 = {'all entering hut (total genotyped)': [('68.5', 281, 45.9, 45.2, 8.9), ('74.3', 76, 55.2, 38.1, 6.6), ('73.3', 73, 52.0, 42.5, 5.5),
                                             ('63.4', 56, 41.1, 44.7, 14.3), ('78.7', 47, 61.7, 34.0, 4.3), ('75.0', 36, 52.7, 44.4, 2.9)]}
for tab, src in [(T5, 'Table 5'), (T4, 'Table 4'), (T3, 'Table 3'), (T2, 'Table 2')]:
    for grp, vals in tab.items():
        for d, (f, n, rr, rs, ss) in zip(doses, vals):
            add(S, arm=d + ('' if d.startswith('untreated') else ' (conventionally treated, holed)'),
                arm_type='untreated net' if d.startswith('untreated') else 'pyrethroid-only net',
                collection_group=grp, n_group=n, pct_RR=rr, pct_RS=rs, pct_SS=ss,
                R_allele_freq=str(round(float(f) / 100, 3)),
                printed_values=f'kdr freq {f}% (N {n}); RR {rr}%, RS {rs}%, SS {ss}%',
                value_source=src,
                notes='Only 60% of control-hut females genotyped; all females from treated huts genotyped. Table 3 prints control-hut 250 mg/m2 total as "63,4". Holed nets (180 holes of 4 cm2).')

# ---------------------------------------------------------------------------
# Asidi et al. 2005 Malar J 4:25
S = dict(study_id='asidi2005',
         citation="Asidi AN, N'Guessan R, Koffi AA, Curtis CF, Hougard JM, Chandre F, Corbel V, Darriet F, Zaim M, Rowland MW. 2005. Malar J 4:25",
         doi='10.1186/1475-2875-4-25', pmcid='PMC1156935', country="Cote d'Ivoire",
         site='Yaokoffikro (Institut Pierre Richet huts), Bouake', trial_years='2002 (33 nights from 15 Aug 2002)',
         species='An. gambiae s.s.', mosquito_source='wild free-flying',
         all_genotyped_arms='untreated control; chlorpyrifos-methyl nets; lambdacyhalothrin 18 mg/m2 nets; chlorpyrifos-methyl + lambdacyhalothrin mixture and two-in-one nets (pooled)',
         marker='ace-1 G119S (PCR-RFLP)', n_unit='mosquitoes',
         value_source='Table 2', exact_or_figure='exact (table)', data_v5_trial='no',
         bioassays_same_study='none on the wild population',
         bioassay_genotyped='no', sequencing_data='none')
A = [('untreated control net', 'untreated net', 'alive', 9, 27, 0), ('untreated control net', 'untreated net', 'dead', 0, 15, 0),
     ('chlorpyrifos-methyl nets (all CM doses pooled)', 'non-pyrethroid net (organophosphate)', 'alive', 11, 23, 1),
     ('chlorpyrifos-methyl nets (all CM doses pooled)', 'non-pyrethroid net (organophosphate)', 'dead', 13, 65, 1),
     ('lambdacyhalothrin 18 mg/m2 nets', 'pyrethroid-only net', 'alive', 2, 16, 0),
     ('lambdacyhalothrin 18 mg/m2 nets', 'pyrethroid-only net', 'dead', 12, 31, 0),
     ('CM + lambdacyhalothrin mixture and two-in-one nets (pooled)', 'combination net (OP + pyrethroid)', 'alive', 1, 21, 0),
     ('CM + lambdacyhalothrin mixture and two-in-one nets (pooled)', 'combination net (OP + pyrethroid)', 'dead', 5, 45, 0)]
for arm, typ, grp, ss, rs, rr in A:
    add(S, arm=arm, arm_type=typ, collection_group=grp, n_group=ss + rs + rr, SS=ss, RS=rs, RR=rr,
        printed_values=f'Ace1R/Ace1R {rr}, Ace1R/Ace1S {rs}, Ace1S/Ace1S {ss}',
        notes='kdr frequency in control huts >90%, so treatment-hut collections were not typed for kdr (no kdr data by outcome). Ace.1R/Ace.1S may include duplicated ace-1 (authors discuss).')

# ---------------------------------------------------------------------------
# Pennetier et al. 2008 Emerg Infect Dis 14:1707
S = dict(study_id='pennetier2008',
         citation='Pennetier C, Costantini C, Corbel V, Licciardi S, Dabire RK, Lapied B, Chandre F, Hougard JM. 2008. Emerg Infect Dis 14:1707-1714',
         doi='10.3201/eid1411.071575', pmcid='PMC2630727', country='Burkina Faso', site='VK7, Vallee du Kou',
         trial_years='2006 (Sep-Oct rainy-season trial genotyped)', species='An. gambiae S form (An. gambiae s.s.) only',
         mosquito_source='wild free-flying',
         all_genotyped_arms='pirimiphos-methyl 150 mg/m2 + DEET 10 g/m2; pirimiphos-methyl + KBR 3023; deltamethrin 25 mg/m2 (Kothrin, dipped)',
         n_unit='mosquitoes', value_source='Table 3', exact_or_figure='exact (table; allele frequency and n only)',
         data_v5_trial='no', bioassays_same_study='none reported', bioassay_genotyped='no', sequencing_data='none')
P = [('deltamethrin 25 mg/m2 (Kothrin, dipped, holed)', 'pyrethroid-only net', '1.00', 33, '0.95', 19, '0.44', 34, '0.39', 19),
     ('pirimiphos-methyl + DEET (holed)', 'non-pyrethroid net (OP + repellent)', '0.93', 22, '0.98', 27, '0.50', 23, '0.45', 28),
     ('pirimiphos-methyl + KBR 3023 (holed)', 'non-pyrethroid net (OP + repellent)', '0.89', 23, '0.96', 28, '0.43', 23, '0.46', 26)]
for arm, typ, ks, kn, kd, kdn, as_, an, ad, adn in P:
    for grp, f, n, mk in [('alive (surviving)', ks, kn, 'kdr L1014F'), ('dead', kd, kdn, 'kdr L1014F'),
                          ('alive (surviving)', as_, an, 'ace-1 G119S'), ('dead', ad, adn, 'ace-1 G119S')]:
        add(S, arm=arm, arm_type=typ, collection_group=grp, marker=mk, n_group=n, R_allele_freq=f,
            printed_values=f'{f}/{n}',
            notes='S molecular form only (88% of rainy-season catch). Genotype counts not printed. Methods sentence says control hut; Table 3 is by treatment.')

# ---------------------------------------------------------------------------
# Chandre et al. 2010 Parasit Vectors 3:65
S = dict(study_id='chandre2010',
         citation="Chandre F, Dabire RK, Hougard JM, Djogbenou LS, Irish SR, Rowland M, N'Guessan R. 2010. Parasit Vectors 3:65",
         doi='10.1186/1756-3305-3-65', pmcid='PMC2920241', country='Burkina Faso', site='Vallee du Kou (6 huts)',
         trial_years='2005 (mid Sep - late Dec)', species='An. gambiae s.s. M form (An. coluzzii) and S form (An. gambiae)',
         mosquito_source='wild free-flying',
         all_genotyped_arms='untreated control; Olyset (permethrin 2%, holed); permethrin ITPS wall lining; ITPS + untreated net; ITPS + Olyset',
         marker='kdr L1014F', n_unit='mosquitoes', value_source='Table 2 (number dead / total collected)',
         exact_or_figure='exact (table)', data_v5_trial='no',
         bioassays_same_study='WHO cones with susceptible Kisumu on Olyset and ITPS only (100% mortality); no test on the wild population',
         bioassay_genotyped='no', sequencing_data='none')
# (form, arm, type, [(genotype, dead, total) for kdr/kdr, kdr/+, +/+])
C = [('M', 'untreated control', 'untreated', [None, (0, 1), (1, 12)]),
     ('M', 'Olyset (holed)', 'pyrethroid-only net', [None, (0, 4), (18, 19)]),
     ('M', 'ITPS (permethrin plastic sheeting wall lining)', 'wall lining (pyrethroid)', [None, (2, 2), (26, 37)]),
     ('M', 'ITPS + untreated net', 'wall lining (pyrethroid) + untreated net', [(0, 1), (3, 4), (22, 24)]),
     ('M', 'ITPS + Olyset', 'wall lining (pyrethroid) + pyrethroid-only net', [(2, 2), (2, 2), (21, 23)]),
     ('S', 'untreated control', 'untreated', [(0, 12), (0, 1), None]),
     ('S', 'Olyset (holed)', 'pyrethroid-only net', [(11, 20), None, None]),
     ('S', 'ITPS (permethrin plastic sheeting wall lining)', 'wall lining (pyrethroid)', [(2, 12), None, (0, 1)]),
     ('S', 'ITPS + untreated net', 'wall lining (pyrethroid) + untreated net', [(3, 12), None, (3, 3)]),
     ('S', 'ITPS + Olyset', 'wall lining (pyrethroid) + pyrethroid-only net', [(6, 9), None, (0, 1)])]
for form, arm, typ, g in C:
    def p(x):
        return '-' if x is None else f'{x[0]}/{x[1]}'
    printed = f'{form} form: kdr/kdr {p(g[0])}, kdr/+ {p(g[1])}, +/+ {p(g[2])} (dead/total)'
    for grp in ['dead', 'alive']:
        vals = []
        for x in g:
            if x is None:
                vals.append(0)
            else:
                vals.append(x[0] if grp == 'dead' else x[1] - x[0])
        add(S, arm=arm, arm_type=typ, collection_group=f'{grp} ({form} form)',
            species=('An. coluzzii (M form)' if form == 'M' else 'An. gambiae s.s. (S form)'),
            n_group=sum(vals), RR=vals[0], RS=vals[1], SS=vals[2], printed_values=printed,
            notes='Alive count = total - dead. "-" printed for genotypes with none collected (entered as 0). Methods say samples from all huts except ITPS + torn untreated net, so the "ITPS + untreated net" row is presumably the intact-net arm (not stated in the table). 202 genotyped; overall kdr 0.37 (M 0.07, S 0.92).')

# ---------------------------------------------------------------------------
# Ngufor et al. 2011 Malar J 10:343
S = dict(study_id='ngufor2011',
         citation="Ngufor C, N'Guessan R, Boko P, Odjo A, Vigninou E, Asidi A, Akogbeto M, Rowland M. 2011. Malar J 10:343",
         doi='10.1186/1475-2875-10-343', pmcid='PMC3229591', country='Benin', site='Akron, Porto Novo',
         trial_years='2010 (June-September)', species='An. gambiae s.s.', mosquito_source='wild free-flying',
         all_genotyped_arms='chlorfenapyr 500 mg/m2 IRS; chlorfenapyr IRS + LLIN (80 holes); LLIN (deltamethrin 55 mg/m2, 80 holes); untreated net (80 holes)',
         marker='kdr L1014F', n_unit='alleles (2 per mosquito)', value_source='Table 3',
         exact_or_figure='exact (table; allele counts only)', data_v5_trial='no',
         bioassays_same_study='none in the paper (resistance cited from earlier work); larval-reared adults from Akron: kdr frequency 0.91 (n 100)',
         bioassay_genotyped='no', sequencing_data='none')
N11 = [('chlorfenapyr 500 mg/m2 IRS', 'IRS (chlorfenapyr)', (14, 18), (32, 38)),
       ('chlorfenapyr IRS + LLIN (deltamethrin 55 mg/m2, 80 holes)', 'IRS (chlorfenapyr) + pyrethroid-only net', (25, 25), (18, 20)),
       ('LLIN (deltamethrin 55 mg/m2 factory-coated, 80 holes)', 'pyrethroid-only net', (33, 40), (19, 22)),
       ('untreated net (80 holes)', 'untreated net', (41, 50), (16, 18))]
for arm, typ, al, de in N11:
    for grp, (r, n) in [('alive', al), ('dead', de)]:
        add(S, arm=arm, arm_type=typ, collection_group=grp, n_group=n, R_allele_freq=f'{r / n:.2f}',
            printed_values=f'kdr alleles/total alleles {r}/{n}',
            notes='n is alleles; mosquitoes = n/2. Genotype counts not printed. LLIN brand not named in text (WHOPES-approved deltamethrin 55 mg/m2 polyester).')

# ---------------------------------------------------------------------------
# Ngufor et al. 2014 Malar J 13:396 (Tiassale)
BA14a = 'WHO cylinder tests (wild Tiassale): deltamethrin 0.05% n 99, 24-h mortality 43% (33-56); pirimiphos-methyl 0.25% n 99, mortality 4% (1-10). Abstract says 57% and 96% "survived".'
S = dict(study_id='ngufor2014_tiassale',
         citation="Ngufor C, Chouaibou M, Tchicaya E, Loukou B, Kesse N, N'Guessan R, Johnson P, Koudou B, Rowland M. 2014. Malar J 13:396",
         doi='10.1186/1475-2875-13-396', pmcid='PMC4203900', country="Cote d'Ivoire", site='Tiassale',
         latitude='5.90 (5 deg 54 min N)', longitude='-4.83 (4 deg 50 min W)', trial_years='not printed in text (data_v5 lists 2012)',
         species='An. gambiae s.s.', mosquito_source='wild free-flying',
         all_genotyped_arms='trial 1: deltamethrin wall lining (WL); pirimiphos-methyl (p-methyl) WL and net wall hangings (NWH), walls only or walls+ceiling. Trial 2: untreated net; LLIN (PermaNet 2.0); p-methyl WL; p-methyl NWH; p-methyl WL + LLIN; p-methyl NWH + LLIN',
         n_unit='mosquitoes', value_source='Table 5 (% alive (live/total) per genotype); Table 4 (allele frequency (n) live vs dead)',
         exact_or_figure='exact (table)', bioassays_same_study=BA14a, bioassay_genotyped='no', sequencing_data='none')
# (trial, arm, type, kdr [(live,total) SS,RS,RR], kdr Table4 (live f,n, dead f,n), ace [..], ace Table4)
N14 = [
    ('trial 1', 'pyrethroid (deltamethrin) WL', 'wall lining (pyrethroid)', [(1, 3), (16, 22), (57, 88)], ('0.87', 75, '0.89', 38), None, None),
    ('trial 1', 'p-methyl WL (walls only)', 'wall lining (OP)', [(0, 3), (6, 11), (10, 34)], ('0.81', 16, '0.83', 32), [(3, 20), (22, 78), None], ('0.44', 25, '0.38', 73)),
    ('trial 1', 'p-methyl NWH (walls only)', 'wall hanging (OP)', [(3, 4), (0, 2), (13, 26)], ('0.81', 16, '0.88', 16), [(3, 12), (30, 51), (0, 4)], ('0.45', 33, '0.43', 34)),
    ('trial 1', 'p-methyl WL (walls and ceiling)', 'wall lining (OP)', [(0, 2), (3, 4), (13, 32)], ('0.91', 16, '0.89', 22), [(2, 13), (22, 43), None], ('0.46', 24, '0.33', 32)),
    ('trial 1', 'p-methyl NWH (walls and ceiling)', 'wall hanging (OP)', [(0, 1), (6, 11), (6, 20)], ('0.75', 12, '0.83', 20), [(0, 9), (24, 56), (1, 4)], ('0.52', 25, '0.44', 45)),
    ('trial 2', 'untreated net', 'untreated net', [(2, 2), (10, 13), (64, 77)], ('0.91', 76, '0.91', 16), [(7, 10), (66, 78), (4, 4)], ('0.48', 77, '0.40', 15)),
    ('trial 2', 'LLIN (PermaNet 2.0, 6 holes)', 'pyrethroid-only net', [(0, 2), (10, 23), (31, 78)], ('0.88', 41, '0.86', 62), None, None),
    ('trial 2', 'p-methyl WL', 'wall lining (OP)', [(0, 2), (6, 12), (18, 34)], ('0.88', 24, '0.79', 24), [(1, 6), (23, 33), (2, 5)], ('0.52', 24, '0.50', 24)),
    ('trial 2', 'p-methyl NWH', 'wall hanging (OP)', [(0, 1), (10, 15), (14, 28)], ('0.79', 24, '0.83', 20), [(3, 7), (19, 34), (2, 4)], ('0.48', 24, '0.45', 21)),
    ('trial 2', 'p-methyl WL + LLIN', 'wall lining (OP) + pyrethroid-only net', [(0, 2), (1, 5), (10, 44)], ('0.95', 11, '0.89', 41), [(2, 10), (7, 39), (2, 4)], ('0.50', 11, '0.43', 42)),
    ('trial 2', 'p-methyl NWH + LLIN', 'wall hanging (OP) + pyrethroid-only net', [(0, 2), (6, 9), (13, 26)], ('0.84', 19, '0.81', 18), [(1, 6), (15, 27), (3, 4)], ('0.55', 19, '0.39', 18)),
]


def lt(x):
    return '-' if x is None else f'{x[0]}/{x[1]}'


def emit_livetotal(S, arm, typ, marker, g, t4, extra_note, v5):
    printed = f'% alive (live/total): SS {lt(g[0])}, RS {lt(g[1])}, RR {lt(g[2])}'
    if t4:
        printed += f'; allele freq live {t4[0]} (n {t4[1]}), dead {t4[2]} (n {t4[3]})'
    for grp in ['alive', 'dead']:
        v = [0 if x is None else (x[0] if grp == 'alive' else x[1] - x[0]) for x in g]
        add(S, arm=arm, arm_type=typ, collection_group=grp, marker=marker, n_group=sum(v),
            SS=v[0], RS=v[1], RR=v[2],
            R_allele_freq=(t4[0] if grp == 'alive' else t4[2]) if t4 else '',
            printed_values=printed, data_v5_trial=v5,
            notes=('Dead = total - live. ' + extra_note).strip())


for trial, arm, typ, kg, k4, ag, a4 in N14:
    v5 = 'Nash trial 14 (PermaNet 2.0 arm P22, untreated arm U14)' if trial == 'trial 2' and arm.startswith(('LLIN', 'untreated')) else 'no (arm not in data_v5; same population as Nash trial 14)'
    note = f'{trial}. Table 4 n and Table 5 totals differ slightly for some arms (e.g. pyrethroid WL live 75 vs 74).'
    emit_livetotal(S, arm + f' [{trial}]', typ, 'kdr L1014F (TaqMan)', kg, k4, note, v5)
    if ag:
        emit_livetotal(S, arm + f' [{trial}]', typ, 'ace-1 G119S (TaqMan)', ag, a4, note, v5)

# ---------------------------------------------------------------------------
# Ngufor et al. 2014 PLoS One 9:e83897 (Vallee du Kou 5)
BA14b = 'WHO cylinder tests (wild VK5): deltamethrin 0.05% n 100, 24-h mortality 2% (0-7); pirimiphos-methyl 0.25% n 102, mortality 100% (96-100)'
S = dict(study_id='ngufor2014_vk5',
         citation="Ngufor C, Tchicaya E, Koudou B, N'Fale S, Dabire R, Johnson P, Ranson H, Rowland M. 2014. PLoS One 9:e83897",
         doi='10.1371/journal.pone.0083897', pmcid='PMC3883662', country='Burkina Faso', site='Vallee du Kou 5 (Centre Muraz huts), near Bobo-Dioulasso',
         latitude='11.40 (11 deg 24 min N)', longitude='-4.42 (4 deg 25 min W)', trial_years='2011 (August-November)',
         species='An. gambiae s.s. M form (An. coluzzii; 98% M form)', mosquito_source='wild free-flying',
         all_genotyped_arms='trial 1: untreated DL; pyrethroid DL (ZeroVector); p-methyl DL and NWH, walls only or walls+ceiling. Trial 2: untreated net; LLIN (PermaNet 2.0); p-methyl DL; p-methyl NWH; p-methyl DL + LLIN; p-methyl NWH + LLIN',
         n_unit='mosquitoes', value_source='Table 7 (% alive (live/total) per genotype); Table 6 (allele frequency (n) live vs dead)',
         exact_or_figure='exact (table)', bioassays_same_study=BA14b, bioassay_genotyped='no', sequencing_data='none')
N14b = [
    ('trial 1', 'untreated DL (control)', 'untreated', [None, (11, 11), (129, 129)], ('0.95', 140, '-', 0), [(96, 96), (1, 1), None], ('0.01', 97, '-', 0)),
    ('trial 1', 'pyrethroid DL (ZeroVector, deltamethrin)', 'wall lining (pyrethroid)', [None, (7, 15), (44, 85)], ('0.91', 51, '0.90', 51), None, None),
    ('trial 1', 'p-methyl DL (walls only)', 'wall lining (OP)', [None, (0, 4), (9, 63)], ('1.0', 9, '0.97', 58), [(19, 47), (2, 2), None], ('0.05', 21, '0.00', 28)),
    ('trial 1', 'p-methyl NWH (walls only)', 'wall hanging (OP)', [None, (0, 6), (18, 70)], ('1.0', 18, '0.95', 58), [(36, 96), None, None], ('0.00', 36, '0.00', 60)),
    ('trial 1', 'p-methyl DL (walls and ceiling)', 'wall lining (OP)', [None, (0, 7), (18, 82)], ('1.0', 18, '0.94', 61), [(24, 88), (4, 4), None], ('0.07', 28, '0.00', 64)),
    ('trial 1', 'p-methyl NWH (walls and ceiling)', 'wall hanging (OP)', [None, (0, 6), (3, 62)], ('1.0', 3, '0.96', 68), [(26, 92), (3, 3), None], ('0.05', 29, '0.00', 66)),
    ('trial 2', 'untreated net (control)', 'untreated net', [(2, 2), (13, 13), (48, 48)], ('0.87', 63, '-', 0), [(75, 75), (6, 6), None], ('0.04', 81, '-', 0)),
    ('trial 2', 'LLIN (PermaNet 2.0, 6 holes)', 'pyrethroid-only net', [(0, 1), (3, 9), (6, 26)], ('0.83', 9, '0.85', 27), None, None),
    ('trial 2', 'p-methyl DL', 'wall lining (OP)', [(0, 3), (0, 5), (0, 23)], ('-', 0, '0.82', 31), [(0, 33), (0, 1), None], ('-', 0, '0.02', 34)),
    ('trial 2', 'p-methyl NWH', 'wall hanging (OP)', [(0, 2), (0, 2), (0, 15)], ('-', 0, '0.84', 19), [(0, 30), (0, 1), None], ('-', 0, '0.02', 31)),
    ('trial 2', 'p-methyl DL + LLIN', 'wall lining (OP) + pyrethroid-only net', [(0, 1), (0, 4), (0, 18)], ('-', 0, '0.87', 23), [(0, 42), None, None], ('-', 0, '0.00', 42)),
    ('trial 2', 'p-methyl NWH + LLIN', 'wall hanging (OP) + pyrethroid-only net', [None, (0, 3), (0, 22)], ('-', 0, '0.94', 25), [(0, 35), (0, 5), None], ('-', 0, '0.07', 40)),
]
for trial, arm, typ, kg, k4, ag, a4 in N14b:
    if trial == 'trial 2' and arm.startswith('LLIN'):
        v5 = 'Nash trial 17 (PermaNet 2.0 arm P26; trial 2 = first combined trial, LLIN mortality 60%)'
    elif trial == 'trial 2' and arm.startswith('untreated'):
        v5 = 'Nash trial 17 (untreated arm U17)'
    else:
        v5 = 'no (arm not in data_v5; same population as Nash trial 17)'
    note = f'{trial}. Controls: only live mosquitoes genotyped (all 100% alive in Table 7). In trial 2 no live mosquitoes in p-methyl huts.'
    emit_livetotal(S, arm + f' [{trial}]', typ, 'kdr L1014F (TaqMan)', kg, k4, note, v5)
    if ag:
        emit_livetotal(S, arm + f' [{trial}]', typ, 'ace-1 G119S (TaqMan)', ag, a4, note, v5)

# ---------------------------------------------------------------------------
# Mugenzi et al. 2019 Nat Commun 10:4652 (release-recapture of FUMOZ x FANG hybrids)
S = dict(study_id='mugenzi2019',
         citation='Mugenzi LMJ, Menze BD, Tchouakui M, Wondji MJ, Irving H, Tchoupo M, Hearn J, Weedall GD, et al. 2019. Nat Commun 10:4652',
         doi='10.1038/s41467-019-12686-5', pmcid='PMC6789023', country='Cameroon', site='Mibellon (Adamawa) hut station',
         latitude='6.0833 (6 deg 4 min 60 s N)', longitude='11.50 (11 deg 30 min E)', trial_years='not printed',
         species='An. funestus (lab hybrid FUMOZ-R x FANG, F5/F6)', mosquito_source='RELEASE-RECAPTURE of lab hybrid strain (80 per hut per night, 6 nights)',
         all_genotyped_arms='untreated net; PermaNet 2.0 (deltamethrin); PermaNet 3.0 (deltamethrin + PBO); all with six 4x4 cm holes',
         n_unit='mosquitoes', value_source='Nature Commun Source Data file (MOESM5 xlsx), sheets Figure 5a, 5c, 6a, 6d, Fig S4a-d',
         exact_or_figure='exact (source-data counts behind figures)', data_v5_trial='no (release-recapture)',
         bioassays_same_study='hybrid strain susceptibility reported in Weedall et al. 2019; this paper: F8 hybrids exposed to permethrin, alive after 180 min vs dead after 30 min',
         bioassay_genotyped='yes, permethrin bioassay alive (RR 9, RS 35, SS 2) vs dead (RR 0, RS 1, SS 41) for CYP6P9b (source data sheet Figure 3c); combined CYP6P9a/b in sheet Fig S3d',
         sequencing_data='none for hut samples')
M = [('PermaNet 2.0', 'pyrethroid-only net', 'dead (room, unfed)', 'CYP6P9b', 12, 7, 2, 'Figure 5a'),
     ('PermaNet 2.0', 'pyrethroid-only net', 'alive (room, unfed)', 'CYP6P9b', 1, 20, 18, 'Figure 5a'),
     ('PermaNet 2.0', 'pyrethroid-only net', 'blood-fed', 'CYP6P9b', 2, 6, 4, 'Fig S4a'),
     ('PermaNet 2.0', 'pyrethroid-only net', 'unfed', 'CYP6P9b', 15, 32, 25, 'Fig S4a'),
     ('PermaNet 3.0', 'PBO net', 'blood-fed', 'CYP6P9b', 1, 7, 10, 'Figure 5c'),
     ('PermaNet 3.0', 'PBO net', 'unfed', 'CYP6P9b', 8, 27, 16, 'Figure 5c'),
     ('untreated net', 'untreated net', 'blood-fed', 'CYP6P9b', 4, 23, 8, 'Fig S4b'),
     ('untreated net', 'untreated net', 'unfed', 'CYP6P9b', 10, 33, 14, 'Fig S4b')]
for arm, typ, grp, mk, ss, rs, rr, src in M:
    add(S, arm=arm, arm_type=typ, collection_group=grp, marker=mk, n_group=ss + rs + rr, SS=ss, RS=rs, RR=rr,
        printed_values=f'RR {rr}, RS {rs}, SS {ss}', value_source='Source Data sheet ' + src,
        notes='Lab hybrid released into closed huts; not a wild population. Text: number of live mosquitoes too low with PermaNet 3.0 to test mortality.')
# combined CYP6P9a/b genotypes
comb = ['RR/RR', 'RR/RS', 'RS/RS', 'RR/SS', 'RS/SS', 'SS/SS']
C6a = {'dead (room)': [0, 1, 2, 1, 10, 8], 'alive (room)': [9, 13, 15, 3, 2, 1]}
C6d = {'blood-fed': [10, 0, 7, 0, 0, 1], 'unfed': [14, 2, 25, 1, 1, 8]}
CS4c = {'unfed': [11, 17, 21, 3, 10, 9], 'blood-fed': [3, 2, 2, 1, 4, 0]}
CS4d = {'blood-fed': [5, 5, 19, 0, 3, 3], 'unfed': [4, 12, 25, 3, 6, 6]}
for arm, typ, d, src in [('PermaNet 2.0', 'pyrethroid-only net', C6a, 'Figure 6a'), ('PermaNet 3.0', 'PBO net', C6d, 'Figure 6d'),
                          ('PermaNet 2.0', 'pyrethroid-only net', CS4c, 'Fig S4c'), ('untreated net', 'untreated net', CS4d, 'Fig S4d')]:
    for grp, v in d.items():
        add(S, arm=arm, arm_type=typ, collection_group=grp, marker='CYP6P9a/CYP6P9b combined genotype',
            n_group=sum(v), printed_values='; '.join(f'{c} {x}' for c, x in zip(comb, v)),
            value_source='Source Data sheet ' + src,
            notes='Combined two-locus genotypes (CYP6P9a/CYP6P9b) in printed_values; SS/RS/RR columns left empty. Lab hybrid release-recapture.')

# ---------------------------------------------------------------------------
# Menze et al. 2020 Genes 11:143 (wild An. funestus, Mibellon)
S = dict(study_id='menze2020',
         citation='Menze BD, Kouamo MF, Wondji MJ, Tchapga W, Tchoupo M, Kusimo MO, Mouhamadou CS, Riveron JM, Wondji CS. 2020. Genes 11:143',
         doi='10.3390/genes11020143', pmcid='PMC7073577', country='Cameroon', site='Mibellon (Adamawa) hut station',
         latitude='6.0833 (6 deg 4 min 60 s N)', longitude='11.50 (11 deg 30 min E)', trial_years='2016 (hut-effect test 10-29 May 2016, then 60-night trial)',
         species='An. funestus s.s.', mosquito_source='wild free-flying',
         all_genotyped_arms='untreated; PermaNet 2.0; PermaNet 3.0; Olyset; Olyset Plus (6 holes each)',
         marker='GSTe2 L119F (AS-PCR)', n_unit='mosquitoes',
         value_source='Figures 3, 4, S1 (genotype distributions); Tables 4-6 give odds ratios only; group n from text',
         exact_or_figure='figure only (genotype % in bar charts, not digitised); n per group from text where printed',
         data_v5_trial='pbo_menze2020_mibellon_2016',
         bioassays_same_study='WHO cones with Mibellon F1: Olyset 5.63%, Olyset Plus 67.23%, PermaNet 2.0 25.06%, PermaNet 3.0 side 71.04%, top 100% mortality (n per net 5 x 10). WHO tubes (permethrin 0.75%, deltamethrin 0.05%, DDT 4%) run as 30-min (dead) vs 90-min (alive) exposures to make extreme phenotypes, 4 x 25 per test; standard 60-min mortality not reported',
         bioassay_genotyped='yes (GSTe2): WHO tube deltamethrin 38 alive vs 38 dead, permethrin 28 vs 37, DDT 29 vs 30; cones PermaNet 2.0 46 vs 34, PermaNet 3.0 39 vs 31, Olyset Plus 40 vs 40 (Table 7 ORs; genotype % in Fig 5)',
         sequencing_data='none')
MZ = [('Olyset Plus', 'PBO net', 'dead', '26', 'Fig 3A / Table 4'), ('Olyset Plus', 'PBO net', 'alive', '110', 'Fig 3A / Table 4'),
      ('PermaNet 2.0', 'pyrethroid-only net', 'dead', '24', 'Fig S1B / Table 4'), ('PermaNet 2.0', 'pyrethroid-only net', 'alive', '89', 'Fig S1B / Table 4'),
      ('PermaNet 3.0', 'PBO net', 'dead', '', 'Fig S1C / Table 4'), ('PermaNet 3.0', 'PBO net', 'alive', '', 'Fig S1C / Table 4'),
      ('Olyset', 'pyrethroid-only net', 'blood-fed', '21', 'Fig 3A / Table 5'), ('Olyset', 'pyrethroid-only net', 'unfed', '92', 'Fig 3A / Table 5'),
      ('Olyset Plus', 'PBO net', 'blood-fed (room only)', '23', 'Fig 3B / Table 5'), ('Olyset Plus', 'PBO net', 'unfed (room only)', '49', 'Fig 3B / Table 5'),
      ('PermaNet 2.0', 'pyrethroid-only net', 'blood-fed', '', 'Fig 3C / Table 5'), ('PermaNet 2.0', 'pyrethroid-only net', 'unfed', '', 'Fig 3C / Table 5'),
      ('PermaNet 3.0', 'PBO net', 'blood-fed', '', 'Fig 3D / Table 5'), ('PermaNet 3.0', 'PBO net', 'unfed', '', 'Fig 3D / Table 5'),
      ('Olyset', 'pyrethroid-only net', 'room', '67', 'Fig 4A / Table 6'), ('Olyset', 'pyrethroid-only net', 'veranda', '48', 'Fig 4A / Table 6'),
      ('Olyset Plus', 'PBO net', 'room', '', 'Fig 4B,C / Table 6'), ('Olyset Plus', 'PBO net', 'veranda', '', 'Fig 4B,C / Table 6'),
      ('PermaNet 2.0', 'pyrethroid-only net', 'room', '', 'Fig 4D / Table 6'), ('PermaNet 2.0', 'pyrethroid-only net', 'veranda', '', 'Fig 4D / Table 6'),
      ('PermaNet 3.0', 'PBO net', 'room', '', 'Fig 4E / Table 6'), ('PermaNet 3.0', 'PBO net', 'veranda', '', 'Fig 4E / Table 6')]
for arm, typ, grp, n, src in MZ:
    add(S, arm=arm, arm_type=typ, collection_group=grp, n_group=n, value_source=src,
        printed_values='genotype distribution in figure only' + (f'; text n {n}' if n else ''),
        notes='Olyset had only 5 dead, so mortality not analysed for Olyset. Text also gives Olyset Plus all fed vs unfed 33 vs 103 (sentence says Olyset). Leave counts empty: figure only.')

# ---------------------------------------------------------------------------
# Menze et al. 2022 Pathogens 11:638 (release-recapture FUMOZ x FANG F5)
S = dict(study_id='menze2022',
         citation='Menze BD, Mugenzi LMJ, Tchouakui M, Wondji MJ, Tchoupo M, Wondji CS. 2022. Pathogens 11:638',
         doi='10.3390/pathogens11060638', pmcid='PMC9228255', country='Cameroon', site='Mibellon (Adamawa) hut station',
         latitude='6.0833 (6 deg 4 min 60 s N)', longitude='11.50 (11 deg 30 min E)', trial_years='2017 (August)',
         species='An. funestus (lab hybrid FUMOZ x FANG, F5)', mosquito_source='RELEASE-RECAPTURE of lab hybrid strain (578 released over 6 nights)',
         all_genotyped_arms='untreated; Olyset (permethrin); Olyset Plus (permethrin + PBO)',
         n_unit='mosquitoes', value_source='Figures 5-7 (genotype % bars, no n); Table S4/S5 odds ratios only',
         exact_or_figure='figure only (no counts or n printed; not digitised)', data_v5_trial='no (release-recapture)',
         bioassays_same_study='hybrid strain WHO tubes: deltamethrin 0.05% 43.7%, propoxur 67.3%, permethrin 0.75% 43.7% (90 min) / 39.3% (30 min), deltamethrin 86.4% (90 min) / 42.3% (30 min); cones Olyset 30.1%, Olyset Plus 100%',
         bioassay_genotyped='yes (CYP6P9a, CYP6P9b, 6.5kb SV) for WHO tube 90-min alive vs 30-min dead and cone alive vs dead (Olyset 34 alive vs 17 dead; Olyset Plus 18 vs 37); ORs in Tables S2-S3, genotypes in Figs 2-4',
         sequencing_data='none')
for mk in ['CYP6P9a', 'CYP6P9b', '6.5kb SV']:
    for grp in ['dead (room, unfed)', 'alive (room, unfed)', 'dead (all)', 'alive (all)', 'blood-fed', 'unfed']:
        add(S, arm='Olyset', arm_type='pyrethroid-only net', collection_group=grp, marker=mk,
            printed_values='genotype % in figure only',
            notes='Lab hybrid release-recapture. Olyset Plus killed 99.1%, so genotype-mortality analysed for Olyset only; Olyset Plus has blood-feeding ORs (Table S4).')
    add(S, arm='Olyset Plus', arm_type='PBO net', collection_group='blood-fed vs unfed (all)', marker=mk,
        printed_values='odds ratios only (Table S4)', notes='Lab hybrid release-recapture.')

# ---------------------------------------------------------------------------
# Tchouakui et al. 2023 Infect Dis Poverty 12:81 (Elende, wild An. funestus)
S = dict(study_id='tchouakui2023',
         citation='Tchouakui M, Thiomela RF, Nchoutpouen E, Menze BD, Ndo C, Achu D, Tabue RN, Njiokou F, et al. 2023. Infect Dis Poverty 12:81',
         doi='10.1186/s40249-023-01132-w', pmcid='PMC10463949', country='Cameroon', site='Elende (Centre region)',
         latitude='3.6993 (3 deg 41 min 57.27 s N)', longitude='11.5579 (11 deg 33 min 28.46 s E)',
         trial_years='Dec 2021 - Jan 2022 (Methods); Table S1 title says Dec 2020 - Jan 2021',
         species='An. funestus s.l.', mosquito_source='wild free-flying',
         all_genotyped_arms='Interceptor G2 (dual-AI chlorfenapyr); Royal Guard (dual-AI pyriproxyfen); PermaNet 3.0 (PBO); Royal Sentry (pyrethroid-only)',
         marker='GSTe2 L119F', n_unit='mosquitoes', value_source='Figs 7 (dead vs alive, room only), 8 (fed vs unfed), 9 (room / net / veranda)',
         exact_or_figure='figure only (not digitised)', data_v5_trial='dual_w32',
         bioassays_same_study='cone/tunnel tests on field An. funestus (Mibellon, Elende), An. gambiae s.l. (Mangoum, Nkolondom), An. coluzzii (Gounougou) and Nkolondom x Kisumu F4 hybrid; WHO tube data for Elende are in Djoko Tagne 2025',
         bioassay_genotyped='yes, but kdr L1014F in the Nkolondom x Kisumu hybrid after cone/tunnel tests (Fig 3), not in the hut population',
         sequencing_data='none')
for arm, typ in [('Interceptor G2', 'dual-AI net (chlorfenapyr)'), ('Royal Guard', 'dual-AI net (pyriproxyfen)'),
                 ('PermaNet 3.0', 'PBO net'), ('Royal Sentry', 'pyrethroid-only net')]:
    for grp in ['dead (room)', 'alive (room)', 'blood-fed', 'unfed', 'room', 'under net', 'veranda']:
        add(S, arm=arm, arm_type=typ, collection_group=grp, printed_values='genotype distribution in figure only',
            notes='Unwashed and 20x-washed nets tested; text does not say which were genotyped. Possibly the same hut collections as Djoko Tagne 2025 (same site, Royal Sentry and PermaNet 3.0 arms) - not stated.')

# ---------------------------------------------------------------------------
# Djoko Tagne et al. 2025 Genetics 229:iyae181 (Elende, wild An. funestus)
S = dict(study_id='djokotagne2025',
         citation='Djoko Tagne CS, Kouamo MFM, Tchouakui M, Muhammad A, Mugenzi LJL, Tatchou-Nebangwa NMT, Thiomela RF, Gadji M, et al. 2025. Genetics 229:iyae181',
         doi='10.1093/genetics/iyae181', pmcid='PMC11708915', country='Cameroon', site='Elende (Centre region)',
         latitude='3.6993 (3 deg 41 min 57.27 s N)', longitude='11.5579 (11 deg 33 min 28.46 s E)',
         trial_years='2022 (Fig 4 legend: "Elende 2022 F0 free-flying")', species='An. funestus s.s.', mosquito_source='wild free-flying',
         all_genotyped_arms='Royal Sentry (alpha-cypermethrin); PermaNet 3.0 (deltamethrin + PBO); untreated net in trial but not genotyped',
         marker='CYP9K1 G454A (AS-PCR)', n_unit='mosquitoes', value_source='Results text (Fig 4g-l); Supplementary Table 5 ORs',
         exact_or_figure='exact (counts in text)', data_v5_trial='possibly dual_w32 (same site and two arms; paper does not link to Tchouakui 2023)',
         bioassays_same_study='WHO tubes, Elende F1, 1 h, 4 x 20-25: alpha-cypermethrin 0.05% 34.4% +/- 2.8, deltamethrin 0.05% 70.21% +/- 2.5, permethrin 0.75% 59.55% +/- 1.7 mortality. Cones (Elende F1): pyrethroid-only nets 8.3-18.33% mortality (five values printed for six nets, so values cannot be matched to nets), PermaNet 3.0 top and Olyset Plus 100%',
         bioassay_genotyped='yes (CYP9K1): WHO tube alpha-cypermethrin alive RR 5, RS 28 (n 40) vs dead SS 18, RS 12, RR 2 (n 32); deltamethrin alive RR 6, RS 24 (n 37) vs dead SS 17, RS 19, RR 1 (n 37); permethrin alive RR 5, RS 20 (n 32) vs dead SS 17, RS 14 (n 32); cones Royal Sentry alive RR 8, RS 21, SS 7 (n 36) vs dead SS 20, RS 14, RR 1 (n 35); Olyset alive RR 5, RS 17 (n 30) vs dead SS 23, RS 8, RR 1 (n 32)',
         sequencing_data='none for hut samples (CYP9K1 SureSelect data are from 2014 Africa-wide samples)')
for arm, typ, grp, rr, rs, ss, n in [('Royal Sentry', 'pyrethroid-only net', 'alive', 7, 23, 20, 50),
                                      ('Royal Sentry', 'pyrethroid-only net', 'dead', 2, 23, 24, 49),
                                      ('PermaNet 3.0', 'PBO net', 'alive', 5, 55, 13, 73),
                                      ('PermaNet 3.0', 'PBO net', 'dead', 5, 25, 20, 50)]:
    add(S, arm=arm, arm_type=typ, collection_group=grp + ' (room, net and veranda pooled)', n_group=n, RR=rr, RS=rs, SS=ss,
        printed_values=f'RR {rr}/{n}, RS {rs}/{n}, SS {ss}/{n}',
        notes='Counts as printed in Results. Royal Sentry dead: text gives S allele 73%. Marker not fixed in Elende (R allele 35% in 2021, 53% in 2023, per Fig 5).')

# ---------------------------------------------------------------------------
# Tchouakui et al. 2024 Cell Rep 43:114566 (release-recapture FANG x FUMOZ F3, Elende)
S = dict(study_id='tchouakui2024',
         citation='Tchouakui M, Ibrahim SS, Mangoua MK, Thiomela RF, Assatse T, Ngongang-Yipmo SL, Muhammad A, Mugenzi LJM, et al. 2024. Cell Rep 43:114566',
         doi='10.1016/j.celrep.2024.114566', pmcid='PMC11372441', country='Cameroon', site='Elende (Centre region)',
         latitude='3.6993', longitude='11.5579', trial_years='not printed',
         species='An. funestus (lab hybrid FANG x FUMOZ, F3)', mosquito_source='RELEASE-RECAPTURE of lab hybrid strain (about 1400 released over 1 week)',
         all_genotyped_arms='nets: Interceptor (alpha-cypermethrin), Interceptor G2 (chlorfenapyr + alpha-cypermethrin), in-house chlorfenapyr-only net 100 mg/m2; IRS huts: deltamethrin 25 mg/m2, clothianidin 200 mg/m2, Fludora Fusion',
         n_unit='mosquitoes', value_source='Figs 3, 5, S5-S9; Tables S5-S8 (odds ratios)',
         exact_or_figure='figure only (n per phenotype printed on figures; not digitised)', data_v5_trial='no (release-recapture)',
         bioassays_same_study='tunnel tests with hybrid strain and Malawi field An. funestus; CDC bottle clothianidin and chlorfenapyr assays',
         bioassay_genotyped='yes (CYP6P9a/b): CDC bottle chlorfenapyr 32 alive vs 40 dead; clothianidin alive vs dead (Fig 4); tunnel-test alive vs dead',
         sequencing_data='none')
for arm, typ, n in [('Interceptor', 'pyrethroid-only net', '150'), ('Interceptor G2', 'dual-AI net (chlorfenapyr)', '114'),
                    ('chlorfenapyr-only net 100 mg/m2 (CFP-100)', 'chlorfenapyr-only net', '121'),
                    ('deltamethrin IRS 25 mg/m2', 'IRS (pyrethroid)', ''), ('clothianidin IRS 200 mg/m2', 'IRS (neonicotinoid)', ''),
                    ('Fludora Fusion IRS', 'IRS (pyrethroid + neonicotinoid)', '')]:
    for mk in ['CYP6P9a', 'CYP6P9b']:
        add(S, arm=arm, arm_type=typ, collection_group='dead vs alive (also fed/unfed, room/veranda for nets)', marker=mk,
            n_group=n, printed_values='genotype distribution in figure only' + (f'; n genotyped for arm {n}' if n else ''),
            notes='Lab hybrid release-recapture. Mortality: Interceptor 66.5%, IG2 83.4%, CFP-100 92.6%.')

# ---------------------------------------------------------------------------
# Oruni et al. 2026 Sci Rep 16:4292 (second hut trial: release-recapture F2 Mayuge x FANG)
S = dict(study_id='oruni2026',
         citation='Oruni A, Menze BD, Fotso-Toguem YG, Ngannang-Fezeu VB, Thiomela RF, Tchouakui M, Hearn J, Kayondo J, et al. 2026. Sci Rep 16:4292',
         doi='10.1038/s41598-025-34493-3', pmcid='PMC12858971', country='Uganda', site='Kigandalo B village, Mayuge district',
         latitude='0.3901 (0 deg 23 min 24.3 s N)', longitude='33.6267 (33 deg 37 min 36.0 s E)',
         trial_years='genotyped trial after Nov 2024 field collection (3 nights); wild-mosquito trial 2023-24',
         species='An. funestus (F2 hybrids, Mayuge field x FANG)', mosquito_source='RELEASE-RECAPTURE of F2 hybrids (75-100 per hut, 3 nights)',
         all_genotyped_arms='PermaNet 2.0; PermaNet 3.0; Interceptor G2 (genotyped subset of 6 arms)',
         n_unit='mosquitoes', value_source='Fig 6 (mortality), Fig 7 / Supplementary Tables 1-3 (ORs)',
         exact_or_figure='figure only (not digitised)', data_v5_trial='no (genotyped trial is the hybrid release; dual_w28/dual_w29 are the wild-mosquito trial)',
         bioassays_same_study='none in this paper (data_v5 dual_w28 uses Oruni 2024 Mayuge bioassays)', bioassay_genotyped='no',
         sequencing_data='none')
for arm, typ in [('PermaNet 2.0', 'pyrethroid-only net'), ('PermaNet 3.0', 'PBO net'), ('Interceptor G2', 'dual-AI net (chlorfenapyr)')]:
    for mk in ['4.3kb SV', 'CYP9K1 G454A']:
        add(S, arm=arm, arm_type=typ, collection_group='dead vs alive; blood-fed vs unfed', marker=mk,
            printed_values='genotype distribution in figure only',
            notes='CYP9K1 RR not present in hybrids. 4.3kb-SV RR survival: 68.4% PermaNet 2.0, 42.9% PermaNet 3.0, 50.0% IG2 (text).')

# ---------------------------------------------------------------------------
# Martin et al. 2026 medRxiv (Tanzania, Magu and Mwagagala)
S = dict(study_id='martin2026',
         citation='Martin JL, Lines J, Messenger LA, Bernard E, Clarke SE, Antony S, Churcher TS, Dee DP, et al. 2026. medRxiv 2026.07.27.26359071 (preprint, posted 30 Jul 2026)',
         doi='10.64898/2026.07.27.26359071', pmcid='', country='Tanzania',
         site='Magu (Welamasonga village; An. funestus) and Mwagagala (An. gambiae s.l.)',
         latitude='-2.5779 (Magu)', longitude='33.1195 (Magu)', trial_years='not found in text',
         species='An. funestus s.s. (Magu); An. arabiensis 77% / An. gambiae s.s. 23% (Mwagagala)', mosquito_source='wild free-flying',
         all_genotyped_arms='dual-AI nets and pyrethroid-only comparator (by treatment and survival status)',
         n_unit='mosquitoes', value_source='Additional file 1 (not found on the medRxiv page); text summary only',
         exact_or_figure='not available (supplement not accessible)', data_v5_trial='no (Magu/Mwagagala trials not in data_v5; extracted in va/extract/martin2026_arms.csv)',
         bioassays_same_study='yes (WHO tube tests at diagnostic and 5x/10x doses, chlorfenapyr bottle tests, PBO synergist tests; values in paper, not extracted here)', bioassay_genotyped='no (hut samples only)',
         sequencing_data='none')
for sp, mk, summ in [('An. funestus (Magu)', '4.3kb SV', 'all RR, any treatment or survival status'),
                     ('An. funestus (Magu)', 'GSTe2 L119F', 'all SS'),
                     ('An. funestus (Magu)', 'CYP6P9a InDel', 'all SS'),
                     ('An. funestus (Magu)', 'CYP9K1 G454A', 'RR frequency 0.70-1.00 across groups'),
                     ('An. arabiensis (Mwagagala)', 'kdr L995F, L995S, R254K', 'all SS')]:
    add(S, arm='all arms', arm_type='dual-AI and pyrethroid-only nets', collection_group='dead vs alive by treatment', marker=mk,
        species=sp, printed_values=summ, notes='Markers fixed or absent, so little information on genotype-mortality.')

# ---------------------------------------------------------------------------
# Djenontin et al. 2010 Am J Trop Med Hyg 83:266-270 (VK7, Burkina; found by search agent)
S = dict(study_id='djenontin2010',
         citation='Djenontin A, Chandre F, Dabire KR, Chabi J, N\'Guessan R, Baldet T, Akogbeto M, Corbel V. 2010. Am J Trop Med Hyg 83:266-270',
         doi='10.4269/ajtmh.2010.10-0012', pmcid='PMC2911168', country='Burkina Faso', site='Vallee du Kou 7 (VK7), near Bobo-Dioulasso',
         trial_years='2008 (October-December)', species='An. gambiae s.s. (98% M form = An. coluzzii)', mosquito_source='wild free-flying',
         all_genotyped_arms='LLIN (PermaNet 2.0); bendiocarb IRS 400 mg/m2; bendiocarb-treated plastic sheeting (CTPS) 400 mg/m2; IRS + LLIN; CTPS + LLIN (control hut kdr 0.90, ace-1R 0.11)',
         n_unit='see notes', value_source='Table 1 (allele frequency, live vs dead, with "(a/b)" in parentheses)',
         exact_or_figure='exact (table; allele frequency only)', data_v5_trial='no',
         bioassays_same_study='WHO cones with susceptible Kisumu only', bioassay_genotyped='no', sequencing_data='none')
D10 = [('LLIN (PermaNet 2.0)', 'pyrethroid-only net', ('0.92', '30/87'), ('0.92', '30/67'), ('0.12', '30/87'), ('0.03', '30/67')),
       ('bendiocarb IRS', 'IRS (carbamate)', ('0.91', '40/174'), ('0.88', '20/128'), ('0.13', '40/174'), ('0.00', '20/128')),
       ('bendiocarb CTPS (wall sheeting)', 'wall lining (carbamate)', ('0.92', '33/94'), ('0.92', '26/104'), ('0.15', '33/94'), ('0.02', '26/104')),
       ('bendiocarb IRS + LLIN (PermaNet 2.0)', 'IRS (carbamate) + pyrethroid-only net', ('0.90', '30/86'), ('0.93', '29/170'), ('0.09', '29/86'), ('0.03', '30/170')),
       ('bendiocarb CTPS + LLIN (PermaNet 2.0)', 'wall lining (carbamate) + pyrethroid-only net', ('0.89', '26/56'), ('0.87', '34/145'), ('0.14', '25/56'), ('0.06', '34/145'))]
for arm, typ, kl, kd, al, ad in D10:
    for grp, mk, (f, ab) in [('alive', 'kdr L1014F', kl), ('dead', 'kdr L1014F', kd),
                             ('alive', 'ace-1 G119S', al), ('dead', 'ace-1 G119S', ad)]:
        add(S, arm=arm, arm_type=typ, collection_group=grp, marker=mk, R_allele_freq=f,
            printed_values=f'{f} ({ab})',
            notes='Read from the PMC web rendering (scanned PDF, no XML body; PDF download blocked): check against the PDF. The table does not define "(a/b)"; a is plausibly the number genotyped (a values sum to 298 of 325 genotyped) and b the number collected, but this is not stated. P (live vs dead) ace-1R: IRS 0.03, CTPS 0.02.')

# ---------------------------------------------------------------------------
# Figure-only or OR-only studies found by the search agent
FIG = [
    (dict(study_id='weedall2019', citation='Weedall GD, Mugenzi LMJ, Menze BD, Tchouakui M, Ibrahim SS, Amvongo-Adjia N, Irving H, Wondji MJ, et al. 2019. Sci Transl Med 11:eaat7386',
          doi='10.1126/scitranslmed.aat7386', pmcid='', country='Cameroon', site='Mibellon (Adamawa) hut station', latitude='6.0833', longitude='11.50',
          trial_years='not printed', species='An. funestus (lab hybrid FANG x FUMOZ, F4-F6)', mosquito_source='RELEASE-RECAPTURE of lab hybrid strain (4 nights)',
          all_genotyped_arms='PermaNet 2.0 (dead/alive, fed/unfed); PermaNet 3.0 (fed/unfed only; 98.7% mortality)',
          value_source='Fig 6 (genotype distributions); Table S6 odds ratios only', exact_or_figure='figure only (not digitised)',
          data_v5_trial='no (release-recapture)',
          bioassays_same_study='hybrid strain WHO tubes (Fig S7A); permethrin-exposed alive vs dead genotyped for CYP6P9a (OR RR vs SS 693)',
          bioassay_genotyped='yes (CYP6P9a), bioassay alive vs dead; counts in figures',
          sequencing_data='ENA PRJEB24351, PRJEB10294, PRJEB24384, PRJEB13485 are RNA-seq/pool-seq of other samples, not hut mosquitoes',
          notes='Same Mibellon release experiment as Mugenzi 2019 and Mugenzi 2020 (likely). Accepted manuscript read (work/search/fulltext/weedall2019.txt). PermaNet 2.0 mortality 33.3%.'),
     [('PermaNet 2.0', 'pyrethroid-only net', 'dead vs alive (room, unfed)', 'CYP6P9a'),
      ('PermaNet 2.0', 'pyrethroid-only net', 'dead vs alive (all samples)', 'CYP6P9a'),
      ('PermaNet 2.0', 'pyrethroid-only net', 'blood-fed vs unfed', 'CYP6P9a'),
      ('PermaNet 3.0', 'PBO net', 'blood-fed vs unfed', 'CYP6P9a')]),
    (dict(study_id='mugenzi2020', citation='Mugenzi LMJ, Menze BD, Tchouakui M, Wondji MJ, Irving H, Tchoupo M, Hearn J, Weedall GD, Riveron JM, Cho-Ngwa F, Wondji CS. 2020. Mol Ecol 29:4395-4411',
          doi='10.1111/mec.15645', pmcid='', country='Cameroon', site='Mibellon (Adamawa) hut station', latitude='6.0833', longitude='11.50',
          trial_years='not printed', species='An. funestus (lab hybrid FANG x FUMOZ)', mosquito_source='RELEASE-RECAPTURE of lab hybrid strain (4 nights)',
          all_genotyped_arms='PermaNet 2.0 (dead/alive, unfed); PermaNet 3.0 (fed/unfed)',
          value_source='Figs 5-6; Tables 1-2 and S3-S8 give odds ratios only', exact_or_figure='figure only (not digitised)',
          data_v5_trial='no (release-recapture)',
          bioassays_same_study='cone tests with PermaNet 2.0 and 3.0 on the hybrid strain', bioassay_genotyped='yes (6.5kb SV, CYP6P9a/b), cone alive vs dead; figures and Tables S3-S4',
          sequencing_data='ENA PRJEB13485, PRJEB24384, PRJEB35040 (pool-seq/other samples, not hut mosquitoes)',
          notes='Probably the same Mibellon release as Weedall 2019 and Mugenzi 2019. '),
     [('PermaNet 2.0', 'pyrethroid-only net', 'dead vs alive (room, unfed)', '6.5kb SV; also combined with CYP6P9a/b'),
      ('PermaNet 2.0', 'pyrethroid-only net', 'blood-fed vs unfed', '6.5kb SV'),
      ('PermaNet 3.0', 'PBO net', 'blood-fed vs unfed', '6.5kb SV; also combined with CYP6P9a/b')]),
    (dict(study_id='thiomela2024', citation='Thiomela RF, Tchouakui M, Menze BD, Nchoutpouen E, Ngongang-Yipmo ES, Wood O, Horstmann S, Mahob RJ, Fomena A, Wondji CS. 2024. BMC Infect Dis 24:733',
          doi='10.1186/s12879-024-09630-4', pmcid='PMC11271210', country='Cameroon', site='Elende (Centre region)', latitude='3.6993', longitude='11.5579',
          trial_years='2021-2022 (M1 printed as "between September and August 2021"; M6 Feb-Mar 2022)',
          species='An. funestus (wild); An. gambiae Kisumu x Nkolondom hybrid (released)', mosquito_source='wild free-flying (An. funestus); RELEASE-RECAPTURE (An. gambiae hybrid)',
          all_genotyped_arms='IRS ONLY (flag): deltamethrin, clothianidin, Fludora Fusion (deltamethrin + clothianidin); unsprayed control',
          value_source='Fig 5 (GSTe2), Fig 6 (kdr); Tables 3-4 odds ratios only', exact_or_figure='figure only (not digitised)',
          data_v5_trial='no (IRS)',
          bioassays_same_study='CDC bottle tests: deltamethrin mortality 78% (Elende An. funestus), 36% (Nkolondom An. gambiae); clothianidin and Fludora Fusion fully susceptible',
          bioassay_genotyped='no', sequencing_data='none',
          notes='IRS hut trial, not nets.'),
     [('deltamethrin IRS', 'IRS (pyrethroid)', 'dead vs alive; fed vs unfed; room vs veranda', 'GSTe2 L119F (wild An. funestus)'),
      ('clothianidin IRS', 'IRS (neonicotinoid)', 'dead vs alive; fed vs unfed; room vs veranda', 'GSTe2 L119F (wild An. funestus)'),
      ('Fludora Fusion IRS', 'IRS (pyrethroid + neonicotinoid)', 'dead vs alive; fed vs unfed; room vs veranda', 'GSTe2 L119F (wild An. funestus)'),
      ('deltamethrin / clothianidin / Fludora Fusion IRS', 'IRS', 'dead vs alive; fed vs unfed; room vs veranda', 'kdr L1014F (released An. gambiae hybrid)')]),
    (dict(study_id='fotso2026', citation='Fotso B, Oruni A, et al. 2026. Research Square rs.3.rs-10058561/v1 (preprint)',
          doi='10.21203/rs.3.rs-10058561/v1', pmcid='PPR1262061 (Europe PMC preprint id)', country='Cameroon', site='Elende (Centre region)', latitude='3.6993', longitude='11.5579',
          trial_years='not printed in the parts read', species='An. gambiae (hybrid Mayuge x Kisumu, F2)', mosquito_source='RELEASE-RECAPTURE of F2 hybrids (1450 released over one week)',
          all_genotyped_arms='untreated (n 250 released); PermaNet 2.0 (300); PermaNet 3.0 (300); PermaNet Dual (300); Interceptor G2 (300)',
          value_source='Fig 2; Table 2 and Supplementary Table 1 odds ratios only', exact_or_figure='figure only (not digitised)',
          data_v5_trial='no (release-recapture)',
          bioassays_same_study='yes (Methods section "Bioassays"; not extracted)', bioassay_genotyped='not confirmed', sequencing_data='none',
          notes='CYP6P4 I236M: RR vs SS survival OR 7.4 on PermaNet 2.0; reversed on PermaNet Dual (RR less likely to survive).'),
     [('PermaNet 2.0', 'pyrethroid-only net', 'dead vs alive; fed vs unfed', 'CYP6P4 I236M'),
      ('PermaNet 3.0', 'PBO net', 'dead vs alive; fed vs unfed', 'CYP6P4 I236M'),
      ('PermaNet Dual', 'dual-AI net (chlorfenapyr)', 'dead vs alive; fed vs unfed', 'CYP6P4 I236M'),
      ('Interceptor G2', 'dual-AI net (chlorfenapyr)', 'dead vs alive; fed vs unfed', 'CYP6P4 I236M')]),
    (dict(study_id='diabate2006', citation="Diabate A, Chandre F, Rowland M, N'Guessan R, Duchon S, Dabire KR, Hougard JM. 2006. Trop Med Int Health 11:597-603",
          doi='10.1111/j.1365-3156.2006.01605.x', pmcid='', country='Burkina Faso', site='Vallee du Kou (veranda-trap huts)',
          trial_years='', species='An. gambiae s.s. (M and S forms)', mosquito_source='wild free-flying',
          all_genotyped_arms='WALL LINING (flag): permethrin-treated plastic sheeting on ceiling and/or walls',
          value_source='full text not accessed (Wiley 403; IRD Horizon copy offline)', exact_or_figure='not accessed',
          data_v5_trial='no', bioassays_same_study='unknown', bioassay_genotyped='unknown', sequencing_data='none',
          notes='Abstract: kdr homozygotes had lower mortality than heterozygotes or susceptible homozygotes. A 2017 wall-lining review (per search agent) quotes 19% mortality for kdr RR vs 64% for other genotypes; not checked.'),
     [('permethrin plastic sheeting (ITPS)', 'wall lining (pyrethroid)', 'dead vs alive', 'kdr L1014F')]),
]
for study, groups in FIG:
    for arm, typ, grp, mk in groups:
        add(study, arm=arm, arm_type=typ, collection_group=grp, marker=mk,
            printed_values='genotype distribution in figure only' if study['study_id'] != 'diabate2006' else '')

with open(OUT, 'w', newline='') as fh:
    w = csv.DictWriter(fh, fieldnames=COLS)
    w.writeheader()
    w.writerows(rows)
print(len(rows), 'rows written to', os.path.abspath(OUT))
