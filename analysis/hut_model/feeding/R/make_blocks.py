# Experiment blocks: arms tested together, with a common untreated control (same huts, nights, season, species).
# Default: the data_v7 trial. Trials holding several experiments are split by hand (reasons in NOTES.md).
import os, csv
FD = os.path.join(os.environ.get('HUT_DIR', 'analysis/hut_model'), 'feeding')   # run from the repository root, or set HUT_DIR
arms = list(csv.DictReader(open(f'{FD}/data/arm_paper_map.csv')))
over = {}
def put(block, ids):
    for i in ids.split(): over[i] = block
put('dual_w20_agbevo2024', 'A27 D25 Q2 U54 G1 G2 G3 G4 G5 G6 G29 G30 G31')
put('dual_w20_fagbohoun2026_6m', 'A29 D27 G7 U55')
put('dual_w20_syme2023b_T1', 'A47 D45 Q46 U56')
put('dual_w20_syme2023b_T2', 'U77 Q63 A52 A53')
put('dual_w21_fagbohoun2026_24m', 'A30 D28 G8 U57')
put('dual_w21_syme2025', 'A48 D46 Q47 G27 G28 G39 U58')
put('dual_w22_kibondo_main', 'A31 D29 U59')
put('dual_w22_kibondo_design1', 'A32 D30 U60')
put('dual_w22_kibondo_design2', 'A33 D31 U61')
put('dual_w26_12m', 'A37 D35 Q26 G9 G11 G32 U65'); put('dual_w26_24m', 'A39 D37 Q28 G13 G15 G34 U66')
put('dual_w26_36m', 'A41 D39 Q30 G17 G19 G36 U67')
put('dual_w27_12m', 'A38 D36 Q25 G10 G12 G33 U68'); put('dual_w27_24m', 'A40 D38 Q27 G14 G16 G35 U69')
put('dual_w27_36m', 'A42 D40 Q29 G18 G20 G37 U70')
put('kweka2019_MAGNet_kweka2019', 'P56 P57 P58 U40')
put('kweka2019_MAGNet_tungu2021veeralin', 'Q54 Q55 U41')
put('Nash trial 10_gambiae', 'P12 U8'); put('Nash trial 10_funestus', 'P13 U9')
put('Nash trial 11_gambiae', 'P14 U10'); put('Nash trial 11_funestus', 'P16 U11')
import sys
extra = dict(x.split('=') for x in sys.argv[1:])   # arm=block overrides from the command line
over.update(extra)
w = csv.writer(open(f'{FD}/data/blocks.csv', 'w', newline='')); w.writerow(['arm_id', 'trial', 'block'])
for a in arms: w.writerow([a['arm_id'], a['trial'], over.get(a['arm_id'], a['trial'])])
print(len(arms), 'arms;', len(set(over.get(a['arm_id'], a['trial']) for a in arms)), 'blocks')
