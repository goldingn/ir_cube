# Agbevo 2025 Fig. 2 (page 6, vector): bar ends and error bars read from the PDF drawing operators.
# Usage (in work/): python3 agbevo2025_fig2.py . agbevo2025_p6.svg   (svg from: pdftocairo -svg -f 6 -l 6 agbevo2025.pdf)
# The x axis (path 255): '0' tick at x = 208.750 pt, '100' tick at 523.547 pt, ticks every 10% (31.48 pt).
# Bars: filled rectangles, one path per colour (pink = Benin/Cove, green = Cameroon/Mibellon, orange = Cote d'Ivoire/M'be),
# each with a separate black outline path. Error bars: grey stroked paths, centre at the bar end, +- half-width.
import sys
sys.path.insert(0, sys.argv[1])
from svgpaths import load
from implied_n import cands
P = load(sys.argv[2])
X0, X100 = 208.750, 523.547
pct = lambda x: (x - X0) / (X100 - X0) * 100
cols = {'85.899353%': 'Benin (Cove)', '51.399231%': 'Cameroon (Mibellon)', '100%, 74.499512%': "Cote d'Ivoire (M'be)"}
groups = [(130, 170, 'PBO 4% + alpha-cypermethrin 0.05%'), (172, 212, 'PBO 4% + permethrin 0.75%'),
          (214, 254, 'alpha-cypermethrin 0.05%'), (256, 296, 'permethrin 0.75%')]
bars = []
for p in P:
    f = p['fill'] or ''
    for k, lab in cols.items():
        if f.startswith('rgb(' + k) and p['stroke'] in (None, ''):
            pts = [s for s in p['segs'] if s[0] in 'ML']
            for i in range(0, len(pts) - 1, 4):
                xs = [q[1][0] for q in pts[i:i + 4]]; ys = [q[1][1] for q in pts[i:i + 4]]
                if len(xs) < 4 or max(ys) < 130: continue        # skip the legend swatches (y ~ 115-121)
                bars.append(dict(site=lab, x1=max(xs), ymid=(min(ys) + max(ys)) / 2))
outline = []                                                       # black outline rectangles: right ends
for p in P:
    if (p['stroke'] or '') == 'rgb(0%, 0%, 0%)' and p['fill'] in (None, '', 'none'):
        for s in p['segs']:
            if s[0] in 'ML': outline.append(s[1])
eb = []
for p in P:
    if (p['stroke'] or '').startswith('rgb(34.89'):
        segs = p['segs']
        for i in range(len(segs) - 1):
            if segs[i][0] == 'M' and segs[i + 1][0] == 'L':
                (xa, ya), (xb, yb) = segs[i][1], segs[i + 1][1]
                if abs(ya - yb) < 1e-3 and abs(xa - xb) > 0.5:
                    eb.append((ya, xa, xb))
print('site,test,fill_end_pct,outline_end_pct,errorbar_centre_pct,ci_lo,ci_hi,halfwidth_pp,implied_counts_wald')
for b in sorted(bars, key=lambda b: b['ymid']):
    test = [g[2] for g in groups if g[0] <= b['ymid'] <= g[1]][0]
    ol = [q[0] for q in outline if abs(q[0] - b['x1']) < 0.05 and q[0] > X0 + 1]
    hits = [e for e in eb if abs(e[0] - b['ymid']) < 1.0]
    if hits:
        cen = hits[0][1]; lo = min(min(e[1], e[2]) for e in hits); hi = max(max(e[1], e[2]) for e in hits)
        p_, l, h = pct(cen), pct(lo), pct(hi); hw = (h - l) / 2
        c = cands(pct(b['x1']), round(hw, 1), tol=0.02, htol=0.051, nmin=40, nmax=200)
        ctext = ' or '.join('%d/%d' % (d, n) for d, n, _, _ in c) or 'none'
        print('%s,%s,%.3f,%.3f,%.3f,%.2f,%.2f,%.2f,%s' % (b['site'], test, pct(b['x1']), pct(ol[0]) if ol else float('nan'), p_, l, h, hw, ctext))
    else:
        print('%s,%s,%.3f,%.3f,,,,,' % (b['site'], test, pct(b['x1']), pct(ol[0]) if ol else float('nan')))
