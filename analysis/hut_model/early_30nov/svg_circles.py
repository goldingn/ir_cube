# Recover the circles of Churcher et al. 2024 Fig. 1A from the page's SVG:
# fit a circle to every cubic Bezier arc of the green fill paths (its two
# ends and midpoint), then cluster the fits
import re, sys, math, collections
svg = open(sys.argv[1]).read()
paths = re.findall(r'<path([^>]*)/>', svg)
green = []
for p in paths:
    fill = re.search(r'fill="rgb\(([\d.]+)%, ([\d.]+)%, ([\d.]+)%\)"', p)
    d = re.search(r' d="([^"]*)"', p)
    if not fill or not d or 'stroke=' in p:
        continue
    r, g, b = map(float, fill.groups())
    if g > r + 15 and g > b + 10:   # greens
        green.append(d.group(1))
print("green fill paths:", len(green), file=sys.stderr)
def circle(p1, p2, p3):
    (ax, ay), (bx, by), (cx, cy) = p1, p2, p3
    dd = 2 * (ax * (by - cy) + bx * (cy - ay) + cx * (ay - by))
    if abs(dd) < 1e-9:
        return None
    ux = ((ax*ax+ay*ay)*(by-cy) + (bx*bx+by*by)*(cy-ay) + (cx*cx+cy*cy)*(ay-by)) / dd
    uy = ((ax*ax+ay*ay)*(cx-bx) + (bx*bx+by*by)*(ax-cx) + (cx*cx+cy*cy)*(bx-ax)) / dd
    return ux, uy, math.hypot(ax-ux, ay-uy)
fits = []
for d in green:
    tokens = re.findall(r'[MCLZ]|-?[\d.]+', d)
    i, cur = 0, None
    while i < len(tokens):
        t = tokens[i]
        if t == 'M' or t == 'L':
            cur = (float(tokens[i+1]), float(tokens[i+2])); i += 3
        elif t == 'C':
            p = [cur] + [(float(tokens[i+1+2*j]), float(tokens[i+2+2*j])) for j in range(3)]
            mid = tuple(0.125*p[0][k] + 0.375*p[1][k] + 0.375*p[2][k] + 0.125*p[3][k] for k in range(2))
            c = circle(p[0], mid, p[3])
            # a true arc: the quarter points also on the circle
            if c:
                q = tuple(0.421875*p[0][k] + 0.421875*p[1][k] + 0.140625*p[2][k] + 0.015625*p[3][k] for k in range(2))
                if abs(math.hypot(q[0]-c[0], q[1]-c[1]) - c[2]) < 0.02 and c[2] < 40:
                    fits.append(c)
            cur = p[3]; i += 7
        else:
            i += 1
# cluster fits by centre and radius
clusters = []
for f in fits:
    for cl in clusters:
        if math.hypot(f[0]-cl[0][0], f[1]-cl[0][1]) < 0.3 and abs(f[2]-cl[0][2]) < 0.3:
            cl[1].append(f); break
    else:
        clusters.append([f, [f]])
print("arcs:", len(fits), "circles:", len(clusters), file=sys.stderr)
print("cx,cy,r,arcs")
for cl in clusters:
    xs = [f[0] for f in cl[1]]; ys = [f[1] for f in cl[1]]; rs = [f[2] for f in cl[1]]
    print("%.4f,%.4f,%.4f,%d" % (sum(xs)/len(xs), sum(ys)/len(ys), sum(rs)/len(rs), len(cl[1])))
