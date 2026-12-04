# Dump every <path> of a pdftocairo SVG with absolute coordinates (path transform applied;
# pdftocairo writes transforms on the path element or on enclosing <g> elements, both handled)
import re, sys
import xml.etree.ElementTree as ET
NS = '{http://www.w3.org/2000/svg}'
def mat(t):
    if not t: return (1,0,0,1,0,0)
    m = re.match(r'matrix\(([^)]*)\)', t)
    if m:
        return tuple(float(v) for v in re.split(r'[ ,]+', m.group(1).strip()))
    m = re.match(r'translate\(([^)]*)\)', t)
    if m:
        v = [float(x) for x in re.split(r'[ ,]+', m.group(1).strip())]
        return (1,0,0,1,v[0],v[1] if len(v)>1 else 0)
    raise ValueError(t)
def mul(A, B):  # A then B? returns A*B (apply B first, then A)
    a,b,c,d,e,f = A; g,h,i,j,k,l = B
    return (a*g+c*h, b*g+d*h, a*i+c*j, b*i+d*j, a*k+c*l+e, b*k+d*l+f)
def ap(M, x, y):
    a,b,c,d,e,f = M
    return (a*x+c*y+e, b*x+d*y+f)
def walk(el, M, out):
    M2 = mul(M, mat(el.get('transform')))
    tag = el.tag.replace(NS, '')
    if tag == 'path':
        d = el.get('d', '')
        toks = re.findall(r'[MLCZHVmlczhv]|-?[\d.]+(?:e-?\d+)?', d)
        segs, i, cmd, cur = [], 0, None, None
        while i < len(toks):
            t = toks[i]
            if t in 'MLCZ':
                cmd = t; i += 1
                if t == 'Z': segs.append(('Z',)); continue
            n = {'M':2,'L':2,'C':6}[cmd]
            v = [float(x) for x in toks[i:i+n]]; i += n
            pts = [ap(M2, v[k], v[k+1]) for k in range(0, n, 2)]
            segs.append((cmd,) + tuple(pts))
        out.append(dict(fill=el.get('fill'), stroke=el.get('stroke'), segs=segs, gfill=el.get('_gfill')))
    for ch in el:
        if tag == 'g' and el.get('fill') and ch.get('fill') is None:
            ch.set('_gfill', el.get('fill'))
        walk(ch, M2, out)
def load(fn):
    root = ET.parse(fn).getroot()
    out = []
    walk(root, (1,0,0,1,0,0), out)
    return out
if __name__ == '__main__':
    for k, p in enumerate(load(sys.argv[1])):
        col = p['fill'] if p['fill'] and p['fill'] != 'none' else ''
        st = p['stroke'] or ''
        if len(sys.argv) > 2 and not re.search(sys.argv[2], (col or '') + '|' + st): continue
        s = ' '.join(c[0] + ' ' + ' '.join('%.3f,%.3f' % q for q in c[1:]) for c in p['segs'])
        print(k, 'fill=' + col, 'stroke=' + st, s[:3000])
