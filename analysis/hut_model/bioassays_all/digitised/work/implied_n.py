# For a bar value p (%) and error-bar half-width hw (pp), list (d, n) with d/n within tol of p
# and Wald half-width 1.96*sqrt(q(1-q)/n) within htol of hw
import sys, math
def cands(p, hw, tol=0.03, htol=0.06, nmin=20, nmax=200):
    out = []
    for n in range(nmin, nmax + 1):
        for d in range(0, n + 1):
            q = d / n
            if abs(100 * q - p) <= tol:
                w = 100 * 1.96 * math.sqrt(q * (1 - q) / n)
                if abs(w - hw) <= htol:
                    out.append((d, n, round(100 * q, 3), round(w, 3)))
    return out
if __name__ == '__main__':
    for line in sys.stdin:
        lab, p, hw = line.strip().split(',')
        print(lab, p, hw, cands(float(p), float(hw)))
