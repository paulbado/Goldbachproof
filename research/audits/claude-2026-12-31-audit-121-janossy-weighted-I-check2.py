"""Claude audit check 2 (PR #121, 2026-12-31 12:00 UTC run).
Independent float recomputation of the free-marginal coarse certificate (ff45752/c05c452),
its band extension (3562ccd/ebe8cb2) and the cap-excess tradeoff (cde511a/44d45b2).
The three coefficient vectors of Z are copied from research/proposals/free-marginal-coarse-20261231.md.
Own code: own overlap expansion, own grid quadrature of E_PD(r) F_k, own Q_w(0) and L(t) integrals.
"""
import sys
from collections import defaultdict
from itertools import combinations_with_replacement, product
from math import comb, factorial, log
import numpy as np
from scipy.signal import fftconvolve

V = [[47,-6,-1,-14,-23,-17,2,12,5,-16,-21,3,-4,-4,4,10,6,-4,-12,-5,3,13,10,-2,-8,9,13,1,-9,2,-9],
     [49,-226,14,80,63,8,-26,-26,-21,-42,-3,71,90,53,27,23,19,-4,-33,-6,-46,-40,-21,-11,1,-33,-32,-13,4,-11,3],
     [-354,13,137,135,147,238,358,342,152,-163,-299,17,13,37,94,102,19,-104,-200,2,63,86,1,-128,-211,50,10,-129,-230,-79,-233]]
nb = 10; lo = 0.02; hi = 0.2499; dx = (hi - lo) / nb
right = [lo + (i + 1) * dx for i in range(nb)]
left = [lo + i * dx for i in range(nb)]
basis = [()] + [(i,) for i in range(nb)] + [u for u in combinations_with_replacement(range(nb), 2)
                                            if right[u[0]] + right[u[1]] < 0.25 - 1e-12]
assert len(basis) == 31
ok = True
def check(c, m):
    global ok
    print(('PASS ' if c else 'FAIL ') + m); ok = ok and c

# own expansion of Z = sum_v (sum_u v_u F_u / 1000)^2 into falling-factorial products
coef = defaultdict(float)
for v in V:
    for i, u in enumerate(basis):
        for j, z in enumerate(basis):
            if v[i] == 0 or v[j] == 0: continue
            cu = [u.count(k) for k in range(nb)]; cz = [z.count(k) for k in range(nb)]
            for ov in product(*[range(min(p, q) + 1) for p, q in zip(cu, cz)]):
                c = v[i] * v[j] / 1e6; idx = []
                for k in range(nb):
                    t = ov[k]; c *= comb(cu[k], t) * comb(cz[k], t) * factorial(t)
                    idx += [k] * (cu[k] + cz[k] - t)
                coef[tuple(idx)] += c
check(max(len(k) for k in coef) <= 4 and all(sum(right[i] for i in k) < 0.5 for k in coef),
      'all expanded terms have <=4 indices and right-endpoint sum < .5')

# grid measures prod dx/x with partial cells at bin edges
h = 1e-5; NG = int(0.5 / h) + 10
binarr = []
for l, r in zip(left, right):
    i0 = int(np.floor(l / h)); i1 = int(np.ceil(r / h))
    x = np.arange(i0, i1) * h
    a_ = np.maximum(x, l); b_ = np.minimum(x + h, r)
    binarr.append((i0, np.log(b_ / a_)))
cache = {}
def tup(u):
    if u in cache: return cache[u]
    if len(u) == 1: res = binarr[u[0]]
    else:
        s0, z = tup(u[:-1]); s1, w = binarr[u[-1]]
        z2 = fftconvolve(z, w); z2[z2 < 0] = 0; res = (s0 + s1, z2)
    cache[u] = res; return res

rgrid = np.arange(0, NG) * h
q = np.full(NG, coef.get((), 0.0))
for u, c in coef.items():
    if not u: continue
    s0, z = tup(u)
    cen = (s0 + np.arange(len(z)) + len(u) / 2) * h
    cum = np.concatenate([[0], np.cumsum(z)])
    # E_PD(r) F_u = mass with sum < r
    q += c * cum[np.searchsorted(cen, rgrid, side='left')]
q05 = coef.get((), 0.0) + sum(c * np.prod([log(right[i] / left[i]) for i in u]) for u, c in coef.items() if u)
print('q(.5) exact product form = %.8f (note upper .1087089191)' % q05)
check(abs(q05 - 0.10870891912786605) < 1e-4 and q05 <= 0.10870891912786605, 'q(.5)')
check(q.min() > -1e-9, 'q(r) >= 0 on grid (Z is a sum of squares): min %.2e' % q.min())

def qf(r): return np.interp(r, rgrid, q)
t = 0.14; A0 = 1000 / 1161; a = 379 / 1500; b = 223 / 600
def loss(wl, wu, nw=6000, nr=4000):
    ws = np.linspace(wl, wu, nw + 1); vals = np.zeros_like(ws)
    for i, w in enumerate(ws):
        H = 2 / (0.5 - w)
        if w <= 0.25:
            vals[i] = H * max(0.0, t - qf(w)); continue
        p = log(4 * w)
        # substitute r = (w-.25)(1-y^2)... use plain fine grid in r with 1/(w-r) smooth (w-r >= .25)
        rs = np.linspace(0, w - 0.25, nr + 1); kr = 1 / (w - rs)
        J = np.trapezoid(qf(rs) * kr, rs)
        Q0 = (qf(w) - J) / (1 - p)
        vals[i] = H * ((1 - p) * max(0.0, t - Q0) + np.trapezoid(np.maximum(0, t - qf(rs)) * kr, rs))
    return np.trapezoid(vals, ws)

L0 = loss(a, b)
mass = (q05 + L0) / t
print('L(.14) = %.8f (note upper .0093157394); mass bound %.6f (note .8430333)' % (L0, mass))
check(L0 <= 0.009315739393079123 + 2e-6 and mass < 0.84304, 'coarse mass bound')
gap = t * A0 - L0 - q05
print('gap t*A0-L-q = %.6f (note > .002561)' % gap)
for d1, d2, note in ((0, 0, .84304), (.003, .003, .85355), (.0048, .0048, .86056), (.01, 0, .85197)):
    m = (q05 + loss(a - d1, b + d2)) / t
    print('band [a-%.4f, b+%.4f]: mass %.6f (note < %.5f)' % (d1, d2, m, note))
    check(m < note, 'band row %.4f/%.4f' % (d1, d2))
thr = (t * A0 - q05) / L0
print('cap-inflation threshold (t*A0-q)/L = %.5f (note > 1.2749)' % thr)
check(thr > 1.2749 and (q05 + 1.27 * L0) / t < 0.861, 'inflation threshold and k=1.27 bound')

# max of Z over selected integer count patterns with sum n_i*left_i <= b
pts = []
def rec(n, s):
    i = len(n)
    if i == nb: pts.append(n); return
    for k in range(int(s / left[i] + 1e-12) + 1): rec(n + [k], s - k * left[i])
rec([], b)
def Zval(n):
    tot = 0
    for v in V:
        y = v[0]
        for c, u in zip(v[1:], basis[1:]):
            if len(u) == 1: tt = n[u[0]]
            elif u[0] == u[1]: tt = n[u[0]] * (n[u[0]] - 1)
            else: tt = n[u[0]] * n[u[1]]
            y += c * tt
        tot += y * y
    return tot / 1e6
zmax = max(Zval(n) for n in pts)
print('selected patterns %d, max Z %.6f (note 1010, 340.099022); TV lower %.3e' % (len(pts), zmax, 0.002561 / zmax))
check(len(pts) == 1010 and abs(zmax - 340.099022) < 1e-5, 'pattern budget and max Z')
print('ALL PASS' if ok else 'SOME FAIL')
sys.exit(0 if ok else 1)
