"""Claude audit check 4 (PR #121): independent float recomputation of the refined
weighted-I certificates 145a315/8ed2a67/e3eea46 (weighted-I-refined-20261231.py,
weighted-I-joint-20261231.py).  The 215-term dual polynomial is read as DATA from the
note's verifier (line 7, via ast.literal_eval; the verifier itself is not executed here).
Different method from the notes: PD(w) exact count laws come from the Janossy density
prod(1/x_i) * Pr(rest has no point in [.05,.374)), with Dickman rho, no Newton
inversion; E p uses an FFT grid (h=1e-5) instead of exact integer convolution.
Usage: python3 -I check4.py <path to weighted-I-refined-20261231.py>
"""
import sys, ast
from fractions import Fraction as Q
from math import log, prod, factorial
import numpy as np
from scipy.signal import fftconvolve

src = open(sys.argv[1]).read().splitlines()
line = [l for l in src if l.startswith('dual = ')][0]
DUAL = ast.literal_eval(line[len('dual = '):])
EDGES = [Q(s) for s in ['0.05', '0.075', '0.10', '0.15', '0.20', '0.25', '0.30', '0.374']]
NB = 7; DEN = 10 ** 32
K0 = Q(5, 3); HH = Q(1, 2)
a_ = K0 - Q('1.414'); b_ = K0 - Q('1.295'); c_ = K0 - Q('1.43'); d_ = K0 - Q('1.28')
ok = True
def check(c, msg):
    global ok
    print(('PASS ' if c else 'FAIL ') + msg, flush=True); ok = ok and bool(c)

def pats(m):
    out = []
    def rec(n, s):
        if len(n) == NB:
            out.append(tuple(n)); return
        e = EDGES[len(n)]
        for k in range(int(s // e) + 1):
            rec(n + (k,), s - k * e)
    rec((), m); return out

terms = [(k[0], tuple(k[1]), v if k[0] == 'BV' else max(0, v)) for k, v in DUAL]
check(len(terms) == 215, 'dual has 215 terms')
cnt = {}
for kind, m, v in terms: cnt[kind] = cnt.get(kind, 0) + 1
print('term kinds', cnt, '(note: 63 BV, 125 BT upper, 27 partial BV)')
check(cnt.get('BV') == 63 and cnt.get('BTref') == 125 and cnt.get('partialBV') == 27, 'term kind counts')
neg = [(k, v) for k, v in DUAL if k[0] != 'BV' and v < 0]
print('negative non-BV multipliers clipped to 0:', len(neg))

def ff(n, m):
    r = 1
    for nj, mj in zip(n, m):
        if mj > nj: return 0
        for t in range(mj): r *= nj - t
    return r
def poly(n):
    return sum(v * ff(n, m) * (-1 if kind == 'partialBV' else 1) for kind, m, v in terms)

C = pats(K0); S = pats(b_)
check(len(C) == 58595 and len(S) == 81, 'pattern counts 58595 / 81 (%d / %d)' % (len(C), len(S)))
check(set(pats(K0 + Q(1, 1000))) == set(C) and set(pats(Q(1675, 1000) - Q(1, 10 ** 9))) == set(C), 'common pattern set stable for K < 1.675')
minp = min(poly(n) for n in C)
eta = max(Q(0), Q(-minp, DEN))
print('eta = %.17g (note .00000789892267895314)' % float(eta))
check(abs(float(eta) - 7.89892267895314e-06) < 1e-18, 'eta matches')

# ---- grid measures ----
h = 1e-5; NG = int(round(1 / h))
ef = [float(e) for e in EDGES]
binarr = []
for l, r in zip(ef, ef[1:]):
    i0, i1 = int(round(l / h)), int(round(r / h))
    x = np.arange(i0, i1) * h
    binarr.append((i0, np.log((x + h) / x)))
cache = {}
def tup(u):
    if u in cache: return cache[u]
    if len(u) == 1: r = binarr[u[0]]
    else:
        s0, z = tup(u[:-1]); s1, w = binarr[u[-1]]
        z2 = fftconvolve(z, w); z2[z2 < 0] = 0
        keep = NG - s0 - s1 + 5
        z2 = z2[:keep] if keep > 0 else z2[:1]
        r = (s0 + s1, z2)
    cache[u] = r; return r
def expand(m): return tuple(i for i, j in enumerate(m) for _ in range(j))
def centres(u):
    s0, z = tup(u); return (s0 + np.arange(len(z)) + len(u) / 2) * h, z

EP = 0.0
for kind, m, v in terms:
    c = v / DEN
    if kind == 'BV':
        assert sum(k * e for k, e in zip(m, EDGES[1:])) < HH
        EP += c * prod(log(ef[i + 1] / ef[i]) ** k for i, k in enumerate(m))
    elif kind == 'partialBV':
        s, z = centres(expand(m)); EP -= c * z[s < 0.5].sum()
    else:
        assert sum(k * e for k, e in zip(m, EDGES[1:])) < 1
        s, z = centres(expand(m))
        EP += c * (z * np.where(s < 0.5, 1.0, 2 / np.maximum(1 - s, 1e-12))).sum()
print('E p (float) = %.10f  (note certified upper .8192748554452607)' % EP, flush=True)

# ---- Dickman ----
du = 1e-4; U = np.arange(0, 9 + du / 2, du); rho = np.ones_like(U); j1 = int(round(1 / du))
for j in range(j1 + 1, len(U)):
    rho[j] = rho[j - 1] - du * (rho[j - 1 - j1] / U[j - 1] + rho[j - j1] / U[j]) / 2
check(abs(rho[2 * j1] - (1 - log(2))) < 1e-7 and abs(rho[3 * j1] - 0.0486083882911) < 1e-6, 'Dickman rho(2), rho(3)')
rho_f = lambda x: np.interp(x, U, rho)
EPS = 0.05; TOP = 0.374
WI = np.arange(int(round(0.2300 / h)), int(round(0.3900 / h)) + 1, 2); wgrid = WI * h
def pn(n):
    if sum(n) == 0:
        # no point in [.05,.374): either no point >= .05 at all, or exactly one point in [.374,w] (rest < .05)
        return rho_f(wgrid / EPS) + np.where(wgrid > TOP, np.log(np.maximum(wgrid, TOP) / TOP), 0.0)
    k = sum(n); s0, z = tup(expand(n)); fac = prod(factorial(j) for j in n)
    top = int(round(0.3900 / h))
    z = z[:max(1, top - s0 + 2)] / fac
    jj = np.arange(0, top + 2); x = (jj - k / 2) * h
    kap = np.where(x > 0, rho_f(np.maximum(x, 0) / EPS), 0.0)
    cv = fftconvolve(z, kap); idx = WI - s0
    return np.where((idx >= 0) & (idx < len(cv)), cv[np.clip(idx, 0, len(cv) - 1)], 0.0)
Sall = pats(d_ + Q(1, 1000))
PN = {n: pn(n) for n in Sall}
tot = sum(PN.values())
mask = (wgrid >= float(c_)) & (wgrid <= float(d_) + 0.001)
check(np.abs(tot[mask] - 1).max() < 3e-4, 'sum_n p_n(w)=1 on [c,d+.001]: max dev %.2e' % np.abs(tot[mask] - 1).max())
Hw = 2 / (0.5 - wgrid)
def integ(f, lo, hi):
    sel = (wgrid >= lo - 1e-12) & (wgrid <= hi + 1e-12); x = wgrid[sel]; y = f[sel]
    return np.trapezoid(y, x) + y[0] * (x[0] - lo) + y[-1] * (hi - x[-1])
AN = {n: poly(n) / DEN + float(eta) for n in Sall}
check(min(AN.values()) >= 0, 'A = p + eta >= 0 on relevant patterns')
def loss(lo, hi, alpha, K, pset):
    f = Hw * sum(PN[n] * np.maximum(0, alpha * (K - wgrid) - AN[n]) for n in pset)
    return integ(f, lo, hi)
base = EP + float(eta)
for dK, note in ((0.0, 1.150681647249395), (0.001, 1.159218769189033)):
    K = 5 / 3 + dK
    l = loss(float(a_) + dK, float(b_) + dK, 1.0, K, pats(b_ + Q(dK).limit_denominator(10 ** 6)))
    tw = base + l
    print('B_I dK=%.3f: loss %.7f total %.7f (note certified %.12f); 7/6+dK-total=%.6f' % (dK, l, tw, note, K - 0.5 - tw), flush=True)
    check(tw < note, 'float value below certified bound dK=%g' % dK)
# joint (C): alpha_I = 1 on [a,b], alpha=.1 on R=[c,a] and L=[b,d]
K = 5 / 3
lI = loss(float(a_), float(b_), 1.0, K, pats(b_))
lR = loss(float(c_), float(a_), 0.1, K, pats(a_))
lL = loss(float(b_), float(d_), 0.1, K, pats(d_))
tj = base + lI + lR + lL
print('joint: I %.7f R %.7f L %.7f total %.7f (note certified 1.161343311489120; losses .33147670 .00295626 .00762760)' % (lI, lR, lL, tj))
check(tj < 1.161343311489120, 'joint float value below certified bound')
print('ALL PASS' if ok else 'SOME FAIL'); sys.exit(0 if ok else 1)
