#!/usr/bin/env python3
"""Audit check 1 (Claude audit lane, 2026-12-31 20:00 UTC run) for PR #121 05266bd/9b310e0
(sieve-xizheng-shared-frontier-20261231).

Independent re-derivation, NOT a copy of the verifier:
 (a) Xi-Zheng coefficients re-derived symbolically from the delta-pairs quoted in the note
     (C = 2/delta, delta = 1 - t + min(pair)); switch points; continuity; domination of
     Iwaniec 8/(6-7t) on every band (exact rationals, linear endpoint test).
 (b) U_X(a) by scipy quadrature of the raw density and by my own partial fractions.
 (c) Rigorous re-certification of ALL 7200 cells (12 kappa x 2 kinds x 300 K-cells) with
     mpmath interval arithmetic, own breakpoint/envelope integration. Parameters (b,z,mu)
     at the two K-ends are read as DATA from the note's table (they are not proofs).
 (d) Triple cap c_max at K=1.67 (claim < .211) by root finding; narrow cohort (> .0569);
     layer-cake excess (> .0018247) in exact rationals.
 (e) Float re-optimisation of the frontier at the binding end K=1.67 (own Nelder-Mead),
     to see that every claim is below the optimum (sanity, not a proof).
Prints PASS/FAIL lines; exit code 1 on any FAIL.
"""
import sys
from fractions import Fraction as Fr
import sympy as sp
from mpmath import iv, mp, mpf, log as mlog, exp as mexp, findroot
from scipy.integrate import quad
from scipy.optimize import minimize
import math

iv.prec = 120
def I(x):
    """exact rational -> enclosing interval"""
    if isinstance(x, Fr):
        return iv.mpf(x.numerator) / iv.mpf(x.denominator)
    if isinstance(x, int):
        return iv.mpf(x)
    return x
FAILS = 0
def check(cond, msg):
    global FAILS
    print(('PASS ' if cond else 'FAIL ') + msg)
    if not cond:
        FAILS += 1

# ---------------- (a) Xi-Zheng algebra ----------------
t = sp.symbols('t', positive=True)
pairs = [((1 - sp.Rational(27, 16) * t, (1 - t) / 4), sp.Rational(1, 2), sp.Rational(32, 61)),
         ((sp.Rational(2, 3) - sp.Rational(25, 24) * t, sp.Rational(1, 3) - sp.Rational(5, 12) * t), sp.Rational(32, 61), sp.Rational(7, 13)),
         ((sp.Rational(3, 4) - sp.Rational(19, 16) * t, sp.Rational(3, 8) - t / 2), sp.Rational(7, 13), sp.Rational(4, 7))]
claimed = [8 / (5 - 5 * t), 32 / (32 - 43 * t), 24 / (16 - 17 * t), 48 / (40 - 49 * t), 16 / (11 - 12 * t), 32 / (28 - 35 * t)]
switch_claim = [sp.Rational(12, 23), sp.Rational(8, 15), sp.Rational(6, 11)]
k = 0
for (p1, p2), l, h in pairs:
    sw = sp.solve(sp.Eq(p1, p2), t)[0]
    check(sw == switch_claim[k] and l < sw < h, f'switch point {sw} inside [{l},{h})')
    # below switch: which of the pair is smaller?
    mid_lo = (l + sw) / 2; mid_hi = (sw + h) / 2
    lowbranch = p1 if p1.subs(t, mid_lo) < p2.subs(t, mid_lo) else p2
    highbranch = p1 if p1.subs(t, mid_hi) < p2.subs(t, mid_hi) else p2
    for br, C in ((lowbranch, claimed[2 * k]), (highbranch, claimed[2 * k + 1])):
        Cder = sp.simplify(2 / (1 - t + br))
        check(sp.simplify(Cder - C) == 0, f'C = 2/delta reproduces {C}')
    # continuity at the switch
    check(sp.simplify(claimed[2 * k].subs(t, sw) - claimed[2 * k + 1].subs(t, sw)) == 0, f'continuity at switch {sw}')
    k += 1
# continuity at regime borders 32/61 and 7/13 (my observation: the eta gaps are conservative only)
for a_, b_, x in ((claimed[1], claimed[2], sp.Rational(32, 61)), (claimed[3], claimed[4], sp.Rational(7, 13))):
    check(sp.simplify(a_.subs(t, x) - b_.subs(t, x)) == 0, f'continuity at regime border {x}')
CII = 240 / (184 - 217 * t)
check(sp.simplify(2 / (sp.Rational(23, 15) - sp.Rational(217, 120) * t) - CII) == 0, 'II: D=x^(23/15) q^(-217/120) gives 240/(184-217t)')
check(sp.solve(sp.Eq(CII, claimed[0]), t)[0] == sp.Rational(34, 67), 'II meets 8/(5-5t) at 34/67')
check(claimed[5].subs(t, sp.Rational(4, 7)) == 4 and (8 / (6 - 7 * t)).subs(t, sp.Rational(4, 7)) == 4, 'last Xi coefficient meets Iwaniec at 4/7 (both = 4)')
check(CII.subs(t, sp.Rational(1, 2)) < (8 / (6 - 7 * t)).subs(t, sp.Rational(1, 2)), f'II already beats Iwaniec at t=1/2: {float(CII.subs(t, sp.Rational(1,2))):.6f} < 3.2')

eta = Fr(1, 100000)
bands = [(Fr(1, 2), Fr(34, 67) - eta, 240, 184, 217), (Fr(34, 67) - eta, Fr(12, 23), 8, 5, 5),
         (Fr(12, 23), Fr(32, 61) - eta, 32, 32, 43), (Fr(32, 61) + eta, Fr(8, 15), 24, 16, 17),
         (Fr(8, 15), Fr(7, 13) - eta, 48, 40, 49), (Fr(7, 13) + eta, Fr(6, 11), 16, 11, 12),
         (Fr(6, 11), Fr(4, 7) - eta, 32, 28, 35)]
ok = True
for l, h, c, A, B in bands:
    for x in (l, h):
        ok &= (A - B * x > 0) and c * (6 - 7 * x) <= 8 * (A - B * x)
for b1, b2 in zip(bands, bands[1:]):
    ok &= b1[1] <= b2[0]
check(ok, 'bands disjoint, denominators positive, each Xi coefficient <= 8/(6-7t) on its band (exact)')

# ---------------- (b) U_X ----------------
def CX_float(x):
    for l, h, c, A, B in bands:
        if float(l) <= x <= float(h):
            return c / (A - B * x)
    return 8 / (6 - 7 * x)
def UX_quad(a):
    pts = sorted({0.5, a} | {float(l) for l, *_ in bands if float(l) < a} | {float(h) for _, h, *_ in bands if float(h) < a})
    return sum(quad(lambda x: (a - x) * CX_float(x) / x, p, q, epsabs=1e-14, epsrel=1e-13)[0] for p, q in zip(pts, pts[1:]))

def prim_iv(a, l, h, c, A, B):
    a, l, h = I(a), I(l), I(h)
    return c * ((a / A) * iv.log(h / l) + (iv.mpf(1) / B - a / A) * iv.log((A - B * h) / (A - B * l)))
def UX_iv(a):
    a = Fr(a)
    # Iwaniec 8/(6-7t) on the complement of the Xi bands within [1/2,a]
    segs = []  # (l,h,c,A,B)
    cur = Fr(1, 2)
    for l, h, c, A, B in bands:
        if l >= a:
            break
        if l > cur:
            segs.append((cur, min(l, a), 8, 6, 7))
        segs.append((l, min(h, a), c, A, B))
        cur = min(h, a)
    if cur < a:
        segs.append((cur, a, 8, 6, 7))
    tot = iv.mpf(0)
    for l, h, c, A, B in segs:
        if h > l:
            tot += prim_iv(a, Fr(l), Fr(h), c, A, B)
    return tot
for a in (0.55, 0.59413, 0.6266, 0.6666):
    q_ = UX_quad(a); Iv_ = UX_iv(Fr(str(a)))
    check(abs(q_ - float(Iv_.mid)) < 1e-11, f"U_X({a}) quad {q_:.12f} vs closed form {float(Iv_.mid):.12f}")
UI = lambda a: 8 * ((a / 6) * math.log(2 * a) + (1 / 7 - a / 6) * math.log((6 - 7 * a) / 2.5))
print(f'      U_I(.59413)={UI(.59413):.10f}  U_X(.59413)={UX_quad(.59413):.10f}')

# ---------------- (c) interval re-certification of all cells ----------------
def H_iv(K, z):
    C = 5 - I(K); z = I(z)
    return 12 * ((z / C) * iv.log(z) + ((1 - 2 * z / C) / 2) * iv.log((C - 2 * z) / (C - 2)))
def capint_iv(Hc, a, z, mu, beta, kind):
    # pieces of G(w) = max(0, a1 - d1 w, a2 - d2 w); exact rational breakpoints
    a1, d1 = (1 + beta) * Hc - z - 3 * beta * a, 1 + beta
    if kind == 'count':
        a2, d2 = Hc - z - mu, Fr(1)
    else:
        a2, d2 = (1 - mu) * Hc - z, 1 - mu
    lines = [(a1, d1), (a2, d2)]
    roots = [ai / di for ai, di in lines if ai > 0]
    if not roots:
        return iv.mpf(0), Fr(0)
    wmax = max(roots)
    pts = {Fr(0), wmax}
    if d1 != d2:
        x = (a1 - a2) / (d1 - d2)
        if 0 < x < wmax:
            pts.add(x)
    for r in roots:
        pts.add(r)
    pts = sorted(p for p in pts if 0 <= p <= wmax)
    tot = iv.mpf(0)
    for x, y in zip(pts, pts[1:]):
        m = (x + y) / 2
        best = max(lines + [(Fr(0), Fr(0))], key=lambda L: L[0] - L[1] * m)
        aa, dd = best
        if aa == 0 and dd == 0:
            continue
        X, Y = I(x), I(y)
        tot += 2 * (I(dd) * (Y - X) + (I(aa) - I(dd) / 2) * iv.log((iv.mpf(1) / 2 - X) / (iv.mpf(1) / 2 - Y)))
    return tot, wmax

data = {'count': [('0.001', '0.6265536', '0.9371646', '0.6743888', '0.6294941', '0.9382981', '0.6766874', '0.0774'), ('0.005', '0.6310257', '0.9389596', '0.674877', '0.6339845', '0.9401084', '0.6772171', '0.0726'), ('0.01', '0.6366951', '0.9412141', '0.6756182', '0.6396732', '0.9423826', '0.6780126', '0.0659'), ('0.015', '0.6424419', '0.9434856', '0.6765103', '0.6454355', '0.9446741', '0.6789615', '0.0587'), ('0.02', '0.6482548', '0.9457782', '0.6775594', '0.6512597', '0.9469869', '0.6800704', '0.0509'), ('0.025', '0.654122', '0.948095', '0.6787722', '0.6571339', '0.9493236', '0.6813456', '0.0425'), ('0.03', '0.6600317', '0.950438', '0.6801554', '0.6630464', '0.9516863', '0.6827943', '0.0336'), ('0.035', '0.6666', '0.9522431', '0.6816101', '0.6666', '0.9562471', '0.6848456', '0.024'), ('0.04', '0.6666', '0.9600715', '0.6844417', '0.6666', '0.9641951', '0.6878419', '0.0122'), ('0.042', '0.6666', '0.9632587', '0.6856783', '0.6666', '0.9674365', '0.6891463', '0.0067'), ('0.043', '0.6666', '0.9648655', '0.6863193', '0.6666', '0.969072', '0.6898215', '0.0038'), ('0.044', '0.6666', '0.9664816', '0.6869754', '0.6666', '0.9707177', '0.6905122', '0.0007')],
        'mass': [('0.001', '0.6258856', '0.9367605', '0.4185741', '0.6288295', '0.9378924', '0.4191066', '0.1259'), ('0.005', '0.6303667', '0.9385542', '0.4182818', '0.6333321', '0.9397033', '0.4188247', '0.1181'), ('0.01', '0.6360583', '0.9408137', '0.4179604', '0.6390473', '0.9419852', '0.4185167', '0.1074'), ('0.015', '0.6418404', '0.9430985', '0.4176881', '0.6448493', '0.9442931', '0.4182585', '0.0958'), ('0.02', '0.6477022', '0.945414', '0.417466', '0.650727', '0.9466322', '0.4180513', '0.0832'), ('0.025', '0.6536325', '0.9477643', '0.4172954', '0.656669', '0.9490061', '0.4178965', '0.0697'), ('0.03', '0.6596198', '0.9501524', '0.4171781', '0.6626638', '0.951418', '0.4177959', '0.0553'), ('0.035', '0.6666', '0.9517232', '0.4172771', '0.6666', '0.9557925', '0.4173956', '0.0397'), ('0.04', '0.6666', '0.9597513', '0.4162565', '0.6666', '0.9639622', '0.4164029', '0.0203'), ('0.042', '0.6666', '0.9630322', '0.4158723', '0.6666', '0.9673066', '0.4160286', '0.0112'), ('0.043', '0.6666', '0.9646889', '0.4156852', '0.6666', '0.969072', '0.4158461', '0.0064'), ('0.044', '0.6666', '0.966357', '0.4155012', '0.6666', '0.9706992', '0.4156666', '0.0014')]}
K0, K1, n = Fr(5, 3), Fr('1.67'), 300
UXcache = {}
cells_ok = 0; cells_bad = 0; maxw = Fr(0)
summary = {}
for kind, rows in data.items():
    for row in rows:
        kap, a0, z0, m0, a1_, z1, m1, claim = map(Fr, row)
        worst = None
        for i in range(n):
            lo = K0 + (K1 - K0) * Fr(i, n); hi = K0 + (K1 - K0) * Fr(i + 1, n)
            lam = Fr(i + 1, n)
            a = a0 + (a1_ - a0) * lam; z = z0 + (z1 - z0) * lam; mu = m0 + (m1 - m0) * lam
            s0 = hi - Fr(1, 2) + kap
            good = (Fr(1, 2) < a < Fr(2, 3)) and (s0 > z) and (2 * a > s0) and (3 * a > hi) and (0 < mu < 1) and z >= Fr('0.8')
            beta = (s0 - z) / (2 * a - s0)
            if a not in UXcache:
                UXcache[a] = UX_iv(a)
            cap, wm = capint_iv(hi, a, z, mu, beta, kind)
            maxw = max(maxw, wm)
            good &= wm < Fr('0.08')
            val = (I(lo) - iv.mpf(1) / 2 - I(z) - I(beta) * UXcache[a] - H_iv(hi, z) - cap) / I(mu)
            if good and val.a > I(claim).b:
                cells_ok += 1
            else:
                cells_bad += 1
            worst = float(val.a) if worst is None else min(worst, float(val.a))
        summary[(kind, float(kap))] = (worst, float(claim))
check(cells_bad == 0, f'interval re-certification: {cells_ok} cells pass, {cells_bad} fail; max support of G = {float(maxw):.5f} < .08')
for (kind, kap), (w, c) in sorted(summary.items()):
    print(f'      {kind:5s} kappa={kap:.3f}: rigorous cell minimum {w:.8f} > claim {c}')

# ---------------- (d) triple cap, narrow cohort, layer cake ----------------
mp.dps = 40
a = mpf('0.59413'); UXa = mpf(str(float(UX_iv(Fr('0.59413')).b)))
f = lambda c, K, aa=a: (3 * aa - K) * c + c / 2 - 1 + mexp(-c / 2)
cmax = findroot(lambda c: f(c, mpf('1.67')) - UXa, 0.2)
check(cmax < mpf('0.211'), f'Xi triple cap at K=1.67, a=.59413: c_max = {float(cmax):.6f} < .211')
# best a for the cap (my optimisation)
best = min(((findroot(lambda c: f(c, mpf('1.67'), mpf(aa)) - mpf(UX_quad(float(aa))), 0.2), aa) for aa in [0.585 + 0.0005 * j for j in range(40)]), key=lambda x: x[0])
print(f'      best a on grid: a={best[1]:.4f}, c_max={float(best[0]):.6f}')
narrow = Fr('0.306') - Fr('0.211') - 2 * Fr(str(float(iv.log(iv.mpf('0.5') / iv.mpf('0.4996')).b + 1e-15))) - Fr('0.001853') / Fr('0.0509')
check(narrow > Fr('0.0569'), f'narrow exact-double cohort {float(narrow):.8f} > .0569')
kap = [Fr(0)] + [Fr(r[0]) for r in data['count']]
hs = [Fr(r[7]) for r in data['count']]
lc = sum((kap[i + 1] - kap[i]) * hs[i] for i in range(len(hs)))
check(lc == Fr('0.0018247'), f'layer-cake sum of listed constants = {lc} (exact)')

# ---------------- (e) float re-optimisation at K = 1.67 ----------------
def H_f(K, z):
    C = 5 - K
    return 12 * ((z / C) * math.log(z) + ((1 - 2 * z / C) / 2) * math.log((C - 2 * z) / (C - 2)))
def cap_f(Hc, a, z, mu, beta, kind):
    G = lambda w: max(0.0, (1 + beta) * (Hc - w) - z - 3 * beta * a, (Hc - w - z - mu) if kind == 'count' else (1 - mu) * (Hc - w) - z)
    return quad(lambda w: G(w) * 2 / (0.5 - w), 0, 0.2, limit=200, points=[0.0, 0.01, 0.03, 0.05, 0.08])[0]
def bound_f(p, K, kap, kind):
    a, z, mu = p
    s0 = K - 0.5 + kap
    if not (0.5 < a <= 0.6666 and s0 > z and 2 * a > s0 and 0 < mu < 1 and 0.8 <= z < 1):
        return -1.0
    beta = (s0 - z) / (2 * a - s0)
    return (K - 0.5 - z - beta * UX_quad(a) - H_f(K, z) - cap_f(K, a, z, mu, beta, kind)) / mu
for kind in ('count', 'mass'):
    for row in data[kind][::3] + [data[kind][-1]]:
        kp = float(row[0]); p0 = [float(row[4]), float(row[5]), float(row[6])]
        r = minimize(lambda p: -bound_f(p, 1.67, kp, kind), p0, method='Nelder-Mead', options={'xatol': 1e-7, 'fatol': 1e-10, 'maxiter': 600})
        v = -r.fun
        check(v >= float(row[7]), f'opt at K=1.67 {kind} kappa={kp}: {v:.6f} >= claim {row[7]}')
print('\nRESULT:', 'ALL PASS' if FAILS == 0 else f'{FAILS} FAIL')
sys.exit(1 if FAILS else 0)
