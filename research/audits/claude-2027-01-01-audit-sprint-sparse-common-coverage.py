#!/usr/bin/env python3
"""Independent audit checks for sprint commits 5ac6633..ac53163
(omega-poly07-sparse-common, coverage 04/05/06-07, failed-slot audit 53106682036).
Reimplemented from the statements; does not import or reuse the author script.
Prints PASS/FAIL per item and 'ALL PASS (k items)' at the end."""
import math, random, time, sys
from fractions import Fraction as Fr
import numpy as np
import mpmath as mp
import sympy as sp

mp.mp.dps = 40
T0 = time.time()
results = []
def check(name, ok, info=""):
    results.append(bool(ok))
    print(("PASS" if ok else "FAIL"), "-", name, ("| " + info if info else ""))

def sieve(n):
    a = np.ones(n + 1, dtype=bool); a[:2] = False
    for p in range(2, int(n ** .5) + 1):
        if a[p]: a[p * p::p] = False
    return np.nonzero(a)[0]

PR = sieve(10 ** 7)

# ---------------- omega-poly07: fixed-radius sparse bound ----------------
th, gam, r = Fr(9074, 10000), Fr(1, 10000), Fr(100001, 100000)
delta = Fr(4, 100000)
a_exp = 2 * th - 1

def setup(Y, rr=1.0, theta=0.9074):
    L = math.log(Y)
    ells = [int(p) for p in PR[(PR > 2) & (PR <= Y)]]
    qs = [int(q) for q in PR[(PR > 2) & (PR > math.sqrt(Y / rr)) & (PR <= Y ** theta)]]
    return L, ells, qs

# 1. Fourier identity Z(N)=F(N)-C = sum_q t_q/q sum_{a!=0} S(a/q) e(aN/q)   (exact, floating)
ok = True; maxerr = 0
for Y in (211, 1009, 2003):
    L, ells, qs = setup(Y)
    m = len(ells); el = np.array(ells, dtype=float)
    SQ = {q: np.exp(-2j * np.pi * np.outer(np.arange(1, q), el) / q).sum(axis=1) / m for q in qs}
    C = sum(math.log(q) / L / q for q in qs)
    for N in random.Random(Y).sample(range(1, Y * Y), 20):
        F = sum(math.log(q) / L * sum(1 for l in ells if (N - l) % q == 0) / m for q in qs)
        Zf = 0j
        for q in qs:
            aa = np.arange(1, q)
            Zf += math.log(q) / L / q * (SQ[q] * np.exp(2j * np.pi * aa * N / q)).sum()
        maxerr = max(maxerr, abs(F - C - Zf))
check("poly07 Fourier identity Z=F-C (primitive modes only, prime q), 60 heights", maxerr < 1e-9, f"max err {maxerr:.1e}")

# 2. inequality (2) and intermediate Cauchy step on actual exceptional sets, small Y
ok2 = True; info = []
for Y, dl in ((211, .05), (401, .03), (1009, .02)):
    L, ells, qs = setup(Y, rr=1.00001)
    m = len(ells); el = np.array(ells, dtype=float)
    t = {q: math.log(q) / L for q in qs}
    C = sum(t[q] / q for q in qs)
    Ns = np.arange(1, Y * Y + 1)
    Fv = np.zeros(len(Ns))
    for q in qs:
        cnt = np.bincount(np.array(ells) % q, minlength=q)
        Fv += t[q] * cnt[Ns % q] / m
    Z = Fv - C
    E = Ns[np.abs(Z) >= dl]; s = len(E); sig = np.sign(Z[np.abs(Z) >= dl])
    A = 0.0
    for q in qs:
        aa = np.arange(1, q)
        S = np.exp(-2j * np.pi * np.outer(aa, el) / q).sum(axis=1) / m
        A += t[q] / q * (np.abs(S) ** 2).sum()
    D0 = sum(t.values())
    second = sum(t[q] * (np.bincount(E % q, weights=sig, minlength=q) ** 2).sum() for q in qs)
    lhs = (sig * Z[np.abs(Z) >= dl]).sum() ** 2
    ok2 &= s > 0 and lhs <= A * second * (1 + 1e-12) and (dl * s) ** 2 <= A * (s * D0 + 2 * s * (s - 1))
    info.append(f"Y={Y}: s={s}")
check("poly07 Cauchy step and (2) delta^2 s^2 <= A(s D0+2s(s-1)) on real exceptional sets", ok2, ", ".join(info))

# 3. collision weight sum_{q|Delta} t_q <= log|Delta|/L <= 2, exhaustive small
ok3 = True
for Y in (101, 307):
    L, ells, qs = setup(Y, rr=1.00001)
    for D in range(1, Y * Y):
        w = sum(math.log(q) for q in qs if D % q == 0) / L
        if w > math.log(D) / L + 1e-12 or w > 2: ok3 = False; break
check("poly07 sum_{q|Delta} t_q <= log|Delta|/L <= 2 (all 1<=Delta<Y^2, Y=101,307)", ok3)

# 4. MV large sieve per dyad: sum |S(a/q)|^2 <= (floor Y + 4D^2 - 1)/m <= 6D^2/m
ok4 = True; worst = 0
for Y in (500, 2000, 6000):
    L, ells, qs = setup(Y, rr=2.0, theta=1.0)
    m = len(ells); el = np.array(ells, dtype=float)
    D = math.sqrt(Y / 1.00001)
    while D <= Y ** 0.9074:
        tot = 0.0
        for q in [q for q in qs if D <= q < 2 * D]:
            aa = np.arange(1, q)
            tot += (np.abs(np.exp(-2j * np.pi * np.outer(aa, el) / q).sum(axis=1) / m) ** 2).sum()
        bound = (math.floor(Y) + 4 * D * D - 1) / m
        worst = max(worst, tot / bound)
        ok4 &= tot <= bound and bound <= 6 * D * D / m
        D *= 2
check("poly07 MV large-sieve dyad bound and (Y+4D^2)/m <= 6D^2/m for D>=sqrt(Y/r)", ok4, f"max ratio {worst:.3f}")

# 5. sufficient condition at L>=1e9 (direct, and the author's u^4/24 route)
L9 = mp.mpf(10) ** 9
direct = 96 * L9 * mp.e ** (-(1 - mp.mpf('0.9074')) * L9)
route = Fr(2304) / (Fr(9, 100) ** 4 * Fr(10) ** 27)
check("poly07 96 L e^{-(1-theta)L} <= delta^2 at L=1e9 (direct and via e^u>=u^4/24)",
      direct < mp.mpf(delta.numerator) ** 2 / delta.denominator ** 2 and route < delta ** 2 and Fr(9, 100) < 1 - th,
      f"route {float(route):.2e} < {float(delta**2):.1e}")
check("poly07 s <= 96 delta^-2 Q^2/Y = 6e10 Y^.8148", Fr(96) / delta ** 2 == 6 * 10 ** 10 and a_exp == Fr(8148, 10000))
# constant chain A<=12Q/m, m>=Y/(2L), D0<2Q/L => s <= 2 A D0/delta^2 <= 96 Q^2/(Y delta^2)
check("poly07 constant chain 2*(24LQ/Y)*(2Q/L)=96 Q^2/Y and 2*6=12, 1.01624<2", 2 * 24 * 2 == 96 and 2 * 6 == 12)

# 6. sanity of explicit prime bounds used (finite range only; not a proof)
xs = np.unique(np.concatenate([np.arange(17, 10 ** 5), np.geomspace(1e5, 1e7 - 1, 4000).astype(int)]))
pi = np.searchsorted(PR, xs, side='right')
lg = np.log(xs)
ok6 = np.all(pi > xs / lg) and np.all(pi < xs / lg * (1 + 1.5 / lg))
cth = np.cumsum(np.log(PR.astype(float)))
ok6 &= np.all(cth < 1.01624 * PR)
check("RS (3.5) pi(x)>x/log x, (3.2) pi(x)<x/log x(1+3/(2log x)), theta(x)<1.01624x on x<=1e7 (sanity)", ok6)

# 7. elementary Mertens |sum_{3<=p<=x} log p/p - log x| <= 7 (finite sanity) and its constant chain
cs = np.cumsum(np.log(PR[1:].astype(float)) / PR[1:])
xx = PR[1:].astype(float)
dev = max(np.max(np.abs(cs - np.log(xx))), np.max(np.abs(np.concatenate([[0], cs[:-1]]) - np.log(xx - 1))))
lowc = -(1 + math.log(2) + 4 + math.log(2) / 2)
check("harmonic05 Mertens |sum log p/p - log x|<=7 (x<=1e7) and chain [-(1+log2+4+log2/2), 2] in [-7,7]",
      dev < 7 and lowc > -7 and 2 * (mp.zeta(1.5) - 1) < 4, f"max dev {dev:.3f}, chain low {lowc:.3f}")

# 8. transfer constants
Lj = Fr(10 ** 9)
rlog = Fr(mp.nstr(mp.log(mp.mpf('1.00001')), 20))
Cj = (th - Fr(1, 2) + Fr(1, 2) * rlog / Lj) + 14 / Lj
check("poly07 C_j <= theta-.5 + .5 log r/L + 14/L <= theta-.5+15/L", Cj <= th - Fr(1, 2) + 15 / Lj)
mu = (1 + Fr(3, 2) / Lj) * (th - Fr(1, 2) + 15 / Lj)
check("poly07 mu_j/Y_j <= (1+3/(2L))(theta-.5+15/L) <= theta-.5+17/L", mu <= th - Fr(1, 2) + 17 / Lj)
g1 = (th - Fr(1, 2) + gam) / r - (th - Fr(1, 2))
check("poly07 (theta-.5+gamma)/r-(theta-.5) > .000095; minus 17/L > .00009; /2 > 4e-5",
      g1 > Fr(95, 10 ** 6) and g1 - 17 / Lj > Fr(9, 10 ** 5) and Fr(9, 10 ** 5) / 2 > delta, f"{float(g1):.9f}")
check("poly07 m L <= pi(Y) L < Y(1+3/(2L)) < 2Y at L>=1e9", 1 + Fr(3, 2) / Lj < 2)
check("poly07 X>=exp(2e9), eps<=1/3 => log U>=1e9 and N<=Y_j^2",
      Fr(2 * 10 ** 9) / 2 >= 10 ** 9 and all(Fr(1) / (2 - e) >= Fr(1, 2) for e in (Fr(1, 100), Fr(1, 3))))

# 9. geometric summation
A = mp.mpf('0.8148'); R = mp.mpf('1.00001')
one_minus = 1 - R ** (-A)
check("poly07 1-r^-a >= a(r-1)/r (MVT, stronger than a(r-1)/r^(1+a)) > 7e-6",
      one_minus >= A * (R - 1) / R and A * (R - 1) / R ** (1 + A) > mp.mpf('7e-6'), mp.nstr(one_minus, 8))
coef = R ** A * mp.mpf(2) ** (mp.mpf('0.6') * A)
total = 6e10 * coef / one_minus
check("poly07 r^a 2^{.6a} < 2 and 6e10 r^a 2^{.6a}/(1-r^-a) < 2e16; .6a=.48888",
      coef < 2 and total < 2e16 and Fr(3, 5) * a_exp == Fr(48888, 10 ** 5), f"coef {mp.nstr(coef,8)}, total {mp.nstr(total,5)}")
# explicit partial-sum test of the geometric bound in log scale
ok9 = True
for lu, lv in ((1e9, 1e9 + 0.5), (1e9, 1e9 + 0.05), (5.0, 9.0)):
    U, V = mp.e ** lu, mp.e ** lv
    J = int(mp.floor(mp.log(V / U) / mp.log(R)))
    ssum = mp.fsum((R * U * R ** j) ** A for j in range(J + 1))
    ok9 &= ssum <= (R * V) ** A / one_minus
check("poly07 sum_j Y_j^a <= (rV)^a/(1-r^-a) on explicit grids", ok9)

# 10. cells cover [U,V] and window/label inclusion (exact integer check, small scale)
ok10 = True
def cap(P, theta=th):  # floor P^theta exactly
    lo, hi = 0, P + 1
    while hi - lo > 1:
        mid = (lo + hi) // 2
        if mid ** theta.denominator <= P ** theta.numerator: lo = mid
        else: hi = mid
    return lo
prs = [int(p) for p in PR[(PR > 2) & (PR < 20000)]]
for Pj in (997, 1500, 4000):
    rr = Fr(11, 10); Yj = int(Pj * rr)
    cY = cap(Yj); big = {q for q in prs if q * q > Pj and q <= cY}
    for P in range(Pj, Yj + 1, 7):
        cP = cap(P); small = {q for q in prs if q * q > P and q <= cP}
        ok10 &= small <= big
check("poly07 q-window (sqrt P, P^theta] inside (sqrt P_j, Y_j^theta] for P in [P_j,Y_j]", ok10)

# 11. F-tail attachment
K, TH = sp.symbols('K theta', real=True)
G = K - TH - 4 * sp.log((6 - K - 3 * TH) / (3 - K))
G2 = sp.simplify(sp.diff(G, K, 2))
ok11 = all(G2.subs({TH: sp.Rational(9074, 10000), K: k}).evalf() < 0 for k in np.linspace(5 / 3, 2, 41))
G2ex = sp.simplify(G2 - (4 / (6 - K - 3 * TH) ** 2 - 4 / (3 - K) ** 2))
check("poly07 G_F'' = 4/(6-K-3th)^2 - 4/(3-K)^2 < 0 (concave) on [5/3,2]", ok11 and G2ex == 0)
def lower(k, theta=th):
    x = 3 * (1 - theta) / (3 - k)
    return k - theta - 4 * sum((-1) ** (j + 1) * x ** j / j for j in range(1, 8)), x
l1, x1 = lower(Fr(5, 3)); l2, x2 = lower(Fr(2))
check("poly07 seven-term rational lower bounds G_F(5/3)>.00224199, G_F(2)>.11202637",
      0 < x1 < 1 and 0 < x2 < 1 and l1 > Fr(224199, 10 ** 8) and l2 > Fr(11202637, 10 ** 8), f"{float(l1):.10f}, {float(l2):.10f}")
Gt = lambda k, theta: k - theta - 4 * mp.log((6 - k - 3 * theta) / (3 - k))
true1 = Gt(mp.mpf(5) / 3, mp.mpf('0.9074'))
check("poly07 true G_F(5/3) (mpmath) >= rational bound and G_F - .002 - gamma > .00014",
      true1 >= mp.mpf(l1.numerator) / l1.denominator and true1 - mp.mpf('0.0021') > mp.mpf('0.00014'), mp.nstr(true1, 12))
ts = mp.findroot(lambda x: Gt(mp.mpf(5) / 3, x) - mp.mpf('0.002'), 0.907)
check("poly07 root theta*=.90736223644, exponent .6(2theta*-1)=.488834684",
      abs(ts - mp.mpf('0.90736223644')) < 1e-10 and abs(mp.mpf('0.6') * (2 * ts - 1) - mp.mpf('0.488834684')) < 1e-9, mp.nstr(ts, 13))
old = Gt(mp.mpf(5) / 3, mp.mpf('0.9076')); lold, _ = lower(Fr(5, 3), Fr(9076, 10000))
check("parent omega-factorable: theta=.9076 seven-term lower bound .00353193 (<= true value), exponent .6*.8152=.48912",
      abs(lold - Fr(353193, 10 ** 8)) < Fr(1, 10 ** 8) and mp.mpf(lold.numerator) / lold.denominator <= old and Fr(3, 5) * Fr(8152, 10 ** 4) == Fr(48912, 10 ** 5), f"rational {float(lold):.9f}, true {mp.nstr(old, 9)}")

# ---------------- cost envelopes quoted in coverage 04 (angular04) ----------------
KK = mp.mpf(5) / 3
CH = lambda t: 12 / (5 - KK - 2 * t)
CMV = lambda t: 2 / (1 - t)
CF = lambda t: 12 / (6 - KK - 3 * t)
def CP(t):
    for k in range(2, 7):
        if mp.mpf(k) / (k + 2) <= t <= mp.mpf(k + 1) / (k + 3):
            return 2 / ((k - (k + 1) * t) / (k - 1) + t / k)
    return mp.inf
def integ(f, brk):
    return mp.quad(f, brk)
brk = [0.5, 5 / 9., 0.6, 2 / 3., 5 / 7., 0.75, 1]
c_mvh = integ(lambda t: min(CH(t), CMV(t)), brk)
c_f = integ(lambda t: min(CH(t), CMV(t), CF(t)), brk)
c_p = integ(lambda t: min(CH(t), CMV(t), CP(t)) if t <= 0.75 else min(CH(t), CMV(t)), brk)
c_fp = integ(lambda t: min(CH(t), CMV(t), CF(t), CP(t)) if t <= 0.75 else min(CH(t), CMV(t), CF(t)), brk)
check("cost MV+H++ at K=5/3 exact 8 log(3/2)=3.2437209; quoted 3.243762531938 is a valid upper Riemann sum (gap <5e-5)", abs(c_mvh - 8 * mp.log(1.5)) < 1e-12 and 0 < mp.mpf('3.243762531938') - c_mvh < 5e-5, mp.nstr(c_mvh, 13))
check("cost Prop F profile exact 2log(9/8)+4log2=3.0081548; quoted 3.008196460464 is a valid upper sum (gap <5e-5)", abs(c_f - (2 * mp.log(mp.mpf(9) / 8) + 4 * mp.log(2))) < 1e-12 and 0 < mp.mpf('3.008196460464') - c_f < 5e-5, mp.nstr(c_f, 13))
check("cost with provisional Pouly cap 3.0348581 (<3.035, quoted right-sum 3.034858122505 is an upper sum)", mp.mpf('3.0348') < c_p < mp.mpf('3.034858122505'), mp.nstr(c_p, 12))
check("cost with Pouly + full-range F profile 2.86446 (<2.865)", mp.mpf('2.8644') < c_fp < mp.mpf('2.864465330718'), mp.nstr(c_fp, 12))
check("budget: 7/6 far below all profiles (no closure)", min(c_mvh, c_f, c_p, c_fp) > mp.mpf(7) / 6 * 2)

# ---------------- coverage 04/05/06-07 arithmetic ----------------
c, h = Fr(71, 1000), Fr(1855, 100000)
a = (Fr(1, 10) - c) / 3; area = 3 * (h - a) ** 2 / 2; muh = c * h - h * h / 2
fac = 1 + (Fr(11475, 10 ** 7) - muh) / area
check("cov04 Maynard-III ideal uncovered area .00011837, mu=.00114499875, factor <1.022",
      abs(area - Fr(118370416666, 10 ** 15)) < Fr(1, 10 ** 15) and muh == Fr(114499875, 10 ** 11) and fac < Fr(1022, 1000), f"{float(fac):.5f}")
pairs = {'.52465': (Fr(2465, 10 ** 5), '.0493', '.02958'), '.51855': (Fr(1855, 10 ** 5), '.0371', '.02226'),
         'h05 .02408': (Fr(2408, 10 ** 5), '.04816', '.028896'), '.5238': (Fr(238, 10 ** 4), '.0476', '.02856'),
         '.52348': (Fr(2348, 10 ** 5), '.04696', '.028176'), 'arith07 h=.03': (Fr(3, 100), '.06', '.036')}
check("cov04/05/06-07 sparse exponents 2h (fixed) and 6h/5 (moving) for all quoted cutoffs",
      all(2 * hh == Fr(f2) and Fr(6, 5) * hh == Fr(f3) for hh, f2, f3 in pairs.values()))
check("cov05 harmonic05 U_grid = U - 1e-7 (.0014484/.0011474); addendum h=.02408 uses U-1e-6 (.001421), mu=.0014197568",
      Fr('.0014485') - Fr(1, 10 ** 7) == Fr('.0014484') and Fr('.0011475') - Fr(1, 10 ** 7) == Fr('.0011474')
      and Fr('.001422') - Fr(1, 10 ** 6) == Fr('.001421') and Fr(71, 1000) * Fr(2408, 10 ** 5) - Fr(2408, 10 ** 5) ** 2 / 2 == Fr('.0014197568')
      and Fr('.001421') - Fr('.0014197568') - Fr('.00000013') > Fr('.0000011'))
check("cov04 arith04 integrated charges .060607920138889 < .072, .045 < .144 = 2*.072",
      Fr('.06060792013888889') < Fr('.072') and Fr('.045') < 2 * Fr('.072') and round(0.06060792013888889, 15) == 0.060607920138889)

# ---------------- failed-slot audit / campaign cost arithmetic ----------------
runs = [Fr('1.463318'), Fr('1.908486'), Fr('1.545568'), Fr('2.158418')]
astra = Fr((90000 + 2000) * 8 + 22000 * 40, 10 ** 6); sol = Fr((90000 + 2000) * 2 + 22000 * 10, 10 ** 6)
check("cost metadata sum 7.075790 (12 calls)", sum(runs) == Fr('7.075790'))
check("script guards: astra 1.616, sol .404, worst_total 14*(2*1.616+.404)=50.904",
      astra == Fr('1.616') and sol == Fr('.404') and 14 * (2 * astra + sol) == Fr('50.904'))
check("audit 53106682036: 7.075790+2*1.616=10.307790; 14/42 calls; 9 slots -> 27 calls, guard 32.724; 5+9=14 slots",
      sum(runs) + 2 * astra == Fr('10.307790') and 12 + 2 == 14 and 14 * 3 == 42 and 9 * 3 == 27
      and 9 * (2 * astra + sol) == Fr('32.724') and 5 + 9 == 14)

n = len(results); passed = sum(results)
print(f"elapsed {time.time() - T0:.1f}s")
if passed == n:
    print(f"ALL PASS ({n} items)")
else:
    print(f"{n - passed} FAIL of {n} items"); sys.exit(1)
