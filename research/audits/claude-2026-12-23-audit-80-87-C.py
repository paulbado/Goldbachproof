#!/usr/bin/env python3
"""Claude Code audit, 2026-12-23: PR #86 (cycle-4 prime-pair rectangle) and PR #87 (AP3 triple sieve).
Independent recomputation of every scalar claim. Exact rationals where possible."""
from fractions import Fraction as Fr
from math import log, ceil
import itertools, random

ok = True
def check(name, cond, val=""):
    global ok
    ok &= bool(cond)
    print(("PASS " if cond else "FAIL ") + name + (f"  [{val}]" if val != "" else ""))

print("=== PR #86 ===")
Klo, Khi = Fr(5, 3), Fr(167, 100)
t0, t1, u0, u1 = Fr(1, 2), Fr(545, 1000), Fr(86, 100), Fr(92, 100)
xi = Fr(1, 10000)
v = Khi - 1 + xi                       # worst v = .6701
check("beta range [.20167,.31]", Klo - t1 - u1 > Fr(2016, 10000) and Khi - t0 - u0 == Fr(31, 100),
      float(Klo - t1 - u1))
# (5) grouping case: x>=.59, a>=.20, m=3, s=.045
x, a, m, s = Fr(59, 100), Fr(20, 100), 3, Fr(45, 1000)
e2 = max(v - x, 0) - 2 * s; e3 = v / 2 - x + max(v - m * a, 0) + (2 * m - 2) * s
check("grouping entries -.0099, -.00485", e2 == Fr(-99, 10000) and e3 == Fr(-485, 100000), (float(e2), float(e3)))
check("first-crossing: .18 <= u-.671 for u>=.86", Fr(18, 100) <= u0 - Fr(671, 1000))
check("Mobius trunc u/5 < u-.671 on [.86,.92]", all(u / 5 < u - Fr(671, 1000) for u in (u0, u1)))
check("at most four large factors: 5(u-.671)>u", 5 * (u0 - Fr(671, 1000)) > u0)
check("one factor: u-.09 > v+.0001 (rapid decay)", u0 - Fr(9, 100) > v + Fr(1, 10000))
two = Fr(1, 10000) + (v - Fr(77, 100)) / 2
check("two factors: Holder exponent < 0", two < 0, float(two))
check("longer poly K-u > v", Klo - u1 > v, float(Klo - u1))
# three factors, a in [u-.671, u/3], x=u-a, m=3, s=.052 ; scan u and a densely
worst2 = worst3 = Fr(-10)
for i in range(61):
    u = u0 + (u1 - u0) * i / 60
    lo, hi = u - Fr(671, 1000), u / 3
    if lo > hi: continue
    for j in range(101):
        aa = lo + (hi - lo) * j / 100
        xx = u - aa
        worst2 = max(worst2, max(v - xx, 0) - Fr(104, 1000))
        worst3 = max(worst3, v / 2 - xx + max(v - 3 * aa, 0) + 4 * Fr(52, 1000))
check("three factors: max 2nd entry < -.0072", worst2 < Fr(-72, 10000), float(worst2))
check("three factors: max 3rd entry <= -.02485", worst3 <= Fr(-2485, 100000), float(worst3))
x4, a4 = 3 * u0 / 4, Fr(189, 1000)
f2 = v - x4 - Fr(40, 1000); f3 = v / 2 - x4 + max(v - 4 * a4, 0) + 6 * Fr(20, 1000)
check("four factors: -.0149, -.18995", f2 == Fr(-149, 10000) and f3 == Fr(-18995, 100000), (float(f2), float(f3)))
# Heath-Brown k=6 savings, Z>=P^.1789, |y|>=P^.15, |y|<=T
k = 6
hb = [(k * .1789 - .6701) / (k * (k - 1)), .1789 / (k * (k - 1)), .15 * 2 / (k * k * (k - 1))]
check("HB k=6 savings all > .0015", min(hb) > .0015, [round(h, 5) for h in hb])
check("low-frequency normalization .15-.1789 < 0", .15 - .1789 < 0)
check("prime powers -.43+v/2+(v-.5)/2 <= -.0099", -.43 + float(v) / 2 + (float(v) - .5) / 2 <= -.0099 + 1e-12,
      -.43 + float(v) / 2 + (float(v) - .5) / 2)
# conductor exponents (K cancels in first three)
c2 = (u1 - 1 + xi) / 2; c3 = max((K - 1 + xi - u0) / 2 for K in (Klo, Khi))
check("hybrid exponents -.03995, -.09495", c2 == Fr(-3995, 100000) and c3 == Fr(-9495, 100000), (float(c2), float(c3)))
check("W plateau: b/B >= 1/(2*2.02) > 1/5", Fr(1, 1) / (2 * Fr(202, 100)) > Fr(1, 5))
A, H = log(109 / 100), log(46 / 43)
mass = 400 / 33 * A * H; exc = 400 / 33 * (.045 * H + .06 * A - A * H)
check("mass (400/33)AH < .07045", mass < .07045, mass)
check("excess < .02902", exc < .02902, exc)
# direct quadrature check of the excess integral of (t+u-1)/(t u) over S
n = 400; q = 0
for i in range(n):
    for j in range(n):
        t = .5 + .045 * (i + .5) / n; u = .86 + .06 * (j + .5) / n
        q += (t + u - 1) / (t * u)
q *= .045 * .06 / n / n * 400 / 33
check("quadrature agrees with closed form", abs(q - exc) < 1e-6, q)
check("Selberg density 4/(2-K) = 400/33 at K=1.67", 4 / (2 - Khi) == Fr(400, 33))

print("=== PR #87 ===")
s = Fr(1, 6)
# exact integrals: 8*int_0^{1/6} s^2/(1+2s) ds and 4*int s^2
import sympy as sp
S_ = sp.symbols('s')
I1 = sp.integrate(8 * S_**2 / (1 + 2 * S_), (S_, 0, sp.Rational(1, 6)))
I2 = sp.integrate(4 * S_**2, (S_, 0, sp.Rational(1, 6)))
check("mass bound = log(4/3)-5/18", sp.simplify(I1 - (sp.log(sp.Rational(4, 3)) - sp.Rational(5, 18))) == 0, float(I1))
check("mass bound < .009905", float(I1) < .009905)
check("excess bound = 1/162", I2 == sp.Rational(1, 162))
check("13/81 = 1/6 - 1/162", Fr(1, 6) - Fr(1, 162) == Fr(13, 81))
check("13/54 = (13/81)/(2/3)", Fr(13, 81) / Fr(2, 3) == Fr(13, 54))
check(".2917 - .009905 > .2817", Fr(2917, 10000) - Fr(9905, 1000000) > Fr(2817, 10000))
# true integrals (sharper than the tuz >= (1+2s)/8 bound) by Monte Carlo over the ordered simplex
random.seed(1); M = 400000; tm = te = 0.0
for _ in range(M):
    a_, b_, c_ = sorted(random.random() / 6 for _ in range(3))
    if a_ + b_ + c_ > 1 / 6: continue
    t, u, z = .5 + a_, .5 + b_, .5 + c_
    w = 12 / (t * u * z); tm += w; te += w * (t + u + z - 1)
vol = (1 / 6) ** 3
tm *= vol / M / 6; te *= vol / M / 6   # sorting maps the cube 6:1 onto the ordered region
check("true mass <= bound (MC)", tm <= float(I1) * 1.01, (round(tm, 6), float(I1)))
check("true excess <= 1/162 (MC)", te <= 1 / 162 * 1.01, (round(te, 6), 1 / 162))
check("tuz >= (1+2s)/8 (expansion)", all((Fr(1, 2) + a1) * (Fr(1, 2) + b1) * (Fr(1, 2) + c1) >= (1 + 2 * (a1 + b1 + c1)) / 8
      for a1, b1, c1 in itertools.product([Fr(i, 60) for i in range(11)], repeat=3)))
check("no four divisors: 4*(1/2) > 5/3", 4 * Fr(1, 2) > Fr(5, 3))
check("interior coefficient 1/(1/12)=12; Selberg 2/log D at D=P^(1/6)", 1 / Fr(1, 12) == 12)
# parameters for several d0
for d0 in (Fr(1, 1000), Fr(1, 10000), Fr(1, 100000)):
    rho, eta = d0 / 100, d0 / 1000
    kk = ceil(5 / d0); c = d0 / (100 * kk**3); om = c / 100
    for K in (Fr(5, 3) - d0 / 1000, Fr(5, 3) + d0 / 1000):
        vv = K - 1 + om / 10; V = vv + 2 * eta
        lo = Fr(1, 2) + d0
        # replacement exponent 1/3 - p + v - (K-p)/2 at p = 1/2 + d0
        rep = Fr(1, 3) - lo + vv - (K - lo) / 2
        # section 3 anchors: worst cases
        a_hi = K - 1 - 3 * d0
        c1 = V - a_hi > 0
        c2 = lo > 3 * V - K                     # 2L<U  <=> a > 3V-K
        c3 = (K - d0) < 2 * (K - V)             # p+2a <= S <= K-d0 < 2K-2V
        xmax = 3 * V - K
        gmin = K - V - (K - Fr(1, 2) - 2 * d0) / 2
        Hmax = (vv + Fr(1, 6) - rho)
        # section 4
        s1 = 2 + 4 * d0 > 3 * V; s2 = Fr(3, 2) + 3 * d0 > 2 * V
        g4 = 1 + 2 * d0 - V
        e5 = om + vv - 2 * g4                   # worst case x>g3 with all g = g4
        hb = min((Fr(8, 10) * kk * d0 - vv) / (kk * (kk - 1)), Fr(8, 10) * d0 / (kk * (kk - 1)),
                 d0 / (2 * kk * kk * (kk - 1)))
        allok = (rep < Fr(-8, 100) and c1 and c2 and c3 and xmax < Fr(335, 1000) and xmax < gmin
                 and gmin > Hmax / 2 and s1 and s2 and g4 > Fr(1, 3) + Fr(19, 10) * d0 and g4 > (om + vv) / 2
                 and e5 <= -3 * d0 and hb > 4 * c)
        check(f"#87 margins d0={d0} K=5/3{'+' if K > Fr(5,3) else '-'}d0/1000", allok,
              dict(rep=float(rep), x=float(xmax), gmin=float(gmin), H2=float(Hmax / 2), e5=float(e5 / d0), hbc=float(hb / (4 * c))))
# section 4 worst case with better anchors (g_i > p_i + max other - V): min of p1+3p2+4p3 over admissible
d0 = Fr(1, 1000); K = Fr(5, 3); V = K - 1
m = min(p1 + 3 * p2 + 4 * p3 for p1, p2, p3 in [(Fr(1, 2) + d0,) * 3])
check("#87 (5) via sharper anchors still <= -3d0", Fr(0) + (K - 1) + 2 * V - m / 2 <= -3 * d0, float((K - 1 + 2 * V - m / 2) / d0))
# section 6 numerics
check("(6) T0=.67 > K-1", Fr(67, 100) > Fr(5, 3) - 1)
check("(6) scales: p2 <= (K+1e-6-.5)/2 <= .59, p3 >= (K-.001)/3 >= .553",
      (Fr(5, 3) + Fr(1, 10**6) - Fr(1, 2)) / 2 <= Fr(59, 100) and (Fr(5, 3) - Fr(1, 1000)) / 3 >= Fr(553, 1000))
check("(6) Cauchy cost .171", abs((.67 - .499) - .171) < 1e-12)
sup_hi = max(.67 / 2 - .553, -.25)   # worst at the top frequency T0=P^.67
check("(6) |y|>=P^.5: .171 + sup < -.04", .171 + sup_hi < -.04, (sup_hi, .171 + sup_hi))
check("(6) P^.4..P^.5: .001 + max(-.2, .25-.553) < -.04", .001 + max(-.2, .25 - .553) < -.04)
check("(6) P^.01..P^.4: a|y|/M3 < 1 (only zero frequency)", .002 + .4 - .553 < 0)
check("sieve error sum_a a^3 * P^-.04 with a<=P^.002 -> P^-.032", abs(4 * .002 - .04 + .032) < 1e-12)
check("density lemma (p-1)^3(p-2) <= (p-1)^4", all((p - 1)**3 * (p - 2) <= (p - 1)**4 for p in range(2, 1000)))
print("ALL PASS" if ok else "SOME CHECK FAILED")
