#!/usr/bin/env python3
"""Independent checks (Claude Code) for PR #121 notes of 31 Dec 2026:
  14871ee prefix-global-dual, fb605eb..a7547d3 path-coherence, 9752144/4dfb51e harmonic-deficit.
High-precision quadrature (mpmath) and exact Fractions; written without reusing the companions' code.
"""
from fractions import Fraction as Fr
from math import factorial
import mpmath as mp
mp.mp.dps = 40

K = Fr(5, 3); h = Fr(1, 2); a = Fr(379, 1500); b = Fr(223, 600)
C0 = Fr(161, 1161); A0 = Fr(1000, 1161)
Kf, hf, af, bf = (mp.mpf(x.numerator) / x.denominator for x in (K, h, a, b))

print("== 1. prefix-global-dual (14871ee)")
# exact critical budget identity
g = Fr(1000000, 138159)
assert 138159 == 1161 * 119
assert g * (b - a) == A0
budget = g * (K * (b - a) - (b * b - a * a) / 2)
assert budget == K - h == Fr(7, 6)
assert g <= 2 / (h - a)
print(" g*(b-a)=1000/1161 exact; int g(K-w)dw = 7/6 exact; g <= H(a) =", float(2 / (h - a)))

def f(r):
    # C >= P_glob(prefix in (r,h)) - int_a^b H(w) P_w(prefix in (r,w)) dw, H = 2/(h-w)
    glob = (hf - r) / (Kf - r)
    sel = mp.quad(lambda w: 2 / (hf - w) * (w - r) / (Kf - r), [max(af, r), bf])
    return glob - sel

def f_closed(r):
    return ((hf - r) - 2 * ((hf - r) * mp.log((hf - r) / (hf - bf)) - (bf - r))) / (Kf - r)

assert abs(f(mp.mpf('0.3')) - f_closed(mp.mpf('0.3'))) < mp.mpf('1e-30')
print(" f(.3) =", mp.nstr(f_closed(mp.mpf('0.3')), 12))
# threshold equation and optimum
eq = lambda r: 2 * ((Kf - hf) * mp.log((hf - r) / (hf - bf)) + bf - r) - (Kf - hf)
rs = mp.findroot(eq, (mp.mpf("0.3008"), mp.mpf("0.3009")), solver="bisect")
fopt = f_closed(rs)
# brute check that r* maximizes f on [a,b]
grid = max(f_closed(af + (bf - af) * i / 4000) for i in range(4001))
print(" r* =", mp.nstr(rs, 12), " f(r*) =", mp.nstr(fopt, 12), " grid max =", mp.nstr(grid, 12))
assert mp.mpf('0.3008') < rs < mp.mpf('0.3009') and grid <= fopt + mp.mpf('1e-15')
assert fopt < mp.mpf('0.1216') < mp.mpf(C0.numerator) / C0.denominator
print(" critical C0 =", float(C0), " mandatory tail (h-b)/K =", float((h - b) / K))

print("== 2. path-coherence (fb605eb..a7547d3)")
al, be, d, eps = mp.mpf('0.374'), mp.mpf('0.490'), mp.mpf('0.0046'), mp.mpf('0.001')
L = mp.log(be / al)
# true value of the unordered close-pair majorant integral (density 2/((1-y-z) y z) on y<=z<y+d, z<=be)
Htrue = mp.quad(lambda y: mp.quad(lambda z: 2 / ((1 - y - z) * y * z), [y, min(y + d, be)]), [al, be])
Hcell = sum(Fr(1, 1000) * Fr(46, 10000) * 2 / ((1 - min(Fr(98, 100), Fr(2 * (j + 1), 1000) + Fr(46, 10000))) * Fr(j, 1000) ** 2)
            for j in range(374, 490))
print(" L =", mp.nstr(L, 14), " H exact-integral =", mp.nstr(Htrue, 10), " H cell majorant =", float(Hcell))
assert Htrue < mp.mpf(Hcell.numerator)/Hcell.denominator and Hcell < Fr('0.062928353606')
ED = d * (L - mp.mpf(C0.numerator) / C0.denominator - mp.mpf(Hcell.numerator) / Hcell.denominator)
PB = (ED - eps * L) / (4 * Kf)
tail23 = mp.log(af / eps) ** 23 / mp.factorial(23)
short = PB - tail23
p57 = short * factorial(22) * (eps / Kf) ** 22 * al / Kf
print(" E D >=", mp.nstr(ED, 12), " Pr(B_e) >=", mp.nstr(PB, 10), " tail23 =", mp.nstr(tail23, 10), " early-stop >=", mp.nstr(p57, 6))
assert p57 > mp.mpf('6.82e-57')
# k!(eps/K)^k decreasing for k<=22
assert all((k + 1) * eps / Kf < 1 for k in range(23))
# addendum: true exponential-majorant integral and tail
lam = 24
I20 = mp.quad(lambda x: mp.exp(-lam * x) / x, [eps, af])
tail20 = mp.exp(lam * af) * I20 ** 20 / mp.factorial(20)
p51 = (PB - tail20) * factorial(19) * (eps / Kf) ** 19 * al / Kf
print(" addendum: I true =", mp.nstr(I20, 10), "(note upper 3.1880330869) tail20 =", mp.nstr(tail20, 8), " early-stop >=", mp.nstr(p51, 6))
assert I20 < mp.mpf('3.1880330869') and p51 > mp.mpf('7e-51')
c = max(b, h - a / 2)
assert c == Fr(1121, 3000)
z0 = mp.log(mp.mpf(1500) / 1121)
print(" zero-stop: c =", c, " log(h/c) =", mp.nstr(z0, 12), " minus C0 =", mp.nstr(z0 - mp.mpf(161) / 1161, 12))
assert 2 * be < 1  # BT pair cap needs qr <= P^{2beta} < P; holds for any compact J' in (c,h)

print("== 3. harmonic-deficit (9752144/4dfb51e)")
e2 = mp.mpf('0.0001'); u = hf - al; t = 2 * u
assert t < af
ED2 = ED  # same d, J, C0, H
full = al * (ED2 - e2 * L) / (4 * t)
I28 = mp.quad(lambda x: mp.exp(-lam * x) / x, [e2, u])
tail28 = al * mp.exp(lam * t) * I28 ** 28 / mp.factorial(28)
print(" full deficit >=", mp.nstr(full, 12), " I true =", mp.nstr(I28, 10), "(note upper 5.4565179017) tail28 =", mp.nstr(tail28, 8),
      " finite cut =", mp.nstr(full - tail28, 10))
assert full - tail28 > mp.mpf('0.0001067')
# sensitivity: how the cut scales with the tunable cutoff e (the claim is a harmonic count, not a probability)
for ee in ('0.001', '0.0001', '0.00001'):
    ee = mp.mpf(ee)
    print("   e =", mp.nstr(ee, 3), " alpha(ED - eL)/(4t) =", mp.nstr(al * (ED2 - ee * L) / (4 * t), 8))

# exact completion identity check on a toy discrete model:
# E sum_tuples (K - s - sum_{y<h-s} y) computed per row equals per-row (K-W) + sum_{y>=h-s} y
import itertools, random
rng = random.Random(7)
for _ in range(300):
    n = rng.randint(2, 9)
    cuts = sorted(rng.sample(range(1, 5000), n))
    parts = [Fr(y - x, 3000) for x, y in zip([0] + cuts, cuts + [5000])]
    low = [x for x in parts if x <= h]; W = sum(low)
    for k in (1, 2):
        for tup in itertools.permutations(range(len(low)), k):
            s = sum(low[i] for i in tup)
            if s >= h: continue
            rest = [low[i] for i in range(len(low)) if i not in tup]
            lhs = K - s - sum(y for y in rest if y < h - s)
            rhs = (K - W) + sum(y for y in rest if y >= h - s)
            assert lhs == rhs
            if W <= b:  # selected-type row: no remaining low y >= h-s
                assert rhs == K - W
print(" completion identity verified on 300 random exact partitions")
print("ALL CHECKS PASSED")
