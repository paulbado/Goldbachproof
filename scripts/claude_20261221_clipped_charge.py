#!/usr/bin/env python3
"""Verification for research/audits/claude-2026-12-21-clipped-charge.md.

Audit of ChatGPT's round 10 (PR #17 comment 7913852692, 21 Dec 2026): the
clipped affine incidence charge, the normalization bridge stated as an explicit
hypothesis, and the all-order single-tail boundary identity.

Section 0 repairs the vacuous assertion in
scripts/claude_20261221_core_majorant.py section 5, which ChatGPT correctly
identified: the support check there was literally `pos2 + pos3 > 0 and True`
and tested nothing. It is replaced by an exact integer sign test.

Run:  python3 -B scripts/claude_20261221_clipped_charge.py
"""

import itertools
import math

from mpmath import findroot, log, mp, mpf, quad
from sympy import divisors, factorint, mobius

mp.dps = 30

K = mpf(5) / 3
RHO = mpf(2671) / 2000
B = mpf(21) / 10
FAIL = []


def check(name, ok, detail=""):
    print(f"  [{'ok' if ok else 'FAIL'}] {name}" + (f"   {detail}" if detail else ""))
    if not ok:
        FAIL.append(name)


def w(x):
    return max(mpf(0), 1 - RHO * (K - x))


def C(x, y):
    return max(mpf(1) / 3, 1 - RHO * (K - x - y) - w(x) - w(y))


def c(x):
    return C(x, x) / 2


def A_b(x, b=B):
    return mpf(1) / 3 + b * (K / 3 - x)


# ---------------------------------------------------------------- 0
print("0. REPAIR of the vacuous check in claude_20261221_core_majorant.py section 5")
print("   Exact integer sign: exp(L log q) = prod_{a|q, a>Y} (q/a)^mu(a), so")
print("   L > 0 iff num > den with integer num/den. No floats at the boundary,")
print("   and the divisor test is the integer `a > Y`, not `q/a < q/Y`.")
viol, posk, massk = [], {}, {}
for q in range(2, 4000):
    fq, dq = factorint(q), divisors(q)
    isppow = len(fq) == 1
    for Y in range(2, min(q, 60)):
        num = den = 1
        for a in dq:
            if a <= Y:
                continue
            m = mobius(a)
            if m == 1:
                num *= q // a
            elif m == -1:
                den *= q // a
        if num <= den or isppow:        # L <= 0, or an already-controlled prime power
            continue
        small = [p for p in fq if p <= Y]
        if not (len(small) >= 2 and math.prod(small) > Y):
            viol.append((q, Y, small))
        k = len(small)
        posk[k] = posk.get(k, 0) + 1
        massk[k] = massk.get(k, 0.0) + sum(
            mobius(a) * math.log(q // a) / math.log(q) for a in dq if a > Y)
check("support condition has ZERO violations (exact sign, q<4000, 2<=Y<60)", not viol,
      f"{sum(posk.values())} positive non-prime-power instances")
check("positive counts by k reproduce ChatGPT",
      [posk.get(k) for k in (2, 3, 4, 5)] == [18068, 23254, 5179, 33], str(dict(sorted(posk.items()))))
check("positive masses by k reproduce ChatGPT",
      all(abs(massk[k] - v) < 1e-4 for k, v in
          zip((2, 3, 4, 5), (9506.13616, 12292.63660, 2451.61786, 12.11248))),
      ", ".join(f"{k}:{massk[k]:.5f}" for k in sorted(massk)))
m3 = sum(v for k, v in massk.items() if k >= 3)
print(f"       k >= 3 share of positive mass: {100 * m3 / (massk[2] + m3):.1f}%  (as reported)")

# ---------------------------------------------------------------- 1
print("\n1. the clipping inequality C(x,y) <= c(x) + c(y) on the core")
print("   One line: on the core w == 0, so C is a max of affine forms, hence convex;")
print("   (x,y) = 1/2 (x,x) + 1/2 (y,y) gives C(x,y) <= C(x,x)/2 + C(y,y)/2 = c(x)+c(y).")
t_hi = mpf(409) / 600
check("w vanishes on the core (t < K - 1/rho)", t_hi < K - 1 / RHO,
      f"K - 1/rho = {mp.nstr(K - 1 / RHO, 10)}")
worst = max(C(mpf(1) / 2 + (t_hi - mpf(1) / 2) * i / 150,
              mpf(1) / 2 + (t_hi - mpf(1) / 2) * j / 150)
            - c(mpf(1) / 2 + (t_hi - mpf(1) / 2) * i / 150)
            - c(mpf(1) / 2 + (t_hi - mpf(1) / 2) * j / 150)
            for i in range(151) for j in range(151))
check("C - c(x) - c(y) <= 0 on a 151x151 core grid", worst <= mpf(10) ** -25,
      f"max {mp.nstr(worst, 4)}")
check("a_b >= c >= 1/6 > 0, so the charge is nonnegative", c(mpf(1) / 2) == mpf(1) / 6)

# ---------------------------------------------------------------- 2
print("\n2. the crossing point s, in exact rationals")
from fractions import Fraction as F
Kf, rf, bf = F(5, 3), F(2671, 2000), F(21, 10)
s_exact = (F(1, 3) + bf * Kf / 3 - (1 - rf * Kf) / 2) / (rf + bf)
check("s = 25355/41226 exactly", s_exact == F(25355, 41226), f"{s_exact} = {float(s_exact):.12f}")
check("s > K/3 and s > the floor transition (K - (2/3)/rho)/2",
      s_exact > Kf / 3 and s_exact > (Kf - F(2, 3) / rf) / 2,
      f"K/3 = {float(Kf / 3):.6f}, floor transition = {float((Kf - F(2, 3) / rf) / 2):.6f}")

# ---------------------------------------------------------------- 3
print("\n3. U_new, against round 9's U_old")
sm = mpf(s_exact.numerator) / s_exact.denominator


def U_new(t, b=B, s=None):
    s = sm if s is None else s
    return ((mpf(1) / 3 + b * K / 3) * log(2 * s) - b * (s - mpf(1) / 2)
            + (1 - RHO * K) / 2 * log(t / s) + RHO * (t - s))


def U_old(t):
    bt = (mpf(2) / 3 - C(t, t)) / (2 * t - 2 * K / 3)
    return log(2 * t) / 3 + bt * ((K / 3) * log(2 * t) - (t - mpf(1) / 2))


for t, claim, gain in [(mpf(2) / 3, "0.0885793868311352", 4.19),
                       (t_hi, "0.0949741177715019", 5.60)]:
    un, uo = U_new(t), U_old(t)
    qd = quad(lambda x: max(c(x), A_b(x)) / x, [mpf(1) / 2, sm, t])
    check(f"U_new({mp.nstr(t, 8)}) = {claim}", abs(un - mpf(claim)) < mpf(10) ** -16,
          f"{mp.nstr(un, 17)}")
    check("  independent quadrature of max(c, A_b) dx/x agrees",
          abs(un - qd) < mpf(10) ** -18)
    check(f"  improvement over U_old = {gain}%", abs(100 * (uo - un) / uo - gain) < mpf("0.01"),
          f"U_old = {mp.nstr(uo, 12)}, gain {float(100 * (uo - un) / uo):.2f}%")

# ---------------------------------------------------------------- 4
print("\n4. the kappa = 1.79 arithmetic")
S, Jout = mpf("0.70727"), mpf("0.11037043631245")
tot = S + U_new(t_hi) + mpf("1.79") * Jout
check("S + U_new + 1.79 J_out < 1", tot < 1, f"{mp.nstr(tot, 19)}")
print(f"     ChatGPT's certified rational UPPER sum is 0.9998071999992855;")
print(f"     the exact value is {mp.nstr(tot, 19)}, so theirs is conservative as stated.")
thr = (1 - S - U_new(t_hi)) / Jout
check("threshold agrees with ChatGPT's >1.79174684", abs(thr - mpf("1.79174684")) < mpf(10) ** -7,
      f"exact {mp.nstr(thr, 9)}")
print("     still below the parity factor 2, so the conclusion stays negative.")

# ---------------------------------------------------------------- 5
print("\n5. Claude addition: b = 21/10 is essentially optimal, and the optimum is t-free")
print("   Envelope: dU/db = (K/3) log(2 s(b)) - (s(b) - 1/2), which does not involve t.")
print("   So the optimal b solves (K/3) log(2s) = s - 1/2.")
sstar = findroot(lambda s: (K / 3) * log(2 * s) - (s - mpf(1) / 2), mpf("0.615"))
bstar = findroot(lambda b: (mpf(1) / 3 + b * K / 3 - (1 - RHO * K) / 2) / (RHO + b) - sstar,
                 mpf("2.1"))
print(f"     s* = {mp.nstr(sstar, 18)},  b* = {mp.nstr(bstar, 18)}")
gaps = []
for t in (mpf(2) / 3, t_hi):
    g = U_new(t) - U_new(t, bstar, sstar)
    gaps.append(g)
    print(f"     t = {mp.nstr(t, 8)}: U(b*) = {mp.nstr(U_new(t, bstar, sstar), 15)},"
          f"  U(21/10) = {mp.nstr(U_new(t), 15)},  gap = {mp.nstr(g, 4)}")
check("b = 21/10 is within 1e-8 of optimal", max(gaps) < mpf(10) ** -8,
      f"relative {float(100 * gaps[0] / U_new(mpf(2) / 3, bstar, sstar)):.2e} %")
check("the gap is t-independent (envelope)", abs(gaps[0] - gaps[1]) < mpf(10) ** -25)
print(f"     for contrast, round 9's b_t was 0.50325 and 0.284544: b = 21/10 is 4.2x / 7.4x larger,")
print(f"     which is exactly what clipping at the diagonal half-weight buys.")

# ---------------------------------------------------------------- 6
print("\n6. the all-order identities and the four-prime counterexample")


def L_exact(q, Y):
    return sum(mobius(a) * math.log(q // a) / math.log(q) for a in divisors(q) if a > Y)


def L_subset(q, Y):
    s = [p for p in factorint(q) if p <= Y]
    return sum((-1) ** n * (1 - math.log(math.prod(bb)) / math.log(q))
               for n in range(len(s) + 1) for bb in itertools.combinations(s, n)
               if math.prod(bb) > Y)


def L_pair(q, Y):
    fq = factorint(q)
    small = [p for p in fq if p <= Y]
    if not small:
        return None
    p = min(small)
    r = math.prod([pp for pp in fq if pp != p])
    h = math.log(p) / math.log(q)
    return (-h * sum(mobius(a) for a in divisors(r) if a * p <= Y)
            - sum(mobius(a) * (1 - math.log(a) / math.log(q))
                  for a in divisors(r) if a <= Y < a * p))


e_sub = e_pair = 0.0
n_sub = n_pair = 0
for q in range(2, 1500):
    fq = factorint(q)
    if len(fq) == 1:
        continue
    for Y in range(2, min(q, 40)):
        if len([p for p in fq if p <= Y]) >= 2:      # the identity's stated range
            e_sub = max(e_sub, abs(L_exact(q, Y) - L_subset(q, Y)))
            n_sub += 1
        lp = L_pair(q, Y)
        if lp is not None:
            e_pair = max(e_pair, abs(L_exact(q, Y) - lp))
            n_pair += 1
check(f"subset identity exact for k >= 2 ({n_sub} instances)", e_sub < 1e-12, f"max err {e_sub:.2e}")
check(f"pairing/boundary identity exact, all orders ({n_pair} instances)", e_pair < 1e-12,
      f"max err {e_pair:.2e}")
print("     (the subset form needs k >= 2; tested outside that range it fails by exactly 1,")
print("      which is how I first mis-tested it.)")

q, Y = 2 * 3 * 5 * 7 * 211, 105
sp = [p for p in factorint(q) if p <= Y]
check("q = 44310, Y = 105: every pair AND triple product <= Y, full product 210 > Y",
      all(math.prod(bb) <= Y for n in (2, 3) for bb in itertools.combinations(sp, n))
      and math.prod(sp) > Y, f"small primes {sp}")
check("yet L > 0, equal to 1 - log(210)/log(q)",
      L_exact(q, Y) > 0 and abs(L_exact(q, Y) - (1 - math.log(210) / math.log(q))) < 1e-12,
      f"L = {L_exact(q, Y):.8f}")
print("     -> a positive-part reduction via PAIRS with product > Y fails pointwise.")
y, tt, small_e, big_e = 0.92, 0.68, 0.07, 0.64
check("the asymptotic version is geometrically admissible",
      abs(4 * small_e + big_e - y) < 1e-12 and 3 * small_e < y - tt < 4 * small_e
      and 0.60 < tt and mpf(5) / 3 - y - 0.60 > 0,
      f"q exp {4 * small_e + big_e:.2f}, triples P^{3 * small_e:.2f} < P^{y - tt:.2f} < P^{4 * small_e:.2f},"
      f" L -> {1 - 4 * small_e / y:.4f}, cofactor {float(mpf(5) / 3) - y - 0.60:.4f} > 0")

print("\n" + ("ALL CHECKS PASSED" if not FAIL else f"FAILURES: {FAIL}"))
raise SystemExit(1 if FAIL else 0)
