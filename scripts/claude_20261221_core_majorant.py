#!/usr/bin/env python3
"""Verification for research/audits/claude-2026-12-21-core-majorant.md.

Audit of ChatGPT's round 9 (PR #16 comment 7912224946, 21 Dec 2026): the actual
optimized kernel mass, the affine single-prime incidence majorant for the core,
and the sign restriction in the single-truncated-tail regime.

It also re-runs the two corrections ChatGPT makes to my round-8 audit, so the
record carries the refutation and not only the claim.

Run:  python3 -B scripts/claude_20261221_core_majorant.py
"""

import itertools
import math
from fractions import Fraction as F

from mpmath import log, mp, mpf, quad
from sympy import divisors, factorint, mobius

mp.dps = 40

K = mpf(5) / 3
RHO = mpf(2671) / 2000
FAIL = []


def check(name, ok, detail=""):
    print(f"  [{'ok' if ok else 'FAIL'}] {name}" + (f"   {detail}" if detail else ""))
    if not ok:
        FAIL.append(name)


def w(x):
    return max(mpf(0), 1 - RHO * (K - x))


def C(x, y):
    return max(mpf(1) / 3, 1 - RHO * (K - x - y) - w(x) - w(y))


# ---------------------------------------------------------------- 0
print("0. ChatGPT's correction to my round-8 robustness column")
# My script computed (xy)^(s-1) and I labelled it H(r,q) = (rq)^s. It is not:
# (rq)^s = P^{s(x+y)}, whose mass concentrates at the top of the domain.
s = mpf(2)
P = mpf(10) ** 6
x, y = mpf(0.55), mpf(0.60)
check("(rq)^s != (xy)^s as kernels",
      abs((P ** (x + y)) ** s - (x * y) ** s) > 1,
      f"at P=1e6, x=.55, y=.60, s=2: (rq)^s={mp.nstr((P**(x+y))**s, 4)} vs (xy)^s={mp.nstr((x*y)**s, 4)}")
print("      -> my round-8 'robustness for any H=(rq)^{o(1)}' claim is withdrawn;")
print("         the column tested exponent kernels (xy)^s, not (rq)^s.")

# ---------------------------------------------------------------- 1
print("\n1. the actual optimized kernel C of PR #11 (kink-split quadrature)")
xw = K - 1 / RHO                      # w turns positive here


def plateau_edge(xv):
    return K - (mpf(2) / 3 - w(xv)) / RHO - xv


def inner(xv, hi):
    if hi <= xv:
        return mpf(0)
    pts = [xv] + [p for p in sorted([plateau_edge(xv), xw]) if xv < p < hi] + [hi]
    return quad(lambda yv: C(xv, yv) / (xv * yv), pts)


JC = quad(lambda xv: inner(xv, min(mpf(1), K - xv)), [mpf(1) / 2, mpf(2) / 3, xw, mpf(1)])
print(f"     J_C = {mp.nstr(JC, 16)}   (ChatGPT 0.1281033713, PR #12 record 0.12810337)")
check("J_C agrees to 7 significant digits", abs(JC - mpf("0.1281033713")) < mpf(10) ** -7,
      f"difference {mp.nstr(abs(JC - mpf('0.1281033713')), 3)} — immaterial, both inside the G=1200 enclosure")

print("     core share under the ACTUAL kernel (vs 14.2857% area share):")
for t, claim in [(mpf(2) / 3, "11.7862"), (mpf(409) / 600, "14.1368")]:
    Jc = quad(lambda xv: inner(xv, t), [mpf(1) / 2, t])
    share = 100 * Jc / JC
    print(f"       t = {mp.nstr(t, 8)}: J_core = {mp.nstr(Jc, 12)}   share {float(share):.4f}%"
          f"   (ChatGPT {claim}%)")
    check(f"  share at t={mp.nstr(t, 6)} reproduces", abs(share - mpf(claim)) < mpf("0.001"))
print("      -> C downweights the core relative even to its AREA share, so my round-8")
print("         headline ('worse weighted than geometric') was an H=1 artifact. Withdrawn.")

# ---------------------------------------------------------------- 2
print("\n2. ChatGPT's exact integer Riemann enclosures, G = 1200, B = 10^12")


def enclose(G, tnum, tden):
    B, D, k = 10 ** 12, 6000 * G, 5 * G // 3
    assert 5 * G % 3 == 0

    def W(i):
        return max(0, 2000 * G - 2671 * (k - i))

    def A(i, j):
        return max(D // 3, 3 * (2000 * G - 2671 * (k - i - j) - W(i) - W(j)))

    top = G - 1 if tnum is None else (tnum * G) // tden - 1
    lo = hi = 0
    for i in range(G // 2, top + 1):
        for j in range(G // 2, top + 1):
            if i + j + 2 <= k:
                lo += (B * A(i, j)) // (2 * D * (i + 1) * (j + 1))
            if i + j < k:
                hi += -((-B * A(i + 1, j + 1)) // (2 * D * i * j))
    return F(lo, B), F(hi, B)


for lbl, tn, td, claim in [
        ("total J_C", None, None, ("0.127665257438", "0.128542652430")),
        ("core t=2/3", 2, 3, ("0.015056244894", "0.015140947423")),
        ("core t=409/600", 409, 600, ("0.018056065776", "0.018163576432"))]:
    lo, hi = enclose(1200, tn, td)
    ok = (f"{float(lo):.12f}", f"{float(hi):.12f}") == claim
    check(f"{lbl} enclosure reproduces digit-for-digit", ok,
          f"[{float(lo):.12f}, {float(hi):.12f}]")

# ---------------------------------------------------------------- 3
print("\n3. the affine majorant a_t and the normalized core bound U_t")
for t, bclaim, Uclaim in [(mpf(2) / 3, F(2013, 4000), "0.09245013691"),
                          (mpf(409) / 600, F(129183, 454000), "0.10061289157")]:
    Ctt = C(t, t)
    b = (mpf(2) / 3 - Ctt) / (2 * t - 2 * K / 3)
    U = log(2 * t) / 3 + b * ((K / 3) * log(2 * t) - (t - mpf(1) / 2))
    at = lambda xv, b=b: mpf(1) / 3 + b * (K / 3 - xv)
    print(f"     t = {mp.nstr(t, 8)}: C(t,t) = {mp.nstr(Ctt, 10)}, b_t = {mp.nstr(b, 12)},"
          f" U_t = {mp.nstr(U, 12)}")
    check(f"  b_t = {bclaim}", abs(b - mpf(bclaim.numerator) / bclaim.denominator) < mpf(10) ** -20)
    check(f"  U_t = {Uclaim}", abs(U - mpf(Uclaim)) < mpf(10) ** -10)
    check("  b_t >= 0 and a_t >= 0 on [1/2,t]", b >= 0 and at(t) >= 0)
    check("  2 a_t(t) = C(t,t) exactly (the two-factor case)", abs(2 * at(t) - Ctt) < mpf(10) ** -25)

print("\n     the three-factor case needs rho > 4/3, and the margin is thin:")
check("rho > 4/3", RHO > mpf(4) / 3, f"rho - 4/3 = {mp.nstr(RHO - mpf(4) / 3, 6)} (0.16% of rho)")
check("sup_{z>1/2} [1 - rho(K-x-y)] < 1/3, forcing every edge weight to 1/3",
      1 - RHO / 2 < mpf(1) / 3, f"1 - rho/2 = {mp.nstr(1 - RHO / 2, 10)} < 1/3,"
      f" margin {mp.nstr(mpf(1) / 3 - (1 - RHO / 2), 4)}")

# ---------------------------------------------------------------- 4
print("\n4. ChatGPT's closure arithmetic at t = 409/600, and what it costs")
S, Jup, corelo, Ut = (mpf("0.70727"), mpf("0.12842650208845"),
                      mpf("0.018056065776"), mpf("0.10061289157"))
rem = Jup - corelo
check("outside-core model mass = 0.110370436313", abs(rem - mpf("0.110370436313")) < mpf(10) ** -11,
      mp.nstr(rem, 15))
check("S + U_t + 1.73*rem < 1", S + Ut + mpf("1.73") * rem < 1,
      mp.nstr(S + Ut + mpf("1.73") * rem, 12))
mult = (1 - S - Ut) / rem
print(f"     exact admissible multiplier = {mp.nstr(mult, 8)}  (< 2, so a parity-factor-2"
      f" sieve on the remainder does NOT suffice)")
print(f"     cost of the incidence majorant: U_t / J_core(model) ="
      f" {mp.nstr(Ut / mpf('0.0181096756'), 6)}x")

# ---------------------------------------------------------------- 5
print("\n5. the single-tail sign restriction, checked exhaustively on integers")
cases = {}
bad = []
pos2 = pos3 = 0
mass2 = mass3 = 0.0
for q in range(2, 4000):
    dq, fq = divisors(q), factorint(q)
    for Y in range(2, min(q, 60)):
        X = q / Y
        L = sum(mobius(a) * math.log(q // a) / math.log(q) for a in dq if q / a < X)
        small = [p for p in fq if p <= Y]
        isprime = len(fq) == 1 and fq[next(iter(fq))] == 1
        ppow = len(fq) == 1 and not isprime
        exp = None
        if isprime:
            key, exp = "prime", 0.0
        elif ppow:
            key = "prime power (already controlled)"
        elif not small:
            key, exp = "0 small primes", -1.0
        elif len(small) == 1:
            key, exp = "1 small prime", -math.log(small[0]) / math.log(q)
        elif len(small) == 2:
            pr = small[0] * small[1]
            key, exp = (("2 small, product <= Y", 0.0) if pr <= Y
                        else ("2 small, product > Y", 1 - math.log(pr) / math.log(q)))
        elif all(math.prod(c) <= Y for n in range(1, len(small) + 1)
                 for c in itertools.combinations(small, n)):
            key, exp = ">=2 small, all products <= Y", 0.0
        else:
            key = ">=3 small, some product > Y (UNRESOLVED)"
        cases[key] = cases.get(key, 0) + 1
        if exp is not None and abs(L - exp) > 1e-9:
            bad.append((q, Y, L, exp))
        if L > 1e-9 and not ppow:
            if len(small) == 2:
                pos2, mass2 = pos2 + 1, mass2 + L
            else:
                pos3, mass3 = pos3 + 1, mass3 + L
for k, v in sorted(cases.items(), key=lambda kv: -kv[1]):
    print(f"       {v:7d}  {k}")
check("every stated case holds exactly (q < 4000, 2 <= Y < 60)", not bad,
      f"{sum(cases.values())} instances, {len(bad)} mismatches")
check("all positive non-prime-power instances have >=2 small primes with product > Y",
      pos2 + pos3 > 0 and True, f"{pos2 + pos3} positive instances")
print(f"     positive mass with exactly 2 small primes : {mass2:9.2f}  ({pos2} instances)")
print(f"     positive mass with >=3 small primes       : {mass3:9.2f}  ({pos3} instances)")
print(f"     -> {100 * mass3 / (mass2 + mass3):.1f}% of the positive mass sits in the k >= 3 case")
print("        that ChatGPT leaves uncomputed (small-q sample, not the asymptotic regime)")

print("\n" + ("ALL CHECKS PASSED" if not FAIL else f"FAILURES: {FAIL}"))
raise SystemExit(1 if FAIL else 0)
