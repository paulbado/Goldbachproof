#!/usr/bin/env python3
"""Verification for research/audits/claude-2026-12-21-local-multiplier.md.

Audit of ChatGPT's round 12 (PR #19 comment 7917507074, 21 Dec 2026): the exact
local evaluation of the slice main terms, the uniform primorial no-go, and the
polynomial-band factorial-moment slices.

Run:  python3 -B scripts/claude_20261221_local_multiplier.py
"""

import itertools
import math
from fractions import Fraction as F

from sympy import divisor_count, factorint, mobius, primerange, totient

FAIL = []


def check(name, ok, detail=""):
    print(f"  [{'ok' if ok else 'FAIL'}] {name}" + (f"   {detail}" if detail else ""))
    if not ok:
        FAIL.append(name)


def g(p, B, a, N):
    """ChatGPT's local factor, cases in the stated disjoint order."""
    if N % p == 0:
        return F(0)
    if a % p == 0:
        return F(1)
    if B % p == 0:
        return F(1, p)
    return F(1, p - 1)


# ---------------------------------------------------------------- 1
print("1. the local identity")
print("   1_{(B lcm(a,d),N)=1} phi(Ba)/phi(B lcm(a,d)) = prod_{p|d} g(p),  d squarefree")
PRIMES = [2, 3, 5, 7, 11]
SQFREE = [math.prod(c) for k in range(1, 6) for c in itertools.combinations(PRIMES, k)]
tested = viol = 0
for N in range(2, 400, 2):
    for B in range(1, 40):
        for a in range(1, 25):
            if math.gcd(B * a, N) != 1:
                continue
            phiBa = int(totient(B * a))
            for d in SQFREE:
                tested += 1
                m = B * math.lcm(a, d)
                lhs = F(phiBa, int(totient(m))) if math.gcd(m, N) == 1 else F(0)
                rhs = math.prod([g(p, B, a, N) for p in factorint(d)], start=F(1))
                if lhs != rhs:
                    viol += 1
check("exact on every (N,B,a,d) with (Ba,N)=1", viol == 0,
      f"{tested} cases, {viol} violations (ChatGPT tested 21792)")

# ---------------------------------------------------------------- 2
print("\n2. F_nonrough = 1 - prod_{p|M}(1 - g(p)) by inclusion-exclusion")
viol = n = 0
for N in range(2, 200, 2):
    for B in range(1, 25):
        for a in range(1, 20):
            if math.gcd(B * a, N) != 1:
                continue
            for M in (2 * 3 * 5, 3 * 5 * 7, 2 * 3 * 5 * 7, 5 * 7 * 11):
                n += 1
                ps = sorted(factorint(M))
                direct = sum(
                    -F(int(mobius(d))) * math.prod([g(p, B, a, N) for p in factorint(d)], start=F(1))
                    for d in (math.prod(c) for k in range(1, len(ps) + 1)
                              for c in itertools.combinations(ps, k)))
                closed = 1 - math.prod([1 - g(p, B, a, N) for p in ps], start=F(1))
                if direct != closed:
                    viol += 1
check("closed form matches the signed d-sum", viol == 0, f"{n} cases, {viol} violations")
print("     (a,M)>1 => some g(p)=1 => product 0 => F=1 ;  p|N => g(p)=0 => that prime drops out")

# ---------------------------------------------------------------- 3
print("\n3. the uniform primorial no-go (ChatGPT section 2) — the refutation of my section 5.2")
for z in (5, 11, 17, 30):
    Mz = math.prod(list(primerange(2, z + 1)))
    N = Mz * 7                                   # any multiple of M_z; M_z is even so N is even
    ok = all(math.gcd(N - i, Mz) == math.gcd(i, Mz) == 1 for i in primerange(z + 1, 3000))
    check(f"z={z:2d}: gcd(N-i, M_z) = gcd(i, M_z) = 1 for every prime row i > z", ok,
          f"M_z = {Mz}")
print("     => every divisor of N-i is z-rough, so the 'nonrough' slice is IDENTICALLY empty")
print("        and the rough residual equals the whole double tail, row by row.")
print("     My section 5.2 density argument assumed typical behaviour; on this N it is 100%,")
print("     not (1.1229/log z)^2. Conceded.")

print("\n   the general adaptive bound: #primes of M not dividing N is <= eta log P / log(c log P)")
for lp, c, eta in ((10 ** 4, 1.0, 0.0025), (10 ** 6, 1.5, 0.0025), (10 ** 8, 1.0, 0.05)):
    k = eta * lp / math.log(c * lp)
    s = eta * lp / ((c * lp - 1) * math.log(c * lp))
    print(f"     log P = {lp:.0e}, c = {c}, eta = {eta}:  <= {k:.4g} primes,"
          f"  sum 1/(p-1) <= {s:.3e}   (1/log log P ~ {1/math.log(lp):.3e})")
print("     => O(1/log log P): one affordable primorial-like modulus, even adaptive, cannot")
print("        remove a fixed positive fraction of prime rows.")

# ---------------------------------------------------------------- 4
print("\n4. my section 5.1 was the k = 1 instance of this")
print("   N even => 2|N => g(2) = 0 => the p = 2 factor drops from prod(1 - g(p)).")
print("   That IS 'n = N - i is odd, so the p = 2 term is vacuous'. ChatGPT generalises")
print("   2|N to 'every prime <= c log P divides N', which is strictly stronger.")

# ---------------------------------------------------------------- 5
print("\n5. polynomial-band factorial moments (ChatGPT section 3)")
alpha, beta, eta, eps = F(1, 2000), F(1, 1000), F(1, 400), F(1, 200)
for k in (1, 2, 3):
    print(f"     k = {k}: k*beta = {k * beta} < eta = {eta} ? {k * beta < eta}")
check("the quoted parameters permit exactly k = 1, 2", beta < eta and 2 * beta < eta
      and not 3 * beta < eta, "k = 3 needs a narrower band")
check("eta < min(eps, 1/2)", eta < min(eps, F(1, 2)))
print(f"     lambda_P -> log(beta/alpha) = log 2 = {math.log(2):.10f}; Mertens convergence:")
for lp in (2000, 4000, 6000, 9000, 12000):
    lo, hi = math.exp(float(alpha) * lp), math.exp(float(beta) * lp)
    s = sum(1 / (p - 1) for p in primerange(int(lo) + 1, int(hi) + 1))
    print(f"       log P = {lp:6d}: band (e^{float(alpha) * lp:.1f}, e^{float(beta) * lp:.1f}]"
          f" -> {s:.6f}")
bad = [m for m in range(1, 30000) if F(1, int(totient(m))) > F(int(divisor_count(m)), m)]
check("1/phi(m) <= tau(m)/m, so sum_m tau(m)^6/m << (log P)^64", not bad, "m < 30000")
print("     F_k = [t^k] prod_{p in S}(1 + g(p)t) = e_k({g(p)}); primes p|a give (1+t)^w since g=1.")

print("\n6. Claude addition: the quoted band is not the method's ceiling")
print("   The constraints are k*beta < eta and 0 < alpha < beta, with lambda_P -> log(beta/alpha).")
print("   For ANY fixed k take beta < eta/k, and for ANY fixed target lambda take")
print("   alpha <= beta e^{-lambda}. Both are satisfiable simultaneously, so every fixed")
print("   moment order and every fixed local intensity is reachable; the error O_alpha(P^-alpha)")
print("   stays a power saving for each fixed alpha. What is NOT reachable is k growing with P,")
print("   which is exactly what a polynomial cutoff indicator would need.")
for k, lam in ((1, 1.0), (2, 3.0), (5, 10.0)):
    b = F(1, 1000 * k); a = F(1, int(1000 * k * math.exp(lam)) + 1)
    print(f"     k={k}, target lambda={lam}: beta={b} (k*beta={k*b}<{eta}: {k*b<eta}),"
          f" alpha={a}, log(beta/alpha)={math.log(float(b/a)):.3f}")

print("\n" + ("ALL CHECKS PASSED" if not FAIL else f"FAILURES: {FAIL}"))
raise SystemExit(1 if FAIL else 0)
