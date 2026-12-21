#!/usr/bin/env python3
"""Verification for research/audits/claude-2026-12-21-untouched-core.md.

Audit of ChatGPT's round 8 (issue #1 comment 7910740721, 21 Dec 2026):
exact full-modulus partition of the unsigned pair count, and the quantified
obstruction that the two small-modulus faces leave a core of the exponent
domain untouched.

Checks
  1. mu(a)mu(b) != mu(ab) exactly for a,b both squarefree with gcd > 1
     (ChatGPT's correction to audit section 7.10.1).
  2. tau_5(m) <= tau(m)^4, so the divisor weight is covered by paper
     eq:eh-max with D = 4.
  3. mu * log = Lambda, i.e. L_X(r) = Lambda(r)/log r once r < X.
  4. The exact rational exponent geometry of ChatGPT's section 3.
  5. Claude addition: the same split under the arithmetic measure
     dx dy/(x y), which ChatGPT explicitly declined to compute.
  6. Claude addition: the core is nonempty for every admissible EH level.

Run:  python3 -B scripts/claude_20261221_untouched_core.py
"""

import math
from fractions import Fraction as F

from mpmath import log, mp, mpf, polylog, quad
from sympy import mobius, primefactors

mp.dps = 30

FAIL = []


def check(name, ok, detail=""):
    print(f"  [{'ok' if ok else 'FAIL'}] {name}" + (f"   {detail}" if detail else ""))
    if not ok:
        FAIL.append(name)


def squarefree(n):
    return all(n % (p * p) for p in primefactors(n))


# ---------------------------------------------------------------- 1
print("1. mu(a)mu(b) vs mu(ab)  (ChatGPT's correction)")
bad = differ = 0
for a in range(1, 200):
    for b in range(1, 200):
        d = mobius(a) * mobius(b) != mobius(a * b)
        pred = math.gcd(a, b) > 1 and squarefree(a) and squarefree(b)
        bad += d != pred
        differ += d
check("differ <=> both squarefree and gcd>1 (a,b < 200)", bad == 0,
      f"{differ} differing pairs, {bad} counterexamples")
check("alpha=4, beta=2 agree (both 0)", mobius(4) * mobius(2) == mobius(8) == 0)
check("alpha=beta=2 differ", mobius(2) * mobius(2) == 1 and mobius(4) == 0)

# ---------------------------------------------------------------- 2
print("\n2. tau_5(m) <= tau(m)^4   (eq:eh-max with D = 4)")
viol = [a for a in range(1, 200) if math.comb(a + 4, 4) > (a + 1) ** 4]
check("tau_5(p^a) <= tau(p^a)^4 for a <= 199 (both multiplicative)", not viol,
      f"e.g. a=1: {math.comb(5, 4)} <= {2**4}")

# ---------------------------------------------------------------- 3
print("\n3. mu * log = Lambda, hence L_X(r) = Lambda(r)/log r for r < X")
err = 0.0
for r in range(2, 3000):
    s = sum(mobius(a) * math.log(r // a) for a in range(1, r + 1) if r % a == 0)
    pf = primefactors(r)
    err = max(err, abs(s - (math.log(pf[0]) if len(pf) == 1 else 0.0)))
check("no squarefree hypothesis needed, r < 3000", err < 1e-12, f"max error {err:.2e}")

# ---------------------------------------------------------------- 4
print("\n4. exact rational exponent geometry (ChatGPT section 3)")


def geometry(K, theta_minus_eps):
    """Returns t and the three exact shares. Kernel support 1/2 < x,y < 1."""
    K, thm = F(K), F(theta_minus_eps)
    t = K - thm
    half = F(1, 2)
    untouched_width = (t - half) / (K - 1)          # product exponent < t + 1/2
    twotail_width = (K - 2 * t) / (K - 1)           # product exponent >= 2t
    # (1/2,1)^2 minus the corner triangle x+y>K, whose legs are 1-(K-1) = 2-K
    domain = F(1, 4) - F(1, 2) * (2 - K) ** 2
    core = (t - half) ** 2                          # (1/2,t)^2
    return t, untouched_width, twotail_width, core / domain, domain


t, uw, tw, ar, dom = geometry(F(5, 3), 1)
check("theta-eps -> 1: t = 2/3", t == F(2, 3))
check("untouched product interval (1,7/6), width share 1/4", uw == F(1, 4))
check("two-tail interval x+y >= 4/3, width share 1/2", tw == F(1, 2))
check("domain area 7/36, core area 1/36, ratio 1/7", dom == F(7, 36) and ar == F(1, 7))

t, uw, tw, ar, dom = geometry(F(5, 3), F(197, 200))
check("Q = P^(197/200): t = 409/600", t == F(409, 600))
check("untouched width share 109/400 = 27.25%", uw == F(109, 400))
check("two-tail width share 91/200 = 45.5%", tw == F(91, 200))
check("core/domain = 11881/70000 = 16.97%", ar == F(11881, 70000),
      f"{float(ar) * 100:.4f}%")

# ---------------------------------------------------------------- 5
print("\n5. Claude addition: the arithmetic measure dx dy/(x y)")
# For primes r ~ P^x, sum 1/r ~ dx/x; the rows i <= P with rq | N-i number
# ~ P/(rq). Hence the first-moment weight of the pair (r,q) in exponent
# coordinates is P dx dy/(x y), with H == 1 on the support.
K = mpf(5) / 3


def mass(xlo, xhi, ylo, yhi):
    return quad(lambda x: quad(lambda y: 1 / (x * y),
                               [ylo, min(yhi, K - x)]) if K - x > ylo else mpf(0),
                [xlo, min(xhi, K - xhi), xhi] if xhi > K - xhi else [xlo, xhi])


W_closed = (log(2) ** 2 - polylog(2, mpf(3) / 5) + polylog(2, mpf(2) / 5)
            + log(mpf(5) / 3) * log(mpf(3) / 2))
W_quad = quad(lambda x: quad(lambda y: 1 / (x * y), [mpf(1) / 2, min(mpf(1), K - x)]),
              [mpf(1) / 2, mpf(2) / 3, mpf(1)])
check("total mass closed form (ln2)^2 - Li2(3/5) + Li2(2/5) + ln(5/3)ln(3/2)",
      abs(W_quad - W_closed) < mpf(10) ** -25, f"{mp.nstr(W_closed, 12)}")

print("     regime shares at K = 5/3 (core = both divisor sums complete):")
for tv, lab in [(mpf(2) / 3, "theta-eps -> 1 "), (mpf(409) / 600, "Q = P^(197/200)")]:
    core = log(2 * tv) ** 2                     # (1/2,t)^2 factorises
    two = mass(tv, mpf(1), tv, mpf(1))
    one = W_closed - core - two
    print(f"       {lab}: core {float(100 * core / W_closed):5.2f}%   "
          f"one tail {float(100 * one / W_closed):5.2f}%   "
          f"two tails {float(100 * two / W_closed):5.2f}%")
    check(f"  core closed form (ln 2t)^2 at t={mp.nstr(tv, 6)}",
          abs(core - mass(mpf(1) / 2, tv, mpf(1) / 2, tv)) < mpf(10) ** -20)

print("     robustness, H(r,q) = (rq)^s i.e. weight (xy)^(s-1), t = 2/3:")
for s in [0, mpf(1) / 2, 1, 2, 4]:
    f = lambda x, y, s=s: (x * y) ** (s - 1)
    tot = quad(lambda x: quad(lambda y: f(x, y), [mpf(1) / 2, min(mpf(1), K - x)]),
               [mpf(1) / 2, mpf(2) / 3, mpf(1)])
    c = quad(lambda x: quad(lambda y: f(x, y), [mpf(1) / 2, mpf(2) / 3]),
             [mpf(1) / 2, mpf(2) / 3])
    print(f"       s = {float(s):3.1f}: core share {float(100 * c / tot):6.2f}%"
          + ("   (= area share 14.29%, sanity check)" if s == 1 else ""))

# ---------------------------------------------------------------- 6
print("\n6. Claude addition: the core never empties")
# core (1/2,t)^2 nonempty <=> t = K - theta > 1/2 <=> theta < K - 1/2.
check("at K = 5/3 emptying the core needs theta > 7/6 > 1 (impossible)",
      F(5, 3) - F(1, 2) > 1, "so it is nonempty at every admissible EH level")
print("     core weighted share at the full EH level theta = 1, by K:")
for Kn in [F(3, 2), F(8, 5), F(5, 3), F(7, 4), F(9, 5)]:
    K = mpf(Kn.numerator) / mpf(Kn.denominator)
    tv = K - 1
    if tv <= mpf(1) / 2:
        print(f"       K = {str(Kn):4s}: t = {float(tv):.4f}   core empty")
        continue
    Wk = quad(lambda x: quad(lambda y: 1 / (x * y), [mpf(1) / 2, min(mpf(1), K - x)]),
              [mpf(1) / 2, K - 1, mpf(1)])
    core = log(2 * tv) ** 2
    two = quad(lambda x: quad(lambda y: 1 / (x * y),
                              [tv, min(mpf(1), K - x)]) if K - x > tv else mpf(0),
               [tv, mpf(1)])
    print(f"       K = {str(Kn):4s}: t = {float(tv):.4f}   "
          f"core {float(100 * core / Wk):5.2f}%   two tails {float(100 * two / Wk):5.2f}%")

print("\n" + ("ALL CHECKS PASSED" if not FAIL else f"FAILURES: {FAIL}"))
raise SystemExit(1 if FAIL else 0)
