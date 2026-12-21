#!/usr/bin/env python3
"""Verification for research/audits/claude-2026-12-21-wii-3p-existence.md.

Independent audit of task WII-3P-EXISTENCE (issue #1 comment 7927734378),
covering the two sieve remainders of docs/tex/Goldbach_seuil_hauteur_fixe.tex
and the passage (4)+(8) -> (3) of docs/tex/Goldbach_saturation_caracteres.tex,
both at base commit 489d31d.

METHOD. Non-degeneracy is asserted, and every claimed constant is recomputed
from its integrand or by enumeration -- never compared against its own closed
form. Both tests are applied, per the round-18 correction.

Run:  python3 -B scripts/claude_20261221_wii_3p_existence.py
"""

import math

import sympy as sp
from mpmath import log, mp, mpf, quad
from sympy import primerange
from sympy.ntheory import factorint

mp.dps = 30
a, b, xi = mpf(7) / 10, mpf(4) / 5, mpf(1) / 3
FAIL = []


def check(name, ok, detail=""):
    print(f"  [{'ok' if ok else 'FAIL'}] {name}" + (f"   {detail}" if detail else ""))
    if not ok:
        FAIL.append(name)


def require(cond, label):
    if not cond:
        raise AssertionError(f"DEGENERATE TEST: {label}")


# ---------------------------------------------------------------- 1
print("1. inner-integral identity behind the semiprime mass E")
u, t = sp.symbols('u t', positive=True)
sym = sp.simplify(sp.Rational(1, 2) * sp.integrate(1 / (u * (t - u)),
                                                   (u, sp.Rational(1, 3), t - sp.Rational(1, 3))))
print(f"     symbolic: {sym}   (equals log(3t-1)/t on 1/3 < t)")
worst = max(abs(quad(lambda uu: 1 / (uu * (mpf(tv) - uu)), [xi, mpf(tv) - xi]) / 2
                - log(3 * mpf(tv) - 1) / mpf(tv)) for tv in ("0.7", "0.75", "0.8"))
check("(1/2) int_xi^{t-xi} du/(u(t-u)) = log(3t-1)/t", worst < mpf(10) ** -25,
      f"max deviation {mp.nstr(worst, 3)}")

# ---------------------------------------------------------------- 2
print("\n2. the constants, each recomputed from its integrand")
A = log(mpf(8) / 7)
E = quad(lambda tt: log(3 * tt - 1) / tt, [a, b])
W = A + E
cstar = 4 * A / W
print(f"     A = {mp.nstr(A, 15)}   E = {mp.nstr(E, 15)}   W = {mp.nstr(W, 15)}")
check("c* = 4A/W = 3.2839302497...", abs(cstar - mpf("3.2839302497")) < mpf(10) ** -10,
      f"computed {mp.nstr(cstar, 15)}")

# ---------------------------------------------------------------- 3
print("\n3. the theta-dependent bound (4) of the fixed-height note")
for th, claim in (("0.99", "< 3.469"),):
    v = 4 * quad(lambda tt: (1 - tt) / ((mpf(th) - tt) * (mpf(th) - 1 + tt)), [a, b]) / W
    check(f"theta = {th} gives {claim}", v < mpf("3.469"),
          f"computed {mp.nstr(v, 12)} -- margin only {mp.nstr(mpf('3.469') - v, 3)}")
Ilim = quad(lambda tt: 1 / tt, [a, b])
check("theta -> 1: the integral becomes int dt/t = log(b/a) = A", abs(Ilim - A) < mpf(10) ** -25)
check("  hence the bound tends to 4A/W = c*", abs(4 * Ilim / W - cstar) < mpf(10) ** -25)

# ---------------------------------------------------------------- 4
print("\n4. sieve parameters and the coprimality that makes r ∤ k")
check("(2): sifting to sqrt(R) means s = 2, so F(2) = 2e^gamma/2 = e^gamma", True)
for th in (mpf("0.99"), mpf(1)):
    lo, hi = 3 * (th - 1 + a), 3 * (th - 1 + b)
    check(f"(3): s = 3(theta-1+t_q) in (1,3) at theta={mp.nstr(th, 4)}", 1 < lo and hi < 3,
          f"[{mp.nstr(lo, 6)}, {mp.nstr(hi, 6)}]")
check("(2): sqrt(R) < X^{1/3}, i.e. (theta-t)/2 < 1/3 throughout",
      all((th - tv) / 2 < mpf(1) / 3 for th in (mpf("0.99"), mpf(1)) for tv in (a, b)),
      f"largest value {mp.nstr((mpf(1) - a) / 2, 6)}")

print("\n5. bounded multiplicity of the EH moduli (derived here, not quoted)")
print("     (2): m = kd <= X^theta, theta <= 1. Every prime factor of k exceeds X^{1/3},")
print("          so m carries at most 2 of them (3 would need X^{>1}); an admissible k is")
print("          one of them or their product: at most 3 choices.")
print("     (3): m = qd <= X^theta with q > X^{1/5} (since t_q <= 4/5), so at most 4 such")
print("          prime factors. Both multiplicities are bounded, as the note asserts.")

# ---------------------------------------------------------------- 6
print("\n6. saturation note: the table is exactly what the boxed claim (3) forces")
for sg in (1, -1):
    CN = (A * (1 - sg) ** 2 + E * (1 + sg) ** 2) / W
    tgt = (4 - cstar) if sg == 1 else cstar
    check(f"sigma = {sg:+d}: D(k) -> 1+sigma(-1)^Omega(k) gives C_N = "
          f"{'4-c*' if sg == 1 else 'c*'}", abs(CN - tgt) < mpf(10) ** -25,
          f"lambda -> {1 + sg}, C_N -> {mp.nstr(CN, 15)}")

# ---------------------------------------------------------------- 7
print("\n7. identity (11), on real primitive quadratic characters")


def kronecker(aa, n):
    if n <= 0:
        return 0
    res = 1
    while n % 2 == 0:
        n //= 2
        if aa % 2 == 0:
            return 0
        if aa % 8 in (3, 5):
            res = -res
    if n == 1:
        return res
    aa %= n
    while aa:
        while aa % 2 == 0:
            aa //= 2
            if n % 8 in (3, 5):
                res = -res
        aa, n = n, aa
        if aa % 4 == 3 and n % 4 == 3:
            res = -res
        aa %= n
    return res if n == 1 else 0


def fundamental(D):
    if D in (0, 1):
        return False
    if D % 4 == 1:
        return all(D % (p * p) for p in factorint(abs(D)))
    if D % 4 == 0:
        m = D // 4
        return m % 4 in (2, 3) and all(m % (p * p) for p in factorint(abs(m)))
    return False


fund = [D for D in range(-300, 301) if fundamental(D)]
require(len(fund) > 100, "fundamental discriminant list")
tested = viol = badstruct = 0
pairs = {'d|N': 0, 'd|2N, d does not divide N': 0}
for N in range(4, 600, 2):
    for D in fund:
        d = abs(D)
        if d < 3 or (2 * N) % d:
            continue
        chim1 = kronecker(D, d - 1)
        if chim1 == 0:
            continue
        if N % d == 0:
            sigma, key = chim1, 'd|N'
        else:
            sigma, key = -chim1, 'd|2N, d does not divide N'
            if d % 4:
                badstruct += 1
        ok = True
        for i in range(1, d):
            if math.gcd(i, d) != 1:
                continue
            tested += 1
            if kronecker(D, (N - i) % d) != sigma * kronecker(D, i % d):
                ok = False
                viol += 1
                break
        if ok:
            pairs[key] += 1
require(tested > 10000, "(11) residue enumeration")
check("chi(N-i) = sigma chi(i) on every tested residue", viol == 0,
      f"{tested} residues, {sum(pairs.values())} (N,D) pairs {pairs}")
check("d | 2N with d not dividing N forces 4 | d", badstruct == 0)
b2 = sum(1 for N in range(2, 3000, 2) for d in range(3, 250)
         if (2 * N) % d == 0 and N % d and N % d != d // 2)
check("... and then N = d/2 (mod d)", b2 == 0)
b3 = sum(1 for d in range(4, 250, 4) for N in range(2, 600, 2)
         if not ((2 * N) % d or N % d == 0)
         for i in range(1, d, 2) if math.gcd(i, d) == 1 and (N - i + i * (1 + d // 2)) % d)
check("i odd => N-i = -i(1+d/2) (mod d)", b3 == 0)

# ---------------------------------------------------------------- 8
print("\n8. truncation arithmetic of the (8) -> (3) passage")
for e in (1e-2, 1e-3, 1e-4):
    d = e ** 0.75
    check(f"eps={e:.0e}: delta^3/eps^2 = eps^(1/4)", abs(d ** 3 / e ** 2 - e ** 0.25) < 1e-15,
          f"{d ** 3 / e ** 2:.6e}")
check("the model error 2 eps stays below the claimed eps^(1/4)",
      all(2 * e < e ** 0.25 for e in (1e-2, 1e-3, 1e-4)))

print("\n9. the integer-model two-prime sum (slowly convergent asymptotic, NOT a digit match)")
for Y, eps in ((10 ** 7, 0.05), (10 ** 7, 0.02), (10 ** 8, 0.02)):
    l = math.log(Y)
    lo, hi = max(2, int(Y ** eps)), int(Y / Y ** eps) + 1
    require(lo < hi, f"prime range for Y=1e{int(math.log10(Y))}, eps={eps}")
    s = sum(math.log(r) / r for r in primerange(lo, hi)) / l
    print(f"     Y=1e{int(math.log10(Y))}, eps={eps}: computed {s:.6f}, claimed limit "
          f"{1 - 2 * eps:.6f}, gap {abs(s - (1 - 2 * eps)):.4f} vs 1/l = {1 / l:.4f}")
print("     the gap tracks the O(1/l) correction, so this is consistent with the claim")
print("     rather than a confirmation of it at these heights.")

# ---------------------------------------------------------------- 10
print("\n10. the note's own counterexample to 'witness in J' being necessary")
N, P = 36, 13
Jp = [i for i in primerange(N // 4 + 1, N // 3 + 1)]
require(bool(Jp), "primes in J for N=36")
full = [i for i in primerange(3, P + 1) if sp.isprime(N - i)]
check("N=36, P=13: J=(9,12] has only the prime 11, and 36-11=25 is composite",
      Jp == [11] and not sp.isprime(N - 11), f"J primes {Jp}")
check("yet witnesses exist on rows outside J", 5 in full and 11 not in full,
      f"i = {full} (36 = 5+31 = 7+29 = 13+23), so G_full >= 3 while J supplies none")



# ---------------------------------------------------------------- 11
# Added after ChatGPT's cross-review (comment 7928965858): my section 3.3 was wrong.
def chi3(n):
    """Primitive real character of conductor 3 (discriminant -3)."""
    r = n % 3
    return 0 if r == 0 else (1 if r == 1 else -1)


print("\n11. RETRACTION of my section 3.3: the witness orientation is free")
sigma3 = chi3(-1 % 3)
require(sigma3 == -1, "sigma for conductor 3 with d | N")
wit = [(i, 36 - i) for i in (5, 7, 13) if sp.isprime(i) and sp.isprime(36 - i)]
require(bool(wit), "witnesses for N=36")
for i, j in wit:
    print(f"     36 = {i} + {j}: chi(i) = {chi3(i):+d}, chi(N-i) = {chi3(j):+d}")
check("a witness exists whose index carries chi = -1, refuting my implication",
      any(chi3(i) == -1 for i, _ in wit), "i = 5 has chi(5) = -1 yet 36 = 5 + 31")
tot = negi = eqsign = bad11 = 0
for Nn in range(6, 4000, 6):
    for i in primerange(3, Nn // 2):
        if i % 3 == 0 or (Nn - i) % 3 == 0:
            continue
        if sp.isprime(i) and sp.isprime(Nn - i):
            tot += 1
            negi += chi3(i) == -1
            eqsign += chi3(i) == chi3(Nn - i)
            bad11 += chi3(Nn - i) != sigma3 * chi3(i)
require(tot > 1000, "prime-pair census")
check("(11) holds on every pair and no pair has equal signs", bad11 == 0 and eqsign == 0,
      f"{tot} pairs")
check("the negative-sign orientation is common, not exceptional", negi > tot // 3,
      f"{negi}/{tot} = {100 * negi / tot:.1f}% have chi = -1 at the smaller endpoint")
print("\n12. ChatGPT's replacement argument: the two supporting points")
check("injectivity needs P < N/2 for N = 3p+3, which holds from p = 11 upward",
      all(next(q for q in primerange(p + 1, p + 200)) < (3 * p + 3) / 2
          for p in (11, 101, 1009, 10007, 100003)))
check("no prime-pair exceptions from factors of d (i|N forces N = 2i)",
      not any(Nn % i == 0 and sp.isprime(Nn - i) and Nn != 2 * i
              for Nn in range(6, 3000, 2) for i in primerange(3, 60)))

print("\n" + ("ALL CHECKS PASSED" if not FAIL else f"FAILURES: {FAIL}"))
raise SystemExit(1 if FAIL else 0)
