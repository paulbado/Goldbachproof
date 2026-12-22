"""Exact rational checks and finite valuation checks (not analytic proofs)."""
from fractions import Fraction as F
from math import factorial, log, lcm, prod
from random import Random

cprime = F(499, 1000)**3 / 2**19
c = F(99, 100) * cprime
assert c == F(12300898401, 52428800000000000)
assert F(499, 1000) / 62 > F(1, 155)
assert F(2, 3) - F(1, 100) > F(499, 1000)
assert F(2, 3)*(F(1, 1000)+F(1, 310)) < F(3, 1000)
assert F(3, 1000) < F(999, 1000)*F(1, 100)
assert F(999, 1000)**3*F(400, 401)**2 > F(99, 100)
assert F(999, 1000)/310 > c/16 > 0
assert 2*c/16 < F(1, 1000)
A = sum((F(3)**n/factorial(n) for n in range(11)), F(0))
T = sum((F(73,50)**n/factorial(n) for n in range(11)), F(0))
R = 27*(F(47**2)/(4*c))**2
assert A == F(899569,44800)
assert T == F(508641253117010745246383,118125000000000000000000)
assert A**15*T > R
print("c =", c, "Taylor product/target =", float(A**15*T/R))
for K in (46, 47, 48, 49, 959):
    U = .5 + 2*log(K*K/(4*float(c))) + 3*log(3)
    print(f"K={K}: U(K)={U:.12f}; gap={K-U:.12f}")

def primes(n):
    a = [True]*(n+1)
    a[:2] = [False, False]
    for p in range(2,n+1):
        if a[p]:
            yield p
            for k in range(p*p,n+1,p):
                a[k] = False

rng = Random(20261222)
trials = 0
for P in (5, 7, 11, 23, 47, 97, 151):
    ps = list(primes(P))
    for K in (4, 8, 47):
        for _ in range(25):
            N = 2*(P**K//2 + rng.randrange(P**2))
            rows = [N-ell for ell in ps if ell > 2]
            restricted = [1]*len(rows)
            predicted = 1
            support = 0
            for q in ps:
                qpow = q
                present = False
                while qpow < N:
                    hit = [i for i,row in enumerate(rows) if row%qpow == 0]
                    if not hit:
                        break
                    present = True
                    for i in hit:
                        restricted[i] *= q
                    if len(hit) >= 2:
                        assert q != 2 and N%q != 0
                        assert 2*qpow <= P-3
                        predicted *= q**(len(hit)-1)
                    qpow *= q
                support += present
            LCM = lcm(*restricted)
            assert prod(restricted) == LCM*predicted
            assert LCM <= N**support
            trials += 1
print(f"Finite restricted-support valuation checks passed: {trials}")
