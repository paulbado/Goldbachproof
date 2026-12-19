"""Rational margins, and a finite test of the truncated Vaughan identity."""
from fractions import Fraction as F
from math import prod
if not __debug__:
    raise RuntimeError("Run with assertions enabled")

a = F(".501")
rho = F(".0001")
kappa = F(".0001")

def log_upper(x):
    assert x >= 1
    z = (x-1)/(x+1)
    return 2*(sum(z**(2*j+1)/(2*j+1) for j in range(12))
              + z**25/(25*(1-z*z)))

for lo, hi, c, beta in [(F(5,3), F("1.68"), F(".909"), F(".25")),
                         (F("1.68"), F("1.97"), F(".909"), F(".20")),
                         (F("1.97"), F(2), F(".899"), F(".20"))]:
    assert hi/3 < c and lo/3 > a
    assert 1 - 12*(1-c)/((3-hi)*(3-hi+3*(1-c))) > 0
    tail = 4*log_upper(1+3*(1-c)/(3-lo))-(1-c)
    initial = 2*log_upper(F(".5")/(1-a))-(a-F(".5"))
    net = lo - 1 - tail - initial - 5*rho
    assert net > F(".009")
    margin = (5-hi-2*c)/6-beta-kappa
    assert margin > F(".0002")
    assert 1 - 2*beta > beta
    print("K upper, net lower, Type I slack", float(hi),float(net),float(margin))

# Work in the free abelian group on formal symbols log p.
B = 500
primes = [p for p in range(2,B+1) if all(p%d for d in range(2,p))]
fac = [[] for _ in range(B+1)]
for n in range(2,B+1):
    p = next(p for p in primes if n%p == 0)
    fac[n] = [p]+fac[n//p]
assert all(prod(fac[n]) == n for n in range(1,B+1))
mu = [(-1)**len(r) if len(set(r))==len(r) else 0 for r in fac]
def prime_power(n):
    return fac[n][0] if len(set(fac[n]))==1 else 0

for U in (3,5,8,11,19):
    for n in range(1,B+1):
        coeff = [0]*(B+1)
        if n < U and prime_power(n):
            coeff[prime_power(n)] += 1
        for d in range(1,min(U,n+1)):
            if n%d: continue
            for p in fac[n//d]:
                coeff[p] += mu[d]
            for b in range(1,min(U,n//d+1)):
                if n%(d*b)==0 and prime_power(b):
                    coeff[prime_power(b)] -= mu[d]
        for b in range(U,n+1):
            if n%b or not prime_power(b) or n//b<U: continue
            coeff[prime_power(b)] -= sum(mu[d] for d in range(1,U) if (n//b)%d==0)
        if prime_power(n):
            coeff[prime_power(n)] -= 1
        assert not any(coeff)
print("Formal Vaughan coefficients verified through", B)
