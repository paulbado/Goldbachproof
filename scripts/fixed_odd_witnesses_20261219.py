"""Directed integer enclosures and finite checks. Python 3 standard library.

No floating point in any test. Run with assertions enabled.
"""
from fractions import Fraction as F
from math import isqrt

if not __debug__:
    raise RuntimeError("Run without -O")

def up(a, b):
    return (a+b-1)//b

H = 36000
S = 10**14
B = 6000
A = 600
T = 6*B
assert B % A == 0 and H % 9 == 0 and A % 3 == 0
J = 125*H//9
# R_1(x)=1 on x>=1. For j>=2 integrate R_{j-1}(x-1)/(x-1).
# Bounds on [k/H,(k+1)/H] use opposite ends for numerator and reciprocal.
lo = [0]*H + [S]*(J+1-H)
hi = lo[:]
C = [2*S]*(7*H+1)
for j in range(2, 6):
    new_lo, new_hi = [0]*(J+1), [0]*(J+1)
    for i in range(j*H+1, J+1):
        new_lo[i] = new_lo[i-1]+lo[i-1-H]//(i-H)
        new_hi[i] = new_hi[i-1]+up(hi[i-H], i-1-H)
    lo, hi = new_lo, new_hi
    if j == 3:
        mass = S + lo[J]
    if j in (3, 5):
        for i in range(len(C)):
            C[i] += 2*hi[i]

def cost(d):
    # d/T is the lower level at a corner, z=9/125.
    i = up(d*125*H, 9*T)
    assert H <= i <= 7*H
    return up(C[i]*T, d)

tab = {d: cost(d) for d in range(T//6, T//2+1)}
bounds = []
for k in range(5*A//3+1, 2*A+1):
    K = k*(B//A)
    total = 0
    for j in range(B//2+1, B+1):
        d = max(6*(B-j), 5*B-K-2*j)
        total += tab[d]
    margin = (2*k-2-A)*mass//(2*A) - up(total, B)
    bounds.append(margin)
    assert 1000*A*margin > 55*k*S
assert 100*min(bounds) > 9*S
print("Lower bound on 1+R3(125/9), in units of 10^-14:", mass)
print("Smallest margin, in units of 10^-14:", min(bounds))
print("Worst K cell (numbered from 1):", bounds.index(min(bounds))+1)

# Rational margins for the two sufficient conditions.
z = F(9,125)
tau = F(1,100000)
b = 12*z*z*(1-2*z)
assert b > F(".053")
assert F(1,6)-10*tau > F(".1665")
assert b*F(".09")-12*tau > F(".0046")
# log 9 = 4 atanh(1/2).
assert 4*sum(F(1, j*2**j) for j in range(1, 31, 2))+4*F(1, 31*2**31)/(1-F(1, 4)) < F("2.2")
for K in (F(5,3), F(2)):
    assert K - F(3,2) - 10*tau - F(".12") > F(".0276")*K
assert 80*F(".0276") > F("2.2")
assert (b*F(".09")-12*tau-F(".001"))/(1+b) > F(".0033")
assert 1500*F(".0033")/2 > F("2.2")
print("Both comparison margins passed.")


# Use *integer* surrogates for the logarithms of primes. Complete additivity
# suffices for the two divisor identities, so both checks are exact.
limit = 20000
mu = [1]*(limit+1)
ell = [0]*(limit+1)
lam = [0]*(limit+1)
for p in range(2, limit+1):
    if ell[p]:
        continue
    for i in range(p, limit+1, p):
        mu[i] *= -1
    for i in range(p*p, limit+1, p*p):
        mu[i] = 0
    a = p
    while a <= limit:
        lam[a] = p
        for i in range(a, limit+1, a):
            ell[i] += p
        a *= p

def conv(a,b):
    c = [0]*(limit+1)
    for i in range(1, limit+1):
        if a[i]:
            for j in range(1, limit//i+1):
                c[i*j] += a[i]*b[j]
    return c

two = conv(lam, lam)
three = conv(lam, two)
g2 = conv(mu, [x*x for x in ell])
g3 = conv(mu, [x**3 for x in ell])
for i in range(1, limit+1):
    assert g2[i] == ell[i]*lam[i]+two[i]
    assert 3*ell[i]*g2[i]-2*g3[i] == ell[i]**2*lam[i]-2*three[i]
print("Exact divisor identities passed for", limit, "indices.")
