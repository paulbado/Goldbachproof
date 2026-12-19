"""Rational exponent and margin checks. No floating point comparisons."""
from fractions import Fraction as F
if not __debug__:
    raise RuntimeError("Use assertions")

def log_upper(x):
    assert x >= 1
    z = (x-1)/(x+1)
    return 2*(sum(z**(2*j+1)/(2*j+1) for j in range(12))
              + z**25/(25*(1-z*z)))

a, c, eta = F(".5001"), F(".9999"), F(".0001")
k0, k1 = F(5,3), F(2)
d0 = F(".166")
assert (5-k1-2*c)/6 - d0 > F(".0006")
assert k0-c-2*d0 > 0
assert k0/3 > a and k1/3 < c
assert 12*(1-c) < (3-k1)*(3-k1+3*(1-c))
for theta, goal in [(F(".86"),F(".0026")),(F(".88"),F(".029"))]:
    removed = 2*log_upper(F(1,2)/(1-a))+4*log_upper(1+3*(1-c)/(3-k0))
    margin = k0 - F(1,2) - removed - 4*eta - 2*(c-a)/theta
    print("theta, lower margin",float(theta),float(margin))
    assert margin > goal
    assert theta/3 < a and theta < 1
    assert 3*d0+c+(k1-5)/2 < -F(".0018")
# Finite check that summing the progression discrepancies before taking
# their absolute value recovers the aggregate sequence's centered sums.
P, N = 101, 4018
primes = [17,23,31,47,83]
weight = lambda i: F(i*(P-i),P*P)
seq = [weight(i)*sum(F(q,100) for q in primes if (N-i)%q==0) for i in range(P+1)]
mean = sum(F(q,100*q) for q in primes)
for d in range(1,50):
    lhs = sum(seq[i]-weight(i)*mean for i in range(d,P+1,d))
    rhs = sum(F(q,100)*sum(weight(d*n)*(int((N-d*n)%q==0)-F(1,q))
                  for n in range(1,P//d+1)) for q in primes)
    assert lhs == rhs
print("Finite aggregation identity passed")
