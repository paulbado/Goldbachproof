"""Wall II. Rational margins and finite local identities for the four-form
sieve and the smooth progression. No asymptotic input is tested numerically.
Run together with scripts/short_gaps_20261219.py.
"""
from fractions import Fraction as F
from math import prod, gcd

upper = F("1.152")
assert prod(1 + F(1, (p-1)**3) for p in (3, 5, 7, 11))*F(400,399) < upper
def cost(k):
    end = k - 1
    cut = min(k/3, end)
    j = ((1-cut)**(-3)-1)/3 + (end-cut)/(1-cut)**4
    return 1536*upper*j
assert cost(F(2)) < 63200
assert cost(F('1.68')) < 12000
print('A4 upper coefficients', float(cost(F(2))), float(cost(F('1.68'))))
for b, ceiling in [('.00059', '1.028'), ('.0001', '.160')]:
    ans = 512*upper*((1-F(b))**(-3) - (1-F('.00001'))**(-3))
    assert ans < F(ceiling)
    print('small d endpoint', b, float(ans))

a, b, delta, u = F('.94'), F('.999998'), F('1e-8'), F('.00001')
y = (1-a)/(1+a)
log_lower = 2*sum(y**j/j for j in range(1,22,2))
loss = 1-a-a*log_lower
T = F(5,3)-F(1,2)-a-12*loss+16*(1-a)**3/6
assert T>F('.2051972206') and 1-16*loss>F('.97')
R = 2-a
tail_cost = R*16*(1-b)/b
# If d > P^b, both primes of the pair lie between P^.5 and P^.500002.
s = F('.5')+1-b
low_cost = R/3*(1-b)*2/(s*(1-s))
tiny_cost = R*8*u/(1-u)**2
assert tail_cost < F('.000035') and low_cost < F('.000007')
assert tiny_cost < F('.000085')
surviving = T - tail_cost - low_cost - tiny_cost - 6*delta
assert surviving > F('.20506')
print('first moment intercept exceeds', float(surviving))
# Direct comparison for local factors in the two-variable sieve.
for p in (2,3,5,7,11,13):
    for N in range(p):
        for W in (1,p):
            if gcd(N,W)>1:
                continue
            for h in range(p):
                s = 1 + int(h != 0)
                good = sum(m*(m+h)*(N-W*d*m)*(N-W*d*(m+h)) % p != 0
                           for d in range(p) for m in range(p))
                expected = (p-s)*(p if W==p else p-1 if not N else p-s)
                assert good == expected
# Verify CRT and reciprocity for pairs of expanded divisors.
def frac(x): return x % 1
for W in (1,3,5,15,35):
    for q in (41,43):
        for i in range(1,26,2):
            for j in range(1,26,2):
                if gcd(i*j,W*q)>1:
                    continue
                g = gcd(i,j)
                m = i*j//g
                for h1, h2 in ((1,1),(-3,4),(7,2)):
                    k = h1*(j//g)-h2*(i//g)
                    lhs = F(h1*pow(i,-1,W*q)-h2*pow(j,-1,W*q),W*q)
                    rhs = F(k,m*W*q)-F(k*pow(W*q,-1,m),m)
                    assert frac(lhs-rhs)==0
print('local counts and reciprocal phases passed')
