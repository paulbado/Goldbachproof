#!/usr/bin/env python3
"""Exact upper Riemann sums for full-level HT3 extension, only algebra/integration.

Assumes local 1-root HT3 cap 2/L_H(K) on v>=1/6000 and
t<=.99998, plus local 2-root density 2/(alpha(K,T)^2*u) on
terminal t>=T=.99998 (alpha=(1-K+T)/2-1e-5).
This is not a proof or finite verification of prime asymptotics.
"""
from fractions import Fraction as Q

D = 4000
F = 10**12
h = Q(93,100)
delta = Q(1,3000)
T = Q(99998,100000)


def ceil(q):
    return (q.numerator + q.denominator - 1)//q.denominator


def loghi(x):
    assert x >= 1
    y = (x-1)/(x+1)
    return 2*sum(y**(2*j+1)/Q(2*j+1) for j in range(12)) + 2*y**25/(25*(1-y*y))


def cap(K):
    return 2/(1-K/2-Q(2,10**6))


def alpha(K):
    return (1-K+T)/2-Q(1,10**5)


C = cap(Q(42,25))
assert C == Q(1000000,79999)
assert alpha(Q(42,25)) == Q(15998,100000)

# Uniform tail coefficients for 0 < z <= .01, groups 8..11.
# Unclipped W=s-h; angular integral model exact if lower limit is
# max(1/2,s-h). For each s-grid cell choose lower endpoint of this
# lower limit, upper endpoint of log numerator and lower s denominator.
for g, target in zip(range(8,12), ('5.43','6.04','4.83','3.81')):
    w = Q(g,16)
    unclipped = []
    for i in range(int((w+h-Q(1,100))*D), int((w+h)*D)):
        x,y = Q(i,D), Q(i+1,D)
        u0 = max(Q(1,2), x-h)
        if u0 <= y/2:
            unclipped.append(C*loghi((y-u0)/u0)/x)
    U = max(unclipped)
    # clipped W=u, any t>=h; use HT3 cap over all t<=T,
    # then add 2-root terminal bound (slight overcount by extending to 1).
    V = Q(0)
    if g >= 9:
        u0 = w-Q(1,100)
        V = C*loghi(1/h)/u0 + 2*(1-T)/(u0*alpha(Q(42,25))**2)
    assert U+V < Q(target)
    print('tail',g,'unclipped',float(U),'clipped',float(V),'total',float(U+V),'certified',target)

# Endpoint-debited group 12: unclipped s>=K-.01, clipped
# triangle u in [K-h-z,K-h], t in [h,K-u], area z^2/2.
s0 = Q(5,3)-delta-Q(1,100)
u0 = s0-h
U = C*loghi(h/u0)/s0
V = C/(u0*h)/2
assert U < Q('1.87')
assert V < Q('9.26')
print('tail 12 <= 1.87 z + 9.26 z^2: exact coefficient uppers',float(U),float(V))

# Full high product band and groups 10-12 model integrations.
# All intersecting s-cells included; cellwise densities upper bounded
# using endpoint-corner logarithms; exact upward rounding at scale F.
def integrate(K, a, A):
    sums = [0,0,0]
    S = K-delta
    for i in range(int(A*D),ceil(S*D)):
        x,y = Q(i,D),Q(i+1,D)
        lo = max(a,x-1)
        U = loghi((y-lo)/lo)/x if lo<y/2 else Q(0)
        # Clip W=u: integrand W/(ut)=1/(s-u).
        hi = min(y-h,y/2)
        V = loghi((x-lo)/(x-hi)) if hi>lo else Q(0)
        # Unclipped W=s-h.
        lo2 = max(a,x-h)
        W = (y-h)*loghi((y-lo2)/lo2)/x if lo2<y/2 else Q(0)
        for j,bound in enumerate((U,y*U,V+W)):
            sums[j] += ceil(bound*F/D)
    terminal = 2/alpha(K)**2*(1-T)*loghi((K-T)/a)
    upper = [cap(K)*Q(z,F)+w*terminal for z,w in zip(sums,(1,K,K-h))]
    return sums,upper

rows = [
    (Q(5,3),('1.150','1.756','.679'),('.676','1.064','.430')),
    (Q(1667,1000),('1.151','1.759','.680'),('.677','1.066','.431')),
    (Q(42,25),('1.237','1.895','.735'),('.743','1.174','.477')),
]
for K,full,groups in rows:
    for name,a,A,target in [
        ('full',Q(1,2),Q('1.414'),full),
        ('groups 10-12',Q(9,16),Q('1.4925'),groups),
    ]:
        sums,upper = integrate(K,a,A)
        assert all(x<Q(t) for x,t in zip(upper,target))
        print(K,name,'integer sums',sums,'uppers',*[float(u) for u in upper], 'certified',target)
