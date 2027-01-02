#!/usr/bin/env python3
"""Exact arithmetic audit of mark-lemma exponents and principal density.
Not a numerical proof of the exponential-sum theorem or Type I level.
No external dependencies/calls.
"""
from fractions import Fraction as F
from math import gcd


def divisors(n):
    return [x for x in range(1, n+1) if n % x == 0]


def phi(n):
    return sum(gcd(x, n) == 1 for x in range(1, n+1))


def mobius(n):
    sign = 1
    p = 2
    while p*p <= n:
        if n % p == 0:
            n //= p
            sign = -sign
            if n % p == 0:
                return 0
        p += 1
    return -sign if n > 1 else sign


def ceil(x):
    return -(-x.numerator // x.denominator)


delta = F(1,3000)
for ap in (F(1,100000), F(1,1000000), F(1,1000000000), F(1,10**30)):
    d0 = xi0 = ap/40
    k = ceil(4/ap)
    theta = ap/(20*k*k*(k-1))
    kap = theta/4
    assert k * ap / 2 >= 2
    assert min((k*ap/2-1)/(k*(k-1)), ap/(2*k*(k-1)), 2*xi0/(k*k*(k-1))) == theta
    assert F(55,100)*ap-d0 >= ap/2
    assert F(55,100)*ap-d0-xi0 >= ap/2
    assert min(theta/2, ap/10) > kap > 0
    assert ap/10-d0-xi0 == ap/20 > 0
    assert 2*xi0 < F(65,100)*delta and xi0 < delta/4
    print(f'a_*={ap}, k={k}, theta={theta}, kappa0={kap}')

for m in range(1,513):
    assert sum((F(mobius(f),f) for f in divisors(m)), F(0))/phi(m) == F(1,m)
    # For all reduced residues, the complete period has exactly one allowed class.
    for a in range(1,m+1):
        if gcd(a,m)!=1:
            continue
        assert sum((x-a)%m==0 for x in range(1,m+1))==1
print('Exact density check: m=1..512')

# Test a full small CRT period, checking the required coprimality filter.
for D in range(1,19):
    for N in range(2,30,2):
        for j in range(1,20):
            if gcd(j,N)!=1:
                continue
            period=D*j//gcd(D,j)
            cnt=sum(n%D==0 and (N-n)%j==0 for n in range(period))
            assert cnt==(gcd(j,D)==1)
print('CRT filter checked on D=1..18,N=2..28 even,j=1..19')
