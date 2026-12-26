"""Rational certificate and finite diagnostics. Python 3.11+, no dependencies."""
from fractions import Fraction as F
from math import prod, gcd, isqrt, log
from itertools import combinations
assert __debug__
g, c, eta = F('.2495'), F('.251'), F('.099')
def logs(x):
    assert 1 <= x <= 4
    t=(x-1)/(x+1)
    low=2*sum(t**i/i for i in range(1,22,2))
    return low,low+2*t**23/(23*(1-t*t))

assert 4*g+g/50 >= 1 and logs((1-g)/g)[1] < F(6,5)
def f(s):
    return logs((s-g)/g)[1]/s if s>2*g else F(0)
def upper(i):
    v,w=F(i,200),F(i+1,200)
    one=logs(v/(v-c))[1]
    two=c/16*sum(f(w-j*c/16) for j in range(16))
    d=max(0,w-3*g)
    three=d**3/(36*g**3)*(F(1,8)+F(7,8)/(1+d/(2*g)))
    four=max(0,w-4*g)**4/(576*g**4)
    return one+two+three+four
worst,i=max((upper(i),i) for i in range(133,200))
smooth=eta**5/prod(F('.666')-k*eta for k in range(5))
assert F(133,200)<F('.666')<F(5,3)-F('.999')
assert F(7,4)-F('.751')<=F('.999') and 5*g>1
assert F('.751')*2+F('.2503')>F(7,4)
assert worst < F('.574') and smooth < F('.000541')
lower=(1-F('.574')-F('.000541'))*logs(F(999,751))[0]
assert lower > F('.1214') and F('.601')*F(5,3)>1
assert F('.099')-2*F('.020')>F('.055')
print('max upper, cell, smooth, lower',float(worst),i,float(smooth),float(lower))
# Search for scalar violations on a finer mesh (not used as a certificate).
for i in range(6660,10000):
    w=i/10000
    s=lambda j:w-j*.251/100
    a=log(w/(w-.251))
    b=.251/100*sum(max(0,log((s(j)-.2495)/.2495))/s(j) for j in range(100))
    d=max(0,w-3*.2495)
    z=d**3/(36*.2495**3)*(.125+.875/(1+d/.499))+max(0,w-.998)**4/(576*.2495**4)
    assert a+b+z < .574
def prime(n):
    return n>=2 and all(n%d for d in range(2,isqrt(n)+1))
P,p,N=1000003,999983,10000829994
assert prime(P) and prime(p) and not any(prime(x) for x in range(p+1,P))
assert N%p==11 and N%P==799994 and N%2==0 and N**3>=P**5 and N**4<=P**7
axes=[177533,177539,56327,56329]
assert all(gcd(a,b)==1 for a,b in combinations(axes,2))
labels={N-q*y for q in axes[:2] for y in axes[2:]}
assert len(labels)==4 and all(3<=l<=P and prime(l) for l in labels)
assert all(prime(q) and P**751<q**1000<P**999 for q in axes[:2])
# Illustrative only, lower cutoff L^12 is dropped here.
for y in axes[2:]:
    small=prod(r for r in range(3,32) if prime(r) and y%r==0 and r**2000<=P**499)
    assert small**10000>P**2503
    assert any(y%r==0 and prime(r) and r**1000>P**99 for r in range(3,y+1))
# Count V by sieving the entire interval of rows. A remaining cofactor
# above one must have a prime factor above P.
sieve=bytearray([1])*(P+1)
sieve[:2]=bytes(2)
rows=list(range(N,N-P-1,-1))
for r in range(2,P+1):
    if not sieve[r]: continue
    for m in range(r*r,P+1,r):sieve[m]=0
    for l in range(N%r,P+1,r):
        while rows[l]%r==0:rows[l]//=r
V=sum(rows[l]>1 for l in range(3,P+1,2) if sieve[l])
assert V*13>F('.399')*P and 2**13<P # use log(P)>13 via exp(1)<11/4
assert F(11,4)**13<P
print('finite labels and V',sorted(labels),V,V*log(P)/P)
