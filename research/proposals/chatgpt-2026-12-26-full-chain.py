"""Finite interval and variance checks for the owner-chain control."""
from math import isqrt, gcd
from fractions import Fraction as F
assert __debug__
def prime(x):
    return x>=2 and all(x%i for i in range(2,isqrt(x)+1))
P,p,N=1000003,999983,10000829994
assert prime(P) and prime(p) and not any(prime(r) for r in range(p+1,P))
intervals=[(3,443),(11,p)]
end=3
for l,r in intervals:
    assert prime(l) and prime(r) and 3<=l<=end<=r<P and (N-l)%r==0
    end=r
assert end==p and N%p==11
print("full chain",intervals)
# Zero frequencies, Parseval and (2) with explicit 4Q²+4pi*n.
tests=misses=0
for Q in [11,19,37,73,101]:
    labels=[x for x in range(3,Q//2+1) if prime(x)]
    rs=[x for x in range(Q+1,2*Q+1) if prime(x)]
    mu=len(labels)*sum(F(1,r) for r in rs)
    mass=mu-len(labels)**2*sum(F(1,r*r) for r in rs)
    for b in (1,2*211,2*223):
        assert all(gcd(r,b)==1 for r in rs)
        for n in (11,89,500,2101):
            for a in (0,37,1050):
                hits=[0]*n
                for r in rs:
                    for l in labels:
                        for t in range(((l-a)*pow(b,-1,r))%r,n,r):
                            hits[t]+=1
                assert hits==[sum((a+b*t-l)%r==0 for l in labels for r in rs)
                              for t in range(n)]
                v=sum(z*z for z in hits)-2*mu*sum(hits)+n*mu**2
                assert hits.count(0)*mu**2<=v<=(4*Q**2+4*F(22,7)*n)*mass
                tests+=1
                misses+=hits.count(0)
print('variance checks, total misses',tests,misses)

from itertools import combinations
N=10002829952
axes=(237157,237163,42175,42177)
assert N-3==p*10003 and 1<10003<P and N%P==799946
assert N**3>=P**5 and N**4<=P**7 and N%2==0
assert all(gcd(x,y)==1 for x,y in combinations(axes,2))
ls={N-q*y for q in axes[:2] for y in axes[2:]}
assert len(ls)==4 and all(prime(x) and 3<=x<=P for x in ls)
print('single owner',p,'labels',sorted(ls))
# Test transfer at arbitrary phases with direct counts and exact Parseval
# sums across the nonzero frequencies for integer weights.
Z=101
ps=[k for k in range(83,103) if prime(k)]
T=[k for k in range(3,Z+1) if prime(k)]
def residue_hist(seq,p):
    a=[0]*p
    for x in seq:a[x%p]+=1
    return a
def energy(a):
    return len(a)*sum(x*x for x in a)-sum(a)**2
for U in [list(range(1201,2399,2)), [x*y for x in ps for y in range(13,23,2)]]:
    for sign in (-1,1):
        disc=F(0); E=F(0); G=F(0)
        for p0 in ps:
            s=residue_hist(T,p0); t=residue_hist(U,p0)
            counts=[sum(s[l]*t[(j-l)%p0] for l in range(p0)) for j in range(p0)]
            target=max(sign*z for z in counts)*sign
            disc+=target-F(len(T)*len(U),p0)
            E+=F(energy(s),p0)
            G+=F(energy(t),p0)
        assert disc**2<=E*G
        print("extreme phase discrepancy",float(disc))
# Weighted diagonal at deliberately coincident progression origins.
from collections import Counter
for length in (500,2600,6300):
    w=Counter(x for d in ps for x in range(0,length,2*d))
    assert length<min(ps)**2
    assert sum(v*v for v in w.values())<=sum(w.values())+len(ps)**2
assert F('.1214043')/F('1.001')>F('.121')
assert (1-F('.399')*F('1.001'))*F(5,3)>1
for K in (F(5,3),F(7,4)):
    rank_exp=(3-K)/2
    height_exp=K+rank_exp-1
    assert rank_exp<1 and height_exp>1 and 3-2*K<=-F(1,3)
    assert F(3,2)-K/2-rank_exp==0
print('weighted diagonal and endpoint budgets passed')
