"""Finite singleton and Cramer checks, not a distribution proof."""
from fractions import Fraction as F
from math import gcd,prod
from itertools import combinations
def primes(m):
    p=bytearray(b'\x01')*(m+1);p[:2]=b'\x00\x00'
    for j in range(2,int(m**.5)+1):
        if p[j]:p[j*j::j]=b'\x00'*((m-j*j)//j+1)
    return [j for j in range(2,m+1) if p[j]]
def pairs(x,N,A):
    return [(a,h,N-a*h) for a in A for h in range(-(-(N-2*x)//a),(N-x-1)//a+1)]
checks=0
for x in range(3,24):
    for N in range(3*x,9*x+1):
        A=range(1,(N-2*x)//x+1);D=pairs(x,N,A)
        assert len({h for a,h,n in D})==len(D)
        assert all(x<n<=2*x for a,h,n in D)
        assert all(sum((N-n)%a==0 for n in range(x+1,2*x+1))==sum(u==a for u,h,n in D) for a in A)
        checks+=1
print('singleton checks',checks)
x,N,A=100000,215443470,[p*q for p in (5,7,11) for q in (13,17)]
D=pairs(x,N,A);PS=set(primes(2*x))
assert len(D)==5888==len({h for a,h,n in D})
assert sum(n in PS for a,h,n in D)==211
assert sum(3 for a,h,n in D if gcd(n,6)==1)==5889
print('illustration: 5888 pairs, 211 prime pairs, Cramer mass 5889')
checks=0
for a in range(1,19):
    for N in range(a):
        for y in range(0,35,3):
            for w in (3,5,7,11):
                ps=primes(w);C=prod(F(p,p-1) for p in ps)
                target=sum(gcd(n,prod(ps))==1 for n in range(1,y+1) if n%a==N%a)
                if any(a%p==0 and N%p==0 for p in ps):
                    assert target==0;continue
                keep=[p for p in ps if a%p];pcount=F(0);pdens=F(0)
                exact=F(y,a)*prod(1-F(1,p) for p in keep)
                for k in range(len(keep)+1):
                    for ss in combinations(keep,k):
                        d=prod(ss);actual=sum(n%d==0 for n in range(1,y+1) if n%a==N%a)
                        assert abs(actual-F(y,a*d))<=1
                        pcount+=(-1)**k*actual;pdens+=(-1)**k*F(y,a*d)
                    assert (pcount>=target and pdens>=exact) if k%2==0 else (pcount<=target and pdens<=exact)
                assert pcount==target and pdens==exact
                assert C*exact==F(y,a)*prod(F(p,p-1) for p in ps if a%p==0)
                checks+=1
print('CRT/Bonferroni checks',checks)
