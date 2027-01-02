from fractions import Fraction as Q
from random import Random
from math import isqrt
def primes(n):
    s=bytearray([1])*(n+1); s[:2]=bytes(2)
    for p in range(2,isqrt(n)+1):
        if s[p]: s[p*p::p]=bytes((n-p*p)//p+1)
    return [p for p in range(2,n+1) if s[p]]
def factor(n,ps):
    a={}
    for p in ps:
        if p*p>n: break
        while n%p==0: a[p]=a.get(p,0)+1;n//=p
    if n>1:a[n]=a.get(n,0)+1
    return a
B=Q(18,100);lam=Q(319,1000);g=Q(1,10000);c=g/200
cap=2*B/lam*c/g
assert cap==Q(9,1595) and g/Q(15,1000)==Q(1,150)
assert Q(815,10000)-cap-Q(1,150)>Q(69,1000)
for p in primes(10000)[1:]:
    F=Q(p-1,p-2)
    assert 1+F/(p-1)==F
rng=Random(2002); nr=nt=ns=0
ps=primes(10000)
for P in [1009,5003,20011]:
    I=primes(P)[1:]
    for _ in range(20):
        N=2*rng.randint(int(P**(5/3)/2)+1,int(P**1.68/2))
        for i in I:
            fac=factor(N-i,ps);nr+=1
            if sum(e for p,e in fac.items() if p*p>P)!=3:continue
            v=1
            for p,e in fac.items():
                if p*p<=P:v*=p**e
            assert v**50<P**9; nt+=1
            for cutoff in [3,5,7,11]:
                b=d=1
                for p,e in fac.items():
                    if p*p<=P:
                        if p<=cutoff:b*=p**e
                        else:d*=p**e
                assert b*d==v
                for k in [2,3,5]:
                    if v>k*k and b<=k:assert d>k
                    if b<=k<=cutoff:assert not any(k<p<=cutoff and p*p<=P for p in fac)
                    ns+=1
print("PASS",nr,"actual prime rows",nt,"three-high rows",ns,"split tests",float(Q(815,10000)-cap-Q(1,150)))
