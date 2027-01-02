from fractions import Fraction as F
from math import isqrt, log
from collections import defaultdict

def J(u, n=16):
    return sum(u**k/k for k in range(1,n+1))+u**(n+1)/((n+1)*(1-u))

for h,b,g,marg,qfloor in [
    (F(13,20),F(1,500),F(1,2000000),F(31,1000),F(8,1000)),
    (F(63,100),F(1,200),F(1,100000),F(46,1000),F(13,1000))]:
    c=F(51,50); eta=F(1,100)
    margin=F(197,300)+c*(h-F(1,2))-2*J(2*h-1)-F(500,29)*J(b)-F(84,25)*J(2*b)-F(42,25)*g/b-F(42,25)*eta
    assert margin>marg and margin/(2*h/(1-h))>qfloor
    assert F(2,3)*eta*c>F(6,1000)
    print('band',h,b,g,'margin',float(margin),'q floor',float(margin/(2*h/(1-h))))
# Independent finite arithmetic stress test. Cutoffs deliberately relaxed so
# small sample sizes are non-vacuous. No claim of actual BF.
def primes(n):
    sieve=[True]*(n+1); sieve[0]=sieve[1]=False
    for p in range(2,isqrt(n)+1):
        if sieve[p]:
            sieve[p*p:n+1:p]=[False]*(((n-p*p)//p)+1)
    return [p for p in range(2,n+1) if sieve[p]]
ps=primes(200000)
systems=fibres=marked=0
for P in [101,251,503,1009,2003]:
    I=[i for i in ps if 2<i<=P]
    for off in range(0,40,2):
        N=2*(int(P**(5/3))//2)+off
        by=defaultdict(list)
        for i in I:
            v=N-i; low=[]; high=[]
            for p in ps:
                if p*p>v: break
                while v%p==0:
                    (low if p<=isqrt(P) else high).append(p);v//=p
            if v>1: (low if v<=isqrt(P) else high).append(v)
            d=1
            for p in sorted(low,reverse=True):
                d*=p
                if d>3: break
            for q in set(high):
                if P**.6<q<=P/3: by[q].append((i,d if d>3 else 0))
        for q,rows in by.items():
            groups=defaultdict(list)
            for i,d in rows:
                if d:
                    assert (N-i)%(q*d)==0 and d>3
                    groups[d].append(i)
            n=len(rows); b=sum(map(len,groups.values())); k=len(groups)
            for d,ls in groups.items():
                assert len(ls)<=1+F(P,2*q*d)
                assert all((j-i)%(2*q*d)==0 for i,j in zip(ls,ls[1:]))
            if not b: continue
            fibres+=1;marked+=b
            assert b<=k*(1+F(P,2*q*3))
            if b>=F(1,10)*n:
                c0=F(n*q,len(I))
                assert k>=F(2,3)*F(1,10)*c0*len(I)*3/P
        systems+=1
print('finite diagnostics',systems,'systems',fibres,'marked fibres',marked,'marked incidences')
