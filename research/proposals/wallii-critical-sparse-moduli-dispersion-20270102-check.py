#!/usr/bin/env python3
from fractions import Fraction as F
from math import gcd, isqrt, lcm
from random import Random
rng=Random(7)
def ceilfrac(x): return -((-x.numerator)//x.denominator)
def floorfrac(x): return x.numerator//x.denominator
def primes(n):
    return [k for k in range(2,n+1) if all(k%e for e in range(2,isqrt(k)+1))]
def mu(n):
    k=n;s=1
    for p in primes(isqrt(n)):
        if k%p==0:
            k//=p;s=-s
            if k%p==0:return 0
    return -s if k>1 else s
def phi(n):return sum(gcd(i,n)==1 for i in range(1,n+1))

weights_tests=0
for _ in range(120):
    k=rng.randint(1,100); R=rng.randint(2,20)
    ds=[d for d in range(1,R+1) if gcd(d,k)==1 and mu(d)]
    G=sum(F(1,phi(d)) for d in ds)
    lam={d:d*sum(F(mu(l//d)*mu(l),phi(l))/G for l in ds if l%d==0) for d in ds}
    assert lam[1]==1 and all(abs(lam[d])<=F(d,phi(d)) for d in ds)
    assert sum(lam[d]*lam[e]/lcm(d,e) for d in ds for e in ds)==1/G
    lo=rng.randint(10,500); length=rng.randint(1,100); hi=lo+length
    a=next(x for x in range(1,k+1) if gcd(x,k)==1)
    seq=[a+k*j for j in range(lo,hi+1)]
    exact=sum(sum(lam[d] for d in ds if n%d==0)**2 for n in seq)
    exact2=sum(lam[d]*lam[e]*sum(n%lcm(d,e)==0 for n in seq) for d in ds for e in ds)
    assert exact==exact2
    rough=sum(all(n%p for p in primes(R)) for n in seq)
    assert rough<=exact<=F(length,1)/G+R**4
    weights_tests+=1

center_tests=0; hitcount=0
for P in [31,71,127,251]:
    ps=[q for q in primes(P) if q*q>P]
    H=int(P**(5/3)); Q0=int(P**(4/3)); Delta=F(1,H)
    for Q in [Q0,max(P,Q0//2)]:
        D=[q*r for i,q in enumerate(ps) for r in ps[i+1:] if max(P,Q//2)<q*r<=Q]
        for rr in range(1,isqrt(H)+1):
            # Determinant decomposition tested at a rational Dirichlet-center z.
            b=next((j for j in range(1,rr+1) if gcd(j,rr)==1),1)
            z=Delta
            if rr<isqrt(H)//2 and rr>1 and rng.randrange(2):z*=2
            if z*rr*rr>1:continue
            alpha=F(b,rr)+z
            hits=[]
            for d in D:
                for aa in range(ceilfrac(d*(alpha-Delta)),floorfrac(d*(alpha+Delta))+1):
                    if gcd(aa,d)!=1:continue
                    mm=aa*rr-b*d; tt=gcd(d,rr)
                    assert mm!=0 and mm%tt==0 and abs(mm)<=2*rr*z*Q
                    dd=d//tt; mprime=mm//tt; k=rr//tt
                    assert gcd(dd,k)==1 and gcd(mprime,k)==1
                    assert (b*dd+mprime)%k==0
                    assert abs(dd-F(mm,rr*z*tt))<=F(Q,tt)*Delta/z
                    hits.append((aa,d))
            # independent enumeration by determinant, then discard non-reduced fractions
            seen=[]
            for d in D:
                tt=gcd(d,rr); k=rr//tt; dd=d//tt
                for mp in range(-floorfrac(2*rr*z*Q/tt),floorfrac(2*rr*z*Q/tt)+1):
                    if mp==0 or gcd(mp,k)!=1 or (b*dd+mp)%k:continue
                    aa=(b*dd+mp)//k
                    if abs(F(aa,d)-alpha)<=Delta and gcd(aa,d)==1:
                        seen.append((aa,d))
            assert sorted(hits)==sorted(seen)
            center_tests+=1;hitcount+=len(hits)
print(f"Selberg exact cases {weights_tests}; determinant centers {center_tests}; primitive hits {hitcount}; no failure.")
