"""Finite diagnostics for wallii unweighted reciprocal terminal sieve.
This is not an asymptotic proof, a check of any infinite height, or a Lean kernel run.
"""
from fractions import Fraction as F
from math import gcd, lcm, prod, sqrt, pi
from cmath import exp
from random import Random

rng = Random(971031)
a,b,delta=F(5,3),F(42,25),F(3,200)
sigma,h,u,t=F(29,250),F(581,5000),F(59,250),F(18,25)
main={
 "ET":1+sigma-h,
 "I-1":sigma+(b+h)/2+(1-delta)*(2*u-F(1,2)),
 "I-2":2*sigma+F(3,2)-a/2,
 "II-diag1":(b+h)/2+sigma*(1+t)/2,
 "II-corr1":F(7,8)+sigma*(5-t)/4,
 "II-diag2":1-u/2+sigma,
 "II-corr2":F(5,4)-a/4+F(5,4)*sigma,
 "II-last":F(3,4)+F(5,4)*sigma,
 "powers":F(1,2)+sigma,
}
margins=[a-sigma-F(3,2), 2*(1-delta)-b-h, F(1,2)-2*u,u/2-sigma]
assert all(v>0 for v in margins)
assert max(main.values())==F(4999,5000)<1
s0,h0,u0=F(999,10000),F(1001,10000),F(21,100)
fallback={
 "ET":1+s0-h0,
 "I-1":s0+(b+h0)/2+(1-delta)*(2*u0-F(1,2)),
 "I-2":2*s0+F(3,2)-a/2,
 "II-diag1":(b+h0+s0)/2,
 "II-corr1":F(7,8)+F(5,4)*s0,
 "II-diag2":1-u0/2+s0,
 "II-corr2":F(5,4)-a/4+F(3,2)*s0,
 "powers":F(1,2)+s0,
}
assert max(fallback.values())==F(7999,8000)<1
for v in main.values(): assert v<1
for v in fallback.values(): assert v<1
def loss(d): return (2/sigma)*(d+d*d/(2*(1-d)))
assert loss(F(1,1000))==F(1999,115884)<F(173,10000)
assert loss(F(1,10000))==F(19999,11598840)<F(18,10000)
d=F(147,10000)
center=1-loss(d)-1/(2*(F(2,3)+d))
assert center==F(2532970249,233630000680)>F(1,100)
print("main exponents:",{k:float(v) for k,v in main.items()})
print("fallback exponents:",{k:float(v) for k,v in fallback.items()})
print("center fraction lower =",center,float(center))

# Small sieve and arithmetic utilities
def primes_upto(n):
    isp=bytearray(b'\1')*(n+1); isp[:2]=b'\0\0'
    for p in range(2,int(sqrt(n))+1):
        if isp[p]: isp[p*p:n+1:p]=b'\0'*((n-p*p)//p+1)
    return [i for i in range(n+1) if isp[i]]
smallpr=primes_upto(7000)
def primefactors(n):
    f=[]
    for p in smallpr:
        if p*p>n: break
        if n%p==0:
            f.append(p)
            while n%p==0: n//=p
    if n>1: f.append(n)
    return f
def sqfree(n): return prod(primefactors(n))==n
def mu(n): return (-1)**len(primefactors(n)) if sqfree(n) else 0
def Hf(n): return F(1,prod(p-1 for p in primefactors(n)))
sf=[d for d in range(1,150) if sqfree(d)]
# Exact Selberg finite minimum and coefficient bound
quad_tests=0
for z in range(1,80):
    ds=[d for d in sf if d<=z]
    G=sum(Hf(d) for d in ds)
    lam={d: mu(d)*prod(1+Hf(p) for p in primefactors(d))*
      sum(Hf(l) for l in ds if l*d<=z and gcd(l,d)==1)/G for d in ds}
    assert lam[1]==1 and all(abs(v)<=1 for v in lam.values())
    Q=sum(lam[d]*lam[e]/lcm(d,e) for d in ds for e in ds)
    assert Q==1/G
    quad_tests += len(ds)**2
print("Selberg square ordered terms checked:",quad_tests)

# Integer floor difference, including d=1, nonreduced target and exact endpoints.
floor_tests=0
for _ in range(30000):
    q=rng.choice([p for p in smallpr if 151<p<1500])
    d=rng.choice(sf); N=2*rng.randint(2000,25000)
    P=rng.choice([p for p in smallpr if 101<p<2100])
    n1,n2=N-P-1,N-3
    r=0 if d==1 else (N*pow(q,-1,d))%d
    explicit=sum((N-j*q)%d==0 for j in range(n1//q+1,n2//q+1))
    via=(n2-r*q)//(q*d)-(n1-r*q)//(q*d)
    assert explicit==via
    floor_tests+=1
print("floor identities checked:",floor_tests)

# Correlation residue and CRT degeneracy exact (integers, no complex tolerance).
crt_tests=0
for _ in range(3000):
    d=rng.choice(sf); k=rng.randint(1,100); N=2*rng.randint(1,1000)
    n=rng.randint(1,200); ell=rng.randint(1,80)
    if gcd(n*(n+ell),d)!=1: continue
    d1=d//gcd(d,k*N); d2=d1//gcd(d1,ell)
    C=0 if d==1 else (k*N*ell*pow(n*(n+ell),-1,d))%d
    assert d2==d//gcd(d,C)
    for m in range(d):
        if gcd(m,d)!=1: continue
        if d>1:
            direct=(-k*N*pow(m*(n+ell),-1,d)+k*N*pow(m*n,-1,d))%d
            assert direct==(C*pow(m,-1,d))%d
        for p in primefactors(d):
            assert (C%p!=0)==(d2%p==0)
        crt_tests+=1
print("exact CRT correlation cases:",crt_tests)

# Local normalized Fourier blocks, degenerates exactly and Weil bound numerically.
fft_tests=0
for p in [p for p in smallpr if p<=67]:
    for c in range(p):
        vals=[]
        for nu in range(p):
            v=sum(exp(2j*pi*((c*pow(m,-1,p)-nu*m)%p)/p)
                  for m in range(1,p))/p
            vals.append(v)
            if c:
                assert abs(v)<=2/sqrt(p)+1e-10
            else:
                assert abs(v-((p-1)/p if nu==0 else -1/p))<1e-10
            fft_tests+=1
        if c==0:
            assert abs(sum(abs(v) for v in vals)-2*(1-1/p))<1e-10
print("local Fourier entries checked:",fft_tests)

# Actual prime incidence against switched pairs on sample real finite heights.
actual_heights=actual_pairs=0
for P in [101,211,503,1009,2003,4001,6991]:
    if P not in smallpr: continue
    lo=int(P**(5/3))+2
    hi=int(P**1.68)
    if lo>=hi: continue
    Ip=[i for i in smallpr if 3<=i<=P]
    Ip_set=set(Ip)
    # Deliberately broaden terminal band at small P to get actual samples.
    T=0.9*P
    Q=[q for q in smallpr if T<q<P]
    for _ in range(100):
        N=2*rng.randint((lo+1)//2,hi//2)
        n1,n2=N-P-1,N-3
        direct={(i,q) for i in Ip for q in Q if (N-i)%q==0}
        switch={(N-j*q,q) for q in Q for j in range(n1//q+1,n2//q+1)
                if N-j*q in Ip_set}
        assert direct==switch
        if T*T>N: assert len(direct)==len({i for i,q in direct})
        actual_heights+=1; actual_pairs+=len(direct)
print("actual heights, terminal incidences:",actual_heights,actual_pairs)
print("ALL CHECKS PASSED (finite diagnostics only)")
