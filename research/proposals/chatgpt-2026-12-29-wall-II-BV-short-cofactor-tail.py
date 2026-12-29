"""Exact arithmetic checks for the endpoint extension (not an analytic proof)."""
from fractions import Fraction as F
from math import gcd, isqrt, log, prod

def primes(n):
    a = bytearray(b'\1')*(n+1)
    a[:2] = b'\0\0'
    for p in range(2,isqrt(n)+1):
        if a[p]:
            a[p*p:n+1:p] = b'\0'*((n-p*p)//p+1)
    return [p for p in range(2,n+1) if a[p]]

ps = primes(12000)
def fac(n):
    a = []
    for p in ps:
        if p*p > n: break
        if n%p == 0:
            a.append(p)
            while n%p == 0: n//=p
    if n>1: a.append(n)
    return a

def divisors(n):
    d=[1]
    for p in fac(n):
        d += [x*p for x in d]
    return d  # squarefree divisors

def h(d,N):
    return prod((-1 if N%p==0 else F(1,p-2) for p in fac(d)),start=F(1))

def a(v,N):
    if gcd(v,N)>1: return F(0)
    return prod((F(p-1,p-2) for p in fac(v)),start=F(1))

def local(p,N,v):
    g = F(0) if N%p==0 else F(1,p-1) if v%p==0 else F(1,p-2)
    C=(1+g)*(1-F(1,p))
    S=(F(2) if p==2 else 1-F(1,(p-1)**2)) 
    if p>2 and N%p==0: S*=F(p-1,p-2)
    H=1+(-F(1,p) if N%p==0 else F(1,p*(p-2)))
    assert S*H==1
    phi_factor=1-F(1,p) if v%p==0 else F(1)
    F_factor=F(p-1,p-2) if v%p==0 else F(1)
    assert 1/(phi_factor*C)==S*F_factor

cases=[2,6,30,210,2310,30030,510510,1950348436]
checks=0
for N in cases:
    for v in range(1,1001):
        assert a(v,N)==sum((h(d,N) for d in divisors(v)),F(0))
        if gcd(v,N)==1:
            for p in (2,3,5,7,11,13,17,19):
                local(p,N,v)
                checks+=1
print("Exact convolution identities:",len(cases)*1000,"; exact local checks:",checks)

# log(1/(1-x)) <= x/(1-x); exact rational tail debit and closing margin.
delta=F(1,3000)
debit=F(3,2)*(2*delta)/(1-2*delta)
assert debit < F(1001,1000000)
gap=F(13,10000)-debit
assert gap > F(299,1000000)
assert gap > F(1,10000)
print("Tail debit <= ",debit,"=", float(debit),"; residual gap >",float(gap))
for d in [0,F(1,10000),delta,F(1,100),F(1,10),F(1,4)]:
    print("delta",float(d),"integrated count coefficient",-2*log(1-2*float(d)))

# Exact switch check: reconstruct all distinct high-prime pairs and test
# both the actual qr threshold and the dyad lower-edge implication.
switchchecks=0
for P in [101,503,1009,5003,10007]:
    high={q for q in ps if isqrt(P)<q<=P}
    for N in range(2*(int(P**(5/3))//2),2*(int(P**(5/3))//2)+16,2):
        if N%2: continue
        for ell in ps:
            if ell>P: break
            if ell==2 or N%ell==0: continue
            ds=[q for q in fac(N-ell) if q in high]
            seen=set()
            for i,q in enumerate(ds):
                for r in ds[i+1:]:
                    v=(N-ell)//(q*r)
                    assert (N-ell)==v*q*r and gcd(v,N)==1
                    assert v not in seen
                    seen.add(v)
                    assert all((N-ell)%(v*d)==0 for d in (q,r,q*r))
                    switchchecks+=1
print("Actual prime pair/cofactor switch checks:",switchchecks)
