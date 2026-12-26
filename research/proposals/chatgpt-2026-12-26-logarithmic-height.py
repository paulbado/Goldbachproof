"""Exact scalar and finite identity checks for logarithmic-height switching."""
from fractions import Fraction as Q
from math import gcd, prod, log
from itertools import combinations

gamma=Q(1,100)
for A,C,gap,eta in [(1,14,Q(498,100),4),(2,22,Q(549,100),5),
                     (5,45,Q(669,100),6),(10,80,Q(564,100),5),
                     (20,155,Q(897,100),8)]:
    kappa=Q(27*C,27*C-70)
    coeff=8*A*kappa/(1-gamma)**2
    assert C+A-coeff>gap>eta
    print('A,C',A,C,'kappa',float(kappa),'top coefficient',float(coeff),
          'necessary excess coefficient',float(C+A-coeff))

def primes(n):
    s=[True]*(n+1);s[0]=s[1]=False
    for i in range(2,int(n**.5)+1):
        if s[i]:
            for j in range(i*i,n+1,i):s[j]=False
    return [p for p in range(2,n+1) if s[p]]
def divisors_squarefree(ps):
    out=[(1,1,1)] # d,phi(d),mu(d)
    for p in ps:
        out += [(d*p,f*(p-1),-mu) for d,f,mu in out]
    return sorted(out)

# Every local cancellation, including p=2, verified exact.
local_checks=0
ps=primes(31)
for mask in range(1<<len(ps)):
    excluded=[p for i,p in enumerate(ps) if (mask>>i)&1]
    C2=prod((1-Q(1,(p-1)**2) for p in ps if p>2),start=Q(1))
    h=prod((Q(p-1,p-2) for p in excluded if p>2),start=Q(1))
    V=Q(1,2)*prod((1-Q(1,p) for p in excluded if p>2),start=Q(1))
    A=prod((1+Q(1,p*(p-2)) for p in ps if p>2 and p not in excluded),start=Q(1))
    assert 2*C2*h*V*A==1
    local_checks+=1

# Exact Selberg normal equations and Markov law on truncated divisor sets.
sieve_checks=0
ps=primes(13)
for mask in range(1<<len(ps)):
    selected=[p for i,p in enumerate(ps) if (mask>>i)&1]
    ds=divisors_squarefree(selected)
    full=sum((Q(1,f) for d,f,mu in ds),Q(0))
    assert full==prod((Q(p,p-1) for p in selected),start=Q(1))
    for p in selected:
        assert sum((Q(1,f) for d,f,mu in ds if d%p==0),Q(0))/full==Q(1,p)
    for z in [2,3,5,9,17,32,60]:
        tr=[(d,f,mu) for d,f,mu in ds if d<z]
        G=sum((Q(1,f) for d,f,mu in tr),Q(0))
        lam={}
        for a,fa,ma in tr:
            # mu(j/a)*mu(j)=mu(a) for squarefree divisors a|j
            lam[a]=Q(a*ma)*sum((Q(1,f) for j,f,mj in tr if j%a==0),Q(0))/G
            assert abs(lam[a])<=Q(a,fa)
        assert lam[1]==1
        value=sum((la*lb*Q(gcd(a,b),a*b) for a,la in lam.items()
                   for b,lb in lam.items()),Q(0))
        assert value==1/G
        # Direct finite sieve square vs indicator and rounding envelope.
        for Y in [12,39]:
            S=sum(sum((l for a,l in lam.items() if n%a==0),Q(0))**2 for n in range(1,Y+1))
            count=sum(all(n%p for p in selected) for n in range(1,Y+1))
            assert S>=count
            assert abs(S-Y/G)<=sum(map(abs,lam.values()))**2
            sieve_checks+=1

# Verify genuine row arithmetic: every >P prime power on a base <=P
# occurs on at most one row; full mass identity checked by integer products.
def factor(n,ps):
    r={}
    for p in ps:
        while n%p==0:
            r[p]=r.get(p,0)+1;n//=p
        if p*p>n:break
    if n>1:r[n]=r.get(n,0)+1
    return r
fq=primes(1000)
mass_checks=0; private_checks=0
for P in [31,101,211,503]:
    labels=[p for p in fq if 3<=p<=P]
    for H in [2,3,5,10,23]:
        for off in range(0,100,2):
            N=2*((P*H+off+1)//2)
            omitted={}; full=1; represented=1; extra=1
            for ell in labels:
                n=N-ell;full*=n
                for q,a in factor(n,fq).items():
                    for j in range(1,a+1):
                        if q**j<=P: represented*=q
                        else:
                            extra*=q
                            if q<=P:omitted.setdefault(q,set()).add(ell)
            assert full==represented*extra
            for q,ls in omitted.items():
                assert q*q<=N and len(ls)<=1
                private_checks+=1
            mass_checks+=1
print('local cancellations',local_checks,'finite sieve checks',sieve_checks,
      'actual row mass cases',mass_checks,'omitted-base checks',private_checks)

# Finite obstruction audit: no b below x shares a prime p>x with N.
# The displayed h(N) is finite truncated singular-factor inflation,
# not a count of prime pairs or a test of the limiting proof.
for y in [100,500,2000,10000]:
    x=int(log(y)**2)
    excluded=[p for p in primes(y) if p>x]
    h=prod((Q(p-1,p-2) for p in excluded),start=Q(1))
    H=x//4
    bs=[b for b in range(H+1,2*H+1) if b%2]
    assert all(all(b%p for p in excluded) for b in bs)
    print('short-cofactor probe y,x,H,h=',y,x,H,float(h))
