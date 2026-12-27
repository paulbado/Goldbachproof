"""One-sided rational certificates for the two sieve constants, plus finite row diagnostics."""
from fractions import Fraction as Q
from math import factorial, isqrt, log
from collections import Counter
SCALE=10**10
def log_bounds(x, n=20):
    assert 1<=x<=2
    v=(x-1)/(x+1)
    w=2*sum((v**(2*j+1)/Q(2*j+1) for j in range(n)),Q(0))
    return w, w+2*v**(2*n+1)/((2*n+1)*(1-v*v))
def fl(x): return x.numerator//x.denominator
def expsum(x,n):
    return sum((x**k/Q(factorial(k)) for k in range(n+1)),Q(0))
def exp_upper(x,n=20):
    assert x>=0 and x<n+2
    return expsum(x,n)+x**(n+1)/Q(factorial(n+1))/(1-x/Q(n+2))
# Euler bound gamma > H_n-log n-1/(2n); log 100=6log2+log(25/16).
gamma_lo=sum((Q(1,k) for k in range(1,101)),Q(0))-(6*log_bounds(Q(2))[1]+log_bounds(Q(25,16))[1])-Q(1,200)
assert gamma_lo>Q(577,1000)
A0=Q(2535,100)
assert 8*expsum(Q(1154,1000),12)>A0
# DHR: F(u) >= A0/[u^2(1-2I(min(u,4)))], also >=1.
def F_lo(u):
    t=min(u,Q(4))
    I=log_bounds(t/2)[0]+4/t-2/(t*t)-Q(3,2)
    return max(Q(1), A0/(u*u*(1-2*I)))
g=0
for k in range(4267,6400):
    a=Q(k,1000);b=Q(k+1,1000)
    g+=fl(SCALE*(b*b-a*a)*(F_lo(b-1)-1))
gain=Q(g,SCALE)
K=Q(4267,1000)**2-gain
assert K<Q(26,5)
# Singleton mass via monotonicity on 587 fixed exponent bands.
lower=0
for k in range(589,1176):
    a=Q(k,10000);b=Q(k+1,10000)
    s=17*(Q(499,1000)-b)
    assert s>Q(32,5)
    lower+=fl(SCALE*2*log_bounds(b/a)[0]*(1-Q(26,5)/s**2))
lower=Q(lower,SCALE)
assert lower>Q(1235,1000)
# Selberg denominator via Chernoff.
t=Q(27,20);s=17*Q(499,2000)
series=2*sum((t**k/Q(k*factorial(k)) for k in range(1,21)),Q(0))
tail=2*t**21/Q(21*factorial(21))/(1-t/Q(22))
assert series+tail-t*s < -Q(7,4)
assert 1/expsum(Q(7,4),16)<Q(174,1000)
upper=1/(1-Q(174,1000))
assert upper<Q(1212,1000)
print("gamma lower",float(gamma_lo),"gain lower",float(gain),"K upper",float(K))
print("singleton mass lower",float(lower),"population upper",float(upper),"margin",float(lower-upper))
# Finite check: use wider diagnostic H to expose rows. The asymptotic
# exponent band is checked by exact integer powers, not floating cutoffs.
LIM=300000
spf=list(range(LIM+1))
for p in range(2,isqrt(LIM)+1):
 if spf[p]==p:
    for v in range(p*p,LIM+1,p):
      if spf[v]==v:spf[v]=p
pr=[p for p in range(2,LIM+1) if spf[p]==p]
from bisect import bisect_right
def fac(n):
    f=[]
    while n>1:p=spf[n];f.append(p);n//=p
    return f
rows=0; counters=Counter()
for N in range(20000,LIM+1,200):
 for m in (3,7):
    if N%m==0:continue
    H=int(N/log(N)**3)
    for ell in pr[bisect_right(pr,H/2):bisect_right(pr,H)]:
      if ell%m!=N%m:continue
      q=(N-ell)//m;r=N-q
      fq,fr=fac(q),fac(r)
      fs=[ell]+fq+fr
      if len(fs)!=len(set(fs)):continue
      if any(p**17<2*N for p in fq+fr):continue
      # X^.1176 = X^(147/1250), integer comparisons via powers.
      h=sum(p**1250<=N**147 for p in fq+fr)
      # since 2/17 > .1176, no product of two rough primes is in this cutoff.
      small=[]
      for f in (fq,fr):
        d=[(1,1)]
        for p in f:d += [(a*p,-mu) for a,mu in d]
        small.append([(a,mu) for a,mu in d if a**1250<=N**147])
      val=sum(va*vb for a,va in small[0] for b,vb in small[1] if (a*b)**1250<=N**147)
      assert val==1-h
      rows+=1;counters[h]+=1
print("finite rows",rows,"h hist",sorted(counters.items()),"truncated total",sum((1-h)*v for h,v in counters.items()))

# Optional random finite diagnostic on F (not the squarefree family); primality
# beyond 64 bits is probable, and the window endpoints use floating logs.
if __import__('sys').argv[1:] == ['--sample']:
    from sympy import primerange,isprime
    from random import Random
    rng=Random(20261227)
    for N in [10**k+4 for k in (12,15,18,21,27,33)]:
        X=N;H=int(X/log(X)**3);y=X**.1176
        primes=list(primerange(2,int(y)+1))
        sm=[p for p in primes if p**17<2*X]
        marks=[p for p in primes if p**17>=2*X and p**1250<=X**147]
        start=H//2+1
        while start%2==0 or start%3!=N%3:start+=1
        n=(H-start)//6+1
        count=mass=labels=0
        while labels<12000:
            ell=start+6*rng.randrange(n)
            if not isprime(ell):continue
            labels+=1
            q=(N-ell)//3;r=N-q
            if any(q%p==0 or r%p==0 for p in sm):continue
            count+=1
            mass+=sum((q%p==0)+(r%p==0) for p in marks)
        print('sample',N,'rough rows',count,'singleton mass',mass)
