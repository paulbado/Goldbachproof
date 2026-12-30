"""Rational interval certificates for a largest-prime stratification.
All integer arithmetic, except random generation of finite test examples.
"""
from fractions import Fraction as F
from random import Random
from functools import lru_cache
from sympy import nextprime, primerange, factorint
S=10**12
Q=6000000       # common exponent denominator, divisible by 3 and 1000
def ceildiv(a,b):return -(-a//b)
def fl(x):return x.numerator//x.denominator
def ce(x):return -fl(-x)
def ix(x):
    n=F(x)*Q
    assert n.denominator==1
    return int(n)
def rawlog(x,n=14):
    assert 1<=x<=2
    z=(x-1)/(x+1)
    lo=2*sum((z**(2*j+1)/F(2*j+1) for j in range(n)),F(0))
    return lo,lo+2*z**(2*n+1)/((2*n+1)*(1-z*z))
ln2=rawlog(F(2))
@lru_cache(None)
def log_bounds(x):
    assert x>=1
    k=0
    while x>2:x/=2;k+=1
    l,h=rawlog(x)
    return fl(S*(l+k*ln2[0])),ce(S*(h+k*ln2[1]))
# rho is decreasing on [0,3]. Right endpoint sum bounds J(z) above.
R=[S]*1001;J=0
for i in range(1001,3001):
    z=F(i,1000)
    l,h=log_bounds(z)
    if i>2000:
        lh=log_bounds(z-1)[1]
        J+=ce(F(lh,1000)/z)
    R.append(min(S,max(0,S-l+J)))
def rho_u(u,v):
    # u/v <=3. If u/v<=1 then exact value 1.
    if u<=v:return S
    i=1000*u//v
    assert i<=3000
    return R[i]
def cells(a,b,step):
    while a<b:
        h=min(a+step,b);yield a,h;a=h
K0,K1=ix(F(5,3)),ix(F(42,25))
s0,s1=ix('1.295'),ix('1.414')
c0,c1=ix('.13'),ix(F(5,24))
half=ix('.5')
tstep=ix('.00025'); sstep=ix('.00025')
def cap(kl,kh,theta):
    # s is descending, w=K-s. All p-marked t<=c1 have w>t.
    ss=list(cells(s0,s1,sstep))[::-1]
    bmax=kh-s0
    # very smooth portion: rho(w/c0)
    un=0
    for l,h in ss:
        ru=rho_u(kl-h,c0)
        # integral 2*s*rho/(theta-w) ds, all bounds outward
        un+=ceildiv(2*h*ru*(h-l),Q*(theta-kh+l))
    mid=0
    for tlo,thi in cells(c0,c1,tstep):
        alpha=min(bmax-tlo,thi);beta=F(half-thi,2)
        if alpha>=beta:f=S
        else:
            loglo=log_bounds(beta/alpha)[0]
            f=min(S,ceildiv(S*S,S+loglo))
        budget=f;weighted=0
        for l,h in ss:
            ru=rho_u(kl-h-thi,thi)
            cell=ceildiv(2*ru*(h-l),theta-kh+l)
            take=min(budget,cell)
            weighted+=ceildiv(h*take,Q)
            budget-=take
            if budget<=0:break
        weighted=min(weighted,ceildiv((kh-half)*S,Q))
        # dt/t upper bound, not just geometric area
        mid+=ceildiv(weighted*(thi-tlo),tlo)
    return mid,un
# Reproduce older non-smooth endpoint upper by a simple sharper rational
# bathtub in the same 1D t mesh as ed1bb88. Monotonicity in K from that note.
def expminus_lo(x):
    from math import factorial
    assert 0<=x<=F(1,2)
    return F(fl(S*sum(((-x)**j/F(factorial(j)) for j in range(14)),F(0))),S)
@lru_cache(None)
def old_large(k):
    a,b=k-s1,k-s0
    out=0
    for t,hi in cells(c1,b,ix('.0005')):
        x=max(a,t);al=b-t;be=F(half-t,2)
        FU=F(1) if al>=be else F(ceildiv(S*S,S+log_bounds(be/al)[0]),S)
        A=F(2*log_bounds(F(half-x,half-b))[1],S)
        u=min(F(1),FU,A)
        D=min(F(k-half,Q),F(k-half,Q)*u+F(2*(half-x),Q)*(1-expminus_lo(u/2)))
        out+=ce(S*D*F(hi-t,t))
    return out
large=old_large(K1)
print('large mark bound at K1',large/S,flush=True)
assert large<=615000000000
# a simultaneous bound (rather than combining unmatched endpoints)
for theta in map(ix,['.5','.655','.653']):
    maxsmooth=maxtotal=0
    for i in range(20):
        kl=K0+(K1-K0)*i//20;kh=K0+(K1-K0)*(i+1)//20
        mid,un=cap(kl,kh,theta);v=mid+un
        # old large-mark cap monotone in K, either evaluate endpoint
        # of each cell or use whole-band bound; use endpoint for sharpness.
        big=old_large(kh)
        maxsmooth=max(maxsmooth,v);maxtotal=max(maxtotal,v+big)
        print('theta/K interval',theta/Q,kl/Q,kh/Q,'mid',mid/S,'very smooth',un/S,'sum',v/S,'with large', (v+big)/S,flush=True)
    print('MAX',theta/Q,maxsmooth/S,maxtotal/S,flush=True)
    if theta==ix('.5'):assert maxsmooth<=822407923836
    if theta==ix('.655'):assert maxtotal<=1161975545338
    if theta==ix('.653'):assert maxtotal<=1165315961417

# Target the newly treated largest-prime mark, including repeated max p.
rng=Random(2026123004);P=int(nextprime(10**8))
hits=gaps=repeated=0
for i in range(14000):
    p=int(nextprime(int(P**rng.uniform(.1301,float(F(5,24))-.002))))
    if p**100<P**13 or p**24>P**5:continue
    e=2*rng.randrange(1,p*p//2+1)+1
    if e>p*p or max(factorint(e))>p:continue
    v=p*e;s=rng.uniform(1.296,1.413)
    q=int(nextprime(int(P**(s/2)*rng.uniform(.85,.99))))
    r=int(nextprime(int(P**s/q)))
    ell=int(nextprime(rng.randrange(100,1000000))); N=ell+v*q*r
    if not (N%2==0 and N**3>=P**5 and N**25<=P**42 and q*q>P and r*r>P and q!=r and max(q,r)<=P and ell<=P):continue
    if not ((q*r)**200>=P**259 and (q*r)**500<=P**707):continue
    n=N-ell
    R0=[int(j) for j in primerange(3,300) if j!=p and N%j and (p*int(j)**2)**2<=P and (j>p or (p*int(j))**200*P**259>N**200)]
    assert all(n%j for j in R0)
    hits+=1;gaps+=bool(R0);repeated+=e%p==0
print('finite newly marked rows',hits,'nonempty gaps',gaps,'repeated mark',repeated,flush=True)
assert hits>100 and gaps>0

# Exact combinatorial identity (at most two distinct divisors > y).
from itertools import combinations
ntests=0
for y in (13,19,23):
    for v in range(1,min(y**3,10000)+1):
        pp=[p for p in factorint(v) if p>y]
        assert len(pp)<=2
        assert int(not pp)==1-len(pp)+sum(1 for _ in combinations(pp,2))
        ntests+=1
assert ntests==19056
print("exact two-divisor inclusion-exclusion checks",ntests)
