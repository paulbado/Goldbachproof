"""Exact scalar/algebra audit of the prime-only moment proposal.
Not a verification of the analytic estimates."""
from fractions import Fraction as F
from itertools import product, permutations
from math import gcd, prod, factorial
from random import Random

# Positive atanh series bounds, including exact rational geometric tail.
def log_unit(x):
    assert 1<=x<=2
    t=(x-1)/(x+1); p=t; a=F(0)
    for k in range(12):
        a+=2*p/(2*k+1); p*=t*t
    return a,a+2*p/(25*(1-t*t))
LOG2=log_unit(F(2))
def log_bounds(x):
    assert x>=1
    k=0
    while x>=2: x/=2; k+=1
    a,b=log_unit(x)
    return a+k*LOG2[0],b+k*LOG2[1]

z=F('.15'); w=F('.375')
a0=F('.5001'); dt=F('.0005')
v0=F('.1501'); dv=F('.0025')
def cutoff(t):
    # Same cutoff as #115, with Kmax fixed at 1.667.
    return F(2,7)*(max((14-F('1.667')-10*t)/14,1-F('1.667')/6-t/2)-F('.0005'))
assert cutoff(a0)<z
lower=F(0); cells=0
# Round down after each coefficient and cell mass to avoid growing denominators.
scale=10**12
def floorfrac(x):
    return F(x.numerator*scale//x.denominator,scale)
log_ratios=[log_bounds((v0+(j+1)*dv)/(v0+j*dv))[0] for j in range(39)]
for i in range(60):
    a=a0+i*dt; b=a+dt
    D=2-3*b-F('.001'); Dmax=2-3*a-F('.001')
    assert 2*z<D<Dmax<4*z and D>w and Dmax-z<3*z
    assert cutoff(a)<=cutoff(a0)<z
    main=2/D*log_bounds(D/z-1)[0]
    Iupper=2/D*log_bounds(w/z)[1]+2*(1/D-1/w)*log_bounds((D-z)/(D-w))[0]
    for j in range(39):
        v=v0+j*dv; V=v+dv
        assert z<v<V<a/2 and V<=F('.2476')
        eta=3-(1-v)/w; assert eta>0
        B=floorfrac(main-Iupper/eta)
        if B>0:
            lower+=floorfrac(dt*B*log_ratios[j]/3)
            cells+=1
assert lower>F('.00075')
print("Certified lower C_strip/P >",float(lower),"positive cells:",cells)

# Generate set partitions by insertion.
def partitions(n):
    if n==0:
        yield ()
        return
    for pi in partitions(n-1):
        yield pi+((n-1,),)
        for j,B in enumerate(pi):
            yield pi[:j]+(B+(n-1,),)+pi[j+1:]
def mob(pi):
    return prod((-1)**(len(B)-1)*factorial(len(B)-1) for B in pi)

checks=0
for s in [2,4,6]:
    ps=list(partitions(s))
    for labels in product(range(3),repeat=s):
        value=sum(mob(pi) for pi in ps if all(len({labels[j] for j in B})==1 for B in pi))
        assert value==int(len(set(labels))==s)
        checks+=1
print("Exact partition indicators:",checks)

# Exact signed centered congruence of reduced distinct denominators.
# For every q, the original modular congruence is equivalent to q|Delta,
# and q|Delta forces every denominator to be a unit. Complement divisors
# have the same gcd property. The centered orthogonality is integer q*I-1.
checks=0
rng=Random(412)
for s in [2,4,6]:
    for trial in range(100):
        pp=rng.sample([11,13,17,19,23,29,31,37],s)
        hh=[rng.choice([*range(-10,0),*range(1,11)]) for _ in pp]
        Dprod=prod(pp); Delta=sum(h*(Dprod//p) for p,h in zip(pp,hh))
        assert Delta!=0 and gcd(Delta,Dprod)==1
        for q in range(2,80):
            if Delta%q==0:
                assert gcd(q,Dprod)==1
                d=abs(Delta)//q
                assert gcd(d,Dprod)==1 and Delta//(Delta//q)==q
            if gcd(q,Dprod)==1:
                r=sum(h*pow(p,-1,q) for p,h in zip(pp,hh))%q
                assert (r==0)==(Delta%q==0)
                assert q*int(r==0)-1==q*int(Delta%q==0)-1
            checks+=1
print("Distinct-denominator modular/complement identities:",checks)

# Odd restriction on arbitrary odd products (including shared prime factors).
for q in [31,37,41]:
    for a in range(1,q):
        for p in [5,7,11]:
            for d in [1,3,5,9]:
                X=447
                ct=lambda Y,c:sum(l%(p*d)==0 and l%q==c for l in range(1,Y+1))
                odd=sum(l%(p*d)==0 and l%q==a for l in range(1,X+1,2))
                assert odd==ct(X,a)-ct(X//2,a*pow(2,-1,q)%q)
print("Exact odd restriction: passed")

# Uniform upper budget supplement: disjoint least-prime composite correction.
dt1=F('.001'); dv1=F('.0025')
gain=F(0); loss=F(0); nc=0; orders=set()
for i in range(150):
    a=a0+i*dt1; b=a+dt1
    aa=1-a-F('.001'); ab=1-b-F('.001')
    za=aa/3
    loss+=dt1*(2/ab-2/(1-b))
    for j in range(1,100):
        v=j*dv1; V=v+dv1
        if v<za: continue
        admissible=[]
        for k in range(2,21):
            if V>=a/k: continue
            D=(k-(k+1)*b)/(k-1)-F('.001')
            if D>2*V:
                admissible.append((D,k))
        if not admissible: continue
        D,k=max(admissible)
        assert 2*V<D<3*V
        assert (k-(k+1)*a)/(k-1)-F('.001')<=aa
        coeff=floorfrac(2/D*log_bounds(D/V-1)[0]*log_bounds(V/v)[0])
        gain+=floorfrac(dt1*coeff)
        nc+=1; orders.add(k)
assert gain>F('.03613')
assert loss<F('.001724')
assert gain-loss>F('.034')
print("Disjoint mark gain >",float(gain),"upper slack loss <",float(loss),
      "net >",float(gain-loss),"cells:",nc,"orders:",sorted(orders))
