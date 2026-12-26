"""Exact finite checks. Run without -O. No certification of asymptotics."""
from fractions import Fraction as F
from math import gcd,lcm,prod,isqrt
from random import Random

assert __debug__
A,B,C,D,E=F(5,3),F(9,4),F('3.01'),F('3.1'),F('2.94')
for lo,hi,a,m,b,k in [(A,B,F('.989'),F('.9781'),48,3),
                       (B,C,F('.989'),F('.9781'),168,4),
                       (C,D,F('.9906'),F('.9813'),168,4)]:
    assert 2*a<1+m
    for K in (lo,hi):
        cost=b*(1-a*a)/(2*(k-K)**2)
        print("K, cost, margin",K,float(cost),float(K-1-cost))
        assert 1+cost < F('.97')*K
        assert K-1-cost>F(".134")
assert max(F('.9781')/3,F('.9813')/C,1/D)<F('.3261')
assert max(F('.9781')/E,F('.34')-F('.02')/E)<F('.3332')
assert F('.9745')+27*(1-F('.9745')**2)/2<A

# Check the joint main term on every residue of x, y modulo lcm(s,r).
sq=[i for i in range(1,18) if all(i%(j*j) for j in range(2,isqrt(i)+1))]
n=0
for s in sq:
    for r in sq:
        M=lcm(s,r)
        for N in (0,1,6,35,210,842):
            numerator=F(0)
            for x in range(0,M,s):
                g=gcd(x,r)
                R=r//g
                assert gcd(lcm(s,g),R)==1
                hits=sum((N-x*y)%R==0 for y in range(M))
                assert F(hits,g)==F(M,r)
                numerator+=F(hits,g)
            assert numerator==F(M*M,s*r)
            n+=1
print("joint densities",n)
# Check the finite downward-closed two-index Selberg diagonalization.
primes=[2,3,5,7,11,13,17]
rows=[]
for i in range(1<<len(primes)):
    a=prod(p for j,p in enumerate(primes) if (i>>j)&1)
    phi=prod(p-1 for j,p in enumerate(primes) if (i>>j)&1)
    rows.append((a,phi,(-1)**i.bit_count()))
for power,norm in [(3,2),(7,3)]:
    support={(a,b):(p*q,t*v) for a,p,t in rows for b,q,v in rows
             if a**norm*b**power<=50**norm}
    G=sum(F(1,p) for p,_ in support.values())
    lam={(a,b):a*b*sum(F(support[a,b][1],p)/G
           for (x,y),(p,t) in support.items() if x%a==y%b==0)
           for a,b in support}
    assert lam[1,1]==1
    assert sum(lam[a,b]*lam[x,y]/(lcm(a,x)*lcm(b,y))
               for a,b in support for x,y in support)==1/G
    print("square support",len(lam))
# Compare actual periodic differences to the Mobius expansion, using
# integer bins for the phase residues. Include shared factors of N and R.
rng=Random(26122026)
from collections import Counter
for trial in range(2000):
    R=rng.choice(sq)
    c=rng.randrange(1,30)
    if gcd(c,R)!=1:c=1
    N=rng.choice([210,2310,2*rng.randrange(10**6)])
    h=rng.randrange(1,15)
    step=R*rng.randrange(1,8)
    stop=rng.randrange(130,400)
    left,right=Counter(),Counter()
    for x in range(1,stop-step):
        phase=(h*N*step)%(R*c*x*(x+step))
        if gcd(x,R)==1:
            assert (h*N*(pow(c*(x+step),-1,R)-pow(c*x,-1,R)))%R==0
            left[phase]+=1
        for e,_,mu in rows:
            if R%e==x%e==0:right[phase]+=mu
    assert left==right
print("periodic shifts",trial+1)
# Count actual top valuations at several finite ranks, looking for small failures
# of the numerical asymptotic bound. Float used only for diagnostics.
from math import log
for P in [11,29,53,101,211,503,1009,4001]:
    ps=[j for j in range(3,P+1,2) if all(j%p for p in range(2,isqrt(j)+1))]
    top=[q for q in ps if q**50>P**49]
    lo=round(P**(5/3))
    while lo**3<P**5:lo+=1
    lo+=lo%2
    samples=list(range(lo,lo+400,2))+[P**3+1+2*i for i in range(50)]
    worst=(-1,0)
    for N in samples:
        cost=0
        for q in top:
            for l in ps:
                x=N-l
                while x%q==0:
                    cost+=log(q)
                    x//=q
        worst=max(worst,(cost/P,N))
    print("P, top bases, maximum cost/P, N",P,len(top),*worst)
