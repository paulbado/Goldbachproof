"""Exact budgets and finite stress tests for local-scatter. Python 3."""
from fractions import Fraction as F
from math import gcd,isqrt,log,pi
from random import Random
from cmath import exp
from collections import Counter
assert __debug__
K=F(5,3)
for row in ("7100 10000 8549 9488 2390 5210","6600 9200 8299 9710 2315 4960","6000 8200 7999 10000 2210 4660"):
    m,b,a,v,u,z=(F(int(j),10000) for j in row.split())
    x=3*(1-v)/2
    C=a+2*(v-a)/z+6*(x-x*x/2+x**3/3)
    margins=[1+m-2*a,5-K-2*v-6*u,K-z-v,1-v-b+m+u,1-v-z+m,2-K-b+m,2-K-2*z+m, K*(1-F(4,1000))-C]
    assert min(margins)>0
    print("m, budget upper, min margin",float(m),float(C),float(min(margins)))
def primes(N):
    return [p for p in range(2,N+1) if all(p%i for i in range(2,isqrt(p)+1))]
R=Random(231223)
def e(x):return exp(2j*pi*(x%1))
# Equality of the rational phases with inverses and gcd reduction.
qs=primes(700)[40:]
c=Counter()
for _ in range(12000):
    q=R.choice(qs)
    d=R.randrange(1,q,2)
    h=R.choice([-1,1])*R.randint(1,2*d)
    g=gcd(d,h)
    b,k=d//g,h//g
    D=R.randint(1,100)
    n=R.randint(100,1000000)
    j=R.randint(0,500)
    raw=F(h*(n+j*D)*pow(d,-1,q),q)
    red=F(k*(n+j*D)*pow(b,-1,q),q)
    y=F(k*n,b*q)-F(n*k*pow(q,-1,b),b)
    y+=j*(F(-D*k*pow(q,-1,b),b)+F(D*k,b*q))
    assert (raw-red).denominator==(red-y).denominator==1 and h%2==k%2
    c['reduced']+=g>1
    c['nonunit step']+=gcd(D,b)>1
print(c)
# Residue energy, including non-invertible step. Fourier samples at moving centres.
for _ in range(600):
    D=R.randint(1,80)
    B=R.randrange(3,70,2)
    k=R.choice([t for t in range(1,B) if gcd(t,B)==1])
    g=gcd(D,B)
    shift=R.random()/B
    js=R.sample(range(70),12)
    def energy(x):
        return abs(sum(e(j*(x+shift)) for j in js)/len(js))**2
    lhs=sum(energy(-D*k*pow(r,-1,B)/B) for r in range(B) if gcd(r,B)==1)
    rhs=g*sum(energy(r/(B//g)) for r in range(B//g) if gcd(r,B//g)==1)
    assert lhs<=rhs+1e-9
# D=b=5 gives four copies of 0, instead of one.
assert sum(1 for r in range(1,5) if (-5*pow(r,-1,5))%5==0)==4
# Test the wrap-aware counting step for q in one class.
bins=0
for _ in range(500):
    Q=R.randrange(80,600)
    n=R.randrange(2*Q,40*Q**2)
    b=R.randrange(1,40,2)
    H=R.randrange(1,100)
    r=R.randrange(b)
    occupancy=Counter((H*n//(b*q))%H for q in range(Q,2*Q+1) if q%b==r)
    assert max(occupancy.values())<=(2+F(n,b*Q))*(1+F(4*Q*Q,n*H))
    bins+=len(occupancy)
print("600 moving centre tests, bins",bins)
# Search adversarial subsets of minimal size in sliding windows.
# For each start take the M smallest V by a histogram.
for m,b in [(71,100),(66,92),(60,82)]:
    count=0
    worst=(100,)
    for P in (29,47,71,101,151,211,307,503,1009):
        X=round(P**(5/3))
        while X**3<P**5:X+=1
        top=2*X-1
        while top**3>8*P**5:top-=1
        base=X+X%2
        ps=primes(P)
        smooth=bytearray(top+1)
        smooth[1]=1
        for q in ps:
            for l in range(q,top+1,q):smooth[l]|=smooth[l//q]
        V=[sum(1-smooth[N-l] for l in ps[1:]) for N in range(base,top+1,2)]
        M=1
        while M**100<P**m:M+=1
        T=1
        while (T+1)**100<=P**b:T+=1
        for D in range(1,P//(M-1)+1):
            width=min(T,P//D)+1
            if width<M:continue
            for r in range(D):
                w=V[r::D]
                hist=Counter(w[:width])
                for i in range(len(w)-width+1):
                    if i:
                        hist[w[i-1]]-=1
                        hist[w[i+width-1]]+=1
                    remaining=M
                    total=0
                    for v in sorted(hist):
                        if hist[v]==0:continue
                        k=min(remaining,hist[v])
                        remaining-=k
                        total+=k*v
                        if not remaining:break
                    assert remaining==0
                    worst=min(worst,(total*log(P)/(P*M),P,base+2*(i*D+r),2*D,width,M))
                    count+=1
    print("m, windows, minimum, P, start, step, window size, subset size",m,count,worst)
