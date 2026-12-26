"""Exact rational certificate and finite checks. Python >=3.9 without -O."""
from fractions import Fraction as F
from math import log, gcd, lcm
from collections import Counter
from random import Random
assert __debug__
grid=4000
scale=10**25
tiny=F(1,10**6)
cuts=[970,971,973,975,980,985,990,995,1000,1005,1010,1015,1020,
      1030,1050,1075,1100,1120,1150,1200,1250,1300,1400,1530,1600,1800,2000,2200,2500]
def exp_lower(x):
    t=F(1)
    for j in range(110,0,-1):
        t=1+t*x/j
    return t
def ceil_product(n,q):
    return (n*q.numerator+q.denominator-1)//q.denominator
def band(a,b):
    product=ceil_product(scale,F(5,3))
    margin=1
    for j in range(1,1201):
        u=F(j,grid)
        t=1-u
        c=F(2) if j<=23 else F(3,2)
        # Upper endpoint in u lowers t and enlarges the period cost.
        fmax=b-1+tiny
        fbase=a-1-2*u-tiny
        T,C,FH,FL=map(float,(t,c,fmax,fbase))
        U=float(u)
        def score(k):
            w=k*(k-1)+C
            return min((T-C*U)/w,(k*T-FH-C*U)/w,
                       (2*FL/k-C*U)/(w+4/k))
        k=max(range(8,46),key=score)
        w=k*(k-1)+c
        r=F(4999,10000)*min((t-c*u-tiny)/w,(k*t-fmax-c*u-tiny)/w,
                          (2*fbase/k-c*u-tiny)/(w+F(4,k)))
        d=c*(u+r)
        fmin=fbase-2*r
        gain=(min(t,k*t-fmax,2*fmin/k)-d)/(k*(k-1))
        assert 0<r<F(56,10000) and fmin>8 and u+r<t
        assert gain-2*r>F(1,10**9)
        assert fmin/k>F(1,10)
        if j>23:
            v=u-F(1,grid)
            assert (v+r)/2 < v-F(1,20000)
        margin=min(margin,gain-2*r)
        product=ceil_product(product,(u+r)/(u+r-F(1,grid)))
    # Product rounds upwards. The exponential truncation rounds down.
    x=a-F(1,2)-F(2,10000)-F(5,1000)
    assert F(product,scale)**2 < exp_lower(x)
    return float(a),float(b),float(a)-.5002-2*log(product/scale),float(margin)
def finite():
    rng=Random(261272)
    for z in range(300):
        L=rng.randrange(2,65)
        lam=[0]+[rng.randrange(-7,8) if all(j%(p*p) for p in range(2,9)) else 0 for j in range(1,L+1)]
        direct=Counter()
        split=Counter()
        for s in range(1,L+1):
            for j in range(1,L+1):
                direct[lcm(s,j)]+=lam[s]*lam[j]
            for a in range(1,L+1):
                if gcd(s,a)==1:
                    split[s*a]+=lam[s]*sum(lam[a*g] for g in range(1,L//a+1) if not s%g)
        assert direct==split
    for _ in range(25000):
        s,a,b=(rng.randint(1,50) for i in range(3))
        g=gcd(a,b)
        M=s*lcm(a,b)
        q=rng.randint(2,200)
        while gcd(q,M)>1:q+=1
        h,i=rng.randint(-70,70),rng.randint(-70,70)
        l=h*(b//g)-i*(a//g)
        n=rng.randint(1,10**25)
        lhs=n*(h*pow(s*a,-1,q)-i*pow(s*b,-1,q))
        assert (lhs*M+n*l*q*pow(q,-1,M)-n*l)%(q*M)==0
    # Directly count the per-residue Taylor-neighbour pairs and their union.
    for _ in range(400):
        Q=rng.randint(10,50)
        k=rng.randint(3,7)
        H=rng.randint(2,8)
        m=rng.randint(1,2*Q)
        C=rng.randint(1,10**12)
        whole=same=0
        for x in range(Q,2*Q):
            for y in range(Q,2*Q):
                for j in range(1,k):
                    xp=x**(j+1)
                    yp=y**(j+1)
                    den=xp*yp
                    num=(C*(yp-xp))%den
                    if min(num,den-num)*H**j>2*den:break
                else:
                    whole+=1
                    same+=int((x-y)%m==0)
        assert Q<=same<=whole
    print("300 signed squares, 25000 phases, 400 Taylor collision counts")
if __name__=="__main__":
    assert F(1600,9)*25**2*F(1,10**9)<F(2,10000)
    assert exp_lower((F(25)-F(1,2)-F(16,9)-1)/2)>50*25**2
    finite()
    rows=[band(F(a,100),F(b,100)) for a,b in zip(cuts,cuts[1:])]
    print("cells",len(rows)*1200,"smallest excess",min(x[-1] for x in rows))
    print("narrowest budget",min(rows,key=lambda x:x[2]))
