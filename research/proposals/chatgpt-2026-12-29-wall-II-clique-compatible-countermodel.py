"""Rational certificate and finite two-moment carrier transport test.
No floating point used in inequalities; asymptotic estimates are separate."""
from fractions import Fraction as F
from math import isqrt
from bisect import bisect_right
from collections import defaultdict

def log_bounds(x,n=18):
    assert x>=1
    y=(x-1)/(x+1)
    s=sum((2*y**(2*j+1)/F(2*j+1) for j in range(n)),F(0))
    return s,s+2*y**(2*n+1)/((2*n+1)*(1-y*y))

a,b,tc,tc2,tc3=F(667,1000),F(9999,10000),F(832,1000),F(554,1000),F(834,1000)
g,k,k2=F(27,100),F(183,1000),F(32,100)
K0=F(333,200)
beta=F(999,1000);eps=F(1,2000);kap=F(1,10)
def R(t):return F(13,18)+eps-t/2

def grid():
    # Fixed grid step .0005, split exactly at tc,tc3.
    points=[a]
    while points[-1]<b:
        x=points[-1];points.append(min(b,x+F(1,2000),*(y for y in (tc,tc3,b) if y>x)))
    for lo,hi in zip(points,points[1:]):
        rhi,rlo=R(lo),R(hi)
        ratio=(beta-2*rhi)/rhi
        l=log_bounds(ratio)[0] if ratio>1 else F(0)
        fhi=(1-rlo)/(1+l)
        alpha=min(F(7,10),g/fhi,k2*lo/fhi)
        if lo>=tc:alpha=min(alpha,k*lo/fhi)
        alpha=F(int(alpha*10**6),10**6)
        assert alpha*fhi<=g and alpha*fhi<=k2*lo
        if lo>=tc:assert alpha*fhi<=k*lo
        # Coefficient numerical Brun--Titchmarsh on every cell.
        assert 1+alpha*(2/rlo-1)<2/(1-lo)
        yield lo,hi,alpha

def certify():
    E0=E1=Et1=I=I2=It=It3=F(0)
    n=0
    for lo,hi,al in grid():
        n+=1
        l0,l1=log_bounds(R(lo)/R(hi))
        E0+=al*(4*l0-hi+lo);E1+=al*(4*l1-hi+lo)
        if lo>=tc:Et1+=al*(4*l1-hi+lo)
        I+=al*(hi-lo)
        l=log_bounds(hi/lo)[0]
        I2+=al*l
        if lo>=tc:It+=al*l
        if lo>=tc3:It3+=al*l
    th=F(2,3)/E0
    assert th<1
    ln2=log_bounds(F(2))[1]
    root=F(707107,10**6);assert root**2>F(1,2)
    C=2*ln2/(1-root)
    caps={
      'mass':F(1,2)+th*max(F(0),C*g-I),
      'top':log_bounds(1/tc)[1]+th*max(F(0),C*k-It),
      'two':log_bounds(1/tc2)[1]+th*max(F(0),C*k2-I2),
      'three':ln2+th*max(F(0),C*k2-I2),
      'mixed':log_bounds(1/(K0-1))[1]+th*max(F(0),2*C*k-It3),
      'prime top':log_bounds(1/tc)[1]+F(2,3)/tc,
      'prime two':log_bounds(1/tc2)[1]+F(2,3)/a,
      'prime three':ln2+F(2,3)/a,
      'prime mixed':log_bounds(1/(K0-1))[1]+F(2,3)/a+th*Et1/tc,
    }
    assert caps['mass']<F(1600,1000)<K0
    assert caps['top']<1
    assert caps['two']<2
    assert caps['three']<F(199,100)<2
    assert caps['mixed']<2
    assert caps['prime top']<1 and caps['prime two']<2 and caps['prime three']<3 and caps['prime mixed']<2
    assert 2*g*ln2<a
    assert R(a)<2*R(b)
    assert tc<K0/2<tc3
    assert K0-1>F(1,2)
    assert 3*(K0-1)>K0
    assert beta-R(a)>R(a)
    assert F(2,5)*(1-(1+R(a))/2)-kap>F(2,100)
    assert 1-2*kap<(1+a)/2
    print('cells',n,'E',float(E0),float(E1),'theta <=',float(th))
    print('I, I2, It, It3',*[float(x) for x in (I,I2,It,It3)])
    print('caps', {z:float(c) for z,c in caps.items()})

def sieve(P):
    sp=[0]*(P+1)
    for p in range(2,isqrt(P)+1):
        if sp[p]:continue
        for n in range(p*p,P+1,p):
            if not sp[n]:sp[n]=p
    return sp,[n for n in range(2,P+1) if not sp[n]]

def lam_mu(X,sp):
    lam=[1]*(X+1);mu=[1]*(X+1)
    for n in range(2,X+1):
        p=sp[n] or n;m=n//p
        lam[n]=-lam[m];mu[n]=-mu[m] if m%p else 0
    return lam,mu

def test_transport():
    P=800_000;X=350;D=17
    sp,primes=sieve(P);lam,mu=lam_mu(X,sp)
    ex=0;negative=0;max_w=F(0);semi=0
    for u,v in [(180000,280000),(280000,400000),(400000,650000),(650000,800000)]:
        H=v-u;mid=F(u+v,2); assert u>X*X
        classes={}
        def carriers(n):
            nonlocal semi
            if n in classes:return classes[n]
            lo=max(X,u//n);hi=v//n
            left=primes[bisect_right(primes,lo):bisect_right(primes,hi)]
            s=left[:]
            for p in primes[bisect_right(primes,X):bisect_right(primes,isqrt(u//n))]:
                for q in primes[bisect_right(primes,max(p,u//(n*p))):bisect_right(primes,v//(n*p))]:
                    s.append(p*q);semi+=1
            assert len(set(s))==len(s)
            A=[n*r for r in s if n*r<=mid];B=[n*r for r in s if n*r>mid]
            assert A and B
            ma=(F(sum(A),len(A))-mid)/H;mb=(F(sum(B),len(B))-mid)/H
            assert ma<0<mb
            classes[n]=(len(A),len(B),ma,mb)
            return classes[n]
        def base_mom(e):
            # odd multiples of odd e in U
            first=(u//e+1); first+=1-first%2
            last=v//e;last-=1-last%2
            count=max(0,(last-first)//2+1)
            if not count:return 0,F(0)
            return count,count*(e*F(first+last,2)-mid)/H
        for alpha in [F(1,10),F(1,5),F(1,4)]:
            base=1-alpha; mass=defaultdict(F)
            for n in range(1,X+1,2):
                m=alpha*F(H,X)*(1-lam[n])
                if not m:continue
                d=1 if n>D and not sp[n] and n>1 else n
                carriers(d);mass[d]+=m
            E0={};E1={}
            for e in range(1,D+1,2):
                c,z=base_mom(e)
                E0[e]=F(H,2*e)-base*c-sum((m for d,m in mass.items() if d%e==0),F(0))
                E1[e]=-base*z
            d0={e:sum((mu[k]*E0[e*k] for k in range(1,D//e+1,2)),F(0)) for e in E0}
            d1={e:sum((mu[k]*E1[e*k] for k in range(1,D//e+1,2)),F(0)) for e in E1}
            halfweights={}
            for j in set(mass)|set(d0):
                na,nb,ma,mb=carriers(j)
                s0=mass[j]+d0.get(j,0);s1=d1.get(j,0)
                l=(mb*s0-s1)/(mb-ma);r=(s1-ma*s0)/(mb-ma)
                assert base+l/na>=0 and base+r/nb>=0
                max_w=max(max_w,base+l/na,base+r/nb)
                halfweights[j]=(l,r,ma,mb)
                negative+=int(d0.get(j,0)<0)
            for e in E0:
                c,z=base_mom(e)
                total=base*c; centered=base*z
                for j,(l,r,ma,mb) in halfweights.items():
                    if j%e==0:total+=l+r;centered+=ma*l+mb*r
                assert total==F(H,2*e) and centered==0
                ex+=2
    print('finite exact mass+center equalities',ex,'negative count corrections',negative,'semiprime carriers',semi,'max toy weight',float(max_w))
def test_quantile():
    import random
    rng=random.Random(12345)
    K=F(333,200)
    total=0;compatible=0;duplicate=0
    # Exact antitone quantile coupling of measure of total mass 2.
    for _ in range(3000):
        xs=sorted(set([F(0)]+[F(rng.randrange(501,1001),1000) for _ in range(rng.randrange(2,12))]))
        w=[F(rng.randrange(0,31),100) for x in xs[1:]]
        if sum(w)>2:continue
        w=[2-sum(w)]+w
        cuts=[F(0)]
        for z in w:cuts.append(cuts[-1]+z)
        assert cuts[-1]==2
        # Exact tail test includes all endpoints and their left limits.
        knots=sorted(set([F(0),K/2,K]+xs+[K-x for x in xs if 0<=K-x<=K]))
        probes=knots+[(l+h)/2 for l,h in zip(knots,knots[1:])]
        tail=lambda z:sum((m for x,m in zip(xs,w) if x>z),F(0))
        ok=all(tail(u)+tail(K-u)<=2 for u in probes)
        ss=sorted(set([F(0),F(1)]+[c for c in cuts if 0<c<1]+[2-c for c in cuts if 1<c<2]))
        out=[F(0)]*len(xs);feasible=True
        for l,h in zip(ss,ss[1:]):
            p=(l+h)/2
            i=max(i for i in range(len(xs)) if cuts[i]<=p)
            j=max(j for j in range(len(xs)) if cuts[j]<=2-p)
            out[i]+=h-l;out[j]+=h-l
            feasible &= xs[i]+xs[j]<=K
            if i==j and xs[i]>0:duplicate+=1
        assert out==w
        assert feasible==ok
        compatible+=ok;total+=1
    print('exact quantile cases',total,'feasible',compatible,'duplicate atom intervals',duplicate)

if __name__=='__main__':
    certify()
    test_transport()
    test_quantile()
