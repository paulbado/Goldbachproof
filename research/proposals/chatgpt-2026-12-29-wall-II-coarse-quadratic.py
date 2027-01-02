"""Exact outward quadrature and finite checks for the coarsened quadratic target.
No numerical assumption about distribution of actual prime labels.
"""
from fractions import Fraction as F
from itertools import combinations, product
from math import isqrt,log,ceil
from random import Random

# Scale chosen so .93, 5/3, 7/4, 1/2 and /3 insurance all fit.
SCALE=10**16
def cup(a,b): return (a+b-1)//b

def upper_grid(K,h,n=2400):
    # t=(n+i)/(2n), u=(n+j)/(2n) on lower edges. Weight upper
    # in units 1/(12*n), which exactly contains h=.93 when n divisible by 100.
    D=12*n
    assert (K*D).denominator==1 and (h*D).denominator==1
    kk=int(K*D); hh=int(h*D)
    assert hh%3==0
    # use upper weights (unrounded, 16 and 32 buckets)
    Bs=(0,16,32)
    A={B:[0,0] for B in Bs}
    for i in range(n):
        tl=6*(n+i); th=tl+6
        for j in range(i,n):
            ul=6*(n+j); uh=ul+6
            if tl+ul>kk: break
            # Insurance if some point in the cell belongs to activated triangle.
            # On exact support K-.5, t,u<=K-1<=h. Using the full
            # cell's base maximum and correction at lower sum is safe.
            bonus=max(0,2*hh//3-(tl+ul)//2) if tl+ul<=kk-D//2 else 0
            w=min(th,hh)+min(uh,hh)-hh+bonus
            assert 0<=w<=D+6
            mult=1 if i==j else 2
            den=2*(n+i)*(n+j)
            for B in Bs:
                if B: num=cup(B*w,D); wd=B
                else: num=w; wd=D
                A[B][0]+=cup(SCALE*mult*num,den*wd)
                A[B][1]+=cup(SCALE*mult*num*num,den*wd*wd)
    return {B:[F(a,SCALE) for a in vals] for B,vals in A.items()}

def debit(K,h,n=4000):
    # U integral upper: numerator at right endpoint, denominator positive
    # bounded by lower t and smallest 5-K-2t.
    out=0
    d=(1-h)/n
    for i in range(n):
        x=h+i*d;y=x+d
        term=d*12*(y-h)/(x*(5-K-2*y))
        out+=cup(term.numerator*SCALE,term.denominator)
    return F(out,SCALE)

def cert():
    z=F(5,3); h=F(93,100); K1=F(7,4)
    A=upper_grid(z,h);U=debit(z,h)
    C=upper_grid(K1,F(1))
    target={0:F(60,100),16:F(48,100),32:F(54,100)}
    for B in [0,16,32]:
        for k,cap,mom,d in [(z,h,A[B],U),(K1,F(1),C[B],F(0))]:
            b1,b2=mom; gap=k-F(1,2)-cap-d-b1
            margin=gap*gap-target[B]/2*b2
            print('K',str(k),'B',B,'I1up',float(b1),'I2up',float(b2),'Uup',float(d),'Dlow',float(gap),'margin',float(margin),flush=True)
            assert gap>F(11 if k==z else 12,100)
            assert margin>F(18,100000)
    # Uniform derivative bounds, worst bucket mesh <=1/16.
    # low band top strip: rounded value <= .82+1/16; density <=.41/(5/3)
    # insurance strip: jump <= 2h/3-7/12+1/16, values <= .32+1/16
    a=F(82,100)+F(1,16); b=F(41,100)/z
    j=2*h/3-F(7,12)+F(1,16); c=F(41,100)/F(7,6)
    u=F(32,100)+F(1,16)
    assert a*b+j*c<F(28,100)
    assert a*a*b+j*2*u*c<F(25,100)
    assert 12*(1-h)**2/2/(h*(5-K1-2)**2)<F(21,1000)
    # upper band: rounded val <=1, insurance diff <=1/24+1/16
    a=F(41,100)/K1;j=F(1,24)+F(1,16);c=F(52,100)/F(5,4)
    assert a+j*c<F(29,100)
    assert a+2*j*c<F(33,100)
    assert 2*F(11,100)*(1-F(28,100)-F(21,1000))-F(30,100)*F(25,100)>0
    assert 2*F(12,100)*(1-F(29,100))-F(30,100)*F(33,100)>0
    # logarithm majorants for densities, using the atanh log series
    for x,bound in [(F(3,2),F(41,100)),(F(5,3),F(52,100))]:
        v=(x-1)/(x+1);n=10
        upper=2*sum((v**(2*j+1)/F(2*j+1) for j in range(n)),F())+2*v**(2*n+1)/(F(2*n+1)*(1-v*v))
        assert upper<bound
    print('derivative and density bounds certified',flush=True)

def W(K,h,a,b):
    s=a+b
    return min(a,h)+min(b,h)-h+(max(F(0),2*h/3-s/2) if s<=K-F(1,2) else 0)

def row_and_group_tests():
    grid=[F(i,100) for i in range(50,101)]
    num=0
    for r in range(4):
        for ts in product(grid,repeat=r):
            total=sum(ts,F())
            for K in [F(5,3),F(7,4),F(9,5),F(2)]:
                if total>K:continue
                h=F(93,100) if K<=F(7,4) else F(1)
                clipped=sum((min(t,h) for t in ts),F())
                assert clipped<=h+sum((W(K,h,a,b) for a,b in combinations(ts,2)),F())
                num+=1
    print('rowwise exact tests',num,flush=True)
    rng=Random(2910)
    for _ in range(500):
        H=[F(rng.randint(1,100),rng.randint(1,29)) for i in range(100)]
        J=[F(rng.randint(0,100),rng.randint(1,29)) for i in range(100)]
        groups=[rng.randrange(16) for i in range(100)]
        Hc=[F() for i in range(16)];Jc=Hc[:]
        for a,b,i in zip(H,J,groups):
            Hc[i]+=a;Jc[i]+=b
        V=sum((max(F(),j-h)**2/h for h,j in zip(H,J)),F())
        Vc=sum((max(F(),j-h)**2/h for h,j in zip(Hc,Jc) if h),F())
        assert Vc<=V
    print('exact group contraction tests 500',flush=True)


def primes(n):
    a=bytearray(b"\1")*(n+1);a[:2]=b"\0\0"
    for p in range(2,isqrt(n)+1):
        if a[p]:a[p*p::p]=b"\0"*(((n-p*p)//p)+1)
    return [i for i in range(2,n+1) if a[i]]

def finite_arithmetic():
    # Sample actual prime labels at deterministic heights; delta=.01
    # is for exploration only (not claimed <= theorem's delta_0).
    delta=.01
    for P in (101,503,1009,5003,10007,20011):
        L=log(P);labels=primes(P)[1:];m=len(labels)
        bounds=[]
        for q in labels:
            if q*q<=P:continue
            i=0
            while q*q>P*4**(i+1):i+=1
            while len(bounds)<=i: bounds.append(0.)
            bounds[i]+=1/q
        edges=[min(1.,.5+i*log(2)/L) for i in range(len(bounds)+1)]
        maxima={0:(0,0),16:(0,0),32:(0,0)};bad=0;trials=0
        for k0 in (5/3,12/7,7/4,1.85):
            N0=2*ceil(P**k0/2);span=254
            lo=N0-P;hi=N0+span
            rest=list(range(lo,hi+1));fs=[[] for _ in rest];witness=[False]*len(rest)
            for p in primes(isqrt(hi)):
                for n in range(((lo+p-1)//p)*p,hi+1,p):
                    i=n-lo
                    if rest[i]%p:continue
                    while rest[i]%p==0:rest[i]//=p
                    if p>P:witness[i]=True
                    elif p*p>P:fs[i].append(p)
            for i,r in enumerate(rest):
                if r>P:witness[i]=True
                elif r*r>P:fs[i].append(r)
            for N in range(N0,N0+span+1,2):
                if not P**(5/3)<=N<P**1.98:continue
                K=log(N)/L;h=.93 if K<=1.75 else 1.
                isbad=not any(witness[N-ell-lo] for ell in labels);bad+=isbad
                J={}
                for ell in labels:
                    factors=fs[N-ell-lo]
                    t=[log(q)/L for q in factors]
                    ww=sum(min(a,h)+min(b,h)-h+(max(0.,2*h/3-(a+b)/2) if a+b<=K-.5+1e-12 else 0.) for a,b in combinations(t,2))
                    assert sum(min(a,h) for a in t)<=h+ww+1e-10
                    for q,r in combinations(factors,2):
                        def idx(q):
                            i=0
                            while q*q>P*4**(i+1):i+=1
                            return i
                        a,b=idx(q),idx(r)
                        J[a,b]=J.get((a,b),0)+1;J[b,a]=J.get((b,a),0)+1
                vc={B:0. for B in maxima}
                hc={B:[0.]*(B+1) for B in (16,32)}
                jc={B:[0.]*(B+1) for B in (16,32)}
                for i,ai in enumerate(bounds):
                    for j,aj in enumerate(bounds):
                        if edges[i]+edges[j]>K-delta:continue
                        H=m*ai*aj;v=J.get((i,j),0)
                        if H==0:
                            assert v==0;continue
                        vc[0]+=max(0.,v-H)**2/H/m
                        env=min(1.,min(edges[i+1],h)+min(edges[j+1],h)-h+(max(0.,2*h/3-(edges[i]+edges[j])/2) if edges[i]+edges[j]<=K-.5 else 0.))
                        for B in (16,32):
                            b=ceil(B*env);hc[B][b]+=H;jc[B][b]+=v
                for B in (16,32):
                    vc[B]=sum(max(0.,v-H)**2/H/m for H,v in zip(hc[B],jc[B]) if H)
                    assert vc[B]<=vc[0]+1e-9
                for B in maxima:
                    if vc[B]>maxima[B][0]:maxima[B]=vc[B],N
                trials+=1
        print('actual P',P,'heights',trials,'bad families',bad,'max(V,N)',maxima,flush=True)

if __name__=='__main__':
    cert();row_and_group_tests();finite_arithmetic()
