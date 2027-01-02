"""Certificate for the pair-only, one-sided quadratic benchmark.
No acceptance of the API's pointwise distribution conjectures.
All analytic constants are enclosed with rational arithmetic.
"""
from fractions import Fraction as F
from itertools import combinations,product
from math import isqrt,log
from random import Random

K0=F(5,3)
C=F(198,1000)

def log_bounds(x,n=10):
    assert 1<=x<=2
    z=(x-1)/(x+1)
    lo=2*sum((z**(2*j+1)/F(2*j+1) for j in range(n)), F(0))
    hi=lo+2*z**(2*n+1)/(F(2*n+1)*(1-z*z))
    return lo,hi

def upper_integrals(K,steps=4000):
    cutoff=min(K-F(1,2),F(4,3))
    pts=sorted(set([F(1),cutoff,F(3,2),K]))
    A=[F(0),F(0)]
    scale=10**15
    for a,b in zip(pts,pts[1:]):
        if a==b: continue
        assert 1<=a<b<=K
        special=b<=cutoff
        rising=b<=F(3,2)
        for j in range(steps):
            x=a+(b-a)*j/steps
            y=a+(b-a)*(j+1)/steps
            R=2*y-1 if rising else 1/(x-1)
            _,lg=log_bounds(R)
            density=lg/x
            w=y/2-F(1,3) if special else y-1
            for k in [1,2]:
                term=(y-x)*density*w**k
                A[k-1]+=F(-((-term*scale)//1),scale)
    return A

def certificate():
    J,J2=upper_integrals(K0)
    d=K0-F(3,2)-J
    margin=d*d-C*J2
    assert d>F(8,100) and margin>0
    # log bounds and derivative estimates valid on K0<=K<=2:
    assert log_bounds(F(3,2))[1]<F(41,100)
    assert log_bounds(F(5,3))[1]<F(52,100)
    dJ=F(1,2)*F(41,100)+F(1,12)*F(52,100)/F(7,6)
    dJ2=F(1,2)*F(41,100)+F(1,9)*F(52,100)/F(7,6)
    assert dJ<F(1,4) and dJ2<F(3,10)
    derivative=2*F(8,100)*F(3,4)-C*F(3,10)
    assert derivative>0
    # .396 is the ordered limiting necessary lower bound. For the
    # truncated core choose any strictly smaller threshold, e.g. .39.
    print('upper J1,J2=',float(J),float(J2),
          'gap=',float(d),'margin at .198=',float(margin))
    print('derivative lower=',float(derivative),'ordered core target=.39')
    return J,J2

def W(K,s):
    return s-1+(max(F(0),F(2,3)-s/2) if s<=K-F(1,2) else 0)

def row_checks():
    # Exhaustive rational grid (including low endpoints by closure).
    grid=[F(i,60) for i in range(30,61)]
    n=0
    for r in range(4):
        for t in product(grid,repeat=r):
            total=sum(t,F(0))
            if total>2:continue
            for K in [K0,F(12,7),F(7,4),F(2)]:
                if total>K:continue
                assert total<=1+sum((W(K,a+b) for a,b in combinations(t,2)),F(0))
                n+=1
    print('rowwise rational grid cases:',n)

def numerical_root_checks():
    # Independent local root calculation for the switched pair upper sieve.
    n=0
    for p in [3,5,7,11,13,17,19]:
        for N in range(p):
            for u in range(p):
                if not N and not u:continue  # excluded gcd(vr,N)>1
                rho=sum(1 for x in range(p) if x*(N-u*x)%p==0)
                assert rho==(1 if N==0 or u==0 else 2)
                d=F(2,p-2)-F(rho,p-rho)
                if rho==1: assert (1+d)*(1-F(1,p))==1+F(2,p*(p-2))
                n+=1
    # Weighted finite CS, exact squared form, for nonnegative a,b,w.
    rnd=Random(2829)
    for _ in range(500):
        H=[F(rnd.randint(1,50),rnd.randint(1,20)) for _ in range(20)]
        J=[F(rnd.randint(0,100),rnd.randint(1,20)) for _ in range(20)]
        w=[F(rnd.randint(0,100),100) for _ in range(20)]
        excess=sum((w[j]*(J[j]-H[j]) for j in range(20)),F(0))
        V=sum((max(F(0),J[j]-H[j])**2/H[j] for j in range(20)),F(0))
        B=sum((w[j]**2*H[j] for j in range(20)),F(0))
        assert max(F(0),excess)**2<=V*B
    print('local root cases:',n,'random exact one-sided CS cases: 500')

def primes(n):
    a=bytearray(b'\1')*(n+1)
    a[:2]=b'\0\0'
    for q in range(2,isqrt(n)+1):
        if a[q]:a[q*q::q]=b'\0'*(((n-q*q)//q)+1)
    return [i for i in range(2,n+1) if a[i]]

def finite_arithmetic():
    # Exact arithmetic rows and ordered dyadic boxes, separate multiplier
    # tail. These heights need NOT be BadFamily, so no asymptotic inference.
    for P in [101,211,503,1009]:
        pp=primes(P); labels=pp[1:]; m=len(labels); high=[q for q in pp if q*q>P]
        K=5/3; X=int(P**K); N0=X+(X%2)
        for N in [N0,N0+2,N0+40,N0+100]:
            assert N<P*P
            K=log(N)/log(P)
            # integer equivalent dyad index, boundaries 2^i sqrt(P)
            def dyad(q):
                i=0
                while q*q>=P*4**(i+1):i+=1
                return i
            D={}; Wt={}; J={}; tail=0; tot=0
            for q in high:
                D[dyad(q)]=D.get(dyad(q),0)+1/q
            for ell in labels:
                n=N-ell
                fs=[q for q in high if n%q==0]
                T=sum(log(q)/log(P) for q in fs)
                S=0
                for q,r in combinations(fs,2):
                    s=log(q*r)/log(P)
                    ww=s-1+(max(0,2/3-s/2) if s<=K-.5+1e-12 else 0)
                    S+=ww; tot+=1
                    if n//(q*r)<=2:tail+=1
                    for a,b in [(q,r),(r,q)]:
                        ij=(dyad(a),dyad(b))
                        J[ij]=J.get(ij,0)+1
                        Wt[ij]=max(Wt.get(ij,0),ww)
                assert T<=1+S+1e-10
            assert sum(J.values())==2*tot
            assert all(0<=x<=1 for x in Wt.values())
            # Direct target is not inferred from rows with >P witnesses.
        print('finite P',P,'last height',N,'ordered pairs',sum(J.values()),
              'multipliers <=2 (unordered)',tail)
if __name__=='__main__':
    certificate();row_checks();numerical_root_checks();finite_arithmetic()
