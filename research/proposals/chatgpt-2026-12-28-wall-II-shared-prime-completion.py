"""Exact scalar certificate of high-band shared-prime H++ completion.
No floating arithmetic in inequalities. Run with Python 3.10+.
"""
from fractions import Fraction as F
from functools import lru_cache
from collections import defaultdict
from math import gcd
SCALE=10**12
def q(n):return F(n,100000)
def down(x):return x.numerator*SCALE//x.denominator
def up(x):return -down(-x)
@lru_cache(maxsize=300000)
def logs(x):
    assert x>0
    if x<1:
        a,b=logs(1/x);return -b,-a
    if x==1:return F(0),F(0)
    if x>2:
        a,b=logs(x/2);c,d=logs(F(2))
        return F(down(a+c),SCALE),F(up(b+d),SCALE)
    y=(x-1)/(x+1);t=y;s=F(0)
    for j in range(14):
        s+=2*t/(2*j+1);t*=y*y
    err=2*t/(29*(1-y*y))
    return F(down(s),SCALE),F(up(s+err),SCALE)
def integral_upper(s,n=4000):
    step=(s-3)/n
    return sum(step*logs(1+(j+1)*step)[1]/(2+j*step) for j in range(n))
def alpha(t,K=F(1667,1000)):
    return (5-K-2*t)/6
def lower(D,z):
    return F(0) if D<=2*z else 2/D*logs(D/z-1)[0]
def scalar_grid():
    # H++ baseline dominates MV on T. Fixed margins avoid all endpoints.
    Kmax=F(1667,1000);Kmin=F(5,3)
    ss=(F(3),F(7,2),F(4),F(9,2),F(5))
    I={s:integral_upper(s) for s in ss}
    dt=q(50);dv=q(50)
    metrics=defaultdict(int);freq=defaultdict(int)
    new_cells=0;strong_gain=0;worst_diag=F(0);worst_off=F(0)
    assert q(66700)>(1+Kmax)/4
    # Width .283; t in [.667,.95]. Mark exponents [.04,.13].
    for ai in range(66700,95000,50):
        a=q(ai);b=a+dt;A=alpha(b)-q(10)
        C=defaultdict(F);plain=defaultdict(F)
        for vi in range(4000,13000,50):
            v=q(vi);V=v+dv;z=V+q(2)
            if v<=A/5:continue
            D0=A-V
            D1=A-F(5,6)*V
            D=D0
            if b+V<=1-q(10) and D1>0:
                assert (1+b+V)/2<=1-q(5)
                assert F(5,4)*V+F(3,2)*D1+b/2+(Kmax-1)/4<=1-F(3,2)*q(10)
                # nonzero reciprocal archimedean phase power height.
                assert Kmin-V-2*D1-b>F(1,5)
                worst_diag=max(worst_diag,(1+b+V)/2)
                worst_off=max(worst_off,F(5,4)*V+F(3,2)*D1+b/2+(Kmax-1)/4)
                D=max(D,D1)
            if D<=2*z:continue
            assert V<a and D<a and V+D<1
            assert Kmin-2*A-b>F(1,5)
            G=lower(D,z)*logs(V/v)[0]
            G0=lower(D0,z)*logs(V/v)[0]
            if G>G0:new_cells+=1
            if G>0 and G0==0:strong_gain+=1
            for s in ss:
                if v>A/s:
                    C[s]+=G;plain[s]+=G0
        base=6*logs((5-Kmax-2*a)/(5-Kmax-2*b))[0] # integral 2/alpha
        scores=[]
        for s in ss:
            cost=dt*(2/A*(1+I[s])-C[s])
            gain=down(base-cost)
            metrics[str(s)]+=max(0,gain)
            # Exact certificate cannot manufacture an unchanged-level gain.
            old=down(base-dt*(2/A*(1+I[s])-plain[s]))
            assert old<=0
            scores.append((gain,s))
        g,s=max(scores)
        if g>0:
            metrics["best"]+=g;freq[str(s)]+=1
    print("new mark cells; positive where baseline zero:",new_cells,strong_gain)
    print("worst diagonal/offdiag exponents:",worst_diag,worst_off)
    print("high-band savings, units 1e-12 P:",dict(metrics),"choices",dict(freq))
    return metrics["best"]

def g_bounds(y):
    if y<=2:return F(0),F(0)
    a,b=logs(y-1)
    return a/y,b/y

def continuum_gain():
    # The full eligible band has exact Buchstab cancellation of the
    # unchanged-level lower term. The extra coefficient is an integral
    # over [4,25/6]. For the tail subtract an interval of equal length.
    K=F(1667,1000);a0=q(66700);t0=(12+K)/15;t1=(25+K)/28
    c=F(5,6)
    assert logs(F(19,6))[1]<F(25,19) # monotonic g on [2,25/6]
    n=3000;step=F(1,6*n)
    I=sum(step*g_bounds(4+j*step)[0] for j in range(n))
    full=6*logs((5-K-2*a0)/(5-K-2*t0))[0]*I
    tail=F(0);nt=400;nw=300
    dt=(t1-t0)/nt
    for j in range(nt):
        a=t0+j*dt;b=a+dt
        r=alpha(b,K)/(1-b)
        assert F(17,6)<=r<=5
        # g=0 on y<=2; increasing through y=25/6.
        ds=F(1,6*nw)
        debit=sum(ds*g_bounds(r-1+(i+1)*ds)[1] for i in range(nw))
        tail+=dt*2/alpha(a,K)*max(F(0),I-debit)
    gain=down(full+tail)
    print("continuum lower full/tail:",float(full),float(tail))
    print("continuum gain lower (units 1e-12 P):",gain)
    assert gain==83_124_956_682
    return gain

def least_mark_tests():
    primes=(3,5,7,11,13,17,19,23,29,31)
    checked=0
    for q0 in (37,41,43):
      for N in range(502,744,2):
       for z0 in (3,5,7):
        labels=[ell for ell in range(1,501,2) if (N-ell)%q0==0 and
                all(ell%p for p in primes if p<z0)]
        removed=[]
        for p in primes:
         if p<=z0:continue
         # Members of this cell have unique least prime p, and m>1.
         removed.extend(p*m for m in range(3,501//p+1,2)
                        if (N-p*m)%q0==0 and
                        all(m%r for r in primes if r<=p))
        assert len(removed)==len(set(removed))
        assert set(removed)<=set(labels)
        assert all(any(ell%p==0 and p!=ell for p in primes) for ell in removed)
        checked+=1
    print("exact marked subtraction identities:",checked)

def reciprocity_tests():
    # p may divide d1 or d2: lcm modulus can contain p^2.
    # Check actual exact rational phases modulo 1 on a grid.
    count=0;repeated=0
    for p in (3,5,7,11):
      for d1 in range(1,24,2):
       for d2 in range(1,24,2):
        g=gcd(d1,d2);u=d1//g;v=d2//g;m=p*g*u*v
        for Q in (29,31,37,41):
         if gcd(Q,m)!=1:continue
         for h1 in (-3,-1,1,3):
          for h2 in (-3,-1,1,3):
           k=h1*v-h2*u
           # left = h1 inv(p*d1)/Q - h2 inv(p*d2)/Q
           left=F(h1*pow(p*d1,-1,Q)-h2*pow(p*d2,-1,Q),Q)
           right=F(-k*pow(Q,-1,m),m)+F(k,m*Q)
           assert (left-right).denominator==1
           count+=1
           if m%(p*p)==0:repeated+=1
    print("exact reciprocity identities:",count,"with squared mark in modulus:",repeated)
if __name__=="__main__":
    reciprocity_tests()
    least_mark_tests()
    grid_gain=scalar_grid()
    gain=continuum_gain()
    assert grid_gain>64_900_000_000
    K=F(1667,1000);tc=(1+K)/4
    baseline=2*logs(F(1,2)/(1-tc))[1]+6*logs((5-K-2*tc)/(3-K))[1]
    print("baseline:",float(baseline),"new band gain:",gain/SCALE)
    A=baseline-F(gain+40155380104,SCALE); B=baseline-F(gain+101408584348,SCALE)
    assert A<F(3121,1000) and B<F(3060,1000)
    print("combined with last cycle (A,B):",float(A),float(B))
