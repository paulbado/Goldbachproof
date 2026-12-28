"""Rational certificate: ordinary upper sieve at s=5, one-prime MR lower,
and a Buchstab second mark with an interchangeable inner prime.
No floating-point arithmetic is used in any inequality.
"""
from fractions import Fraction as F
from functools import lru_cache
from collections import defaultdict
from itertools import combinations
SCALE=10**12
def q(n):return F(n,100000)
def down(x):return x.numerator*SCALE//x.denominator
def up(x):return -down(-x)

@lru_cache(maxsize=200000)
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

def lower(D,z):
    return F(0) if D<=2*z else 2/D*logs(D/z-1)[0]

def mark_levels(a,b):
    # sigma=.00005, explicit margin in both factor lengths .0001
    return [(a/k-q(10),(k-(k+1)*b)/(k-1)-q(10),k)
            for k in range(2,21)]

def integral_const(l,r,E):
    assert E>0
    return 2/E*logs(r/l)[1]
def integral_old(l,r,D):
    assert D>r
    return 2/D*(logs(r/l)[1]+logs((D-l)/(D-r))[1])
def integral_cap(l,r):
    return F(2,3)*(1/l-1/r)

def buchstab_upper(D,V,z,levels):
    """At x in [D/4,z], E=max(D-x,max_{cap>=x}(mu-V)).
    Integrate 2/(x min(E,3x)) with exact piecewise bounds."""
    l0=D/4
    if l0>=z:return F(0)
    caps=sorted({l0,z}|{c for c,M,k in levels if l0<c<z and M>V})
    total=F(0); swapped=False
    for l,r in zip(caps,caps[1:]):
        C=max([M-V for c,M,k in levels if c>=r]+[F(0)])
        if max(D-r,C)<=0:return None
        cuts=sorted({l,r}|{s for s in (D-C,C/3,D/4) if l<s<r})
        for a,b in zip(cuts,cuts[1:]):
            x=(a+b)/2
            E=max(D-x,C)
            if E<=0:return None
            if 3*x<=E:
                total+=integral_cap(a,b)
                if 3*x>D-x:swapped=True
            elif C>=D-x:
                total+=integral_const(a,b,C)
                if C>D-x:swapped=True
            else:
                total+=integral_old(a,b,D)
    return total,swapped

def F_integral_upper(s=F(5),n=2000):
    # upper bound integral_0^2 log(1+x)/(2+x) dx,
    # exact by monotonicity of the two factors.
    if s<=3:return F(0)
    step=(s-3)/n
    return sum(step*logs(1+(j+1)*step)[1]/(2+j*step) for j in range(n))

def cell(a,b,v,V,levels):
    opts=[(M,k) for c,M,k in levels if V<=c and M>0]
    if not opts:return F(0),F(0)
    D,k=max(opts);z=V+q(5)
    direct=lower(D,z)
    if D/4>=z:return direct,direct
    ret=buchstab_upper(D,V,z,levels)
    if ret is None:return direct,direct
    penalty,swapped=ret
    if not swapped:return direct,direct
    return direct,max(direct,lower(D,D/4)-penalty)

def grid():
    I5=F_integral_upper()
    print("I5 upper:",float(I5),flush=True)
    dt=q(100);dv=q(200)
    metrics=defaultdict(int);counts=defaultdict(int)
    # Actual mark cells in [.06,.300], t=[.5001,.6651].
    for ai in range(50010,66510,100):
        a=q(ai);b=a+dt;A=1-b-q(20)
        levels=mark_levels(a,b)
        low3=low5=direct5=F(0); extra=F(0)
        for vi in range(6000,30000,200):
            v=q(vi);V=v+dv
            if v<=A/5:continue
            d,s=cell(a,b,v,V,levels)
            mass=logs(V/v)[0]
            if s>d:
                extra+=(s-d)*mass
                counts["swapped"]+=1
                if not d and s>0:
                    metrics["new_zero_direct"]+=down(dt*s*mass)
                    counts["zero_direct"]+=1
            low5+=s*mass;direct5+=d*mass
            if v>A/3:low3+=d*mass
        # Normalized BT integral exact. Main upper uses constant A on cell.
        BT=2*logs((1-a)/(1-b))[0]
        # Gain over MV for this cell: integral MV minus our upper.
        # Global lower certificates round each signed cell down, even if negative.
        g3=BT-dt*(2/A-low3)
        g5=BT-dt*(2/A*(1+I5)-low5)
        gd=BT-dt*(2/A*(1+I5)-direct5)
        metrics["s3_direct"]+=down(g3)
        metrics["s5_direct"]+=down(gd)
        metrics["s5_switch"]+=down(g5)
        metrics["swap_increment"]+=down(dt*extra)
        # choose either MV or new method, disjoint t cells.
        metrics["best"]+=max(0,down(g3),down(g5))
        # Conditional MA/FA profile (unshifted) for comparison, not used for MV+H++.
        # Max of descending affine profiles is decreasing, so 2/lambda is increasing.
        lam=max((14-F(1667,1000)-10*a)/14,1-F(1667,1000)/6-a/2)
        mf=dt*2/lam
        metrics["best_vs_FA_F"]+=max(0,down(mf-dt*(2/A*(1+I5)-low5)))
    print("integer totals (units 1e-12):",dict(metrics),flush=True)
    print("active cells:",dict(counts),flush=True)
    assert metrics["s5_switch"]>101_000_000_000
    assert metrics["swap_increment"]>1_000_000_000
    assert metrics["new_zero_direct"]>60_000_000
    # MV+H++ baseline at worst K=1.667; crossing t_c=(1+K)/4.
    K=F(1667,1000);tc=(1+K)/4
    baseline=2*logs(F(1,2)/(1-tc))[1]+6*logs((5-K-2*tc)/(3-K))[1]
    print("MV+H++ baseline upper:",float(baseline),
          "new upper:",float(baseline-F(metrics["best"],SCALE)),flush=True)
    assert baseline<F(3245,1000)
    assert baseline-F(metrics["best"],SCALE)<F(3143,1000)

def elementary_level(b,V):
    # 2k-th reciprocal energy, all k fixed. Power saving >= .00005.
    return max((2*k*(1-b)-max(b+k*V,2*k*V))/(2*k-1)-q(10)
               for k in range(1,21))

def elementary_grid():
    ss=(F(3),F(7,2),F(4),F(9,2),F(5))
    ints={s:F_integral_upper(s) for s in ss}
    metrics=defaultdict(int);freq=defaultdict(int)
    dt=q(100);dv=q(200)
    for ai in range(50010,66510,100):
        a=q(ai);b=a+dt;A=1-b-q(20)
        C=defaultdict(F)
        for vi in range(6000,30000,200):
            v=q(vi);V=v+dv
            if v<=A/5:continue
            D=elementary_level(b,V)
            if D<=2*(V+q(5)):continue
            assert D<a and V+D<1
            val=lower(D,V+q(5))*logs(V/v)[0]
            for s in ss:
                if v>A/s:C[s]+=val
        BT=2*logs((1-a)/(1-b))[0]
        candidates=[]
        for s in ss:
            g=down(BT-dt*(2/A*(1+ints[s])-C[s]))
            metrics[str(s)]+=max(0,g)
            candidates.append((g,s))
        g,s=max(candidates)
        if g>0:metrics["best"]+=g;freq[str(s)]+=1
    print("elementary reciprocal totals:",dict(metrics),"selected:",dict(freq),flush=True)
    assert metrics["best"]>40_000_000_000
    K=F(1667,1000);tc=(1+K)/4
    baseline=2*logs(F(1,2)/(1-tc))[1]+6*logs((5-K-2*tc)/(3-K))[1]
    print("new elementary MV+H++ upper:",float(baseline-F(metrics["best"],SCALE)),flush=True)
    assert baseline-F(metrics["best"],SCALE)<F(3205,1000)

def test():
    # Exact least-factor Buchstab identity on actual weighted residue slices.
    primes=[3,5,7,11,13,17,19,23,29]
    checked=0
    for p in primes:
        for mod in (31,37):
            for N in range(2,22,2):
                Ms=[m for m in range(1,300//p+1,2) if (p*m-N)%mod==0]
                for lo,hi in combinations(primes,2):
                    def sieve(cut):
                        return [m for m in Ms if all(m%r for r in primes if r<cut)]
                    marked=[]
                    for r in primes:
                        if lo<=r<hi:
                            marked += [m for m in sieve(r) if m%r==0]
                    assert sorted(sieve(hi)+marked)==sieve(lo)
                    checked+=1
    print("exact Buchstab residue identities:",checked,flush=True)
    # Zero direct lower coefficient but a strictly positive switched lower.
    a,b,v,V=map(q,(64110,64210,13000,13200))
    direct,switched=cell(a,b,v,V,mark_levels(a,b))
    assert direct==0 and switched>F(16403,100000)
    print("zero-direct test: positive switched coefficient",float(switched),flush=True)
if __name__=="__main__":
    test();elementary_grid();grid()
