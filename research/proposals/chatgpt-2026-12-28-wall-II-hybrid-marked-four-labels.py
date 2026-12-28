"""Exact certificate for hybrid factored marking. Floating point only chooses
candidate w; every reported lower bound is re-evaluated with rational bounds."""
from fractions import Fraction as F
from functools import lru_cache
from math import log
from collections import defaultdict
from itertools import combinations_with_replacement

SCALE=10**12
Q=100000
def q(n):return F(n,Q)
def down(x):return x.numerator*SCALE//x.denominator
def up(x):return -down(-x)

@lru_cache(maxsize=200000)
def log_bounds(x):
    assert x>0
    if x<1:
        a,b=log_bounds(1/x)
        return -b,-a
    if x==1:return F(0),F(0)
    if x>2:
        a,b=log_bounds(x/2); c,d=log_bounds(F(2))
        return F(down(a+c),SCALE),F(up(b+d),SCALE)
    y=(x-1)/(x+1)
    t=y; s=F(0)
    for j in range(14):
        s+=2*t/(2*j+1)
        t*=y*y
    err=2*t/(29*(1-y*y))
    return F(down(s),SCALE),F(up(s+err),SCALE)

def prof(t):
    K=q(166700)
    return F(2,7)*(max((14-K-10*t)/14,1-K/6-t/2)-q(50))

def opts(a,b,V,z):
    out=[]
    for k in range(2,12):
        mu=(k-(k+1)*b)/(k-1)-q(100)
        nu=a/k-q(100)
        D=mu+nu-V
        if mu<=0 or nu<=0 or D<=0:continue
        capacities=[]
        if V<nu:capacities += [mu,nu-V]
        if V<mu:capacities += [nu,mu-V]
        if not capacities:continue
        c=min(max(capacities),D)-q(10)
        out.append((D,c,k))
    return out

def segments(z,options):
    caps=sorted(set([z]+[c for D,c,k in options if c>z]))
    seg=[]
    for l,r in zip(caps,caps[1:]):
        D,k=max((D,k) for D,c,k in options if c>=r)
        if seg and seg[-1][2:]==(D,k):seg[-1]=(seg[-1][0],r,D,k)
        else:seg.append((l,r,D,k))
    return seg

def penalty_float(seg,z,w):
    I=0.
    for l,r,D,k in seg:
        if w<=l:break
        r=min(r,w); t=max(l,min(r,D-3*z))
        if t>l:I+=2/(3*z)*(log(t/l)-(t-l)/w)
        I+=2/D*log(r/t)+2*(1/D-1/w)*log((D-t)/(D-r))
    return I

def penalty_upper(seg,z,w):
    I=F(0)
    for l,r,D,k in seg:
        if w<=l:break
        assert D>w
        r=min(r,w); t=max(l,min(r,D-3*z))
        if t>l:I+=2/(3*z)*(log_bounds(t/l)[1]-(t-l)/w)
        # coefficient of second log is negative, use LOWER log bound
        I+=2/D*log_bounds(r/t)[1]+2*(1/D-1/w)*log_bounds((D-t)/(D-r))[0]
    return I

def grid():
    lengths=(3,4,5,6,8)
    sums=defaultdict(int); outer=defaultdict(int); counts=defaultdict(int)
    dt=q(50); dv=q(125)
    # .5001 to .7401, .0751 to .3001
    for ai in range(50010,74010,50):
        a=q(ai);b=a+dt
        for vi in range(7510,30010,125):
            v=q(vi);V=v+dv;z=V+q(10)
            if v<=prof(a):continue
            options=opts(a,b,V,z)
            if not options:continue
            D=max(o[0] for o in options)
            if D<=2*z:continue
            low=2/D*log_bounds(D/z-1)[0]
            rec=log_bounds(V/v)[0]
            sums[100]+=down(dt*low*rec)
            seg=segments(z,options)
            if not seg:continue
            segf=[(float(l),float(r),float(D),k) for l,r,D,k in seg]
            h=1-v
            candidates={J:(0.,None) for J in lengths}
            zf=float(z); hf=float(h); lf=float(low); capf=float(seg[-1][1])
            for wi in range(20000,56000,500):
                wf=wi/Q
                if wf<=zf or wf>=capf:continue
                I=penalty_float(segf,zf,wf)
                for J in lengths:
                    eta=J-hf/wf
                    if eta<=0:continue
                    bfloat=lf-I/eta
                    if bfloat>candidates[J][0]:candidates[J]=(bfloat,q(wi))
            for J,(score,w) in candidates.items():
                if w is None:continue
                assert z<w<seg[-1][1]
                eta=J-h/w
                assert eta>0
                val=low-penalty_upper(seg,z,w)/eta
                if val>0:
                    add=down(dt*val*rec)
                    sums[J]+=add;counts[J]+=1
                    if a>=q(55510):outer[J]+=add
    print("lower sums:", {J:sums[J]/SCALE for J in (*lengths,100)})
    print("outside previous t strip:",{J:outer[J]/SCALE for J in lengths})
    print("positive cells:",dict(counts))
    for J,lower in [(3,q(800)),(4,q(5000)),(5,q(7700)),(6,q(8700)),(8,q(9200)),(100,q(9700))]:
        assert F(sums[J],SCALE)>lower

def mean4():
    # Exact convolution formula, integrate half by symmetry.
    ans=0; dt=q(100); m=160
    for ai in range(50010,99990,100):
        a=q(ai); b=min(a+dt,q(99990)); u=prof(a)
        assert u< F(1,4)
        ds=(F(1,2)-2*u)/m
        block=F(0)
        for i in range(m):
            l=2*u+i*ds; r=l+ds
            # log at left for first, at right for second, denominator at right.
            x=log_bounds(l/u-1)[0];y=log_bounds((1-r)/u-1)[0]
            assert x>=0 and y>=0
            block+=ds*x*y/(3*r*(1-r))
        ans+=down((b-a)*block)
    print("mean reference b4 lower:",ans/SCALE)
    assert F(ans,SCALE)>q(33890)

def diagnostic():
    a,b,v,V=q(55510),q(55560),q(14010),q(14135)
    z=V+q(10)
    o=opts(a,b,V,z)
    D,c,k=next(x for x in o if x[2]==2)
    E,d,j=next(x for x in o if x[2]==3)
    assert (D,c)==(q(46740),q(33210)) and d==q(38770)
    assert c<q(34000)<d
    count=0
    for J in (3,4,5,6,8):
        for w in (q(29500),q(33000),q(37000)):
            h=1-v;eta=J-h/w
            if eta<=0:continue
            values=[z+i*q(2500) for i in range(15)]
            for k in range(J,min(8,int(h/z))+1):
                for xs in combinations_with_replacement(values,k):
                    if sum(xs)>h:continue
                    weight=1-sum((max(0,1-x/w) for x in xs),F(0))/eta
                    assert weight<=0
                    count+=1
    print("exact bad-factor weight checks:",count)

if __name__=="__main__":
    diagnostic()
    grid()
    mean4()
