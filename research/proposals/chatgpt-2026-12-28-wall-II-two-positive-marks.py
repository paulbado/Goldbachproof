"""Exact rational certificate for two *positive* prime marks.
Floating point selects a feasible w; conclusions are rational.
The import refers to the previous #122 certificate in the same directory.
"""
from fractions import Fraction as F
from collections import defaultdict
from math import log
from functools import lru_cache
# The previous certificate's filename has hyphens on the research branch.
import importlib.util
from pathlib import Path
p=Path(__file__).with_name("chatgpt-2026-12-28-wall-II-hybrid-marked-four-labels.py")
if not p.exists(): p=Path(__file__).with_name("chatgpt_factorable_multi_cutoff.py")
spec=importlib.util.spec_from_file_location("previous_certificate",p)
prev=importlib.util.module_from_spec(spec);spec.loader.exec_module(prev)
q,down,log_bounds,prof=prev.q,prev.down,prev.log_bounds,prev.prof
SCALE=prev.SCALE

def opts(a,b,V,R):
    out=[]
    for k in range(2,12):
        mu=(k-(k+1)*b)/(k-1)-q(10)
        nu=a/k-q(10)
        D=mu+nu-V-R
        caps=[max(mu-s,nu-(V+R-s)) for s in (F(0),V,R,V+R)
              if mu>s and nu>V+R-s]
        if caps:
            c=min(max(caps),D)-q(5)
            out.append((D,c,k))
    return out

def floating_opts(a,b,V,R):
    out=[]
    for k in range(2,12):
        mu=(k-(k+1)*b)/(k-1)-.0001
        nu=a/k-.0001
        D=mu+nu-V-R
        caps=[max(mu-s,nu-(V+R-s)) for s in (0,V,R,V+R)
              if mu>s and nu>V+R-s]
        if caps:out.append((D,min(max(caps),D)-.00005,k))
    return out

def certify_cell(a,b,v,V,r,R,J,w):
    z=R+q(5)
    assert v>prof(a) and r>=v and (r==v or r>=V)
    assert (r==v and R==V) or r>=V
    op=opts(a,b,V,R)
    D=max(o[0] for o in op)
    assert D>2*z
    low=2/D*log_bounds(D/z-1)[0]
    h=1-v-r
    if w is None:
        assert h<J*z # then no unwanted cofactor
        B=low
    else:
        seg=prev.segments(z,op)
        assert z<w<seg[-1][1] and J>h/w
        B=low-prev.penalty_upper(seg,z,w)/(J-h/w)
    mass=log_bounds(V/v)[0]*log_bounds(R/r)[0]
    if r==v:mass/=2
    return max(0,down((b-a)*mass*B))

def grid():
    sums=defaultdict(int); counts=defaultdict(int); sizecounts=defaultdict(int)
    # fixed finite grid: a in [.5001,.5396], v,r in [.1351,.1941].
    for ai in range(50010,54010,50):
        a=q(ai);b=a+q(50);af,bf=float(a),float(b)
        minv=float(prof(a))
        for vi in range(13510,19510,100):
            v=q(vi);V=v+q(100);vf,Vf=float(v),float(V)
            if vf<=minv:continue
            for ri in range(vi,19510,100):
                r=q(ri);R=r+q(100);rf,Rf=float(r),float(R)
                zf=Rf+.00005;hf=1-vf-rf
                op=floating_opts(af,bf,Vf,Rf)
                if not op:continue
                Df=max(o[0] for o in op)
                if Df<=2*zf:continue
                lf=2/Df*log(Df/zf-1)
                seg=prev.segments(zf,op)
                # If size alone bounds length, use the full lower sieve.
                best={J:(lf,None) if hf<J*zf else (0.,None)
                      for J in (3,4,5)}
                if seg:
                    capf=seg[-1][1]
                    for wi in range(18000,36000,100):
                        wf=wi/100000
                        if wf<=zf or wf>=capf:continue
                        I=prev.penalty_float(seg,zf,wf)
                        for J in (3,4,5):
                            eta=J-hf/wf
                            if eta<=0 or hf<J*zf:continue
                            score=lf-I/eta
                            if score>best[J][0]:
                                best[J]=(score,q(wi))
                for J,(score,w) in best.items():
                    if score<=0:continue
                    # Skip exactly infeasible boundary cases found by float.
                    if w is None and 1-v-r>=J*(R+q(5)):continue
                    add=certify_cell(a,b,v,V,r,R,J,w)
                    if add:
                        sums[J]+=add;counts[J]+=1
                        if w is None:sizecounts[J]+=1
    print("sum in integer 1e-12 units:",dict(sums),flush=True)
    print("positive cells:",dict(counts),"size-only:",dict(sizecounts),flush=True)
    assert sums[3]>10_000_000 # 1e-5
    assert sums[4]>400_000_000 # 4e-4
    assert sums[5]>600_000_000 # 6e-4

def triple_mark():
    # Three distinct unordered marks in one band, two outer and one inner.
    a,b,v,V,z=map(q,(50010,50020,14960,14975,14980))
    mu=2-3*b-q(10);nu=a/2-q(10)
    assert v>prof(a) and 2*V<mu and V<nu
    D=mu+nu-3*V
    assert D>2*z and 3*v+4*z>1 and 3*V<1
    B=2/D*log_bounds(D/z-1)[0]
    m=(b-a)*log_bounds(V/v)[0]**3*B/6
    print("triple-mark lower coefficient (exact):",float(m),flush=True)
    assert m>F(1,10**17)

def combinatorial_checks():
    from itertools import combinations_with_replacement, permutations
    # Toy prime bands: product multiplicity after splitting and symmetrizing.
    lo=(5,7,11);hi=(13,17);rest=(19,23,29)
    from itertools import combinations
    checked=0
    for j in range(3,7):
        for factors in combinations(lo+hi+rest,j):
            # At most one cell contributes: all remaining factors must
            # exceed the upper endpoint of the second mark band.
            n2=0
            for A in (lo,hi,rest):
                for B in (lo,hi,rest):
                    if A[0]>B[0]:continue
                    count=0
                    for p,r in permutations(factors,2):
                        if p not in A or r not in B:continue
                        if all(x>max(B) for x in factors if x not in (p,r)):
                            count+=1
                    if A==B:
                        assert count%2==0
                        count//=2
                    n2+=count
            assert n2<=1
            checked+=1
    assert len(set(permutations(lo)))==6
    print("exact unique two-mark tests:",checked,flush=True)
    # Exact rational Richert sign on a grid of possible cofactor exponents.
    z=F(1531,10000);h=F(698,1000);w=F(31,100)
    n=0
    for J in (3,4,5):
        eta=J-h/w
        assert eta>0
        vals=[z+i*F(1,100) for i in range(25)]
        for k in range(J,int(h/z)+1):
            for xs in combinations_with_replacement(vals,k):
                if sum(xs)>h:continue
                assert 1-sum(max(F(0),1-x/w) for x in xs)/eta<=0
                n+=1
    print("exact weight sign checks:",n,flush=True)

def envelope():
    # Necessary exponent bands, even without budget slack.
    K=F(1667,1000)
    A=F(2,7)*((14-K)/14-F(1,2000))
    B=F(10,49)
    cut2=[];cut3=[]
    for k in range(2,6):
        M=F(k,k-1); T=F(k+1,k-1)-F(1,k)
        assert T>5*B
        assert M*B-T*A<0 # S_k/u_first decreases
        cut2.append((M-4*A)/(T-4*B))
        cut3.append((M-5*A)/(T-5*B))
    assert F(1,2)+F(1,12)<4*(A-B/2) # k>=6
    # S_k slopes >1 (all k); 4u slopes in absolute value <1.
    assert max(cut2)==F(4058,6875)
    assert max(cut3)==F(3637,7250)
    assert F(3,4)/(A-B/2)<F(251,50)
    assert A-B*max(cut2)>F(13,100)
    assert A-B*max(cut3)>F(149,1000)
    assert log_bounds(F(67,50))[1]<F(3,10)
    assert log_bounds(F(101,50))[1]<F(71,100)
    assert max(cut2)-F(1,2)<F(91,1000)
    ub2=F(91,1000)*F(3,10)**2/2*F(71,100)/F(13,100)
    assert ub2<F(23,1000)
    assert (F(251,50)-2)/3 < F(1007,1000)
    assert max(cut3)-F(1,2)<F(166,100000)
    ub3=F(166,100000)*F(7,1000)**3/6*F(2,100)/F(149,1000)
    assert ub3<F(2,10**11)
    # No 4 marks: on triple feasible band, 6u> .894 > .75.
    assert 6*(A-B*max(cut3))>F(3,4)
    print("direct marking envelope:", max(cut2), max(cut3), float(ub2), float(ub3),flush=True)

if __name__=="__main__":
    combinatorial_checks()
    envelope()
    triple_mark()
    grid()
