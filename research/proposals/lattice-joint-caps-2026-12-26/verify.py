"""Exact standard-library verification of the finite certificate and log-bin law."""
from collections import Counter
from fractions import Fraction as F
from functools import lru_cache
from itertools import combinations_with_replacement, product
from math import comb, factorial, prod
import base64, gzip, json, pathlib, sys


@lru_cache(None)
def partitions(s, b):
    if s == 0:
        return ((),)
    return tuple((j,) + p for j in range(min(s,b),0,-1)
                 for p in partitions(s-j,j))


def z(q):
    return prod(j**a*factorial(a) for j,a in Counter(q).items())


def volume(K, a, b):
    """Volume of a box intersected with sum(t)<=K; exact inclusion-exclusion."""
    assert all(x <= y for x,y in zip(a,b))
    s=len(a); t=K-sum(a)
    return sum((-1)**sum(bits) *
               max(F(0),t-sum((y-x)*i for x,y,i in zip(a,b,bits)))**s
               for bits in product(range(2),repeat=s))/factorial(s)


def exp_bounds(t):
    """Positive Taylor series with rational geometric upper tail."""
    assert 0 <= t < 50
    v=F(1); S=v
    for k in range(1,49):
        v=v*t/k; S+=v
    return S,S+v*t/49/(1-t/50)


def endpoints(n):
    step=F(5,3*n); beta=F(561459,1000000)*step
    grid=10**12; H=F(0)
    ep=[(beta,beta)]
    for j in range(1,3*n//5+1):
        H+=F(1,j)
        l,u=exp_bounds(H); l*=beta; u*=beta
        ep.append((F(l*grid//1,grid),F(-((-u*grid)//1),grid)))
    return ep


def caps(n, logarithmic):
    step=F(5,3*n); K=F(5,3)
    if logarithmic:
        ep=endpoints(n)
        beta=ep[0][0]
        # For each j, its entire possible shifted macro value stays in its bin.
        for j in range(1,3*n//5+1):
            assert ep[j-1][1]+beta/2+F(1,100000)<j*step
            assert j*step+F(1,100000)<ep[j][0]
        low=lambda j:ep[j-1][1]
        high=lambda j:ep[j][0]
        upper=lambda j:ep[j][1]
    else:
        low=lambda j:(j-F(1,2))*step
        high=lambda j:(j+F(1,2))*step
        upper=high
    out={}
    for j in range(1,3*n//5+1):
        if j*step>=F(2,3):
            a=max(F(2,3),low(j)); b=min(F(1),high(j))
            out[(j,)]=max(0,b-a)*F(383,50)
    for r in (2,3):
        for q in combinations_with_replacement(range(1,3*n//5+1),r):
            if min(q)*step<=F(1,2) or sum(q)>n:
                continue
            a=[max(F(1,2),low(j)) for j in q]
            b=[min(F(1),high(j)) for j in q]
            up=[min(F(1),upper(j)) for j in q]
            # Integral of 12/(t1...tr) on the ordered simplex:
            # a rigorous LOWER bound using an inner box and upper denominators.
            out[tuple(reversed(q))]=12*volume(K,a,b)/prod(up)/prod(
                factorial(v) for v in Counter(q).values())
    return out


def verify(path):
    data=json.loads(gzip.decompress(base64.b64decode(path.read_text())))
    n,m,D=data["n"],data["m"],int(data["denominator"])
    assert (n,m)==(32,15)
    ps=[(tuple(p),Counter(p),int(w)) for p,w in data["partitions"]]
    assert len({p for p,c,w in ps})==len(ps)
    assert all(w>0 and sum(p)==n and min(p)>0 and max(p)<=19 for p,c,w in ps)
    assert sum(w for p,c,w in ps)==D
    count=0
    for s in range(m+1):
        for q in partitions(s,s):
            cq=Counter(q)
            tot=sum(w*prod(comb(c[j],a) for j,a in cq.items()) for p,c,w in ps)
            assert tot*z(q)==D,q
            count+=1
    assert count==684

    for logarithmic in (False,True):
        cs=caps(n,logarithmic); peak={i:F(0) for i in (1,2,3)}
        for q,cap in cs.items():
            cq=Counter(q)
            mass=F(sum(w*prod(comb(c[j],a) for j,a in cq.items()) for p,c,w in ps),D)
            assert mass<=cap,(q,mass,cap)
            peak[len(q)]=max(peak[len(q)],mass/cap)
        assert peak[1]<F(".817") and peak[2]<F(".991") and peak[3]==0
        print("logarithmic" if logarithmic else "midpoint",
              "bins: cap counts",Counter(map(len,cs)),
              "peak ratios",{k:float(v) for k,v in peak.items()})

    failed_clean=0
    count_large=[0]*4
    central=0
    for p,c,w in ps:
        attainable={(0,0)}
        for j in p:
            attainable|={(a+j,b+(j>=3)) for a,b in attainable}
        assert any(13<=a<=19 for a,b in attainable),p
        B=sum(j>=3 for j in p)
        if not any(13<=a<=19 and 1<=b<B for a,b in attainable):
            failed_clean+=w
        count_large[sum(j>=10 for j in p)]+=w
        if c[12]>=2:
            central+=w
            # On every packing these two 12s are split between axes, and
            # each axis has another part (each side sums to at least 13).
            assert sum(p)==32 and c[12]==2
    assert F(failed_clean,D)<F(".000018")
    assert count_large[3]==0
    assert F(count_large[2],D)>F(".47517")
    assert F(central,D)<F(".000254")

    step=F(5,96); beta=endpoints(32)[0][0]; eps=F(1,100000)
    assert beta<F(".03")
    assert 10*step-beta/2-eps>F(1,2)
    assert 9*step+eps<F(1,2)
    assert 3*step-beta/2-eps>F(".099")
    assert 11*step+eps<F(".615")
    assert 13*step-beta/2-eps>F(".635")
    assert 12*step-beta/2+eps<F(".615")
    assert 19*step+32*eps<F(".9998")
    assert F(5,6)+beta/2+32*eps<F(".9998")
    assert F(5,3)-9*step-beta-32*eps>F(7,6)
    # One-prime F cap: t(13/3-3t) <= 169/108.
    assert F(383,50)<F(1296,169)
    assert 16*step==F(5,6)
    print("support",len(ps),"exact identities",count,
          "denominator digits",len(str(D)))
    print("clean packing",float(1-F(failed_clean,D)),
          "two large parts",float(F(count_large[2],D)),
          "large log-mass lower",float(F(5,3)-9*step-beta-32*eps),
          "micro mass",float(beta))
    print("No central pair after the specified redistribution; exact checks PASS.")


if __name__=="__main__":
    for p in sys.argv[1:] or [str(pathlib.Path(__file__).with_name(
            "certificate-32-15.json.gz.b64"))]:
        verify(pathlib.Path(p))
