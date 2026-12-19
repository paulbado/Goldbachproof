"""Vertex certificate for the third derivative extension."""
from fractions import Fraction as F
from itertools import combinations
if not __debug__:
    raise RuntimeError("Enable assertions")

# Each half-space a*K+b*t>=c, with rational vertices found by intersection.
for full in [True,False]:
    cuts=[(3,0,5),(-1,0,-2),(0,-1,-1)]
    if full:
        cuts.extend([(0,40,33),(-7,15,0),(20,-37,0)])
    else:
        cuts.extend([(-7,25,10),(20,-7,30)])
    vertices=set()
    for (a,b,c),(e,f,g) in combinations(cuts,2):
        if a*f==b*e:continue
        K,t=F(c*f-b*g,a*f-b*e),F(a*g-e*c,a*f-b*e)
        if all(v*K+w*t>=z for v,w,z in cuts):
            vertices.add((K,t))
    assert len(vertices)>=3
    print("full" if full else "absolute",sorted(vertices))
    for K,t in vertices:
        s=1-t if full else F(0)
        delta=(25*t-7*K-10+10*s)/246
        d=(5-K-2*t+s)/6+delta
        h=d+t-1
        r=d-s
        tau=h+r
        x=3*delta
        assert delta>=0 and t>d and r>=h>0
        assert K-t-2*d+s>F(1,10)
        assert 3*d+t+(K-5)/2-s/2==x
        assert 12*h-2*tau+t-K==30*x
        assert K-t+12*h-7*tau>=18*x
        assert h-4*x>0
        if full:
            assert h-2*x>=max(2*s/3,d/3,F(1,10))
            assert h-4*x>=s/2
print("All level, splitting and derivative constraints hold.")

# Both completed-frequency polygons, Section 4

def vertices(constraint):
    Q = F
    vals = constraint(Q(0),Q(0))
    rows = [(a-b,c-b,b) for b,a,c in zip(vals,constraint(Q(1),Q(0)),constraint(Q(0),Q(1)))]
    for (a,b,c),(u,v,w) in combinations(rows, 2):
        det = a*v-b*u
        if det:
            K = (b*w-c*v)/det
            t = (c*u-a*w)/det
            if min(constraint(K,t))>=0:
                yield K,t

for full in [False,True]:
    def constraints(K,t):
        base=[K-F(5,3), 2-K, t-F(1,2), 1-t]
        return base+([37*t-17*K, K-2*t] if full else [54*t-17*K-17,39*K-43-25*t,8*K+8-23*t])
    vv=set(vertices(constraints))
    print("bilinear" if full else "absolute", len(vv),"vertices")
    assert vv
    for K,t in vv:
        s=1-t if full else 0
        delta=(8*K+8-23*t-8*s)/246
        assert delta>=0
        d=(5-K-2*t+s)/6+delta
        h=d+t-1
        r=d-s
        j=K-2*t+h+r
        x=3*delta
        assert 2*h+(j-t)/2 == x
        assert K-t-2*d+s>=F(1,10) and 0<d<t and h>0
        assert 4*j-t==30*x and t-j>=18*x
        assert j-r-4*x>=0
        if full:
            assert j-r-2*x>=max(F(12,100),d/3,2*s/3)
            assert j-r-4*x>=s/2
