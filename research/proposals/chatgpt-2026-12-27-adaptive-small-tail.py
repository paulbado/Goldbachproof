from fractions import Fraction as Q

def log_bounds(x,n=48):
    if x<1:
        a,b=log_bounds(1/x,n); return -b,-a
    z=(x-1)/(x+1)
    a=sum((2*z**(2*j+1)/Q(2*j+1) for j in range(n)),Q(0))
    return a,a+2*z**(2*n+1)/(Q(2*n+1)*(1-z*z))

def expneg_lower(x,n=25):
    assert 0<=x<=1 and n%2==1
    t=s=Q(1)
    for j in range(1,n+1):
        t*=-x/j; s+=t
    return s

def Uupper(h,K,typ):
    A,B=(5-K,Q(2)) if typ=='H++' else (6-K,Q(3))
    lo,_=log_bounds(1/h); _,hi=log_bounds((A-B*h)/(A-B))
    return 12/A*(-h*lo+(A/B-h)*hi)

K=Q(5,3)
# inequality at candidate r: a*r + 1-exp(-r/2) must reach K-.5-h-U
for typ,h,r in [('unconditional','1','.26235'),('H++','.922','.30717'),('F','.920','.30792')]:
    h,r=Q(h),Q(r)
    U=Q(0) if typ=='unconditional' else Uupper(h,Q('1.67'),typ)
    gap=K-Q(1,2)-h-U-((K-h-Q(1,2))*r+1-expneg_lower(r/2))
    assert gap>0
    print(typ,'r23 >',float(r),'margin',float(gap),'U<=',float(U))
for d in map(Q,('.06','.071','.08','.1')):
    _,hi=log_bounds(1-2*d)
    tail=2*(d+(Q(1,2)-d)*hi)
    old=d*d/(Q(1,2)-d)
    assert 0<tail<old
    print('delta',float(d),'new',float(tail),'old',float(old))
# A numerical finite-grid check on the layer-cake identity for arbitrary finite rows.
import random
rng=random.Random(83)
for _ in range(1000):
    vals=[Q(rng.randrange(200),100) for i in range(39)]
    d=Q(rng.randrange(50),100)
    f=sum(max(Q(0),d-v) for v in vals)
    points=sorted({Q(0),d,*[v for v in vals if v<d]})
    integ=sum((b-a)*sum(v<=a for v in vals) for a,b in zip(points,points[1:]))
    assert f==integ
print('1000 finite layer-cake checks passed')
