"""Directed enclosures for the minimum reference beyond semiprime indices.
Run using Python 3 without -O. Integer rectangles and rational integration.
"""
from fractions import Fraction as Q
from itertools import accumulate

if not __debug__:
    raise RuntimeError("Enable assertions")

G=60000
A=12000
C=10**16
K0=Q(5,3)


def up(m,n):
    return -(-m//n)


def ceil(x):
    return up(x.numerator, x.denominator)


def tab(above):
    lo=[0]*(G+1)
    h=[0]*(2*G+1)
    for i in range(G+1,19*G+1):
        lo.append(lo[-1]+(up(C,i-1) if above else C//i))
        if i>2*G:
            h.append(h[-1]+(up(lo[i-G],i-1) if above else lo[i-1-G]//i))
    return lo,[0]*G+h


loglo,hlo=tab(False)
loghi,hhi=tab(True)


def cost(i):
    # sF0(s)=2+2H3(s) on [3,4]. The approximate minimizer Y is explicit.
    d=Q(i,G)
    y=3/d+Q(1,3)+d/5+d*d/12
    s=d*y
    assert 3<s<4 and 6<y<19
    a=2*(C+hlo[int(G*s)])/d-loghi[ceil(G*y)-G]
    b=2*(C+hhi[ceil(G*s)])/d-loglo[int(G*y)-G]
    # The derivative of Y F0(dY)-log(Y-1) is f0(dY-1)-1/(Y-1).
    gmin=2*loglo[int(G*s)-2*G]/(s-1)-C/(y-1)
    gmax=2*loghi[ceil(G*s)-2*G]/(s-1)-C/(y-1)
    err=max(abs(gmin),abs(gmax))**2*(4/d-1)**2/(2*C)
    assert a>err and Q(1,20)<1/y<Q(4,25)
    return int(a-err),ceil(b),hlo[int(G*y)],hhi[ceil(G*y)]


dl=G//6
du=G//2
records=[cost(i) for i in range(dl,du+1)]
assert all(x[2]>=y[2] for x,y in zip(records, records[1:]))
# Nonincreasing upper hull in d, avoiding dependence on grid rounding.
hull=list(accumulate((r[1] for r in reversed(records)),max))[::-1]
upper=hull[:-1]
lower=[r[0] for r in records[1:]]
ref=[r[2] for r in records[:-1]]
old=[r[3] for r in records[:-1]]


def prefix(vals):
    table=[0]+list(accumulate(vals))
    def get(x):
        y=G*x
        assert dl<=y<=du
        k=int(y)
        return (table[k-dl]+((y-k)*vals[k-dl] if k<du else Q(0)))/(C*G)
    return get


u,l,h,full=map(prefix,(upper,lower,ref,old))
cuts=[Q(3,10),Q(5,13),Q(25,52),Q(1,2),Q(27,52),Q(3,5)]
gains=[(2,-3,66),(20,-39,390),(8,-15,246),(-7,15,246),(-19,39,390)]


def integrate(k,f,end=Q(1)):
    # d(t) declines, first as 1-t, then by the signed levels.
    start=Q(1,2)
    m=min(end,3*k/10)
    value=f(1-start)-f(1-m)
    for left,right,(a,b,c) in zip(cuts,cuts[1:],gains):
        x=max(start,left*k)
        y=min(end,right*k)
        if x>=y:
            continue
        top=1-k/6+a*k/c
        slope=Q(1,2)-Q(b,c)
        assert slope>0
        value+=(f(top-slope*x)-f(top-slope*y))/slope
    return value


def upper_cost(k):
    return integrate(k,u)-k+Q(1,2)+Q(1,A)


def target(k):
    return upper_cost(k)+Q(1,5000)


T=100000
overshoot=Q(max(y-x for x,y in zip(ref,old)),2*C)+Q(max(old),T*C)
def stop(k):
    i,j=T//2,989*T//1000
    while i+1<j:
        z=(i+j)//2
        if integrate(k,h,Q(z,T))>=target(k):
            j=z
        else:
            i=z
    return Q(j,T)


table=[
    (K0, '.70945', '.98872', '.70991'),
    (Q('1.68'), '.71259', '.98731', '.71307'),
    (Q('1.70'), '.71753', '.98535', '.71802'),
    (Q('1.80'), '.74561', '.97810', '.74611'),
    (Q('1.90'), '.77657', '.97392', '.77710'),
    (Q(2), '.80431', '.97024', '.80485'),
]
for k,minimum,cutoff,limit in table:
    low=integrate(k,l)-k+Q(1,2)
    bound=upper_cost(k)
    cut=stop(k)
    print("Height",k,"minimum above",float(low),"cost below",float(bound))
    print("Triple cutoff",cut,"retained mass below",float(integrate(k,full,cut)))
    assert target(k)<=integrate(k,h,cut)<=integrate(k,full,cut)<=target(k)+overshoot
    assert low>Q(minimum) and cut==Q(cutoff) and integrate(k,full,cut)<Q(limit)
    if k==K0:
        assert low>Q('.70945') and bound<Q('.70969')
        assert target(k)+overshoot<Q('.710')
    if k==2:
        assert low>Q('.80431') and bound<Q('.80461')

cells=[Q(i,A) for i in range(5*A//3,2*A+1)]
largest=Q(0)
least=Q(1)
minfloor=Q(1)
fullslack=Q(1)
for k in cells:
    r=target(k)
    minfloor=min(minfloor,integrate(k,l)-k+Q(1,2)-Q(1,A))
    fullslack=min(fullslack,integrate(k,h)-upper_cost(k))
    largest=max(largest,r+overshoot)
    least=min(least,integrate(k,h,Q('.989'))-r)
print("Rounding cost",float(overshoot))
print("Maximum retained triple reference below",float(largest))
print("Minimum slack through .989",float(least))
assert least>Q('.00064') and largest<Q('.80487') and overshoot<Q('.000057')
print("Uniform floor",float(minfloor),"without trimming",float(fullslack))
assert minfloor>Q(".70936")
assert fullslack>Q(".02608")
