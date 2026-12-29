# Independent continuum evaluation of f91ccbb (11): G_extra = int_t int_v Delta(t,v) dv/v dt
from math import log
from scipy.integrate import quad
K=1.667; c=5/6; a0=.667; T=.964; t1=(25+K)/28
A=lambda t:(5-K-2*t)/6
def R(D,h):
    l=D/4
    if h<=l: return 0.0
    f=lambda x: 2/(x*(D-x))-2/(x*min(D-c*x,3*x))
    k=6*D/23
    pts=[p for p in (k,) if l<p<h]
    return quad(f,l,h,points=pts or None,limit=200)[0]
def Delta(t,v):
    At=A(t)
    if v<1-t: D=At-c*v; h=min(v,1-t-v)
    else: D=At-v; h=min(v,1-t)
    if not (D/4<v<D): return 0.0
    ld=2*log(D/v-1)/D
    return max(0.0,R(D,h)+min(0.0,ld))
def inner(t):
    At=A(t); lo=At/5; hi=At/2*1.2+.2
    bps=sorted({lo,1-t,(1-t)/2,At*6/29,6*At/11,At/2,6*At/23} )
    bps=[b for b in bps if b>=lo]
    s=0.0
    for a,b in zip(bps[:-1],bps[1:]):
        s+=quad(lambda v: Delta(t,v)/v,a,b,limit=200)[0]
    return s
G1=quad(inner,a0,t1,limit=200)[0]; G2=quad(inner,t1,T,limit=100)[0]
print("G_extra continuum: on [a0,t1]",G1," beyond t1",G2," total",G1+G2)
# example t=.956
t=.956; At=A(t); v=.32*At; D=At-v; l=6*D/23; h=.044
ex=(2/D)*log((D-c*h)*(D-l)/((D-h)*(D-c*l)))
print("example: A",At,"v",v,"D",D,"6D/23",l,"inactive-cap refund",ex," D>2v",D>2*v)
print("totals: A-path",3.120940590596-.035498866161," exact-ish",3.12078385-(G1+G2))
