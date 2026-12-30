"""One-sided compact cutoff and integrated rough-count budget; exact certificates."""
from fractions import Fraction as Q
from math import factorial
from itertools import combinations_with_replacement

if not __debug__:
    raise RuntimeError('Enable assertions for the certificate.')

C=Q(147,40); c=Q(61,200); cap=Q(4003,1000)
K=174; eta=Q(1,10**76); b=K*eta
def exp_upper(x):
    assert 0<=x<31
    return sum(x**i/factorial(i) for i in range(30))+x**30/factorial(30)/(1-x/31)
assert Q(223,71)>Q(314,100)
assert Q(1414,1000)**2<2<Q(1415,1000)**2
assert Q(99,70)**2>2
assert 2*(Q(1,3)+Q(1,81)+Q(1,1215))>Q(693,1000)
assert C*C>Q(27,2)
assert Q(7,24)/Q(314,100)<c*c
A=Q(111,40)
assert exp_upper(Q(1))<3
assert exp_upper(A)<Q(161,10)
assert exp_upper(Q(3,2)*A/Q(1414,1000))<19
assert 2*Q(314,100)*175>33**2
assert 2*Q(5,9)**175<Q(1,1000)
assert Q(943,1000)**2>Q(8,9)>Q(9,10)**2
J=C*(Q(1,1000)+c*19*(1/(Q(3,2)*Q(693,1000))+Q(1,33)))
assert J<Q(106,5)
# high positive tail, including signed benchmark allowance
btail=2*Q(4**K,factorial(K+1)*(K+1))
assert btail<Q(1,10**9)
high=cap/4*Q(106,5)*9*Q(943,1000)*Q(8,9)**(K//2)+cap/2*btail
assert Q(3,2)-Q(99,70)==Q(3,35)
assert Q(531,1000)**35>Q(1,2**32)
assert Q(943,1000)**35>Q(1,8)
assert Q(1000,469)+Q(1000,57)<20
u=Q(506,10**9)
assert u**35>(2*b)**3
edge=cap/2*C*(3*b+c*Q(161,10)*20*u)+2*cap*eta
loss=high+edge
assert high<Q(638479,10**8)
assert edge<Q(366,10**6)
assert loss<Q(6751,10**6)
assert Q(1,2)-loss-btail>87*Q(566,100000)
assert Q(1,2)-Q(6751,10**6)-btail>87*Q(566,100000)
assert (Q(1141,1000)-Q(1139751,10**6))/Q(23,100)>Q(54,10000)
print("high positive, edge, loss, one-length margin:",float(high),float(edge),float(loss),float(Q(1,2)-loss-btail-87*Q(566,100000)))

# Rational log enclosures. All arguments positive; reciprocal reduction if needed.
def log_bounds(x):
    x=Q(x)
    if x<1:
        l,h=log_bounds(1/x)
        return -h,-l
    y=(x-1)/(x+1)
    lo=2*sum(y**(2*j+1)/(2*j+1) for j in range(16))
    hi=lo+2*y**33/(33*(1-y*y))
    return lo,hi
# gamma > H_100 - log 101, bound e^-gamma < .57 using exp on a rational lower gamma.
# use a power-of-two log reduction for 101 to ensure fast convergence.
gamma_lo=sum(Q(1,j) for j in range(1,101))-(6*log_bounds(2)[1]+log_bounds(Q(101,64))[1])
assert sum(gamma_lo**j/factorial(j) for j in range(10))>Q(100,57)
assert 4*Q(57,100)*Q(106,100000)<Q(3,1000)
# a=1/9, v=27/100. Integral on [3,9/2] with decreasing denominator reciprocal.
a=Q(1,9); v=Q(27,100)
def Hent_lo(x):
    return -x*log_bounds(x)[1]-(1-x)*log_bounds(1-x)[1]
int_upper=Q(0)
n=1500
for j in range(n):
    s=3+Q(j,1000)
    t=s+Q(1,1000)
    term=Q(2,1000)*log_bounds(t-2)[1]/(s*(s-1))
    unit=10**12
    int_upper+=Q(-(-term.numerator*unit//term.denominator),unit)
# Round each upper summand upward to a fixed rational unit.
constant=cap*(-log_bounds(1-a)[0]+log_bounds(2)[1]-Hent_lo(v)+v)+int_upper
print("integrated joint-budget constant",float(constant),"integral upper",float(int_upper))
assert constant<Q(2133,1000)

def f(xs):
    k=len(xs)
    return sum((-1)**sum((mask>>j)&1 for j in range(k))*max(Q(0),Q(1,2)-sum(xs[j] for j in range(k) if (mask>>j)&1)) for mask in range(1<<k))
# Integer-grid exact profiles; use normalized integral coordinates.
tested=0
for k in (2,4,5,6,7,8):
    for vs in combinations_with_replacement(range(1,6),k):
        xs=tuple(Q(t,sum(vs)) for t in vs)
        val=f(xs)
        if k>=4 and xs[-1]>=Q(1,2): assert val==0
        if k%2: assert val==0
        if k==4: assert val==-2*max(0,min(xs[0],Q(1,2)-xs[-1]))
        if k==2: assert val==xs[0]
        tested+=1
print("exact simplex shapes",tested)

# The layer-cake decomposition for any finitely supported semiprime measure.
# Equality includes the clipped high section and the endpoint mass at a.
rows=[(Q(1,20),3),(a,4),(Q(1,7),9),(v,7),(Q(2,5),8),(Q(1,2),2)]
wsmall=sum(t*w for t,w in rows if t<a)
wa=sum(w for t,w in rows if t>=a)
middle=sum(w*max(0,min(t,v)-a) for t,w in rows)
top=sum(w*max(0,t-v) for t,w in rows)
assert sum(t*w for t,w in rows)==wsmall+a*wa+middle+top
print("layer-cake equality",sum(t*w for t,w in rows))
