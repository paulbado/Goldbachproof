#!/usr/bin/env python3
"""Exact arithmetic sanity checks for complementary modulus identities and forecast.
These are finite algebra checks only, not an asymptotic or prime-distribution proof."""
from fractions import Fraction as F
from itertools import combinations, product
from math import gcd, prod
from random import Random
import sympy as sp

def W(x):
    if x <= F(1,2) or x >= 3: return F(0)
    if x < 1: return 2*x-1
    if x <= 2: return F(1)
    return 3-x

# The congruence over q and over d tests the same integer numerator.
# Exact comparison before and after subtracting the nonzero-residue kernel.
def check_tuple(ns,hs,Q):
    P=prod(ns); delta=sum(h*(P//n) for h,n in zip(hs,ns))
    assert delta != 0 and gcd(P,delta)==1
    divs=sp.divisors(abs(delta)); eps=1 if delta>0 else -1
    first=sum(W(F(q,Q)) for q in divs)
    switched=sum(W(F(delta,eps*d*Q)) for d in divs)
    assert first==switched
    old0=sum((W(F(q,Q))/q for q in range(1,3*Q+1) if gcd(q,P)==1),F(0))
    # q=delta/d is just a weight argument; nondivisor d are allowed in new0.
    if 2*abs(delta)//Q <= 2000:
      new0=sum((W(F(abs(delta),d*Q))/d for d in range(1,2*abs(delta)//Q+1) if gcd(d,P)==1),F(0))
      kernel_old=first-old0
      kernel_new=switched-new0
      assert kernel_old-kernel_new==new0-old0
    for q in list(range(max(2,int(Q/2)),3*Q+1))[::7]:
      if gcd(P,q)!=1: continue
      assert (sum(h*pow(n,-1,q) for n,h in zip(ns,hs))%q == 0) == (delta%q==0)

rng=Random(2027010104)
checked=0
for k in (1,2,3):
    for _ in range(150):
      N=rng.randint(6,26)
      ns=rng.sample(list(sp.primerange(N+1,4*N)),2*k) if len(list(sp.primerange(N+1,4*N)))>=2*k else list(sp.primerange(7,30))[:2*k]
      hs=[rng.choice([h for h in range(-N,N+1) if h and gcd(abs(h),n)==1]) for n in ns]
      # Q deliberately not in the asymptotic application; this is an identity test.
      check_tuple(ns,hs,rng.randint(5,80));checked+=1
print('Complementary divisor and coprime congruence checks:', checked)

# Pair expansion and local graph multiplicity (7.3)-(7.5).
# For each prime a nonempty edge-set forces at least two incident vertices.
graphs=0
for s in (2,4,6):
  edges=list(combinations(range(s),2))
  for bits in range(1,1<<len(edges)):
    vertices=set()
    for j,e in enumerate(edges):
      if bits>>j&1: vertices.update(e)
    assert len(vertices)>=2
    graphs+=1
print('Local nonempty graph checks:',graphs)

# Exact monotone quadrature of tail using c=.068,h=.0202; source lower bound rounded DOWN.
c,h=F('.068'),F('.0202')
L=F('.00464946')
step=F('.00001')
x=h; tail=F(0)
while x<c:
    y=min(c,x+step)
    tail+=(y-x)*(c-(x+y)/2)*2/(F(3,4)-F(5,2)*y)
    x=y
mu=c*h-h*h/2
assert tail<F('.003470190643')
assert L-tail>F('.001179269')
assert mu==F('.00116958') and mu<F('.001174')<L-tail
print('Pouly coefficient transfer: tail upper',float(tail),'W lower',float(L-tail),'mu',float(mu),'gap',float(L-tail-mu))
assert 2*h==F('.0404') and F(6,5)*h==F('.02424')
print('sparse exponents:',float(2*h),float(F(6,5)*h))

a=(F('.1')-c)/3
rem=F(3,2)*(h-a)**2
assert rem==F(20449,150000000)
assert mu+F(5,3)*rem==F(157139,112500000)
assert 1+(F('.001174')-mu)/rem==F(1624,1573)
print('Maynard ideal uncovered area and required complement factor:',float(rem),float(F(1624,1573)))
