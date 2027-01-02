"""Exact arithmetic checks for the wider-domain semiprime cap and cutoff.

Analytic inputs and transfer are proved/audited in companion Markdown.
Finite congruence diagnostics only; not a proof of asymptotics.
"""
from fractions import Fraction as F
from math import gcd
from collections import Counter
from itertools import product

t0,t1,c=F(1,2),F('.571'),F('.071')
orders=range(2,8)
def ns(t,j):
    lam=2-F(2,j)
    return ((1-(F(3,2)+F(1,4*j))*t)/lam,
            (F(1,2)-(F(1,2)+F(1,2*j))*t)/lam,t/4)
def n(t):
    return max(min(ns(t,j)) for j in orders)
for j in orders:
    assert ns(t0,j)[1]==F(1,8)
    assert ns(t0,j)[2]==F(1,8)
    assert min(ns(t1,j))>F('.04')
    # first two affine branches strictly decreasing, third inactive on t>1/2.
    assert ns(t1,j)[0]<ns(t0,j)[0] and ns(t1,j)[1]<ns(t0,j)[1]
assert F('.3')+2*F(1,8)+F('2.5')*t1==F('1.9775')<2
assert 1+F(3,2)*F(1,2)+2*F(1,8)==2 # nonunit; decrement provides strict saving
assert 2-t0+2*F(1,8)==F('1.75')<2
assert F(1,8)*4==t0 # exact energy; decrement provides strict inequality
assert F('.3')>c # 2K<r on large M blocks

# Explicit cap: direct SB for all discarded moduli, no split at old .52408.
def sb(t):
    return min(8/(6-7*t),2/(1-t+n(t)))
st=F('.00001')
scale=10**20
V=F('.00536245581774')
for h,U,Ug in [(F('.02374'),F('.0014055'),F('.0014045')),
                (F('.02375'),F('.001407'),F('.001406'))]:
    assert ((c-h)/st).denominator==1
    tail=0
    for i in range(1,int((c-h)/st)+1):
        right=h+i*st; left=right-st
        z=sb(F(1,2)+right)*(right-left)*(c-(left+right)/2)*scale
        tail+=-(-z.numerator//z.denominator)
    tail=F(tail,scale)
    W=V-tail; mu=c*h-h*h/2
    assert W>U and U/F('1.0005')>Ug>mu
    d=F('.0000006') if h==F('.02374') else F('.0000016')
    assert Ug-mu-F('.00000013')>d
    bound=2*F('.71')*F('.073')/d**2
    assert bound < (3*10**11 if h==F('.02374') else 5*10**10)
    L=10**9
    assert F(30)/(F('.47')**3*L**2)<d**2/2
    assert (U-F(16,L))/F('1.00005')>Ug
    print('h',float(h),'tail',float(tail),'W',float(W),'mean',float(mu),
          'U, grid',float(U),float(Ug),'exponents',float(2*h),float(F(6,5)*h))

# Small finite checks of divisibility accounting, rational collision exactness,
# and the gcd decomposition used in sieve05 §2D.
checks=0
for H,L in [(1,3),(2,4),(3,5),(4,7)]:
    rhos=Counter()
    for l1,l2,j1,j2 in product(range(L,2*L),range(L,2*L),
                              [i for i in range(-H,H+1) if i],
                              [i for i in range(-H,H+1) if i]):
        det=j1*l2-j2*l1
        if not det: continue
        d=gcd(l1,l2);a,b=l1//d,l2//d;z=j1*b-j2*a
        assert gcd(z,d*a*b)<=gcd(z,d)*gcd(j1,a)*gcd(j2,b)
        rhos[F(det,l1*l2)]+=1
        checks+=1
    # For q larger than the possible cross-products, rational and modular
    # equality classes coincide for invertible denominators.
    q=1000003
    rs=Counter()
    for f,w in rhos.items():
        rs[(f.numerator*pow(f.denominator,-1,q))%q]+=w
    assert sum(x*x for x in rs.values())==sum(x*x for x in rhos.values())
print('finite gcd/energy diagnostics',checks)
