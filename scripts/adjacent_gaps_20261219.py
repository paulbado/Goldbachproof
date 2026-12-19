"""Bounded adjacent-gap test. All assertions use rational arithmetic."""
from fractions import Fraction as Q
from contextlib import redirect_stdout
from io import StringIO

from triple_charge_20261219 import first, profiles, y, log_bound, S
with redirect_stdout(StringIO()):
    from mean_obstruction_20261219 import K0, K1, a, b, g_bounds, T, D

if not __debug__:
    raise RuntimeError("Run with assertions enabled")

alpha=profiles['weil'][0]
assert alpha==Q('.954') and y==Q(b,T)
for k in (Q(K0,T),Q(K1,T)):
    r=k-alpha
    j=r*y-y*y/2
    B=first(k,'weil')-Q('.000135')
    for h,t,lo,match in [(8,'.044','.1277','.091'),(36,'.052','.1502','.108')]:
        t=Q(t)
        mass=B-j/h
        assert mass>Q(lo)
        # Upper bound on 2t + (1-2t) log(1-2t).
        z=1-2*t
        cost=2*t-z*Q(log_bound(z.denominator,z.numerator),S)
        assert mass-cost>2*Q(match)*(r-t)
        print(k,h,'adjacent weight, disjoint edges',float(mass),
              float((mass-cost)/(2*(r-t))))

# A majorant on 0 <= Z <= X <= 1.68.
A,B,C,F=map(Q,('.74635','.98968','.861','.27496'))
R=Q('1.68')-alpha
assert 4*C*(A-F*Q('1.68'))>B**2 and 4*C*(A-R)>(B+F-1)**2
moment=A-B/4+3*C/32-F/2
print('unconditional upper constant',float(moment))
assert moment<Q('.4422')

# Ordinary heights, marked area. The peak 3/2 is on the mesh.
assert K0-b<3*T//2<K0-a and T%2==0
assert g_bounds(K0-a)[1]<g_bounds(K0-b)[0]
unweighted=weighted=0
prev=g_bounds(K0-b)[1]
assert (T*alpha).denominator==1
cut=int(T*alpha)
for j in range(K0-b+1,K1-a+1):
    nxt=g_bounds(j)[1]
    upper=max(prev,nxt)
    if j<=K0-a:
        unweighted+=upper
    weighted+=upper*(j-cut)
    prev=nxt
matching=Q(unweighted,2*T*D)
gap=Q(weighted,T*T*D)
print('ordinary matching and weight upper constants',float(matching),float(gap))
assert matching<Q('.0909') and gap<Q('.088')

