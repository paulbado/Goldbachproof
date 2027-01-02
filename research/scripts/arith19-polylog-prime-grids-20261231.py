"""Exact rational cohort/exponent checks + finite prime-grid diagnostic.
Finite test only; does not certify asymptotic inherited bounds."""
from fractions import Fraction as F
from math import factorial, isqrt
from itertools import combinations
import random

def logs(x,n=120):
    if x<1:
        a,b=logs(1/x,n);return -b,-a
    z=(x-1)/(x+1)
    l=2*sum((z**(2*j+1)/F(2*j+1) for j in range(n)),F(0))
    return l,l+2*z**(2*n+1)/(F(2*n+1)*(1-z*z))
def logrange(x):
    r=0
    while x>2:x/=2;r+=1
    lo,hi=logs(x);a,b=logs(F(2))
    return lo+r*a,hi+r*b
K0,K1,A=F(5,3),F('1.67'),F('.59413')
Z,U,W,lo=map(F,('.9241','.072','.147','.0004'))
b0,c0,c1=map(F,('.31','.2085','.213'))
r0,lam=12,F('.025')
alpha=W*lam
log40=logrange(1/lam)[0]
tail=1-lam*sum((log40**j/factorial(j) for j in range(r0)),F(0))
mass=2*logs((F('.5')-lo)/(F('.5')-W))[1]
# Loss from residual <= v^delta (previously certified), plus first-12-stick
# failure union (sum_{j=1}^{12}2^j < 2^13).
loss=F('.00001138688')+mass*F(2**13,10**9)
assert mass<F('.695')
assert loss<F('.000017081')
gamma=F('.0004')*F(1,10**18)
for T,claim in [(F('.995'),F('.0734')),(F('.95'),F('.028')),(F('.945'),F('.010'))]:
    g=min(W-U,T-Z)
    assert g>0
    assert 1-(K0-U-Z)/g<0
    assert F('.668')/g-c1/(3*A-K1)>0
    lower=b0-c0-2*logs(F('.5')/(F('.5')-lo))[1]-F('.001853')/g-mass*tail-loss
    assert lower>claim,(float(T),float(lower),float(claim))
    assert 1-T-alpha>0
    assert 1-(K1+W)/2>0
    assert gamma*4<(1-T-alpha)/2
    print('T, lower, min U exponent/pattern exponent',float(T),float(lower),float(1-T-alpha))
# Certify combinatorial inequality over random K_{r,s}-free finite graphs
rng=random.Random(131)
for r,s in ((2,2),(2,3),(3,2),(3,4),(4,3)):
    for trial in range(200):
        A,B=13,17
        rows=[set(j for j in range(B) if rng.random()<.25) for _ in range(A)]
        # greedily remove K_{r,s} (one grid uses all r*s edges)
        initial=sum(map(len,rows));packed=0
        while True:
            found=None
            for rr in combinations(range(A),r):
                bb=set.intersection(*(rows[i] for i in rr))
                if len(bb)>=s:found=(rr,set(sorted(bb)[:s]));break
            if not found:break
            rr,bb=found
            for i in rr:rows[i].difference_update(bb)
            packed+=r*s
        e=sum(map(len,rows));assert e+packed==initial
        # exact counting moment; compare real-power bound via raising to s
        assert sum(__import__('math').comb(len(row),s) for row in rows)<=(r-1)*__import__('math').comb(B,s)
        if e>2*s*A:assert (e-2*s*A)**s<=2**s*(r-1)*B**s*A**(s-1)
print('1000 random grid packing and integer KST checks')
# A finite genuine shifted-prime rectangle/grid with d=1 and no canonical
# small marks (only check label arithmetic and affine pattern, not asymptotics).
from sympy import isprime
P=10**6
qs=[q for q in range(90001,100000,2) if isprime(q) and isprime(q+2)]
bs=[b for b in range(115001,125000,2) if isprime(b) and isprime(b+6) and (isprime(b+2) or isprime(b+4))]
found=None
for q in qs[:20]:
    aa=(q,q+2)
    for b in bs[:30]:
        bb=(b,b+2 if isprime(b+2) else b+4,b+6)
        low=aa[-1]*bb[-1]+3
        high=aa[0]*bb[0]+P
        if high<low:continue
        for N in range((low+29)//30*30,high+1,30):
            lbl=[[N-a*b for b in bb] for a in aa]
            if all(isprime(x) for row in lbl for x in row):
                found=(N,aa,bb,lbl);break
        if found:break
    if found:break
assert found
N,aa,bb,lbl=found
assert 5/3<=__import__('math').log(N,P)<1.67  # may require choose q,b matching range
assert len(set(x for row in lbl for x in row))==6
for i,j in combinations(range(3),2):
    assert lbl[0][i]+lbl[1][j]-lbl[0][j]-lbl[1][i]==-(aa[1]-aa[0])*(bb[j]-bb[i])
print('finite genuine 2x3 prime grid',found)
