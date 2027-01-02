"""Exact constants and finite diagnostics; not proof of GM asymptotics."""
from fractions import Fraction as F
from math import log, ceil
from bisect import bisect_right
from random import Random
from sympy import primerange, factorint

def ln_bounds(x, n=128):
    z=(x-1)/(x+1)
    if z < 0:
        l,u=ln_bounds(1/x,n);return -u,-l
    a=2*sum((z**(2*j+1)/F(2*j+1) for j in range(n)), F(0))
    tail=2*z**(2*n+1)/(F(2*n+1)*(1-z*z))
    return a,a+tail

k=F(5,3); t=F(96,100); z=F(92,100); delta=F(1333,1000000)
lower=F(12,1)/(6-k)*ln_bounds((6-k-3*t)/(t*(3-k)))[0]-delta/(t-z)
assert lower>F(3183,10000)
# f(t) increasing, since t/(k-t)>1>1-ln(2(k-t)).
steps=80; step=(1-t)/steps
upper=step*sum(((1-ln_bounds(2*(k-t-j*step))[0])/(t+j*step) for j in range(1,steps+1)),F(0))
assert upper<F(279,10000)
assert upper/F(3183,10000)<F(88,1000)
print('exact smooth lower, reference upper, saturation fraction upper:',float(lower),float(upper),float(upper/F(3183,10000)))
a=F(7607,20000); T=F(233,250)
marked_upper=ln_bounds(1/T)[1]*ln_bounds(F(1,2)/a)[1]
assert marked_upper/F(616,10000)<F(313,1000)
print('marked reference, saturation fraction upper:',float(marked_upper),float(marked_upper/F(616,10000)))

def exponent_floor(P,a,b):
    x=int(P**(a/b))
    while (x+1)**b <= P**a:x+=1
    while x**b > P**a:x-=1
    return x

# compare denominator compression to independent actual factorization,
# and check exact reversal on windows H~P^.2.
rng=Random(19)
for P in [503,1009,2003,10007,50021]:
    N=2*ceil(P**(5/3)/2)+2*rng.randrange(5,P)
    H=ceil(P**.2)
    labels=list(primerange(3,P+1)); heights=list(range(N,N+H,2))
    rt=exponent_floor(P,7607,20000); half=exponent_floor(P,1,2)
    Tm=exponent_floor(P,233,250); Ts=exponent_floor(P,24,25)
    marked=set(); smooth=set()
    for q in primerange(Tm+1,P+1):
        for M in range((N-P+q-1)//q,(N+H-1)//q+1):
            if M%2==0: continue
            fac=factorint(M)
            if any(rt<r<=half for r in fac):
                assert M*q not in marked
                marked.add(M*q)
            if q>Ts and all(r<=half for r in fac):
                assert M*q not in smooth
                smooth.add(M*q)
    for A,mode in [(marked,'marked'),(smooth,'smooth')]:
        brute=set()
        for n in range((N-P)|1,N+H,2):
            fac=factorint(n)
            hi=[p for p in fac if half<p<=P]
            if mode=='marked':
                pred=any(q>Tm for q in hi) and any(rt<r<=half for r in fac)
            else:
                pred=len(hi)==1 and hi[0]>Ts and n//hi[0]==int(n//hi[0]) and fac[hi[0]]==1 and all(p<=half or p==hi[0] for p in fac)
            if pred:brute.add(n)
        assert A==brute,(P,mode,len(A),len(brute),A^brute)
        direct=sum(N0-ell in A for N0 in heights for ell in labels)
        reverse=sum(bisect_right(labels,heights[-1]-n)-bisect_right(labels,heights[0]-n-1) for n in A)
        assert direct==reverse
        print(P,H,mode,'field',2*len([n for n in A if n<N])/P,'row mean',direct/(len(heights)*len(labels)))
