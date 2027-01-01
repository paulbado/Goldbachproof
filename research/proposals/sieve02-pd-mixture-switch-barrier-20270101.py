"""Exact rational certificates for the PD-mixture/switching note; simulations diagnostic only."""
from fractions import Fraction as F
from random import Random
from math import log

# atanh series, positive z>=1, omitted tail bounded geometrically.
def log_bounds(z, n=20):
    assert z>=1
    y=(z-1)/(z+1); y2=y*y
    lower=sum((2*y**(2*k+1)/F(2*k+1) for k in range(n)), F(0))
    return lower,lower+2*y**(2*n+1)/F(2*n+1)/(1-y2)
def ceil(x): return -((-x.numerator)//x.denominator)
def S_bounds(c):
    a,b=log_bounds(2*c);return 1-b,1-a
h=F(1,2);K0=F(5,3);K1=F(16687,10000);a0=K0-1
A=12/(3-K1);lam=F(61,100);Ccap=F(739,1000)
assert S_bounds(Ccap)[1]<lam
assert Ccap<K0-F(92,100)
assert S_bounds(F(1))[1]<lam
Gupper=max(F(0),1-lam/S_bounds(a0)[1]);assert Gupper<F(144,1000)
# Left Riemann upper sum; round each g-value UP on rational lattice.
n=1500;Q=10**12;width=(Ccap-a0)/n
R=sum(ceil(Q*max(F(0),1-lam/S_bounds(a0+i*width)[1])) for i in range(n))
I=A*width*F(R,Q)
assert I<F(482,10000)
ks=(1-lam-F(482,10000)-F(31,100))/(1+2*F(144,1000))
assert ks>F(246,10000)
print('dual integral exact upper',float(I),'gmax upper',float(Gupper),'KS lower',float(ks))

# Explicit anchor countermodels with C uniform on [a,b].
def X_mean(a,b):
    l=1-b;r=1-a
    return F(1,16)-(l*l+l*r+r*r)/12
def b_mean_bounds(a,b):
    alo,ahi=log_bounds(2*a);blo,bhi=log_bounds(2*b)
    return ((b*blo-a*ahi)/(b-a)-1,(b*bhi-a*alo)/(b-a)-1)
a=F(2,3);b=F(19,24)
assert X_mean(a,b)==F(101,2304)<F(4911,100000)
assert b_mean_bounds(a,b)[0]>F(376,1000)
# Gamma increasing t over [.92,1]. At .92 its denominator <=? direct check.
z=F(92,100)
assert F(8)<=12/(z*(6-K0-3*z))
# Crude upper bound on staircase using psi decreasing and worst C.
W=F(749,1000);a_h=F(56,75)
psi_upper=log_bounds(F(1,2)/(W-F(1,2)))[1]/W
Zupper=psi_upper*((b-a_h)**2-(W-a_h)**2)/2
assert Zupper<F(133214,10**8)
print('countermodel A',float(X_mean(a,b)),tuple(map(float,b_mean_bounds(a,b))),'Z upper',float(Zupper))
b=F(203,300)
assert X_mean(a,b)<F(4911,100000)
assert b_mean_bounds(a,b)[1]<F(31,100)
assert b<W
print('countermodel B',float(X_mean(a,b)),tuple(map(float,b_mean_bounds(a,b))))

# Optimistic direct or complete-switch coverage below K/2.
def cover(theta,K):
    assert F(1,2)<=theta<=K/2
    return F(1,16)-(1-theta)**2/F(4)+max(F(0),1-K+theta)**2/F(4)
theta=F(3,4);assert cover(theta,K0)==F(7,144)<F(4911,100000)
threshold=(K0-4*(F(1,16)-F(4911,100000))/(2-K0))/2
assert cover(threshold,K0)==F(4911,100000)
print('optimistic coverage at 3/4',float(cover(theta,K0)),'threshold',threshold,float(threshold))
assert K0-F(809,1000)>F(85,100)

# Finite-stick diagnostics for row identities. The residual is retained as last part,
# so sum is exactly C in real arithmetic. Does not prove PD or arithmetic law.
rng=Random(20270101)
for t_lo in (7/8,.99):
    M=20000;sx=sb=0.
    for j in range(M):
        t=rng.uniform(t_lo,1);C=5/3-t;remain=C;parts=[]
        for k in range(70):
            z=remain*rng.random();parts.append(z);remain-=z
        parts.append(remain)
        lows=[x for x in parts if x<=.5]
        L=sum(lows);btest=any(x>.5 for x in parts)
        assert abs(sum(parts)+t-5/3)<1e-12
        assert (L<2/3)==btest
        sx+=sum(x*y for i,x in enumerate(lows) for y in lows[i+1:] if x+y>.5)
        sb+=btest
    print('simulation diagnostic',t_lo,'X',sx/M,'b',sb/M)
