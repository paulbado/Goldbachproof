"""Rational verifier; cited analytic distribution results are external assumptions."""
from fractions import Fraction as F

def log_bounds(r,n=24):
    assert r>=1
    z=(r-1)/(r+1)
    lo=2*sum((z**(2*j+1)/F(2*j+1) for j in range(n)),F(0))
    return lo,lo+2*z**(2*n+1)/((2*n+1)*(1-z*z))

Q=10**14
def down(x): return F(x.numerator*Q//x.denominator,Q)
def up(x): return F(-((-x.numerator*Q)//x.denominator),Q)
def rounded_logs(r):
    lo,hi=log_bounds(r)
    return down(lo),up(hi)
def cells_for(eta,w):
    pad=F(1,5000); step=F(1,4000)
    a=((40*eta+pad)//step+1)*step
    upper=F(1,20)-7*eta-pad
    cells=[]
    while a+step<=upper:
        A=a+step;b=F(1,10)+12*eta-a+pad
        B=min(F(1,10)-4*eta-F(3,5)*A-pad,w-A-pad)
        if B>b and b>upper:
            cells.append((a,A,b,B))
        a=A
    assert cells
    for a,A,b,B in cells:
        e=pad/4
        assert a>40*eta and A+e<F(1,20)-7*eta
        assert b>F(1,10)+12*eta-(a-e)
        assert B+e<F(1,10)-4*eta-F(3,5)*(A+e)
        assert A+B<w and b>upper
    return cells
# w thresholds, eta in units 1e-5, beta in units 1e-4
raw=[(102,5,197),(104,15,292),(106,20,430),(108,25,503),
     (110,30,527),(112,35,521),(114,35,556),(116,40,494),
     (118,40,488)]
table=[]
for wi,ei,bi in raw:
    w,eta,beta=F(wi,1000),F(ei,100000),F(bi,10000)
    cells=cells_for(eta,w)
    A=[rounded_logs(a1/a0) for a0,a1,b0,b1 in cells]
    B=[rounded_logs(b1/b0) for a0,a1,b0,b1 in cells]
    E0=sum(a[0]*b[0] for a,b in zip(A,B))
    E1=sum(a[1]*b[1] for a,b in zip(A,B))
    D1=max(b[1] for b in B)
    endpoints={v for a0,a1,b0,b1 in cells for v in (b0,b1)}
    D2=max(sum(a[1] for a,(_,_,b0,b1) in zip(A,cells) if b0<=y<=b1) for y in endpoints)
    lower=E0-(E1*(D1+D2)+E1**2)/2
    assert lower>beta
    assert beta*2*eta/((F(1,2)-w)*(F(1,2)+eta-w))>F(12,10**6)
    table.append((w,eta,beta))
    print('w, eta, beta, rectangles, certified beta lower',float(w),float(eta),float(beta),len(cells),float(lower))

L,H=log_bounds(F(5,3))
# Exact maximum ratio of PD(A) aggregate density to full EH envelope
assert F(6385,10000)<F(5,4)*L and F(5,4)*H<F(6386,10000)
# Exact formal single-level rejection threshold (algebraic extrapolation only)
assert F(14717,10000)<F(1,6)+2/(3*H)
assert F(1,6)+2/(3*L)<F(14718,10000)
assert 3*H<F(1533,1000)
assert (3*H)**2<3
assert F(64,100)>F(5,4)*H
print('PD/EH exact ratio',float(F(5,4)*L),float(F(5,4)*H))
print('formal level threshold',float(F(1,6)+2/(3*H)),float(F(1,6)+2/(3*L)))

# Product slab covering groups 10--12, w from .102 through 5/3-1.4925.
# Integral of density saved beta*(2/(.5-w)-2/(.5+eta-w)).
end=F(5,3)-F(14925,10000)
gain0=gain1=F(0)
for i,(a,eta,beta) in enumerate(table):
    b=table[i+1][0] if i+1<len(table) else end
    r=(F(1,2)-a)/(F(1,2)-b)
    rr=(F(1,2)+eta-a)/(F(1,2)+eta-b)
    l0,l1=log_bounds(r);m0,m1=log_bounds(rr)
    gain0+=2*beta*(l0-m1)
    gain1+=2*beta*(l1-m0)
assert F(2,100000)<gain0<gain1<F(3,100000)
print('integrated saving on [0.102,5/3-1.4925]',float(gain0),float(gain1))
