"""Exact dyadic budget certificate. Python >=3.9, assertions enabled."""
from fractions import Fraction as F
from math import log
assert __debug__
scale=10**24
def exp_lower(x):
    assert x>0
    y=F(1)
    for i in range(80,0,-1):y=1+y*x/i
    return y
def cell(a,b,j):
    u=F(j,4000)
    t=1-u
    tiny=F(1,10**6)
    fmax=b-1+tiny
    fbase=a-1-2*u-tiny
    T,U,H,L=map(float,(t,u,fmax,fbase))
    def score(k):
        w=k*(k-1)+2
        return min((T-2*U)/w,(k*T-H-2*U)/w,(2*L/k-2*U)/(w+4/k))
    k=max(range(3,20),key=score)
    w=k*(k-1)+2
    r=F(4999,10000)*min((t-2*u-tiny)/w,(k*t-fmax-2*u-tiny)/w,
                     (2*fbase/k-2*u-tiny)/(w+F(4,k)))
    fmin=fbase-2*r
    gain=(min(t,k*t-fmax,2*fmin/k)-2*(u+r))/(k*(k-1))
    assert 0<r<F('.07') and u+r<t
    assert gain-2*r>F(1,10**9) and fmin/k>2*r+F('.001')
    return (u+r)/(u+r-F(1,4000))
def check(a,b):
    n=292 if a<F('2.70') else 300
    m=F('.8541') if n==292 else F('.8501')
    t=1-F(n,4000)
    assert 2*t<1+m
    prod=scale
    for j in range(1,n+1):
        x=cell(a,b,j)
        prod=(prod*x.numerator+x.denominator-1)//x.denominator
    budget=a-t-F('.0002')-F('.002')*b
    margin=float(budget)-2*log(prod/scale)
    assert exp_lower(budget-F('.005'))>F(prod,scale)**2,(a,b,margin)
    return margin,a,b,n
cuts=list(range(265,971,5))
res=[check(F(i,100),F(j,100)) for i,j in zip(cuts,cuts[1:])]
print("strips",len(res),"cells",sum(x[-1] for x in res),"minimum slack",min(res))
assert F('.8501')/3<F('.2834')
assert F('.8541')/F('2.7')<F('.317')
