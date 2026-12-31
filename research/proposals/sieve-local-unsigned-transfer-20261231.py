#!/usr/bin/env python3
"""Exact arithmetic checks for the local short-interval transfer (not a PNT test)."""
from fractions import Fraction as F
from math import isqrt
K=F(42,25); s=F(597,400); delta=F(1,3000)
rho0=K-F(13,15)*s/2
assert rho0==F(4133,4000)
rho=F(26,25); eps=F(1,200); D=24000
margin=rho-K+(F(13,15)-eps)*(s/2-F(1,D))
assert margin>F(29,10000)
assert F(2,D)<delta/2
assert K-(s/2-F(1,D))<2*(F(9,16)-F(1,D))

def area(D=9600,scale=10**15):
    total=cells=0
    for i in range((9*D)//16,D):
        for j in range(i,D):
            if 16*(i+1)<=9*D or 400*(i+j+2)<=597*D or 3000*(i+j)>5039*D:
                continue
            total+=(scale+i*j-1)//(i*j)
            cells+=1
    cap=F(total,scale)
    assert cap==F(59395527740771,10**15)
    assert cap<F(594,10000)
    assert 1-cap/F(149,1000)>F(601,1000)
    return cells,cap

def floor(a):return a.numerator//a.denominator
def ceil(a):return -floor(-a)

def thickening_tests():
    eta=F(1,16); rows=0
    for R in (67000,137000,223000):
      for M in (79000,157000,211000):
        X=R*M; Y=100*M; h0=F(Y*R,X)
        assert F(Y,X)<eta
        Rp=R*(1+eta)
        yup=ceil((1+3*eta)*h0); ylo=floor((1-3*eta)*h0)
        ma=ceil(F(X,Rp)); mb=floor(F(X+Y,R))
        mset=set(range(ma,mb+1,max(1,(mb-ma)//41)))
        mset|={ceil(F(X+Y,Rp)),floor(F(X,R))}
        def count(a,b,lc=False,rc=False):
            # artificial marks congruent to 0 or 1 modulo 13, no primality assumed
            lo=ceil(a) if lc else floor(a)+1
            hi=floor(b) if rc else ceil(b)-1
            if hi<lo:return 0
            return sum((hi-t)//13-(lo-1-t)//13 for t in (0,1))
        for m in sorted(mset):
            if not ma<=m<=mb:continue
            xm=F(X,m); hm=F(Y,m)
            top=count(xm,xm+hm,True,False)
            starts=range(ceil(xm-eta*h0),floor(xm-1)+1)
            assert len(starts)>=eta*h0/2
            for x in starts:
                assert x<xm and x+yup>=xm+hm
                assert count(F(x),F(x+yup),False,True)>=top
                rows+=1
            if F(X+Y,Rp)<=m<=F(X,R):
                assert xm>=R and xm+hm<=Rp
                for x in range(ceil(xm+1),floor(xm+eta*h0)+1):
                    assert x>xm and x+ylo<xm+hm
                    assert count(F(x),F(x+ylo),False,True)<=top
                    rows+=1
    return rows

if __name__=='__main__':
    print("rho0",rho0,"concrete margin",margin)
    print("grid",area())
    print("synthetic integer start containments",thickening_tests())
