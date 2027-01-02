#!/usr/bin/env python3
"""Rational check for poly-m23.md. Python stdlib only. Run without -O."""
from fractions import Fraction as F
from math import comb
from random import Random

def log_bounds(r):
    v=(r-1)/(r+1)
    assert 0<=v<1
    l=2*sum(v**(2*i+1)/(2*i+1) for i in range(20))
    return l,l+2*v**41/(41*(1-v*v))

def prim(l,h,a,c,A,B):
    assert l<=h and 0<a*B<A
    return c*(a/A*log_bounds(h/l)[1] - (F(1,B)-a/A)*log_bounds((A-B*l)/(A-B*h))[0])

def cap(a):
    b=min(a,F('.6666'))
    v=prim(F('.5'),b,a,8,6,7)+prim(b,a,a,2,1,1)
    return F(-(-v*10**14//1),10**14)

def f(x):
    return x*(x-1)

def check(band,a,k,mu,T,X,B,goal,n=200):
    band,a,k,mu,T,X,B,goal=map(F,(band,a,k,mu,T,X,B,goal))
    C=cap(a)
    best=F(-1)
    for j in range(n):
        l=F(5,3)+(band-F(5,3))*j/n
        h=l+(band-F(5,3))/n
        p=h-F('.5')+k
        assert 1<p<2*a and h<3*a and band<2
        be=f(p)/(2*a-p)
        s=F(0)
        if not mu:
            be=max(be,f(h)/(3*a-h))
            assert F(5,3)+F('.5')+be>=5
        else:
            def env(x):
                return max(F(0),f(h-x)-mu,f(h-x)-be*(3*a-h+x))
            r=F('.072')
            assert not env(r)
            for jj in range(32):
                x=r*jj/32
                y=x+r/32
                s+=(y-x)*(env(x)+env(y))/(F('.5')-y)
        val=(be*C+s-f(l-F('.5')))/2
        best=max(best,val)
    assert best<T
    assert F('.5')<B<1 and F('1.0005')*X<F(1,16)-(1-B)**2/4
    gain=(2*(X-T)-(2*band-1)*F('.0001'))/(mu or f(band))
    assert gain>goal
    print('Kmax',float(band),'kappa',float(k),'switch',bool(mu),
          'max-T-bound',format(float(best),'.12f'),'certified H>',float(goal),
          'exponents',float(2*B-1),float(F(3,5)*(2*B-1)))
    return n

data=[
# top     a        k       mu       T          X         B         H
('1.67','.635','.045','0',    '.04753','.04825','.762','.001'),
('1.67','.662','.070','0',    '.06082','.0616','.942','.001'),
('1.68','.659','.060','0',    '.06111','.0619','.953','.001'),
('1.67','.656','.050','.994', '.03498','.0357','.673','.001'),
('1.67','.668','.060','1.003','.04182','.0425','.718','.001'),
('1.67','.680','.070','1.015','.04967','.0504','.781','.001'),
('1.67','.692','.080','1.031','.05865','.0600','.901','.0023'),
('1.67','.698','.083','1.035','.06175','.0621','.962','.0004'),
('1.68','.676','.060','1.033','.04704','.0480','.760','.0016'),
('1.68','.694','.075','1.055','.06037','.0611','.927','.001')]
def test_rows():
    rng=Random(2027010108)
    for n in range(4000):
        band,a,k,mu,*_=map(F,data[n%len(data)])
        K=F(5,3)+(band-F(5,3))*rng.randrange(1001)/1000
        j=n%4
        w=K-sum([F(1,2)]*j)
        hi=[]
        for _ in range(j):
            dx=min(F(1,2),w)*rng.randrange(1,1001)/1000
            hi.append(F(1,2)+dx)
            w-=dx
        s=sum(hi,F(0))
        assert int(j>=2)==comb(j,2)-2*comb(j,3)
        assert int(j==2)==comb(j,2)-3*comb(j,3)
        p=K-F('.5')+k
        H=int(j==2 and s>p)
        assert H==sum(x+y>p for i,x in enumerate(hi) for y in hi[i+1:])
        be=f(p)/(2*a-p)
        if mu:
            extra=max(F(0),f(K-w)-mu,f(K-w)-be*(3*a-K+w)) if j>=2 else F(0)
        else:
            be=max(be,f(K)/(3*a-K))
            mu=f(K)
            extra=-5*w*int(j==3)
        assert f(s)<=be*sum(max(0,a-t) for t in hi)+mu*H+extra
    print('4000 exact synthetic rows passed')

if __name__=='__main__':
    print('height cells passed',sum(check(*row) for row in data))
    test_rows()
