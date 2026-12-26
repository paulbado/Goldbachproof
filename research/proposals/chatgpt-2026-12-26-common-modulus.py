"""Rational budgets, complete phase tests, and adversarial near-product checks."""
from fractions import Fraction as R
from math import gcd, log
from random import Random
from collections import Counter
from cmath import exp, pi
assert __debug__
scale=10**22
def exp_low(x):
    assert x>0
    y=R(1)
    for i in range(70,0,-1):y=1+x*y/i
    return y
methods=Counter()
def cell(b,j):
    # Integer units of 1e-6 for all exponents, rounding candidate down.
    u=1000*j
    t=10**6-u
    F=b*10000-10**6+10
    opts=[(min(t//8,(3*t-F-u)//13),2),(min(t//16,(4*t-F-u)//29),3)]
    opts += [(min(t-u,k*t-F-u)//(2*k*(k-1)+1),k) for k in range(4,16)]
    r,k=max(opts)
    r=r*4998//5000
    z=u+r
    methods[k]+=1
    assert 3000<r<=125000 and z*4<t and 2*r*4<t
    if k==2: assert 13*r<3*t-F-u
    elif k==3: assert 16*r<t and 29*r<4*t-F-u
    else:
        assert 2*r*k*(k-1)<min(t-z,k*t-F-z)
        assert 16*r<t
    return z
def strip(a,b,n,m):
    assert 2*(1000-n)*10<10000+m
    p=scale
    for j in range(1,n+1):
        z=cell(b,j)
        p=(p*z+z-1001)//(z-1000)
    cap=R(a,100)-R(b,50000)-R(1000-n,1000)-R(2,10000)
    slack=float(cap)-2*log(p/scale)
    assert R(p,scale)**2 < exp_low(cap-R(1,100)),(a,b,slack)
    return slack,a,b
def finite():
    gen=Random(26813)
    def e(a,m):return exp(2j*pi*(a%m)/m)
    for _ in range(3000):
        b=gen.randrange(2,120)
        q=gen.randrange(2,500)
        while gcd(q,b)>1:q+=1
        D=gen.randrange(-10**16,10**16)
        assert (D*(b*pow(b,-1,q)+q*pow(q,-1,b)-1))%(b*q)==0
        S=sum(e(-D*pow(x,-1,b),b) for x in range(1,b) if gcd(x,b)==1)
        assert abs(S)<=gcd(D,b)+1e-8
    # Enumerate concentrated heights, exact ratios and a mixed family.
    for Q in (3,8,15,29):
        for U in (1,3,6):
            C=U*Q
            A=3*C+1
            for ns in (range(A,A+10),range(A,11*A,A),[A,2*A,2*A+1,3*A-1]):
                H=7
                terms=[h*n for n in ns for h in range(-H,H+1) if h]
                near=sum(0<abs(x-y)<=C for x in terms for y in terms)
                assert near<=2*H*len(ns)**2
                for D in range(1,C+1):
                    assert sum(gcd(D,b) for b in range(U,2*U))<=2*U*sum(D%d==0 for d in range(1,D+1))
    # Exact counts of V_P. These checks have no asymptotic force.
    from math import isqrt
    primes=[p for p in range(2,202) if all(p%d for d in range(2,isqrt(p)+1))]
    for P in (11,31,61,101,199):
        labels=[p for p in primes if 2<p<=P]
        def witness(x):
            for p in labels:
                while x%p==0:x//=p
            return int(x>1)
        def count(N):return sum(witness(N-p) for p in labels)
        lo=2*((P**3+1)//2)
        print('P, min (V,N) over 500 even heights from cube',P,min((count(N),N) for N in range(lo,lo+1000,2)))
if __name__=='__main__':
    finite()
    for x,y,n,m in [(232,395,115,7701),(395,970,105,7901)]:
        rows=[strip(i,min(i+2,y),n,m) for i in range(x,y,2)]
        print(len(rows),'bands, cells',len(rows)*n,'minimum slack, endpoints in hundredths',min(rows))
    print(methods)
    assert  R(7701,30000)==R(2567,10000)
    assert R(7901,10000)/R(395,100)<R(2567,10000)
    assert R(34,100)*R(232,100)-R(2,100)<R(7701,10000)
