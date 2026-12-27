"""Exact rational certificate for the joint clipped-excess bounds.
No primality/distribution or analytic-input claims are verified by this script.
"""
from fractions import Fraction as Q
from math import ceil
from itertools import combinations_with_replacement

K0=Q(5,3); K1=Q(12,7)
NK=120; NS=160; NT=12; SCALE=10**12

def q(x): return Q(str(x))

def log_bounds(x):
    assert x>=1
    t=(x-1)/(x+1)
    assert t<1
    s=sum((2*t**(2*i+1)/(2*i+1) for i in range(12)),Q(0))
    return s,s+2*t**25/(25*(1-t*t))

def tail_upper(h,k,profile):
    if profile=='none': return Q(0)
    A,b=(5-k,2) if profile=='H++' else (6-k,3)
    l,_=log_bounds(1/h)
    _,u=log_bounds((A-b*h)/(A-b))
    return 12/A*(-h*l+(A/b-h)*u)

def pair_upper(h,v,K):
    """Strip rectangles in s, exact piecewise-linear integration in t.
    For s0<=s<=s1 use [max(s0-1,v),s1/2], d1=s1-h-v.
    Denominator t*(s0-t) is concave; endpoints suffice.
    """
    C=4/(2-K)
    ds=(K-h-v)/NS
    assert ds>0 and h+v>2*(K-1) and h+v>Q(3,2) and h>K/2
    total=0
    for i in range(NS):
        s0=h+v+i*ds
        s1=s0+ds
        a=max(s0-1,v,Q(1,2))
        b=s1/2
        if b<=a: continue
        d=s1-h-v
        step=(b-a)/NT
        for j in range(NT):
            x=a+j*step;y=x+step
            den=min(x*(s0-x),y*(s0-y))
            assert den>0
            w=x-v;z=y-v
            assert w>=0
            num=(z*z-w*w-max(z-d,0)**2+max(w-d,0)**2)/2
            assert num>=0
            total+=ceil(SCALE*C*ds*num/den)
    return Q(total,SCALE)

def triple_upper(h,v,K):
    C=4/(2-K)
    step=(K-Q(3,2))/NS
    assert K-1<h
    total=0
    for i in range(1,NS+1):
        x=i*step
        total+=ceil(SCALE*step*(2*C/3)*max(Q(3,2)+x-h-v,0)*x*x/(1+2*x))
    return Q(total,SCALE)

def test_pointwise():
    checks=0
    for K in range(36,41):
        for h in range(21,24):
            for v in range(13,18):
                # Exponent mesh 1/24; count with repeated components included.
                for n in range(4):
                    for ts in combinations_with_replacement(range(13,25),n):
                        if sum(ts)>K:continue
                        w=max(sum(min(t,h) for t in ts)-h,0)
                        lhs=sum(ts)
                        overshoot=sum(max(t-h,0) for t in ts)
                        rhs=h+overshoot+(v+max(w-v,0) if n>=2 else 0)
                        assert lhs<=rhs
                        if n==2:
                            s=sum(ts); t,u=ts
                            assert w==max(min(t,s-h),0)
                        checks+=1
    print("pointwise clipped-excess checks",checks)

def check():
    for profile in ('none','H++','F'):
        min_margin=Q(1)
        for j in range(NK):
            k=K0+(K1-K0)*j/NK
            K=K0+(K1-K0)*(j+1)/NK
            d=k-K0
            if profile=='none':
                h=Q(1);v=k-1-q(.075)-q(.3)*d
                target=q(.2645)+q(1.12)*(K-K0)
            elif profile=='H++':
                h=q(.911)+q(.112)*d
                v=q(.649)+q(.665)*d
                target=q(.3165)+q(.97)*(K-K0)
            else:
                h=q(.908)+q(.114)*d
                v=q(.651)+q(.666)*d
                target=q(.3176)+q(.97)*(K-K0)
            assert (K-h)/v<Q(59,50)
            a=tail_upper(h,K,profile)
            b=pair_upper(h,v,K)
            c=triple_upper(h,v,K)
            numerator=k-Q(1,2)-h-a-b-c
            margin=numerator/v-target
            assert margin>q(.0003),(profile,j,float(margin))
            min_margin=min(min_margin,margin)
            if j in (0,NK-1):
                print(profile,j,"costs",float(a),float(b),float(c),
                      "lower",float(numerator/v),"target",float(target),flush=True)
        print(profile,"min strict margin across",NK,"cells:",float(min_margin),flush=True)
    test_pointwise()

if __name__=='__main__':check()
