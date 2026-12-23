"""Enclose the costs of all exponent cells by rational arithmetic."""
from fractions import Fraction as F
from math import log, isqrt
assert __debug__
def upper(x):
    assert x>=1
    y=(x-1)/(x+1)
    return 2*sum(y**j/j for j in range(1,22,2))+2*y**23/(23*(1-y*y))
def t(n):return F(n,1000)
def cell(A,B,m,c0,d):
    k=A
    num=0
    low=F(1)
    minimum=1
    while k<B:
        K=min(B,k+t(1))
        a=(1+m)/2-F(1,10000)
        eps=F(1,5000)
        assert K<2*a and 2*a<1+m
        c=c0
        light=True
        while c>0:
            if light:
                h=c0
                z,v=F(1,2),a
            else:
                h=max(0,c-t(5))
                p=3 if d==2 and c<=t(220) else d
                f=m-c/(2*p)
                v=min(t(999),(5-K+6*f)/8-F(1,2000))
                z=1+(f-K)/2-F(1,2000)
                u=(5-K-2*v)/6-eps
                assert a<v<1 and 0<u<z<a and k>2*u+v and 6*u<5-K-2*v
                assert p*c<k-1 and c+z+v-k<c/(2*p)
                assert v+z<k and u+a>1
                assert v-u<f and K-1<f and v+z<1+f and K+2*z<2+f
                minimum=min(minimum,k-1-p*c,f+1-K,k-c+c/(2*p)-v-z)
            def lam(x):return 2+h-2*x-eps
            w=max(v,min(1,F(3,5)*(lam(0)-(5-K)/6)))
            for x in (v,w):
                assert 0<lam(x)<F(1,2)
                assert 2*x+2*lam(x)-m<2 and 2*x+lam(x)-h<2
            C=a+2*(v-a)/z+upper(lam(v)/lam(w))+6*upper(1+2*(1-w)/(3-K))
            assert C<k*(1-F(6,1000))
            low=min(low,1-C/k)
            num+=1
            if light:light=False
            else:c=h
        k=K
    print('through',B,'m',m,'cells',num,'mean lower',float(low),'least path slack',float(minimum))
    return num
rows=[(1672,730,t(229),2),(1690,730,F(2228,10000),3),(1714,750,t(209),3),
      (1744,770,t(178),4),(1775,790,t(147),5),(1789,800,t(128),6),(1800,805,t(87),9)]
A=F(5,3)
total=0
for b,m,c,d in rows:
    total+=cell(A,t(b),t(m),c,d)
    A=t(b)
print('verified cells',total)
# Finite scan, exact integer roots for all cutoffs.
def ceilpow(P,p):
    guess=round(P**float(p))
    target=P**p.numerator
    while guess**p.denominator<target:guess+=1
    while (guess-1)**p.denominator>=target:guess-=1
    return guess
scanned=checked=0
worst=(100,)
for P in [29,47,71,101,151,211,307,503,1009,2003]:
    low=ceilpow(P,F(5,3))
    top=ceilpow(P,F(9,5))-1
    ps=[q for q in range(2,P+1) if all(q%i for i in range(2,isqrt(q)+1))]
    smooth=bytearray(top+1)
    smooth[1]=1
    for q in ps:
        for i in range(q,top+1,q):smooth[i]|=smooth[i//q]
    V=[sum(1-smooth[N-l] for l in ps[1:]) for N in range(low+low%2,top+1,2)]
    scanned+=len(V)
    for b,m,c,d in rows:
        last=ceilpow(P,t(b))-1
        M=ceilpow(P,t(m))
        sub=sorted(V[:(last-low-low%2)//2+1])
        if len(sub)<M:continue
        value=sum(sub[:M])*log(P)/(P*M)
        assert value>.006
        worst=min(worst,(value,P,b,M))
        checked+=1
print('heights, prefix tests, minimum',scanned,checked,worst)
