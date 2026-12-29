"""Exact rational certificate, plus finite checks of gcd summation and ratio spacing.
No paid API; no finite check substitutes for the proof."""
from fractions import Fraction as F
from math import ceil, gcd, isqrt, sqrt
from random import Random

K0, K1 = F(5,3), F(42,25)
D0 = [F(12078,100000),F(11428,100000),F(11759,100000)]
I2 = [F(4742,100000),F(5364,100000),F(5042,100000)]
groups=(0,16,32)
targets = {
    105: (54,42,48), 110: (39,28,33), 112: (31,22,26),
    114: (23,14,18), 116: (13,6,9)
}

def roundw(x,B): return F(ceil(B*x),B) if B else x

def check():
    cells=0
    for S,cs in targets.items():
        C=[F(0)]*3; low=[F(0)]*3
        for k in range((S-100)*10):
            a=1+F(k,1000); b=a+F(1,1000); x=a-1;y=b-1
            lam=F(999,1000)-max(K1/2,3*b/4)
            assert 0<lam<F(1,6)
            assert K0-b-lam>F(1,100)
            assert 1-max(b-F(1,2),2*b-K0)-lam>F(1,100)
            assert 1-max(K1/2,3*b/4)-lam==F(1,1000)
            assert b<K0-F(1,2)
            # Bounds for rho(s)=log(2s-1)/s on a cell, integrated against 2(s-1).
            mass=(y*y-x*x)*(1-x+F(4,3)*x*x)/a
            L=(y*y-x*x)/((2*b-1)*b)
            for i,B in enumerate(groups):
                lo=roundw(a/2-F(31,100),B); hi=roundw(b/2-F(31,100),B)
                C[i]+=(2/lam-1)*hi*mass
                low[i]+=lo**2*L
            cells+=1
        for i,c in enumerate(map(lambda x:F(x,100),cs)):
            g=D0[i]-C[i]-F(13,10000)
            J=I2[i]-low[i]
            assert J>0 and g>0 and g*g>c*J/2
            # Derivative of the lower gap >= .699 - c*.25/(4 sqrt(c J/2)).
            assert F(699,1000)**2*c*J/2>(c/16)**2
        print('S',S,'C upper',*[ceil(v*10**6)/10**6 for v in C],
              'I2 removal lower',*[int(v*10**6)/10**6 for v in low],
              'rest thresholds',cs)
    # Rational bounds for broad full strip, independent of rounding/budget.
    for S in (F(11,10),F(112,100),F(122,100),F(129,100),F(130,100),F(132,100)):
        lam=F(999,1000)-max(K1/2,3*S/4)
        assert 0<lam<min(K0-S,1-max(S-F(1,2),2*S-K0),F(1,6))
        print('uniform full-strip S',S,'level',lam,'cap',float(2/lam))
    print('exact cells',cells)

def divisor_checks():
    rng=Random(20261229)
    ntests=0
    for _ in range(500):
        N=rng.randrange(2,300000)*2; D=rng.randrange(1,1000)
        div=[h for h in range(1,isqrt(N)+1) if N%h==0]
        div=sorted(set(div+[N//h for h in div]))
        # Numerical checks only; proof uses sum_{d<=D,h|d} d^{-1/2} <=2sqrt(D)/h.
        a=sum(sqrt(gcd(N,d)) for d in range(1,D+1))
        b=sum(sqrt(gcd(N,d)/d) for d in range(1,D+1))
        C=sum(1/sqrt(h) for h in div)
        assert a<=D*C+1e-9 and b<=2*sqrt(D)*C+1e-9
        ntests+=1
    print('gcd divisor-weight checks:',ntests)

if __name__=='__main__':
    check();divisor_checks()
