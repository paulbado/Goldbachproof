from math import isqrt
from fractions import Fraction
def primes(n):
    a=bytearray(b'\1')*(n+1); a[:2]=b'\0\0'
    for i in range(2,isqrt(n)+1):
        if a[i]: a[i*i::i]=bytes((n-i*i)//i+1)
    return [i for i in range(2,n+1) if a[i]]
def ceiling_root(P,a,b):
    lo,up=0,P*P
    while up-lo>1:
        c=(lo+up)//2
        if c**b>=P**a: up=c
        else: lo=c
    return up
def test(P):
    pp=primes(P)
    labels=pp[1:]; hi=[q for q in pp if q*q>P]
    Y=ceiling_root(P,259,200)
    N=ceiling_root(P,5,3); N+=N%2
    heights=[N+2*i for i in range(15)]+[2*N,3*N]
    def field(H):
        a={}
        for ell in labels:
            n=H-ell
            f=[q for q in hi if n%q==0]
            for j,q in enumerate(f):
                for r in f[j+1:]:
                    if q*r>=Y:
                        assert q*r not in a
                        a[q*r]=ell
        return a
    fs=[field(H) for H in heights]
    count=maxshare=maxexceptions=0
    for i,H in enumerate(heights):
        for j in range(i+1,len(heights)):
            Hp=heights[j]; shared=set(fs[i])&set(fs[j]); count+=1
            maxshare=max(maxshare,len(shared))
            ratio={r:Fraction(Hp-fs[j][r],H-fs[i][r]) for r in shared}
            if not ratio:continue
            a=min(ratio.values(),key=lambda x:x.denominator)
            exceptions=sum(v!=a for v in ratio.values())
            maxexceptions=max(maxexceptions,exceptions)
            D=a.denominator*Hp-a.numerator*H
            for r,v in ratio.items():
                if v==a:
                    assert a.denominator*fs[j][r]==a.numerator*fs[i][r]+D
                    assert (H-fs[i][r])%(a.denominator*r)==0
                    assert (Hp-fs[j][r])%(a.numerator*r)==0
            if Hp-H<Y-P:assert all(v==1 for v in ratio.values())
    return P,Y,len(labels),count,maxshare,maxexceptions
for P in (509,1009,2003,5003): print(test(P))
