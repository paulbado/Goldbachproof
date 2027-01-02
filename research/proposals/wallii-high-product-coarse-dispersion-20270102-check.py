from math import isqrt,log
from fractions import Fraction as F
from itertools import combinations
from collections import Counter
from random import Random

def primes(P):
    ar=bytearray(b'\1')*(P+1); ar[:2]=b'\0\0'
    for p in range(2,isqrt(P)+1):
        if ar[p]:ar[p*p::p]=b'\0'*((P-p*p)//p+1)
    return [i for i in range(3,P+1,2) if ar[i]]

rng=Random(20270102); norms=crt_checks=height_checks=dual_checks=0
for P in (101,257,503,1009,2003,5003):
    I=primes(P); m=len(I); Iset=set(I)
    # band .55<log_P q<=.65, exact rational exponent test
    QS=[q for q in I if q**20>P**11 and q**20<=P**13]
    W={q:F(int(256*log(q)/log(P)),256) for q in QS}
    Cs={q:Counter(i%q for i in I) for q in QS}
    Es={q:sum(n*n for n in Cs[q].values()) for q in QS}
    DS=[(q,r,q*r,W[q]*W[r]) for q,r in combinations(QS,2)]
    if not DS:continue
    B2=sum((w*w/d for q,r,d,w in DS),F())
    H1=sum((W[q]/q for q in QS),F())
    Q=max(d for q,r,d,w in DS)
    J=min(5,len(DS))
    energies=[F() for _ in range(J)]
    # Full additive Plancherel exactly d/m; primitive Ramanujan sum
    for q,r,d,w in DS:
        assert d>P and len({i%d for i in I})==m
        primitive=F(d*m-q*Es[q]-r*Es[r]+m*m,m*m)
        assert 0<=primitive<=F(d,m)
        energies[(q+r)%J]+=w*w*primitive/(d*d)
        norms+=1
    assert sum(energies)<=B2/m
    for _ in range(3):
        H=min(P,40); M=2*rng.randrange(P,P*P//2)
        L2=[F() for _ in range(J)]; sumtv=F()
        for N in range(M+1,M+H+1):
            x=[F() for _ in range(J)]; z=[F() for _ in range(J)]; b=[F() for _ in range(J)]
            TS=sum((W[q]*abs(F(Cs[q][N%q],m)-F(1,q)) for q in QS),F())
            for q,r,d,w in DS:
                c=F(int(N%d in Iset),m)
                low_q=F(Cs[q][N%q],m); low_r=F(Cs[r][N%r],m)
                zd=F(d*int(N%d in Iset)-q*Cs[q][N%q]-r*Cs[r][N%r]+m,d*m)
                assert c-F(1,d)==zd+(low_q-F(1,q))/r+(low_r-F(1,r))/q
                j=(q+r)%J
                x[j]+=w*c; z[j]+=w*zd; b[j]+=w/d
                crt_checks+=1
            assert sum(abs(xj-bj-zj) for xj,bj,zj in zip(x,b,z))<=H1*TS
            assert sum(abs(zj) for zj in z)**2<=J*sum(zj*zj for zj in z)
            for j in range(J):L2[j]+=z[j]**2
            sumtv+=sum(abs(zj) for zj in z)**2
            height_checks+=1
        assert all(L2[j]<=(H+Q*Q)*energies[j] for j in range(J))
        assert sumtv<=J*(H+Q*Q)*B2/m
        dual_checks+=1
    print('P, high pair moduli, cells:',P,len(DS),J)
print('exact primitive norm checks, CRT, heights, dual intervals:',norms,crt_checks,height_checks,dual_checks)
