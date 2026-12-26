"""Rational lower rectangles for the residual saving and integer tests."""
from fractions import Fraction as F
from math import isqrt
assert __debug__
def logup(x):
    assert 1<=x<=3
    t=(x-1)/(x+1)
    return 2*sum(t**i/i for i in range(1,26,2))+2*t**27/(27*(1-t*t))
def gain(x,r):
    d=F(1,2)-r
    dx=min(x-r,F('.28')*d)/400
    total=0
    for j in range(1,401):
        y=j*dx
        L=logup((d-y)/(d-2*y))
        total+=max(0,dx*(1-2*L)/(r+y)*10**12//1)
    return F(total,10**12)
def cert(B,lo,old,ext):
    h=F('.999999')
    r=2*h-B; v=B-h; a=B-F(4,3)+F('.00001')
    assert 7*r>B and r>F(1,4)
    A=1-F('.005541')-8/h*(1/(1+h-B)-1/(2-B))
    low=logup(1/(2*r))-gain(F(1,2),r)
    direct=A-(low+2*logup(v/(1-v)))/3
    s=B-F(3,2)
    triple=(logup(1+2*s)-2*s+2*s*s)/(3*(2-B))
    second=A-low-triple
    cap=(B-3*h/2)**3/9/(2-B)*(8/h**3+27/B**3+4/(h*h*v)+1/(r*v*v))
    third=A-cap-logup(a/r)+gain(a,r)
    print(B,*(round(float(x),7) for x in (direct,second,third)))
    assert direct>F(lo) and second>F(old) and third>F(ext)
for b,x,y,z in [('1.667','.422','.657','.953'),('1.67','.411','.650','.949'),
                ('1.69','.333','.597','.884'),('1.71','.253','.541','.754'),
                ('12/7','.235','.528','.724'),('1.73','.169','.479','.612')]:
    cert(F(b),x,y,z)
# Exact finite diagnostic. If H is the integer capacity, K0 is an upper
# bound for every row, R=H²/K0. Failure forces smallpart*R<min(big).
def check(P):
    H=P-1
    left,right=P,P*P
    while left+1<right:
        mid=(left+right)//2
        if mid**100<=P**173:left=mid
        else:right=mid
    K0=left
    assert H**14>K0**8
    sp=list(range(K0+1))
    for u in range(2,isqrt(K0)+1):
        if sp[u]==u:
            for n in range(u*u,K0+1,u):
                if sp[n]==n:sp[n]=u
    assert sp[P]==P
    labels=[l for l in range(3,P+1,2) if sp[l]==l]
    low=next(m for m in range(P,K0+1) if m**3>=P**5)
    total=0
    for n in range((low-P)|1,K0-2,2):
        y=n; fs=[]; ds=[1]
        while y>1:
            q=sp[y];y//=q;fs.append(q)
            ds += [q*d for d in ds if q*d<=H]
        if fs[-1]>H or any(n//d<=H for d in ds):continue
        big=[q for q in fs if q*K0>H*H]
        assert len(big)>=3 and max(big)*H<K0
        small=n
        for q in big:small//=q
        assert small*H*H<big[0]*K0
        total+=sum(low<=n+l<=K0 for l in labels)
    print(P,'failed row occurrences',total)
for P in (101,251,1009,2003):check(P)
assert 9990-101==11*29*31 and 11*29>251 and 11**2<251
assert 9990**3>=251**5 and 9990**1000<=251**1667
assert F('.0000009')<F('.000001') and 2*F('.020')<F('.041')
assert F('.041')+F('.0550009')<F('.099')<F('.135')
assert 18*F('.099')>F('1.73')
# Check the weighted first-neighbor identity and common-neighborhood counts
# directly in small graphs, admitting conflicts within each role.
from itertools import product
from random import Random
rng=Random(106)
for _ in range(500):
    n=rng.randrange(3,8);m=rng.randrange(n,n+5)
    links=[{x for x in range(n) if rng.randrange(4)} for _ in range(m)]
    col=[rng.randrange(4) for _ in range(n)]
    k=3
    total=good=0
    for y,A in enumerate(links):
        for x in A:
            total+=len(A)**(k-1)
            for z,t in product(A,repeat=2):
                nbr=sum({x,z,t}<=B for B in links)
                good+=int(len({col[x],col[z],col[t]})==3 and nbr>=2)
    counts=[(len({col[x] for x in tup})==3,sum(set(tup)<=B for B in links))
            for tup in product(range(n),repeat=k)]
    assert sum(j for ok,j in counts)==total
    assert sum(j for ok,j in counts if ok and j>=2)==good
print('500 star decompositions verified')
