from fractions import Fraction as Q
from bisect import bisect_left
from math import isqrt

D=200
cells={(i,j) for i in range(100,200) for j in range(i+1,200)
       if Q(i+j,D)>=Q(61,40)
       and Q(i+j+2,D)<=Q(333,200)
       and Q(j+1,D)<=Q(199,200)}
assert len(cells)==1060
geom=sum((Q(1,(i+1)*(j+1)) for i,j in cells),Q(0))
z=Q(8,25)
log_lower=2*sum((z**(2*k+1)/Q(2*k+1) for k in range(3)),Q(0))
assert log_lower>Q(66,100)
assert geom*Q(66,100)>Q(281,10000)
assert (Q(281,10000)-Q(4,1000))/(1-Q(4,1000))>Q(24,1000)
assert Q(5,3)-Q(333,200)==Q(1,600)
assert Q(5,3)-Q(61,40)==Q(17,120)<Q(29,200)
print("cells",len(cells),"mass lower",float(geom),"marked lower",float(geom*Q(66,100)))

def sieve(n):
    a=bytearray(b'\1')*(n+1)
    a[0:2]=b'\0\0'
    for p in range(2,isqrt(n)+1):
        if a[p]:a[p*p:n+1:p]=b'\0'*((n-p*p)//p+1)
    return [p for p in range(2,n+1) if a[p]]

def ceil_cube_root(n):
    lo,hi=0,n
    while lo+1<hi:
        mid=(lo+hi)//2
        if mid**3>=n:hi=mid
        else:lo=mid
    return hi

def finite(P):
    X=ceil_cube_root(P**5)
    ps=sieve(P)
    powers=[P**i for i in range(D+1)]
    bins={}
    for p in ps:
        i=bisect_left(powers,p**D)-1
        bins.setdefault(i,[]).append(p)
    # v can be small at test P; explicitly impose the sqrt(v) and original
    # cofactor cuts in addition to the counting construction.
    Vmax=isqrt(P)+1
    lowprimes=sieve(Vmax)
    largest=[1]*(Vmax+1)
    for p in lowprimes:
        for v in range(p,Vmax+1,p):largest[v]=p
    ns={}
    ns_all={}
    for i,j in cells:
        for q in bins.get(i,[]):
            for r in bins.get(j,[]):
                k=q*r
                for v in range((X+k-1)//k,(2*X-P-1)//k+1):
                    if v%2==0 or v>Vmax or v**200>P**29 or v**2500<P:continue
                    p=largest[v]
                    if p*p<=v:continue
                    n=k*v
                    assert X<=n<2*X-P
                    assert n%2==1 and q*q>P and r*r>P and q<r
                    assert n not in ns_all
                    ns_all[n]=q,r,v,p
                    # p > (P^(5/3)/(qr))^.51, p <= V^.99
                    # cube both sides before comparing all rational powers.
                    if p**300*k**153<=P**255:continue
                    if p**300*k**297>P**495:continue
                    n=k*v
                    assert X<=n<2*X-P
                    assert n%2==1 and q*q>P and r*r>P and q<r
                    assert n not in ns
                    ns[n]=q,r,v,p
    lo=X+(X%2); hi=2*X
    counts=[0]*((hi-lo)//2+1)
    labels=ps[1:]
    for n in ns_all:
        for ell in labels:
            N=n+ell
            assert lo<=N<=hi and N%2==0
            counts[(N-lo)//2]+=1
    assert sum(counts)==len(ns_all)*len(labels)
    i=max(range(len(counts)),key=counts.__getitem__)
    print(P,"strict subfield",len(ns),"full square-root-marked grid",len(ns_all),"mean grid fraction",float(Q(len(ns_all),len(counts))),
          "max selected fraction",float(Q(counts[i],len(labels))),"N",lo+2*i)
for P in (503,1009,2003,3001):finite(P)
