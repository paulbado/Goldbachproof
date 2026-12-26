"""Exact scalar certificates and finite arithmetic control. Not analytic/Lean verification."""
from fractions import Fraction as F
from math import isqrt, prod, gcd

def log_bounds(x):
    assert x>=1
    t=(x-1)/(x+1)
    # Positive series with a geometric tail, rounded outward.
    s=2*sum(t**j/j for j in range(1,49,2))
    u=s+2*t**49/(49*(1-t*t))
    Q=10**12
    return F(s*Q//1,Q),F(-(-u*Q//1),Q)

rows=[
    (F("1.667"),".980",".025",".110",".0198",".0330",".0155"),
    (F("1.667"),".985",".030",".110",".0148",".0396",".0437"),
    (F("1.667"),".990",".040",".100",".0098",".0528",".0708"),
    (F("1.69"),".995",".040",".095",".0048",".0528",".0537"),
    (F(12,7),".999",".040",".085",".0008",".0528",".0152"),
]
def upper_cost(K,h):
    C=4/(2-K)
    v=K-1; s=3*v-2
    assert s>=0 and h>v
    b=K-h
    assert b>F(1,2) and b<h
    ll,lu=log_bounds(2*b)
    D=C*((b-F(1,2))*lu-ll**2/2)
    E=min(F(1,300), C*4*(2*v-1)*log_bounds((2*v-1)/(1-v))[1]*s**2/12)
    T=C*((K-F(1,2))*log_bounds(1/h)[1]-(1-h))
    U=C*(K-F(3,2))**3/9
    return D+E+T+U

for B,h0,alpha,beta,g,a,threshold in rows:
    h0,alpha,beta,g,a,threshold=map(F,(h0,alpha,beta,g,a,threshold))
    h=h0+F(".0001")
    assert F("1.315")*alpha<a and g<1-h and a+beta+g<(2-B)/2
    A=F(5,3); mn=F(2); cells=0
    while A<B:
        D0=min(B,A+F(1,50000))
        val=(A-F(3,2)-upper_cost(D0,h0))/(D0-1)
        assert val>threshold, (B,h0,A,float(val),float(threshold))
        mn=min(mn,val);cells+=1
        A=D0
    print("B,h0,cells,certified lower",str(B),str(h0),cells,float(mn),flush=True)

assert F(".999")*log_bounds(F(2))[0]>F(".69")
assert log_bounds(F(64,51))[0]*log_bounds(F(88,75))[0]>F(".03629")

def prime(n):
    if n<2:return False
    if n%2==0:return n==2
    if n%3==0:return n==3
    for v in range(5,isqrt(n)+1,6):
        if n%v==0 or n%(v+2)==0:return False
    return True

def factor(x):
    fs={};p=2
    while p*p<=x:
        if x%p==0:
            e=0
            while x%p==0:x//=p;e+=1
            fs[p]=e
        p=3 if p==2 else p+2
    if x>1:fs[x]=1
    return fs

P,N,l=1000000000039,100760429942010541132,607781133067
assert prime(P) and N%2==0 and P**5<=N**3 and N**1000<=P**1667
A=(9983353515,10092843971);B=(3327784505,30278531913)
assert A[0]==3*B[0] and B[1]==3*A[1]
assert prod(A)==prod(B)==N-l and prime(l)
def high(x):
    fs=factor(x)
    q,=[p for p in fs if p*p>P]
    assert fs[q]==1
    return q

anchors=(high(A[0]),high(A[1]))
assert anchors==(high(B[0]),high(B[1])) and anchors[0]!=anchors[1]
assert all(x**100<P**98 for x in (*A,*B))
assert all(not prime(x) for x in (*A,*B))
grids=[
    (*A,9983353573,10092843933),
    (*A,9983353489,10092843959),
    (*B,3327784521,30278531815),
    (*B,3327784515,30278531857)]
labels={l};seen=set(anchors);row_splits={}
for a,b,c,d in grids:
    assert all(x**100<P**98 for x in (a,b,c,d))
    for x in (c,d):
        q=high(x);assert q not in seen;seen.add(q)
    assert len({high(x) for x in (a,b,c,d)})==4
    cells={N-x*y for x in (a,c) for y in (b,d)}
    assert len(cells)==4 and cells&labels=={l}
    assert all(3<=z<=P and z%2 and prime(z) for z in cells)
    cf=[[x*y//(high(x)*high(y)) for y in (b,d)] for x in (a,c)]
    assert cf[0][0]*cf[1][1]==cf[0][1]*cf[1][0]
    labels|=cells
    row_splits.update({N-x*y:(x,y) for x in (a,c) for y in (b,d)})
assert len(labels)==13 and len(seen)==10
full=labels|{7,79}
assert all(prime(z) for z in full)
for z in labels:
    x,y=row_splits[z];fs=factor(x)
    for p,e in factor(y).items():fs[p]=fs.get(p,0)+e
    assert prod(p**e for p,e in fs.items())==N-z
    assert sum(p*p>P for p in fs)==2 and all(e==1 for p,e in fs.items() if p*p>P)
    for p,e in fs.items():
        assert any(r!=z and (N-r)%p**e==0 for r in full),(z,p,e)
W=N-71;fac=(2,5,17,37997,1879391,4149967)
assert W>P and prime(71) and 2*prod(fac)==W-1 and all(prime(q) for q in fac)
assert pow(2,W-1,W)==1 and all(gcd(pow(2,(W-1)//q,W)-1,W)==1 for q in fac)
print("13 exact-double labels, four rank-one cofactor grids with two anchor allocations.")
print("Individually unique nonanchor high primes; deficiency verified with 7 and 79.")
print("Witness prime certified by full order:",W)
