"""Finite checks only; these do not establish asymptotic analytic estimates."""
from fractions import Fraction as F
from itertools import combinations, combinations_with_replacement, product
from math import gcd, isqrt, prod


def log_upper(x, terms=60):
    assert x >= 1
    t = (x-1)/(x+1)
    return 2*sum(t**(2*j+1)/F(2*j+1) for j in range(terms)) + 2*t**(2*terms+1)/((2*terms+1)*(1-t*t))


B,b,e,eta=map(F,("1.667",".9975",".0023",".099"))
r,v,s=2*b-B,B-b,F(".499")-e
T0=8/b*(1/(1+b-B)-1/(2-B))
C0=(log_upper(s/r)+2/(1-e)*log_upper(v*(1-e-s)/(s*(1-e-v))))/3
assert T0<F(".182181") and C0<F(".620452")
assert T0+C0+eta/F(".66")<F(".953")
assert 1-T0-C0-eta/F(".66")>F(".04")
assert F("0.04")*e>F(".00009")
assert F(5,3)-b-e-F(".002")>F(".66")
assert b+T0<F("1.18")<F(4,3)
assert 2*b<1+F("1.2")
assert b+e==F(".9998")
print("Margins:",float(T0),float(C0),float(T0+C0+eta/F(".66")))


def toggles(x,y):
    ps=[]
    n=x*y
    for p in range(2,isqrt(n)+1):
        if n%p==0:
            ps.append(p)
            while n%p==0: n//=p
    if n>1: ps.append(n)
    seen=set()
    for k in range(len(ps)+1):
        for chosen in combinations(ps,k):
            d=prod(chosen)
            a,c=x,y
            for p in chosen:
                if x%p==0: a//=p; c*=p
                else: a*=p; c//=p
            assert a*c==x*y and a<=x*d and c<=y*d
            assert (a,c) not in seen
            seen.add((a,c))
    assert len(seen)==2**len(ps)


for x in range(2,80):
    for y in range(2,80):
        toggles(x,y)
print("Toggle injection and capacity:",78**2,"base splits")


def packed(items, cap):
    target=sum(items)
    attainable={0}
    for x in items:
        attainable |= {a+x for a in attainable}
    return any(target-cap<=x<=cap for x in attainable)


# Rescale the packing lemma; verify exhaustively for integer capacities.
tests=0
for cap in (5,6,7,8,9,10):
    total=cap*5//3
    low,high=2*cap-total,total-cap
    for k in range(1,9):
        for a in combinations_with_replacement(range(1,cap+1),k):
            if sum(a)>total: continue
            if not packed(a,cap):
                assert not any(x>=high for x in a)
                assert sum(x>low for x in a)>=3
            tests+=1
print("Packing obstruction:",tests,"multisets")


# All 3x4 adjacency matrices, allowing repeated vertices in hom4.
n,m=3,4
for mask in range(1<<(n*m)):
    A=[[bool(mask>>(i*m+j)&1) for j in range(m)] for i in range(n)]
    E=sum(map(sum,A))
    hom4=sum(sum(A[i][j] and A[k][j] for j in range(m))**2
             for i in range(n) for k in range(n))
    assert hom4*n*n*m*m>=E**4
print("Cauchy rectangle lower bound:",1<<(n*m),"graphs")


def divisors(n):
    return {d for i in range(1,isqrt(n)+1) if n%i==0 for d in (i,n//i)}


def isprime(n):
    if n<2: return False
    return all(n%d for d in range(2,isqrt(n)+1))


for x1,x2,y1,y2 in product(range(1,10),repeat=4):
    m11,m12,m21,m22=x1*y1,x1*y2,x2*y1,x2*y2
    N=max(m11,m12,m21,m22)+100
    l11,l12,l21,l22=(N-u for u in (m11,m12,m21,m22))
    delta=l12+l21-l11-l22
    assert delta==(x2-x1)*(y2-y1)
    assert (l12-l11)*(l21-l11)==m11*delta
    g=gcd(gcd(m11,m12),gcd(m21,m22))
    assert g==gcd(x1,x2)*gcd(y1,y2)
    representations=0
    for a in divisors(gcd(m11,m12)):
        c,d=m11//a,m12//a
        if m21%c==0 and (m21//c)*d==m22:
            representations+=1
    assert representations==len(divisors(g))
print("Discrepancy and exact representation multiplicity:",9**4,"quadruples")


# Real prime-label rectangles, from the #105 finite control.
P,N=1000000007,1062626052213568
for axes in [(34500045,34500049,30800693,30800699),
             (48300063,48300071,22000495,22000507)]:
    x1,x2,y1,y2=axes
    labels=[N-x*y for x in (x1,x2) for y in (y1,y2)]
    assert len(set(labels))==4 and all(2<l<=P and isprime(l) for l in labels)
    assert all(gcd(a,c)==1 for a,c in combinations(axes,2))
    assert (labels[1]-labels[0])*(labels[2]-labels[0]) == (N-labels[0])*(labels[1]+labels[2]-labels[0]-labels[3])
assert N-47>P and isprime(N-47)
print("Two exact deficient rectangles at a witness-containing height (finite control only).")
