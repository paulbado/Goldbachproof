#!/usr/bin/env python3
"""Exact rational margins and finite centered-CRT moment diagnostics.
No finite computation certifies asymptotic BV, HL or the two large sieves.
"""
from fractions import Fraction as F
from itertools import product, combinations
from math import prod, comb
from random import Random
c, K = F('.071'), F('1.6687')
for h,alpha,lower,upper,Tstar,R in (
    map(F,['.0238','.24','.971','1.168','.0014128','.0014127']),
    map(F,['.0238','.32','.962','1.224','.00141505','.00141495']),
    map(F,['.02374','.32','.962','1.224','.0014122','.0014121']),
):
    mu=c*h-h*h/2
    I=h*(6*c*c+6*c*c*h-8*c**3-2*h*h-h**3)/24
    G=mu+alpha*(I-F('.001')**3/6)
    lo=1-alpha*c*K; hi=1+alpha*(K*K/4+mu)
    assert lo>lower and hi<upper
    assert G>Tstar>R and G-Tstar>F('0.000000079')
    assert (G-Tstar)/F('.7')>F('1.1e-7')
    assert K*K/4<F('.7')
    assert F(1,2)+h+c*11 < F(4,3)
    assert F(1,2)+h+F('.074')*10 < F(4,3)
    print("row h,alpha,lo,hi,mean",*(float(x) for x in (h,alpha,lo,hi,G)))
print("degree k=11, c=.071, sigma",float(F('.5238')+11*c),"margin",float(F(4,3)-F('.5238')-11*c))

# Exact polynomial algebra in z_p=J_p−1/p, squarefree basis; z_p^2 =
# (1−2/p)z_p + (1/p−1/p^2).
def add(A,B):
    R=A.copy()
    for m,v in B.items():R[m]=R.get(m,F(0))+v
    return {m:v for m,v in R.items() if v}
def scale(A,v): return {m:v*w for m,w in A.items() if v*w}
def mul(A,B):
    R={}
    for I,x in A.items():
        for J,y in B.items():
            T={I^J:x*y}
            for p in I&J:
                T=add(scale(T,F(1,p)-F(1,p*p)),{M|{p}:v*(1-F(2,p)) for M,v in T.items()})
            R=add(R,T)
    return R
one={frozenset():F(1)}
def z(p):return {frozenset({p}):F(1)}
def j(p):return add(z(p),scale(one,F(1,p)))
def ev(A,n):
    return sum(v*prod(F(int(n%p==0))-F(1,p) for p in m) for m,v in A.items())
def berr(A,I):
    return sum(v*prod(F(int(p in I))-F(1,p) for p in m) for m,v in A.items())
low=(3,5,7); high=(11,13); allp=low+high
w={3:F(1,32),5:F(1,16),7:F(11,128),11:F(27,64),13:F(31,64)}
S={}
for p in low:S=add(S,scale(j(p),w[p]))
S2=add(scale(j(3),w[3]),scale(j(5),w[5]))
g={}
for p,r in ((3,11),(5,13),(7,11),(7,13)):
    g=add(g,scale(mul(z(p),z(r)),w[p]*w[r]))
Q=one
rng=Random(27010106)
tests=0; ctests=0
for k in range(12):
    G=mul(g,Q)
    assert frozenset() not in G
    assert all(len(M&set(high))==1 for M in G)
    assert all(len(M&set(low))<=k+1 for M in G)
    assert all(len(M)<=k for M in Q)
    # Complete Bernoulli mean exactly computed by 2^5 configurations.
    mu=mg=F(0)
    for mask in product([0,1],repeat=len(allp)):
        I={p for p,b in zip(allp,mask) if b}
        prob=prod(F(1,p) if b else 1-F(1,p) for p,b in zip(allp,mask))
        mu+=prob*berr(Q,I); mg+=prob*berr(G,I)
    assert mu==Q.get(frozenset(),F(0)) and mg==0
    ctests+=1
    # Direct evaluation on actual integers; alternate mixed powers of S,S2.
    for n in [0,1]+[rng.randrange(1,prod(allp)) for _ in range(60)]:
        s=sum(w[p] for p in low if n%p==0)
        s2=sum(w[p] for p in low[:2] if n%p==0)
        direct=s**((k+1)//2)*s2**(k//2)
        assert ev(Q,n)==direct and ev(G,n)==ev(g,n)*direct
        tests+=1
    Q=mul(Q,S if k%2==0 else S2)
# Verify c^k M_k formula recurrence from independent set partition recursion 
# by enumerating partitions for small k (avoid Bell(11) memory).
M=[F(1)]
def parts(k):
    if k==0:
        yield ()
        return
    for b in parts(k-1):
        for j in range(len(b)):
            yield b[:j]+(b[j]+1,)+b[j+1:]
        yield b+(1,)
for k in range(1,9):
    M.append(sum(F(comb(k-1,j-1),j)*M[k-j] for j in range(1,k+1)))
    assert M[k]==sum(prod(F(1,r) for r in q) for q in parts(k))
print("centered product/CRT tests",tests,"complete mixed moments",ctests,"partition moments through",len(M)-1)
