"""Finite checks for the signed largest-factor completion and residue sandwich.
No asymptotic assertion or Burgess test is made by these diagnostics.
Requires Python 3 and numpy. All factor/weight tests use exact integer weights.
"""
from collections import Counter, defaultdict
from math import isqrt, log
from fractions import Fraction as F
import numpy as np


def primes(n):
    s=bytearray(b'\x01')*(n+1)
    s[:2]=b'\x00\x00'
    for q in range(2,isqrt(n)+1):
        if s[q]: s[q*q::q]=b'\x00'*(((n-q*q)//q)+1)
    return [q for q in range(2,n+1) if s[q]]


def dyadic_cells(a,b):
    """Disjoint aligned integer half-open cells covering [a,b)."""
    while a<b:
        s=(a & -a) if a else 1 << ((b-a).bit_length()-1)
        while s>b-a: s//=2
        yield (a,s)
        a+=s


def test_case(P):
    ps=primes(P); p=ps[-2]
    X=int(P**(5/3)); H=X//3
    # Finite diagnostic cutoff enforces the load-bearing b<p condition;
    # the asymptotic cutoff X/P^(1-.005) does not do so at small P.
    Y=max(isqrt(P)+1,(X+H)//p+1)
    assert Y<p
    high=[q for q in ps if q*q>P and q<p]
    w=lambda q,r:min(q,9*p//10)+min(r,9*p//10)-p//2
    lo=X-p+1; hi=X+H
    direct=np.zeros(hi+1,dtype=np.int64)
    low=np.zeros_like(direct)
    qlarge=np.zeros_like(direct)
    for i,q in enumerate(high):
        for r in high[:i]:
            d=q*r
            start=(lo+d-1)//d
            if start%2==0: start+=1
            direct[d*start:hi+1:2*d]+=w(q,r)
            (qlarge if q>Y else low)[d*start:hi+1:2*d]+=w(q,r)
    np.testing.assert_array_equal(direct,low+qlarge)
    # Actual grouped high sum: unique smaller high-prime divisor of b.
    group=np.zeros_like(direct)
    qbs=[]
    for q in high:
        if q<=Y: continue
        for b in range((lo+q-1)//q,hi//q+1):
            if b%2==0: continue
            assert b<p<P
            rs=[r for r in high if r<q and b%r==0]
            assert len(rs)<=1
            if rs:
                group[q*b]+=w(q,rs[0]);qbs.append((q,b))
    np.testing.assert_array_equal(group,qlarge)

    # Orthogonality test and simultaneous interval-mask dyadic bound.
    # Use one rectangle collection across the whole finite q range.
    # At each pair of scales q occurs <=4 times; b belongs to at most
    # one nonzero cell-pair because b<p<P has at most one high factor.
    cells=defaultdict(set)
    for q in high:
        if q<=Y: continue
        A=max(1, (lo+q-1)//q); D=hi//q+1
        for ri,rs in dyadic_cells(isqrt(P)+1,q):
            for bi,bs in dyadic_cells(A,D):
                cells[ri,rs,bi,bs].add(q)
    counts=defaultdict(Counter); energy=defaultdict(Counter)
    k=1
    z=np.exp(2j*np.pi/p)
    total=0j
    # Use w(q,r)=uq(q)+vr(r)-p/2 as three separate completions.
    for (ri,rs,bi,bs),qs in cells.items():
        level=(rs,bs)
        for q in qs: counts[level][q]+=1
        for b in range(bi,bi+bs):
            if b%2==0: continue
            rr=[r for r in high if ri<=r<ri+rs and b%r==0]
            assert len(rr)<=1
            if not rr:continue
            energy[level][b]+=1
            r=rr[0]
            total+=sum(w(q,r)*z**((k*q*b)%p) for q in qs)
    assert max((v for c in counts.values() for v in c.values()),default=0)<=4
    assert max((v for c in energy.values() for v in c.values()),default=0)<=1
    target=sum(int(qlarge[n])*z**(n%p) for n in range(lo,hi+1) if n%2)
    assert abs(total-target)<=1e-7*max(1,np.sum(np.abs(qlarge)))

    # Low sorted-pair product residue counts have multiplicity <=2 per integer.
    pairs=[q*r for i,q in enumerate(high) if q<=Y for r in high[:i]]
    multiplicity=Counter(pairs)
    assert max(multiplicity.values(),default=0)<=2
    c=Counter(d%p for d in pairs)
    assert sum(v*v for v in c.values())<=2*(1+Y*Y/p)*len(pairs)+1e-8

    # In the actual theorem use the clipped log weight, which is nonnegative.
    h=.93
    flo=np.zeros_like(direct,dtype=float); fhi=np.zeros_like(flo)
    ll=log(P)
    for i,q in enumerate(high):
        for r in high[:i]:
            d=q*r;start=(lo+d-1)//d
            if start%2==0:start+=1
            ww=min(log(q)/ll,h)+min(log(r)/ll,h)-h
            assert ww>0
            (fhi if q>Y else flo)[d*start:hi+1:2*d]+=ww
    labels=[l for l in ps if 3<=l<=p][::2]
    # Exact high conditional numerator and two n-window sandwiches, all a.
    numerator=np.zeros(p); lower=np.zeros(p); upper=np.zeros(p)
    for n in range(X+1,X+H+1):
        if n%2: continue
        numerator[n%p]+=sum(fhi[n-l] for l in labels)
    for b in range(lo,hi+1):
        if b%2==0:continue
        for l in labels:
            upper[(b+l)%p]+=fhi[b]
            if X<b<=X+H-p:lower[(b+l)%p]+=fhi[b]
    assert np.all(lower<=numerator+1e-8) and np.all(numerator<=upper+1e-8)
    B=np.bincount(np.array(labels)%p,minlength=p).astype(float)
    g=np.bincount(np.arange(lo,hi+1)%p,weights=fhi[lo:hi+1],minlength=p)
    conv=np.fft.ifft(np.fft.fft(B)*np.fft.fft(g)).real
    np.testing.assert_allclose(conv,upper,rtol=1e-10,atol=1e-9)
    G=2*p/(H*len(labels))*upper
    coeff=2/(H*len(labels))*np.fft.fft(B)*np.fft.fft(g)
    assert abs(np.mean((G-G.mean())**2)-np.sum(abs(coeff[1:])**2))<1e-10
    print('P,p,Y,groups,mask rectangles, high mean, residue variance',
          P,p,Y,len(qbs),len(cells),G.mean(),np.mean((G-G.mean())**2))


def rational():
    K0,K1=F(5,3),F(12,7); delta=F(1,200); nu=F(1,20000)
    lam=F(27,100); r=25; xi=F(1,10000)
    assert 2-K1-2*delta-nu>lam
    rho=lam/r-F(r+1,4*r*r)-xi
    assert rho==F(3,10000) and rho>2*nu
    assert K1-1+delta<1
    h=F(93,100)
    margin=F(44,100)*F(212,1000)-F(92501216417,10**12)
    derivative=(K1-h)/(K0-1)*(1-K0/2)
    assert margin>0 and derivative<F(44,100)*F(8,10)
    print('cofactor exponent min:',float(2-K1-2*delta-nu),
          'Burgess saving:',float(rho),'residue exponent at K0:',float(2-K0),
          'cap margin:',float(margin))

if __name__=='__main__':
    rational()
    for P in [101,211,503,1009,2003]:
        test_case(P)
