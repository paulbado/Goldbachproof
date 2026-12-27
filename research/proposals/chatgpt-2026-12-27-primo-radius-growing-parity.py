"""Exact checks for the growing parity note. Diagnostic cutoffs, NOT an asymptotic certificate."""
from fractions import Fraction as F
from math import gcd, isqrt, prod, comb
from collections import Counter
from random import Random

def spf_sieve(n):
    spf=list(range(n+1))
    for p in range(2,isqrt(n)+1):
        if spf[p]==p:
            for k in range(p*p,n+1,p):
                if spf[k]==k: spf[k]=p
    return spf

def factor(a,spf):
    f={}
    while a>1:
        q=spf[a]; e=0
        while a%q==0: a//=q; e+=1
        f[q]=e
    return f

def mu_divs(f):
    out=[(1,1)]
    for q in f:
        out += [(q*d,-s) for d,s in out]
    return out

def all_divs(f):
    out=[1]
    for q,e in f.items():
        out=[d*q**j for d in out for j in range(e+1)]
    return out

def verify(a,f,D,counts):
    assert D>=1 and D*D<a
    md=mu_divs(f); div=all_divs(f)
    U=sum(s for d,s in md if d<=D)
    C=sum(d>D and a//d>D for d in div)
    m=sum(f.values()); squarefree=(m==len(f))
    counts['cutoff_rows']+=1
    # Exact finite difference, including repeated q with full exponent.
    for q,e in f.items():
        ff={p:j for p,j in f.items() if p!=q}
        diff=sum(s for d,s in mu_divs(ff) if q*d>D and d<=D)
        assert U==diff,(a,f,D,q,U,diff)
        counts['prime_factor_differences']+=1
    if squarefree and m%2==0:
        assert 2*U == -sum(s for d,s in md if d>D and a//d>D)
        assert 2*abs(U)<=C
        counts['even_squarefree']+=1
    if m>=2 and max(f)>D:
        assert abs(U)<=C,(a,f,D,U,C)
        counts['large_prime']+=1
    if squarefree and m==3 and max(f)<=D:
        assert U==-2, (a,f,D,U)
        counts['triprime']+=1
    if squarefree and m==5 and max(f)<=D and C==0:
        primes=tuple(f)
        edges=[(j,k) for j in range(5) for k in range(j+1,5)
               if primes[j]*primes[k]>D]
        assert all(set(e)&set(g) for e in edges for g in edges)
        assert len(edges)<=4 and U==6-2*len(edges)
        counts['five_j_'+str(len(edges))]+=1
    return U,C

def certify_beta():
    # log(40/7) = 2 * atanh(33/47). Exact positive terms and rational tail.
    t=F(33,47)
    m=32
    lo=2*sum((t**(2*j+1)/ (2*j+1) for j in range(m)),F(0))
    hi=lo+2*t**(2*m+1)/((2*m+1)*(1-t*t))
    beta_lo=F(7,20)*(1+lo)
    beta_hi=F(7,20)*(1+hi)
    assert beta_hi<F(9601,10000)
    assert F(1)-beta_hi-F(1,100)>F(299,10000)
    assert F(1)-beta_hi-F(1,100)-F(1,50)>F(99,10000)
    print('beta interval:',float(beta_lo),float(beta_hi),
          'certified < .9601; margin before loglog losses > .0099')

def check_multisets():
    z=F(7,40)
    primes=(3,5,7,11)
    w=[F(q-1,q*(q-2)) for q in primes]
    # Coefficients for two independent multisets.
    maxr=10
    coeff=[F(1)]+[F(0)]*maxr
    for x in w:
        coeff=[sum(coeff[k]*(j+1)*x**j for j in range(n+1)
                   if (k:=n-j)>=0) for n in range(maxr+1)]
    K=prod((1-z*x)**(-2) for x in w)
    for R in range(2,maxr+1):
        for e in range(R-1):
            assert sum(coeff[:R-e-1])<=z**(e+2-R)*K
    print('exact multiset generating checks:',sum(range(1,maxr)))

def check_balanced_and_five_shapes():
    # Rational logarithmic profiles; no arithmetic rows implied.
    for k in range(1,20):
        assert sum((-1)**j*comb(2*k+1,j) for j in range(k+1))==(-1)**k*comb(2*k,k)
    rng=Random(20261227); seen={}
    for _ in range(100000):
        cuts=sorted(rng.sample(range(1,1000),4))
        v=[j-i for i,j in zip([0]+cuts,cuts+[1000])]
        if max(v)>=500 or any(v[j]+v[k]==500 for j in range(5) for k in range(j+1,5)):
            continue
        U=sum((-1)**mask.bit_count() for mask in range(32)
              if sum(v[j] for j in range(5) if (mask>>j)&1)<500)
        j=sum(v[l]+v[m]>500 for l in range(5) for m in range(l+1,5))
        assert j<=4 and U==6-2*j
        seen.setdefault(j,tuple(v))
    assert set(seen)==set(range(5))
    print('All exact five-factor profile scores realized:',sorted(seen.items()))

def main():
    certify_beta()
    check_multisets()
    check_balanced_and_five_shapes()
    spf=spf_sieve(1063000)
    counts=Counter()
    for a in range(2,120001):
        f=factor(a,spf)
        root=isqrt(a-1)
        for D in {1,max(1,root//2),max(1,root*9//10),root}:
            verify(a,f,D,counts)
    print('All integer diagnostic checks:',dict(counts))
    # Actual prime-complement rows, at finite diagnostic cutoffs.
    counts=Counter(); heights=0
    primes=[i for i in range(2,354150) if spf[i]==i]
    for j,p in enumerate(primes[:-1]):
        if p<5 or (p>12000 and p!=354139): continue
        P=primes[j+1]; N=3*p+3
        root=isqrt(N-P-1)
        heights+=1
        for i in primes:
            if i>P: break
            if i==2 or gcd(i,N)!=1: continue
            a=N-i; f=factor(a,spf)
            for D in {max(1,root//2),max(1,root*9//10),root}:
                verify(a,f,D,counts)
    a=1062347; f=factor(a,spf)
    assert f=={11:1,13:1,17:1,19:1,23:1}
    assert verify(a,f,500,counts)[0]==6
    print('Actual prime-complement heights:',heights,'checks:',dict(counts))
    print('PASS. Finite diagnostic D only; does not verify the analytic estimate or prove Goldbach.')

if __name__=='__main__': main()
