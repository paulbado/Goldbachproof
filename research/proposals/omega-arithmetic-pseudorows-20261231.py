"""Finite diagnostic only: narrowed exponents/cutoffs chosen for small X.
Asymptotic theorem uses Delta=(log log X)^3, not these finite choices.
No assertion of primality, effective error or Goldbach."""
import math
import numpy as np
from fractions import Fraction as F

def primes_to(x):
    z=np.ones(x+1,dtype=np.bool_);z[:2]=False
    for p in range(2,math.isqrt(x)+1):
        if z[p]: z[p*p::p]=False
    return np.flatnonzero(z)

def pseudo_case(P,rng):
    # Finite wide band makes enough rough candidates at tractable P.
    P=int(P);N=2*int(P**(5/3)//2)
    primes=primes_to(P)
    m=len(primes)-1;lo=math.isqrt(P);hi=int(P**.88)
    qlist=primes[(primes>lo)&(primes<=hi)]
    A=np.zeros(P+1,dtype=np.int8);S=np.zeros(P+1)
    for q0 in qlist:
        q=int(q0)
        if N%q: 
            A[N%q::q]+=1
            S[N%q::q]+=math.log(q)
    allowed=A>0;allowed[:3]=False
    for p in (2,3):allowed[p::p]=False
    # remove common factors with N
    NN=N
    for p0 in primes:
        p=int(p0)
        if p*p>NN:break
        if NN%p==0:
            allowed[p::p]=False
            while NN%p==0:NN//=p
    if NN>1 and NN<=P:allowed[NN::NN]=False
    rows=np.flatnonzero(allowed)
    assert len(rows)>=m
    w=A[rows].astype(float);w=w/w.sum()
    selected=rng.choice(rows,size=m,replace=False,p=w)
    assert len(set(selected))==m and all(math.gcd(int(l),N)==1 for l in selected)
    assert np.all(A[selected]>0)
    R=float(S[selected].sum()/P)
    assert R>=len(selected)*math.log(lo+1)/P-1e-12
    # Measure maximum absolute reduced residue error averaged over small d,
    # compared to identical statistic for actual odd primes. No finite theorem claimed.
    dmax=30
    def bv(vals):
        result=0
        for d in range(1,dmax+1):
            good=[a for a in range(d) if math.gcd(a,d)==1]
            cc=np.bincount(vals%d,minlength=d)
            result+=max(abs(cc[a]-m/len(good)) for a in good)
        return result/m
    print(f"P={P}, N={N}, m={m}, candidates={len(rows)}, lower_anchor={len(selected)*math.log(lo+1)/P:.6f}, R911 contribution from forced band={R:.6f}, pseudoBV30={bv(selected):.6f}, trueBV30={bv(primes[1:]):.6f}")
    return selected

def exact_ls_budget(P,M):
    # exact dyadic coefficient sum with q <= P^.911 bounded by 5*m*J*L²
    theta=F(911,1000);assert 2*theta-1==F(411,500)
    # rational consequence of root bound in previous note
    assert F(40498511,12000000000)-F(1,1000)>F(2,1000)
    # finite additive Fourier/check LS normalization on small P
    primes=primes_to(P);rows=primes[1:];m=len(rows)
    qlist=primes[(primes>math.sqrt(P))&(primes<=P**float(theta))]
    S0 = m*sum(math.log(int(q))/int(q) for q in qlist)
    weights=[];freq=[]
    for q0 in qlist:
        q=int(q0)
        cnt=np.bincount(rows%q,minlength=q)
        ff=np.fft.fft(cnt)
        weights.extend((math.log(q)/q)*ff[1:]);freq.extend((2*a/q)%1 for a in range(1,q))
    weights=np.array(weights);freq=np.array(freq)
    N0=int(P**(5/3))//2
    E=np.zeros(M)
    # independently compute residues and Fourier exact identity up to roundoff
    for q0 in qlist:
        q=int(q0);cc=np.bincount(rows%q,minlength=q)
        E+=math.log(q)*cc[(2*np.arange(N0,N0+M))%q]
    E-=S0
    mat=np.exp(2j*np.pi*(np.arange(N0,N0+M)[:,None]*freq[None,:]%1))
    err=np.max(np.abs(mat@weights-E))
    assert err<1e-7
    B=(M+float(qlist[-1])**2)*float(np.sum(np.abs(weights)**2))
    actual=float(E@E)
    assert actual<=B+1e-7
    print(f"P={P}, M={M}, Fourier max error={err:.3g}, exact-incidence LS observed/upper={actual/B:.6g}")

if __name__=="__main__":
    rng=np.random.default_rng(20261231)
    for P in (20000,100000,500000):
        pseudo_case(P,rng)
    for P in (79,251,503): exact_ls_budget(P,101)
