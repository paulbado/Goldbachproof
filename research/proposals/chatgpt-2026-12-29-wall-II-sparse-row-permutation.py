"""Finite diagnostic for a non-arithmetic relaxation. No Goldbach claim."""
from math import isqrt, log, ceil
from itertools import combinations
import sys

def primes(n):
    a=bytearray(b'\1')*(n+1);a[:2]=b'\0\0'
    for d in range(2,isqrt(n)+1):
        if a[d]:a[d*d::d]=b'\0'*((n-d*d)//d+1)
    return [i for i in range(2,n+1) if a[i]]

def icbrt(n):
    k=int(n**(1/3))
    while (k+1)**3<=n:k+=1
    while k**3>n:k-=1
    return k

def trial(P):
    ps=primes(P);assert ps[-1]==P
    p=ps[-2];labels=ps[1:];m=len(labels);L=log(P)
    X=icbrt(P**5);N0=2*((X+P+1)//2)
    # Enforce previous-rank eligible condition, at most a short search.
    rs=set(labels[:-1])
    while (N0%p or p) not in rs:N0+=2
    K=log(N0)/L;h=.93
    lo=N0-P;hi=N0
    rem=list(range(lo,hi+1));G=[[] for _ in rem]
    for q in ps:
        if q*q>hi:break
        for n in range((lo+q-1)//q*q,hi+1,q):
            i=n-lo
            if rem[i]%q==0:
                if q*q>P:G[i].append(q)
                while rem[i]%q==0:rem[i]//=q
    for i,r in enumerate(rem):
        if r*r>P and r<=P:G[i].append(r)
    # exact dyad index: Q_i^2=P*4^i
    def ix(q):
        i=0
        while q*q>P*4**(i+1):i+=1
        return i
    A=[]
    for q in ps:
        if q*q>P:
            i=ix(q)
            while len(A)<=i:A.append(0.)
            A[i]+=1/q
    def is_low(q,r):
        # (Q_i Q_j)^30 <= P^37, with Q_i Q_j=P*2^(i+j).
        return 2**(30*(ix(q)+ix(r)))<=P**7
    # Finite search uses broad bands, containing the narrow proof rectangle
    # eventually. Exponent tests are exact.
    Qs=[q for q in ps if P**31<q**50<=P**32]
    Rs=[r for r in ps if P**32<r**50<=P**33]
    originals={N0-l:tuple(G[N0-l-lo]) for l in labels}
    # Finite diagnostic: no asymptotic small-A floor or balancing.
    targets={n%p:n for n,g in originals.items() if n%p and
             not any(is_low(q,r) for q,r in combinations(g,2))}
    assert len(targets)==len(set(targets.values()))
    swaps={}
    for q in Qs:
        for r in Rs:
            if is_low(q,r):continue
            d=q*r
            v0=(115*X+100*d-1)//(100*d)
            v1=(169*X)//(100*d)
            if v0%2==0:v0+=1
            for v in range(v0,v1+1,2):
                if v*v>=P:continue
                n=d*v;s=n%p
                if s in targets and s not in swaps:
                    a=targets[s];assert a<n and n<=2*X
                    assert a%p==n%p and len(originals[a])<=3
                    swaps[s]=(a,n,q,r)
        if len(swaps)==len(targets):break
    modified=originals.copy()
    for a,n,q,r in swaps.values():modified[a]=(q,r)
    # Check unchanged low incidence vector per INTEGER, not just at N0.
    def lowvec(g):return sorted((ix(q),ix(r)) for q,r in combinations(g,2) if is_low(q,r))
    for a,n,q,r in swaps.values():
        g=originals[a]
        assert not lowvec(g) and not lowvec((q,r))
        assert q*r<=a and __import__('math').prod(g)<=n
        assert a%p==n%p
    def stats(rows):
        J={};T=0.
        for g in rows.values():
            T+=sum(log(q)/L for q in g)
            for q,r in combinations(g,2):
                i,j=ix(q),ix(r)
                J[i,j]=J.get((i,j),0)+1;J[j,i]=J.get((j,i),0)+1
        V={}
        for B in (0,16,32):
            Hs={};Js={}
            for i,ai in enumerate(A):
                for j,aj in enumerate(A):
                    t=.5+i*log(2)/L;u=.5+j*log(2)/L
                    if t+u>K-.01:continue
                    if B:
                        w=min(1.,min(t+log(2)/L,h)+min(u+log(2)/L,h)-h+
                              (max(0.,2*h/3-(t+u)/2) if t+u<=K-.5 else 0.))
                        g=ceil(B*w)
                    else:g=(i,j)
                    Hs[g]=Hs.get(g,0.)+ai*aj
                    Js[g]=Js.get(g,0.)+J.get((i,j),0)/m
            V[B]=sum(max(0.,Js[g]-H)**2/H for g,H in Hs.items() if H)
        return T/m,V
    print('P',P,'p',p,'N0',N0,'m',m,'eligible targets',len(targets),
          'swaps',len(swaps),'fraction',round(len(swaps)/m,6),'before',stats(originals),
          'after',stats(modified),flush=True)
    return len(swaps)/m

if __name__=='__main__':
    for P in map(int,sys.argv[1:] or ['100003','500009','1000003']):trial(P)
