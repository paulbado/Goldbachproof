"""Exact grid comparisons; floating point only for log scores, not divisibility."""
from math import gcd, isqrt, log, ceil, comb
from collections import Counter
from functools import lru_cache
LIM=240_000
spf=list(range(LIM+1))
for p in range(2,isqrt(LIM)+1):
    if spf[p]==p:
        for v in range(p*p,LIM+1,p):
            if spf[v]==v: spf[v]=p
pr=[i for i in range(2,LIM+1) if spf[i]==i]
from bisect import bisect_right
@lru_cache(maxsize=200000)
def factors(n):
    fs=[]
    while n>1:
        p=spf[n]; fs.append(p); n//=p
    return tuple(fs)
@lru_cache(maxsize=200000)
def divmu(n):
    a=[(1,1)]
    for p in sorted(set(factors(n))):
        a += [(d*p,-v) for d,v in a]
    return tuple(sorted(a))
def bounds(N,H,m):
    return (2*(N-H),2*N-H), (2*(m-1)*N+H,2*(m-1)*N+2*H)
def udw(n,a,b,m,J):
    dm=divmu(n); den=2*m
    us=[sum(mu for d,mu in dm if den*J*d*d<=a*(J-k)+b*k) for k in range(J+1)]
    Ld=.5*log(a/den)
    W=sum(mu*(1-log(d)/Ld) for d,mu in dm if den*d*d<=a)
    return us,W
def val(n,a,b,m,J,R=1):
    u,w=udw(n,a,b,m,J)
    return w**(2*R) if all(u) else 0.
# Validate local root count with arbitrary unit u.
loc=0
for N in range(10,200,2):
 for m in (3,5,7,11,13):
    if N%m==0 or (N%3 and m%3==2): continue
    for p in (2,3,5,7,11,13,17,19,23):
      exp=2 if p==m else (1 if N%p==0 else (2 if (m-1)%p==0 else 3))
      for u in range(1,min(p,5)):
        rq=sum(v%p==0 or (N-u*v)%p==0 or (N-m*u*v)%p==0 for v in range(p))
        rr=sum(v%p==0 or (N-u*v)%p==0 or (m*u*v-(m-1)*N)%p==0 for v in range(p))
        assert rq==rr==exp, (N,m,p,u,rq,rr,exp)
        loc+=2
Js=(1,2,4,8,16,32)
even=Counter(); tested=Counter(); pairs=Counter(); residual=Counter(); compress=0
for i,N in enumerate(range(12000,240001,140)):
 for m in (3,7):
    if N%m==0: continue
    # Large diagnostic windows intentionally chosen to expose crossings.
    H=N//10 if i%8==0 else int(N/log(N)**3)
    Qs,Rs=bounds(N,H,m)
    for ell in pr[bisect_right(pr,H/2):bisect_right(pr,H)]:
      if ell%m!=N%m: continue
      q=(N-ell)//m;r=N-q
      fq,fr=factors(q),factors(r)
      if any(p**17<2*N for p in fq+fr):continue
      tested['rows']+=1
      primepair=len(fq)==len(fr)==1
      sf=len(set((ell,)+fq+fr))==1+len(fq)+len(fr)
      if primepair: pairs['success']+=1
      if sf: tested['squarefree_rows']+=1
      prev=1
      for J in Js:
        v=1.
        for n,fs,ab in ((q,fq,Qs),(r,fr,Rs)):
          a,b=ab
          us,w=udw(n,a,b,m,J)
          assert max(map(abs,us))<=2**len(set(fs))
          v*=w*w if all(us) else 0.
          if len(fs)==1: assert all(us) and abs(w-1)<1e-12
          if sf and len(fs)>1 and len(fs)%2==1:
            u0=sum(mu for d,mu in divmu(n) if d*d<=n)
            j0=sum(mu*(.5*log(n)-log(d)) for d,mu in divmu(n) if d*d<=n)
            assert abs(j0)<1e-10
            assert abs(w)<=2**len(fs)*.5*log(b/a)/(.5*log(a/(2*m)))+1e-12
          if sf and len(fs)%2==0 and all(us):
            even[J]+=1
            ds=[d for d,_ in divmu(n) if d*d<n]
            d=max(ds); e=n//d
            assert d*d<n<e*e
            # Exact rational check: a central factor is within one mesh cell
            # in squared-cutoff coordinates.
            assert J*(2*m*n-2*m*d*d)<=b-a, (n,a,b,m,J,d)
        if primepair: assert abs(v-1)<1e-12
        else: residual[J]+=v
        active=(v!=0.)
        assert active<=prev # nested meshes; same W each time
        prev=active
      if compress<2000 and sf:
        for n,ab in ((q,Qs),(r,Rs)):
          a,b=ab; J=4; R=2
          def coeff(t):
            return sum(mu*val(t//d,a,b,m,J,R) for d,mu in divmu(t))
          rec=sum(coeff(t) for t,_ in divmu(n))
          direct=val(n,a,b,m,J,R)
          assert abs(rec-direct)<1e-9*(1+abs(direct))
          assert all(abs(coeff(t))<=(1+2**(2*R))**len(factors(t))+1e-9 for t,_ in divmu(n))
          compress+=1
print('local root checks',loc)
print('diagnostics',tested,'prime_pairs',pairs,'compressed identities',compress)
print('even side survival by grid',sorted(even.items()))
print('failed pair score sum by grid',sorted(residual.items()))
