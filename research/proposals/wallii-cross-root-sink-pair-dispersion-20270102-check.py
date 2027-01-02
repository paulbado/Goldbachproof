from collections import Counter
from math import isqrt
from random import Random

def primes(n):
    a=bytearray(b'\1')*(n+1); a[:2]=b'\0\0'
    for p in range(2,isqrt(n)+1):
        if a[p]: a[p*p:n+1:p]=b'\0'*((n-p*p)//p+1)
    return [p for p in range(3,n+1,2) if a[p]]

def band(q,P):
    j=0
    while q*q>=4**(j+1)*P:j+=1
    return j

rng=Random(2027010206)
heights=roots=pairs=branches=triangles=0
max_mult=(0,None)
for P in (101,503,1009,2003,5003,10007,20011,50021):
    pl=primes(P); Q=[p for p in pl if p*p>P]; L=set(pl)
    # Find ceil(P^(5/3)), floor(P^(42/25)) by integer search.
    a,b=0,P*P
    while b-a>1:
        c=(a+b)//2
        if c**3<P**5:a=c
        else:b=c
    low=b+(b%2)
    a,b=0,P*P
    while b-a>1:
        c=(a+b)//2
        if c**25<=P**42:a=c
        else:b=c
    high=a-a%2
    for _ in range(20):
        N=2*rng.randint(low//2,high//2); heights+=1
        assert N**3>=P**5 and N**25<=P**42
        G={p:set() for p in pl}
        for q in Q:
            for i in range(N%q,P+1,q):
                if i in L:G[i].add(q)
        seen=set(); left={}; right={}; cell=Counter(); full=Counter()
        for i,children in G.items():
            roots+=1
            assert len(children)<=3
            gg=sorted(children)
            for j,q in enumerate(gg):
                for r in gg[j+1:]:
                    pairs+=1
                    assert (q,r) not in seen;seen.add((q,r))
                    assert (N-i)%(q*r)==0
                    v=(N-i)//(q*r)
                    for s in G[q]:
                        for t in G[r]:
                            branches+=1
                            k=s,t,q,v; old=left.setdefault(k,r);assert r==old
                            k=s,t,r,v; old=right.setdefault(k,q);assert q==old
                            assert P<q*v*t and P<r*v*s
                            cell[s,t,band(q,P),band(r,P)]+=1
                            full[s,t]+=1
        D=1+band(P,P)
        for (s,t,j,k),c in cell.items():
            # weighted per-cell bound: c<=4 max((N/(st))^(2/3),
            # sqrt(N/(sqrt(P)s)), sqrt(N/(sqrt(P)t)), 1).
            assert c<=4 or c**3*s*s*t*t<=64*N*N or c**4*P*s*s<=256*N*N or c**4*P*t*t<=256*N*N
            assert c**3*P*P<=64*N*N
        for (s,t),c in full.items():
            assert c**3*P*P <=51**3*N*N
            if c>max_mult[0]:max_mult=(c,(P,N,s,t))
        for i in Q:
            for q in G[i]:
                for r in G[q]:
                    if i in G[r] and len({i,q,r})==3:
                        triangles+=1
                        aa=(N-i)//q;bb=(N-q)//r;cc=(N-r)//i
                        assert (aa*bb*cc+1)%N==0
                        assert aa*bb*cc*i*q*r<N**3
print(f'{heights=}, {roots=}, {pairs=}, {branches=}, {triangles=}, {max_mult=}')
