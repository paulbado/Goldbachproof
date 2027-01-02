#!/usr/bin/env python3
from bisect import bisect_left
from collections import Counter
from itertools import combinations
from math import gcd,isqrt
from random import Random

def primes(P):
    a=bytearray(b'\1')*(P+1); a[:2]=b'\0\0'
    for k in range(2,isqrt(P)+1):
        if a[k]: a[k*k::k]=b'\0'*((P-k*k)//k+1)
    return [k for k in range(3,P+1,2) if a[k]]

def ithroot(n,k):
    a,b=0,1<<((n.bit_length()+k-1)//k)
    while b-a>1:
        c=(a+b)//2
        if c**k<=n:a=c
        else:b=c
    return a if b**k>n else b

def count_odd_ap(B,N,d):
    # for odd d, odd representative of N mod d in [1,2d]
    x=N%d
    if x%2==0:x+=d
    return 0 if x>B else 1+(B-x)//(2*d)

rng=Random(50201)
C=Counter(); witnesses={}
for P in (101,503,1009,2003,5003,10007,20011,50021):
    ps=primes(P); S=set(ps); hi=[q for q in ps if q*q>P]
    low=ithroot(P**5,3)+1; high=ithroot(P**42,25)
    assert low<=high
    for _ in range(20):
        N=2*rng.randrange((low+1)//2,high//2+1)
        assert (N-P)**2>=P**3
        G={i:[] for i in ps}
        for q in hi:
            for i in range(N%q,P+1,q):
                if i in S:G[i].append(q)
        assert all(len(G[i])<=3 for i in G)
        root_pairs={}
        for i,qs in G.items():
            for q,r in combinations(qs,2):
                assert q*r>P and (q,r) not in root_pairs
                assert (N-i)%(q*r)==0
                root_pairs[q,r]=i
        C['heights']+=1; C['rows']+=len(G); C['pairs']+=len(root_pairs)
        R=isqrt(N); D=isqrt(P) # gcd shared prime and absolute gcd thresholds
        # fixed terminal split R0=floor(P^(109/150)) for high-prime child.
        R0=ithroot(P**109,150)
        # fixed split for D=P^.4, R1=P^(52/75), exact Q/P powers.
        D1=ithroot(P**2,5); R1=ithroot(P**52,75)
        seen_rel=set(); seen_abs=set(); seen_prime=set(); seen_fold=set()
        common_rows=set(); fold_rows=set(); rel_rows=set(); abs_rows=set()
        for (q,r),i in root_pairs.items():
            v=(N-i)//(q*r); g=gcd(N-q,N-r)
            assert (N-P)<=q*r*v<=N-3
            assert (N-P)<=q*v*P and q*v<=N
            if g**10*P**9>(q*r)**10: # eta=1/10, exact
                C['relative_fail']+=1; rel_rows.add(i)
                if r>R:
                    C['relative_terminal']+=1
                    assert q*v<=R and g*q*v>P-3
                    key=(q,v,g)
                    assert key not in seen_rel
                    seen_rel.add(key)
                else:
                    Q0=1<<(q.bit_length()-1); Rq=1<<(r.bit_length()-1)
                    assert g**10*P**9>(Q0*Rq)**10
            if g**5>P**2: # D=P^.4
                C['absolute_fail']+=1; abs_rows.add(i)
                if r>R1:
                    C['absolute_terminal']+=1
                    # actual divisor g>D1, all candidates in progression g
                    assert q*v*g>P-3
                    key=(q,v,g)
                    assert key not in seen_abs
                    seen_abs.add(key)
            shared=set(G[q])&set(G[r])
            if shared:
                C['diamond_pairs']+=1; common_rows.add(i)
                if r>R0:
                    C['diamond_terminal_pairs']+=1
                    witnesses.setdefault('terminal_diamond',(P,N,i,q,r,tuple(sorted(shared))))
                    for s in shared:
                        assert s*q*v>P-3 and (N-q)%s==0 and (N-r)%s==0
                        key=(q,v,s)
                        assert key not in seen_prime
                        seen_prime.add(key)
            if r in G[q] or q in G[r]:
                C['fold_pairs']+=1; fold_rows.add(i)
                if q in G[r] and r>R:
                    C['fold_terminal']+=1
                    assert q*v<=R and q*q*v>P-3
                    key=(q,v)
                    assert key not in seen_fold
                    seen_fold.add(key)
                    if i!=r and i!=q:witnesses.setdefault('terminal_fold',(P,N,i,q,r,v))
        # exact check partition of all repeated root/first/second labels:
        for i in ps:
            qs=G[i]
            level2=[s for q in qs for s in G[q]]
            all_labels=[i]+qs+level2
            repeats=len(set(all_labels))<len(all_labels)
            bad_small=i*i<=P
            bad_loop=i in qs
            bad_recip=any(i in G[q] for q in qs)
            bad_common=i in common_rows
            bad_fold=i in fold_rows
            if repeats:
                C['noninjective_roots']+=1
                assert bad_small or bad_loop or bad_recip or bad_common or bad_fold
            if not(bad_small or bad_loop or bad_recip or bad_common or bad_fold):
                assert not repeats
                C['injective_root_certificates']+=1
        # finite upper counts with integer harmonic overestimate:
        for DD,RR,kind in [(D,R0,'diamond'),(D1,R1,'absolute')]:
            small=[(q,r) for (q,r),i in root_pairs.items() if r<=RR and
                   ((gcd(N-q,N-r)**5>P**2) if kind=='absolute' else bool(set(G[q])&set(G[r])))]
            # small term = R²/(4 floorD)+R/2(1+ln R)
            assert 4*DD*len(small)<=RR*RR+2*DD*RR*(1+RR.bit_length())
        C['root_diamond_union']+=len(common_rows); C['root_fold_union']+=len(fold_rows)
print(dict(sorted(C.items())))
print('witnesses',witnesses)
