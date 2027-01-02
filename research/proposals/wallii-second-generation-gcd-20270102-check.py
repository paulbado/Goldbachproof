from math import isqrt,log,gcd,lcm
from random import Random
from itertools import combinations

def primes(P):
    ar=bytearray(b'\1')*(P+1); ar[:2]=b'\0\0'
    for p in range(2,isqrt(P)+1):
        if ar[p]:ar[p*p::p]=b'\0'*((P-p*p)//p+1)
    return [i for i in range(3,P+1,2) if ar[i]]

rng=Random(20270102)
num_heights=num_rows=num_arcs=num_double=num_cycle2=num_cycle3=num_tri80=num_reach=num_reach3=num_inactive=num_lineage=0
witness2=witness3=None
triple_gcd_checks=triple_lcm_checks=0
for P in (101,503,1009,2003,5003,10007):
    I=primes(P); high=[q for q in I if q*q>P]; Iset=set(I)
    for _ in range(120):
        N=rng.randrange((int(P**(5/3))+2)//2, (int(P**1.68)+2)//2)*2
        if N<=P: continue
        num_heights+=1;num_rows+=len(I)
        G={ell:[] for ell in I}
        for q in high:
            b=N%q
            for ell in range(b,P+1,q):
                if ell in Iset:
                    G[ell].append(q);num_arcs+=1
        assert all(len(v)<=3 for v in G.values())
        owners={}
        for ell,qs in G.items():
            for q,r in combinations(qs,2):
                assert q*r>P and (q,r) not in owners
                owners[q,r]=ell
            if len(qs)==2:num_double+=1
            if len(qs)==3:
                good=all(gcd(N-q,N-r)**10 * P**9 <= (q*r)**10
                         for q,r in combinations(qs,2))
                triple_gcd_checks+=1
                if good:
                    assert (lcm(*(N-q for q in qs))*N*N)**10 >= (N-P)**30 * P**27
                    triple_lcm_checks+=1
        # Loops if and only if q divides N; distinct cycles only
        for i,step in G.items():
            for j in step:
                if i>=j:continue
                a=(N-i)//j
                if i in G[j]:
                    b=(N-j)//i; c=(a-1)//i
                    assert a>1 and b>1 and c>=1 and N==i+j+c*i*j
                    assert (a*b-1)%N==0 and (c*i+1)*(c*j+1)==c*N+1
                    num_cycle2+=1
                    if witness2 is None:witness2=(P,N,i,j,a,b,c)
                for k in G[j]:
                    if k<=i or k==j or i not in G[k]:continue
                    b=(N-j)//k;c=(N-k)//i
                    assert (a*b*c+1)%N==0
                    num_cycle3+=1
                    if min(i,j,k)>P**.80:num_tri80+=1
                    if witness3 is None:witness3=(P,N,i,j,k,a,b,c)
        C=[p for p in I if p<=P**.92]
        # Finite, illustrative H=2, which is larger than the rigorous asymptotic H(P) at these small P
        reachable={}
        seen=set(); n_pairs=0
        for v in C:
            reach={v};
            for _ in range(2):reach |= {j for i in reach for j in G[i]}
            assert len(reach)<=13
            reached=[q for q in reach if q*q>P]
            for q,r in combinations(sorted(reached),2):
                if (q,r) in owners:seen.add(owners[q,r])
            n_pairs+=len(reached)*(len(reached)-1)//2
            reachable[v]=reach
        assert len(seen)<=n_pairs<=len(C)*78
        num_lineage+=len(seen)
        for i,qs in G.items():
            if len(qs)==2:
                q,r=qs
                if q not in reachable or r not in reachable:continue
                if r in reachable[q] or q in reachable[r]:num_reach+=1
                else:num_inactive+=1
        
print('heights rows arcs doubles',num_heights,num_rows,num_arcs,num_double)
print('unordered 2cycles, rooted directed 3cycles, tri80',num_cycle2,num_cycle3,num_tri80)
print('trimmed core .92, H=2 direct reach double rows, no reach double rows, common ancestry all pair-or-triple rows',num_reach,num_inactive,num_lineage)
print('triple rows checked, lcm implications',triple_gcd_checks,triple_lcm_checks)
print('witness2',witness2,'witness3',witness3)
