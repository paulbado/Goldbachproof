from math import isqrt, gcd, log, ceil
from collections import defaultdict
from random import Random

def primes(P):
    z=bytearray(b'\1')*(P+1); z[:2]=b'\0\0'
    for p in range(2,isqrt(P)+1):
        if z[p]: z[p*p::p]=b'\0'*((P-p*p)//p+1)
    return [p for p in range(3,P+1) if z[p]]

rng=Random(621)
ntests=0; nontriv=0
for P in (509,1009,2003,5003,10007):
    ps=primes(P); m=len(ps)
    for K in (5/3,1.68,1.85):
        if K==1.85 and P==10007: continue
        N=2*(ceil(P**K/2)+rng.randrange(5,P//2))
        A=[N-p for p in ps]
        ct=defaultdict(int); paths=defaultdict(list)
        for i,x in enumerate(A):
            for y in A[i:]:
                v=x*y
                if v in ct: paths[v].append((x,y))
                elif P<=5003: paths[v].append((x,y))
                ct[v]+=1 if x==y else 2
        E=sum(c*c for c in ct.values())
        E0=E-2*m*m+m
        assert E0>=0
        # exact elementary bound after orient with M<=sqrt N: <=8 P^3/(N-P) sum_{M>=...}^{sqrt N}1/M
        L=ceil((N-P)/P)
        U=isqrt(N)
        ub=8*P**3/(N-P)*sum(1/M for M in range(L,U+1))
        assert E0<=ub+1e-9
        nb=0
        if P<=5003:
            for pairs in paths.values():
                if len(pairs)>1:
                    for i,(a,d) in enumerate(pairs):
                        for b,c in pairs[i+1:]:
                            assert a*d==b*c and a!=b and a!=c
                            g=gcd(a,b); r,s=a//g,b//g
                            assert c%r==0 and d%s==0 and c//r==d//s
                            g2=gcd(a,c); u,v=a//g2,c//g2
                            assert min(max(r,s),max(u,v))<=U
                            assert min(max(r,s),max(u,v))*P>=N-P
                            nb+=1
        print(P,K,N,m,E0,nb,round(ub,3),round(E0*log(P)**3*N/P**3,6))
        ntests+=1; nontriv+=nb
print('heights:',ntests,'nontriv unordered collisions checked:',nontriv)
