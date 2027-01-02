from math import gcd, isqrt
from itertools import combinations
from fractions import Fraction as F
from random import Random
h,beta,rho,gamma=F(2,3),F(41,20000),F(1,50),F(1,10**8)
assert max(1-gamma,rho+F(1,2),1+rho-beta-h/2)<1
def primes(n):
    s=bytearray(b'\1')*(n+1);s[:2]=b'\0\0'
    for p in range(2,isqrt(n)+1):
        if s[p]:s[p*p:n+1:p]=b'\0'*((n-p*p)//p+1)
    return [i for i in range(3,n+1,2) if s[i]]
rng=Random(121); count=packed=0
for P in [503,1009,2003]:
    ps=primes(P)
    for _ in range(15):
        N=2*rng.randrange(P**5//P**3,2*P**2)
        qs=[q for q in ps if q>isqrt(P) and q<4*isqrt(P)]
        ds=[3,5,7,9,11,13,15,21,25,27,35]
        G={}
        for i in ps:
            qd=[(q,d) for q in qs if (N-i)%q==0 for d in ds if (N-i)%d==0]
            if qd:
                q,d=rng.choice(qd);G.setdefault(q,{}).setdefault(d,[]).append(i)
        for q,Fib in G.items():
            for d,labels in Fib.items():
                for i in labels:
                    bad=sum(len(js) for e,js in Fib.items() if gcd(e,d)>1)-1
                    assert bad<=sum(1+P//(2*q*p) for p in ps if d%p==0)
        while True:
            found=None
            for q,r in combinations(G,2):
                for d,e in combinations(set(G[q])&set(G[r]),2):
                    if gcd(d,e)==1 and all(G[a][b] for a,b in [(q,d),(q,e),(r,d),(r,e)]):
                        found=(q,r,d,e);break
                if found:break
            if not found:break
            q,r,d,e=found
            x,y,z,t=[G[a][b].pop() for a,b in [(q,d),(q,e),(r,d),(r,e)]]
            assert len({x,y,z,t})==4 and x+t-y-z!=0
            assert ((N-x)*(N-t)-(N-y)*(N-z))%(q*r*d*e)==0
            packed+=1
        es=[sum(map(len,f.values())) for f in G.values()]
        E=sum(es)
        if E:
            M=max(len(xs) for f in G.values() for xs in f.values())
            H=max(sum(len(js) for e,js in f.items() if gcd(e,d)>1)-1 for f in G.values() for d,xs in f.items() if xs)
            D=len({d for f in G.values() for d,xs in f.items() if xs})
            assert F(E*E,len(es))-(1+H)*E<=D*(D-1)*M*M
            count+=1
print('actual relaxed terminal systems',count,'coprime rectangles',packed)
