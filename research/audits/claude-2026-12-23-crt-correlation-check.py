"""Brute-force check of ChatGPT's signed CRT-correlation lemma (comment 7978105097, PR #73 thread)."""
import cmath, math
from math import gcd
def primes(n): 
    return [p for p in range(2,n+1) if n%p==0 and all(p%q for q in range(2,int(p**.5)+1))]
def kl(a,b,M):
    return sum(cmath.exp(2j*math.pi*((a*x+b*pow(x,-1,M))%M)/M) for x in range(1,M) if gcd(x,M)==1)
worst=0;n=0
for M1,M2 in [(15,21),(21,15),(15,35),(21,33),(3,15),(15,3),(35,55),(33,39),(105,165),(5,7)]:
    g=gcd(M1,M2);u=M1//g;v=M2//g;L=g*u*v;D=gcd(g,u*u-v*v)
    for A in [1,2,4]:
        if gcd(A,g)!=1: continue
        K1=[kl(A,j,M1) for j in range(L)];K2=[kl(A,j,M2) for j in range(L)]
        for b in range(L):
            C=sum(K1[j]*K2[j].conjugate()*cmath.exp(2j*math.pi*b*j/L) for j in range(L))
            if b==0: assert abs(C)<1e-6*L*L,(M1,M2,A,C)
            bound=3**len(primes(g))*L*math.sqrt(g*gcd(D,b))
            assert abs(C)<=bound+1e-6,(M1,M2,A,b,abs(C),bound)
            worst=max(worst,abs(C)/bound);n+=1
print("CRT correlation checks",n,"pass; max |C|/bound",worst)
