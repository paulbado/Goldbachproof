from fractions import Fraction as F
from random import Random
from itertools import combinations
from math import gcd, comb
R=Random(2027010221)
g=F(1,10000); c=F(1,2000000); B=F(15,1000); a=F(55,100); b=F(575,1000); theta=F(14,1000); eta=F(9,100000)
assert B+theta/4+a+3*b/4==F(3999,4000)<1
assert B+b<1 and eta<g and eta+a+B<1
assert F(68,100)-2*c==F(679999,1000000)
assert F(18,100)/g==1800
# Check exact finite residual implication for random proper colored graphs.
graphs=0
for _ in range(300):
    X,Y=R.randrange(4,10),R.randrange(4,20); t=R.randrange(2,5)
    M={(i,j) for i in range(X) for j in range(Y) if R.random()<.7}
    # proper cyclic colors, randomized subset
    q=max(X,Y)+R.randrange(4)
    for A in combinations(range(X),4):
        cols=[j for j in range(Y) if all((i,j) in M for i in A)]
        chosen=[]; colors=set()
        for j in cols:
            new={(i+j)%q for i in A}
            if not(colors & new): chosen.append(j);colors |= new
        assert len(chosen)>= (len(cols)+12)//13
        if len(cols)>13*(t-1): assert len(chosen)>=t
    graphs+=1
# Synthetic exact common divisor with private high and rough factors; no prime-label claim.
primes=[p for p in range(3,3000,2) if all(p%d for d in range(3,int(p**.5)+1,2))]
pairs=0
for _ in range(200):
    q,b=primes[1],primes[0]**R.randrange(1,4)
    pp=R.sample(primes[10:30],6); hh=R.sample(primes[100:],12)
    values=[q*b*pp[j]**R.randrange(1,4)*hh[2*j]*hh[2*j+1] for j in range(6)]
    N=max(values)+3
    assert N%2==0 and all((N-n)%2==1 for n in values)
    for x,y in combinations(values,2):
        assert gcd(x,y)==q*b
        assert gcd(x//(q*b),y//(q*b))==1
        assert (x-y)%(2*q*b)==0
        pairs+=1
print("PASS",graphs,"random properly colored finite graphs,",pairs,"synthetic exact-gcd pairs; rational exponent margins")
assert F(815,10000)-F(9,1595)-F(1,20)>F(25,1000)
assert F(2,1000)+F(66,1000)/4+F(55,100)+3*F(575,1000)/4==F(3999,4000)
assert F(99,100000)<F(1,1000)
assert F(99,100000)+F(55,100)+F(2,100)<1
print("PASS optimized fixed-parameter margins")
