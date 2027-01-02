from fractions import Fraction as F
from itertools import combinations
from math import comb,gcd
import random

for beta,k,theta in [(F(3,100),4,F(74,1000)),(F(5,100),5,F(23,1000)),(F(6,100),5,F(59,1000)),(F(65,1000),5,F(78,1000))]:
    a=(F(42,25)-beta)/3
    b=(F(59,50)-beta)/2
    assert theta<k-k*a-(k-1)*b
    assert b<1
    assert 2-b-2*a>0
assert F(815,10000)**4*F(55,100)**2*F(575,1000)**2/4>F(1,10**6)
assert 3*(2-F(167,100))>F(835,1000)
rng=random.Random(18)
tests=0;packed=0
# proper coloring (sum mod n), tested on sampled bipartite role graphs
for k,t in [(2,3),(3,3),(4,3),(5,4)]:
    for _ in range(40):
        X=k+2;Y=30;M=Y+X
        edges={(a,b):(a+b)%M for a in range(X) for b in range(Y) if rng.random()<.78}
        while True:
            found=None
            for left in combinations(range(X),k):
                neigh=[b for b in range(Y) if all((a,b) in edges for a in left)]
                used=set(); cols=[]
                for b in neigh:
                    cc={edges[a,b] for a in left}
                    assert len(cc)==k
                    if not cc&used:
                        used|=cc;cols.append(b)
                        if len(cols)==t:
                            found=(left,cols);break
                if found:break
                assert len(neigh)<=(1+k*(k-1))*(t-1)
            if not found:break
            ll,rr=found; es=[(a,b) for a in ll for b in rr]
            assert len({edges[e] for e in es})==k*t
            for e in es: del edges[e]
            packed+=k*t
        E=len(edges)
        assert sum(comb(sum((a,b) in edges for a in range(X)),k) for b in range(Y))<=(1+k*(k-1))*(t-1)*comb(X,k)
        if E>4*k*Y:
            assert E**k<=4**k*(1+k*(k-1))*t*X**k*Y**(k-1)
        tests+=1
print("exact exponents; proper-colored systems",tests,"packed edges",packed)

# Exact minor identities on synthetic privately colored low-cofactor matrices.
def primes(n):
    out=[]
    for x in range(2,n+1):
        if all(x%p for p in out if p*p<=x):out.append(x)
    return out
colors=[p for p in primes(1000) if p>200]
minors=0
for k,t in [(4,8),(5,10)]:
    cols=colors[:k*t]
    u=[[cols[a*t+b]*rng.choice([1,3,5,9,15,21]) for b in range(t)] for a in range(k)]
    for a,c in combinations(range(k),2):
        for b,d in combinations(range(t),2):
            det=u[a][b]*u[c][d]-u[a][d]*u[c][b]
            assert det
            assert gcd(det,cols[a*t+b]*cols[c*t+d]*cols[a*t+d]*cols[c*t+b])==1
            minors+=1
print("synthetic private-color minors",minors)
