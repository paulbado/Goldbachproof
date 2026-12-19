"""Finite exact identities for centered products and their differences."""
from fractions import Fraction as F
from itertools import combinations
from math import prod
if not __debug__:
    raise RuntimeError('Enable assertions')
ps=(3,5,7,11)
ds=[g for j in range(5) for g in combinations(ps,j)]
N=prod(ps)
def z(g,x):
    return prod(F(int(x%p==0))-F(1,p) for p in g)
def subs(g):
    return [e for e in ds if all(p in g for p in e)]
ys={g:[z(g,x) for x in range(N)] for g in ds}
G=[(x*x+7*x+2)%13-6 for x in range(N)]
X={g:prod(g)*sum(G[x] for x in range(0,N,prod(g)))+23 for g in ds}
delta={g:sum((-1)**(len(g)-len(e))*X[e] for e in subs(g)) for g in ds}
for g in ds:
    assert sum(delta[e] for e in subs(g))==X[g]
    if g:
        assert sum(v*w for v,w in zip(G,ys[g]))==F(delta[g],prod(g))
    for h in ds:
        moment=sum(v*w for v,w in zip(ys[g],ys[h]))
        expect=N*prod(F(p-1,p*p) for p in g) if g==h else 0
        assert moment==expect
for p in ps:
    assert 1+F(4,p)+F(1,p)+F(3,p*p)<=1+F(8,p)
print('All exact finite identities passed.')
