"""Exact checks of parameter certificates and finite rectangular counts. Not analytic proof."""
from fractions import Fraction as F
from random import Random
from math import ceil, floor, gcd, isqrt
from collections import Counter
rng=Random(20261222)
K=F(5,3)
# K,alpha,gamma,a,b,r; prime mean conditions
prime_cases=[
(K,F(1),F(27,100),F(1271,1000),F(1278,1000),100),
(K,F(101,100),F(218,1000),F(1229,1000),F(1231,1000),7),
(F(237,100),F(1),F(68,100),F(1681,1000),F(1688,1000),3)]
for k,A,g,a,b,r in prime_cases:
    assert max(1,A+g,k-A,k/2)<a<b<k-g
    assert k-g/2-b>A*(r+1)/(4*r)+r*(A-1)/2
    assert 2*k-g-2*a<A
    assert k-g-A>0
    print('prime margin',k,A,k-g/2-b-A*(r+1)/(4*r)-r*(A-1)/2,'gap',k-g-A)
beta=F(1,100); A=1+beta; g=F(195,1000); a=F(1206,1000); b=F(1208,1000);r=7
s=K-g-b
assert A+g<a<b<K-g and s>beta
assert s+g/3>A*(r+1)/(4*r)+r*(A-1)/2 and s>A/(2*r)
assert (b-a)/b>F(1,1000)
assert (F(1278,1000)-F(1271,1000))/F(1278,1000)>F(5,1000)
print('composite margin',s+g/3-A*(r+1)/(4*r)-r*(A-1)/2,'gap',K-g-A)
assert K/3-F(1,6)==F(7,18)
assert F(11,24)-F(7,18)==F(5,72)
assert 2*K/5-(1+beta)/4==F(5,12)-beta/4
def prime(n):
    return n>=2 and all(n%d for d in range(2,isqrt(n)+1))
def oddints(lo,hi):
    lo=ceil(lo);hi=floor(hi)
    if lo%2==0:lo+=1
    return range(lo,hi+1,2)
checks=0; segment_checks=0; overlap_checks=0
for P in [53,101,211,389]:
    p=max(x for x in range(3,P) if prime(x))
    ell=[x for x in range(3,P+1,2) if prime(x)]
    for rr in [None,3,5,7]:
      M=p*(rr or 1)
      for _ in range(12):
        V=rng.randrange(P*P//2,P*P)
        Y=rng.randrange(P,max(P+1,V//2))
        Q=rng.randrange(max(P+1,M+1),max(P+2,M+2)+P)
        width=rng.randrange(1,max(2,Q*Y//(8*V)))
        j=rng.randrange(M)
        exact=inner=outer=nonunit=nonunit_bound=0
        overlaps=Counter()
        for R in range(Q,2*Q,width):
          D=width
          inn=list(oddints(F(V,R),F(V+Y-P,R+D)))
          out=list(oddints(F(V-P,R+D),F(V+Y,R)))
          qs=[q for q in range(R,min(R+D,2*Q)) if prime(q)]
          for u in out:overlaps[u]+=1
          for q in qs:
            for l in ell:
              true=set(oddints(F(V-l,q),F(V+Y-l,q)))
              assert set(inn)<=true<=set(out)
              checks+=1
              congr=lambda u:(l+q*u-j)%M==0
              exact+=sum(congr(u) for u in true)
              inner+=sum(congr(u) for u in inn)
              outer+=sum(congr(u) for u in out)
              if rr:
                nonunit+=sum(congr(u) and u%rr==0 and u%p!=0 for u in true)
          if rr:
            nonunit_bound+=sum(l%rr==j%rr for l in ell)*sum(u%rr==0 for u in out)*(1+D//p)
        assert inner<=exact<=outer
        if rr:assert nonunit<=nonunit_bound
        # At most O(Y Q/(V width)+1) outer intervals can cover any fixed u.
        # Exact bound: R satisfying R <= (V+Y)/u and R >= (V-P)/u-width.
        for u,ct in overlaps.items():
            assert ct<=floor((F(Y+P,u)+width)/width)+1
            overlap_checks+=1
        segment_checks+=1
print('rectangles',checks,'segments',segment_checks,'overlap checks',overlap_checks)
