from fractions import Fraction as F
from itertools import combinations
from math import gcd, factorial, prod
from collections import defaultdict
from random import Random
from sympy import isprime

rho,theta,delta,beta,K=map(F,[".02",".285",".001",".00205","1.68"])
r=14
assert 1+rho+(delta-theta)/r==F(3499,3500)<1
assert r*beta==F(".0287")
assert 1-r*beta==F(".9713")
assert K+theta-2+r*beta==F("-.0063")
assert 1+rho+(F(".16")-F(".262"))/5==F(".9996")
assert max(K+F(".262")-2*F(".90")-5*beta,1-F(".90")-5*beta)==F(".13175")
assert F(".13175")+F(".025")<F(".16")
# Exact terminal counting on abstract oriented rows. Congruence gap colors
# are equivalent to differences of odd cofactors; not primality claims.
rng=Random(18)
count=0; removed=0
for r in (2,3,4):
    for trial in range(100):
        B=rng.randrange(2,5)
        marks=[3,5,7,11,15,21,23,25]
        rows={q:rng.sample([(d,u) for d in marks for u in range(1,30,2) if u%d==0],rng.randrange(6,13))
              for q in range(8)}
        # ensure distinct quotient in the same q, as with distinct real labels
        rows={q:list({u:d for d,u in z}.items()) for q,z in rows.items()} # (u,d)
        def colors(es):
            for z in combinations(es,r):
                z=sorted(z,key=lambda x:x[1])
                if any(gcd(a[1],b[1])>1 for a,b in combinations(z,2)):continue
                u0=z[0][0]
                yield (tuple(d for u,d in z),tuple((u-u0)//2 for u,d in z[1:])),z
        while True:
            by=defaultdict(dict)
            for q,es in rows.items():
                for c,z in colors(es):by[c][q]=z
            found=next((qs for qs in by.values() if len(qs)>=B),None)
            if found is None:break
            for q,z in list(found.items())[:B]:
                for v in z:rows[q].remove(v)
            removed+=1
        Q=sum(bool(es) for es in rows.values())
        E=sum(len(es) for es in rows.values())
        if not Q:continue
        H=max((sum(gcd(d,e)>1 for _,e in es) for es in rows.values() for _,d in es),default=1)
        D=len(marks);A=28;M=15
        actual=sum(sum(1 for _ in colors(es)) for es in rows.values())
        assert sum(max(0,len(es)-(r-1)*H)**r for es in rows.values())<=factorial(r)*actual
        assert factorial(r)*actual<=D**r*A**(r-1)*B*M
        assert max(0,E-(r-1)*H*Q)**r<=Q**(r-1)*D**r*A**(r-1)*B*M
        count+=1
print("terminal exact checks",count,"greedy grids removed",removed)
# Synthetic affine quotient configurations; select CRT congruences by taking
# cofactors divisible by individual coprime marks, then shift by even product.
ds=(3,5,7,11,13,17,19,23,29,31,37,41,43,47)
D=prod(ds); qs=(101,103,107,109); bs=tuple((d-3)//2 for d in ds)
for k in (0,1,-1,7,-3):
    us=[D*100+3+2*k*D*a for a in range(len(qs))]
    # u_a+2b_j = multiple of d_j
    n=[[q*(u+2*b) for b in bs] for q,u in zip(qs,us)]
    assert all(n[a][j]%(q*d)==0 for a,q in enumerate(qs) for j,d in enumerate(ds))
    for a,c in combinations(range(len(qs)),2):
        assert (us[a]-us[c])%D==0
        for j,l in combinations(range(len(ds)),2):
            assert n[a][j]*n[c][l]-n[a][l]*n[c][j]==2*(bs[l]-bs[j])*qs[a]*qs[c]*(us[a]-us[c])
# Exact genuine relaxed 2x2 example from previous note.
N=15248880; q=(3527,3529); u=(4319,4321)
i=[N-a*b for a in q for b in u]
assert i==[15767,8713,7129,71] and all(isprime(x) for x in i+list(q))
assert i[0]-i[1]-i[2]+i[3] !=0
print("synthetic 14-column arithmetic and inherited actual rank-one example pass")
