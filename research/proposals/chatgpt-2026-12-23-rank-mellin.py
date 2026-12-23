from fractions import Fraction as F
from math import isqrt
from random import Random
assert __debug__
v=F(2,3)+F(155,100000)
assert v-4*(F(1,2)-F(33,100))<-F(11,1000)
assert F(33,100)/14-F(9,4*14*8)>F(348,100000)
assert F(345,100000)-F(155,100000)>F(180,100000)>F(145,100000)>F(14,10000)
assert min((F(3,2)-v)/6,F(1,2)/6,F(1,10)/9)>F(1,100)
assert F(3,35)>F(8,100)
assert F(105,100)**2<F(195,100) and F(195,100)**2>2*F(105,100)
rng=Random(2302)
M=70000
prime=bytearray([1])*(M+1)
prime[0:2]=bytes(2)
for p in range(2,isqrt(M)+1):
    if prime[p]: prime[p*p::p]=bytes((M-p*p)//p+1)
tests=0
for P in [101,211,503]:
    p=max(t for t in range(2,P) if prime[t])
    X=round(P**(5/3))
    qs=[q for q in range(P,4*P) if prime[q] and q**15>P**16 and q**6<=P**7]
    for _ in range(25):
        j=rng.randrange(p)
        rows=[l for l in range(3,P+1) if prime[l] and rng.randrange(2)]
        heights=[n for n in range(X,2*X+1) if not n%2 and n%p==j]
        raw={(n,l,q) for n in heights for l in rows for q in qs if (n-l)%q==0}
        switched={(l+q*u,l,q) for l in rows for q in qs for u in range(1,2*X//q+1,2)
                  if X<=l+q*u<=2*X and (j-l-q*u)%p==0}
        assert raw==switched
        assert len({(n,l) for n,l,q in raw})==len(raw)
        tests+=1
print(tests,'exact switched incidence checks passed')
# Stress the stronger shared-row conclusion on small ranks. The comparison
# at these sizes uses only existence. It cannot test the asymptotic constant.
from bisect import bisect_left
from itertools import combinations

for P in [101,211,503,997,1999]:
    p=max(t for t in range(2,P) if prime[t])
    X=int(P**(5/3))
    assert X**3<P**5<(X+1)**3
    end=int(2*P**(5/3))
    assert end**3<8*P**5<(end+1)**3
    qs=[q for q in range(P,4*P) if prime[q] and q**15>P**16 and q**6<=P**7]
    rows=[l for l in range(3,P+1) if prime[l]]
    assert max(qs)<4*P and (4*P)**6>P**7
    hits=0
    assert 98**5000*P**7<100**5000
    assert end//min(qs)<p
    for _ in range(10):
        j=rng.randrange(p)
        first=X+1+(j-X-1)%p
        if first%2: first+=p
        masks={n:0 for n in range(first,end+1,2*p)}
        for q in qs:
            for i,l in enumerate(rows):
                u=((j-l)*pow(q,-1,p))%p
                if not u%2: u+=p
                n=l+q*u
                if n in masks: masks[n] |= 1<<i
        good=[n for n in masks if masks[n].bit_count()*50>=len(rows)]
        pairs=[(a,b) for a,b in combinations(masks,2) if
               (masks[a]&masks[b]).bit_count()*500>=len(rows)]
        for Z in (X+1,3*X//2,end):
            count=0
            for a,b in pairs:
                idx=bisect_left(good,a*b/Z)
                for c in good[max(0,idx-3):idx+3]:
                    if c!=a and c!=b and (abs(a*b-Z*c)*100<=98*P*c or abs(a*b-Z*c)<P*c and abs(a*b-Z*c)**5000<=P**4993*c**5000):
                        count+=1
                        break
                if count: break
            if count: hits+=1
            else:
                assert all(abs(a*b-Z*c)**5000>P**4993*c**5000 for a,b in pairs for c in good if c not in (a,b))
                if (P,p,j,Z)==(101,97,53,3285):
                    assert min((abs(F(a*b,c)-Z),a,b,c) for a,b in pairs for c in good if c not in (a,b))==(abs(F(2672*3642,3060)-3285),2672,3642,3060)
                print("no triple",P,p,j,Z,len(pairs),len(good))
    print('P',P,'sampled class-target pairs with a shared-row triple',hits,'/30')
