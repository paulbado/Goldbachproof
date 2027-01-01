"""Exact finite CRT diagnostics; final toy sampling has deliberately nonasymptotic shell."""
from fractions import Fraction as F
from itertools import combinations
from math import gcd, lcm, isqrt, log
import random

def J(p,n):
    return int(n%p==0)

def centered(p,r,n):
    return (J(p,n)-F(1,p))*(J(r,n)-F(1,r))

def pair_cov(p,r,s,t):
    # Complete CRT expectation of each monomial in expanded kernel.
    return (F(1,lcm(p,r,s,t))-F(1,r*lcm(p,s,t))
            -F(1,p*lcm(r,s,t))+F(1,p*r*lcm(s,t)))

def expected_cov(p,r,s,t):
    return F((p-1)*(r-1),p*p*r*r) if {p,r}=={s,t} else F(0)

ps=[3,5,7,11,13,17]
pairs=list(combinations(ps,2))
nres=0
checked=0
for p,r in pairs:
    d=p*r
    for q in range(1,d):
        # Include nonreduced n classes since n=N-h need not be reduced.
        for a in range(q):
            if nres%7==0 or a in (0,1,q-1):
                vals=(a+q*k for k in range(d//gcd(d,q)))
                # evaluate with integer numerator, exact zero
                total=sum((p*J(p,n)-1)*(r*J(r,n)-1) for n in vals)
                assert total==0,(p,r,q,a,total)
                checked+=1
            nres+=1
print("CRT residue queries iterated/checked:",nres,checked)

cov_tests=0
for p,r in pairs:
    for s,t in pairs:
        assert pair_cov(p,r,s,t)==expected_cov(p,r,s,t)
        cov_tests+=1
        if lcm(p,r,s,t)<10000:
            lim=lcm(p,r,s,t)
            u=sum((p*J(p,n)-1)*(r*J(r,n)-1)*J(s,n)*J(t,n) for n in range(lim))
            assert F(u,p*r*lim)==expected_cov(p,r,s,t)
print("exact complete-CRT covariance tests:",cov_tests)
a,b,c,eps=F(2,100),F(5,100),F(53,1000),F(1,100)
C=(a+b)/4-(a*a+a*b+b*b)/3
assert C==F(162,10000)
assert c*c/2+eps*C==F(15665,10000000)
assert F(156,100000)-F(153,100000)>F(3,2)*F(1,60000)
assert 1-eps*F(17,10)/(b-a)>F(4,10)
print("exact shell covariance, mean, positive-density threshold:",float(C),float(c*c/2+eps*C))
for h,ordinary,tilted,lo,sel in [
    (F(26,1000),F(143,100000),F(1592,1000000),F(1585,1000000),F(155,100000)),
    (F(31,1000),F(16275,10000000),F(17895,10000000),F(178,100000),F(174,100000))]:
    assert F(68,1000)*h-h*h/2==ordinary
    assert ordinary+eps*C==tilted
    assert tilted>lo and lo-sel>F(3,2)/60000
# Complete covariance with low multilinear tail: any q lacking p or r.
ntail=0
for p,r in pairs:
    for k in range(1,5):
        for qs in combinations(ps,k):
            if p in qs and r in qs: continue
            d=lcm(*qs)
            v=F(1,lcm(p,r,d))-F(1,r*lcm(p,d))-F(1,p*lcm(r,d))+F(1,p*r*d)
            assert v==0
            ntail+=1
print("exact W constants and low multilinear tail covariance tests:",ntail)


def primes_up_to(x):
    arr=bytearray(b"\x01")*(x+1)
    arr[:2]=b"\x00\x00"
    for p in range(2,isqrt(x)+1):
        if arr[p]:
            arr[p*p:x+1:p]=b"\x00"*(((x-p*p)//p)+1)
    return [p for p in range(2,x+1) if arr[p]]

# Finite toy: broader c=.25, z=5, shell sqrt(P)<pr<=2sqrt(P), because
# asymptotic Delta=(loglog P)^5 is larger than log P at these toy sizes.
P=100003
allp=primes_up_to(P)
assert P in allp
m=len(allp)-1
pr=[p for p in allp if 2<p<=isqrt(P)]
p_small=[p for p in pr if 7<=p<=17]
S=[(p,r) for p in p_small for r in pr if p<r and isqrt(P)<p*r<=2*isqrt(P)]
assert S
# Exact rational proxy logs. They are used for finite identities, not asymptotic constants.
scale=100000
tp={p:int(scale*log(p)/log(P)) for p in pr}
w={(p,r):tp[p]*tp[r] for p,r in S}
big=1
for s in {p for d in S for p in d}: big*=s
Wint=sum(w[p,r]*(big//(p*r)) for p,r in S)
assert Wint>0
N=int(P**(5/3))
N+=N%2
# Use a height in narrow power band; sample independent labels with rough z=5.
Gnum=[Wint]*(P+1)
stars={}
for p,r in S:
    ww=w[p,r]
    for q,v in ((p,ww*(big//r)),(r,ww*(big//p))):
        stars[q]=stars.get(q,0)+v
    d=p*r
    for ell in range(N%d,P+1,d):
        Gnum[ell]+=ww*big
for q,v in stars.items():
    for ell in range(N%q,P+1,q):
        Gnum[ell]-=v
Z=[ell for ell in range(3,P+1) if ell%2 and ell%3]
Fnum={ell:100*Wint+Gnum[ell] for ell in Z}
assert min(Fnum.values())>0
Ftotal=sum(Fnum.values())
assert max(Fnum.values())*m <= Ftotal
# Verify signed expansion matches exactly direct Fraction on random rows.
rng=random.Random(2027010103)
for ell in rng.sample(Z,100):
    n=N-ell
    exact=sum(w[p,r]*centered(p,r,n) for p,r in S)
    assert F(Gnum[ell],big)==exact
    direct_negative=sum(v for q,v in stars.items() if n%q==0)
    assert Gnum[ell]>=-direct_negative
Dtest=[(p,r) for p in pr if p**4<=P for r in pr if p<r and p*r>isqrt(P)]
H=[0]*(P+1)
for p,r in Dtest:
    d=p*r
    for ell in range(N%d,P+1,d):
        H[ell]+=tp[p]*tp[r]
expected=F(sum(Fnum[ell]*H[ell] for ell in Z),Ftotal*scale*scale)
A=[ell for ell in Z if rng.random()<m*Fnum[ell]/Ftotal]
initial=len(A)
if len(A)>m:
    A=A[:m]
elif len(A)<m:
    unused=iter(sorted(set(Z)-set(A)))
    while len(A)<m:A.append(next(unused))
assert len(A)==m and len(set(A))==m
assert all(ell%2 and ell%3 for ell in A)
observed=F(sum(H[ell] for ell in A),m*scale*scale)
base=F(sum(H[ell] for ell in Z),len(Z)*scale*scale)
delta=F(sum(w[p,r] for p,r in S),scale*scale)
print("toy P,N,|S|,|Z|,m,pre-round sample:",P,N,len(S),len(Z),m,initial)
print("toy expected tilted, observed, rough base, total shell proxy mass:",
      float(expected),float(observed),float(base),float(delta))
print("ALL PASS (no finite claim of asymptotic near-BV)")
