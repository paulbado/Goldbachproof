"""Finite exact certificates; no numerical assertion about actual prime asymptotics."""
from fractions import Fraction as F
from math import gcd,lcm
from itertools import combinations
import random
K=F('1.6687'); alpha=F('1.42'); a=F('.001')
rows=[('.068','.026','.00146760','.0014674'),('.071','.0248','.00149250','.0014923'),('.071','.0247','.00148770','.0014875'),('.071','.0186','.00117730','.0011771'),('.071','.0187','.00118270','.0011825'),('.071','.01855','.00117460','.0011744'),('.071','.02465','.00148530','.0014851')]
for c,h,T,end in rows:
    c,h,T,end=map(F,(c,h,T,end))
    mu=c*h-h*h/2
    I=h*(6*c*c+6*c*c*h-8*c**3-2*h*h-h**3)/24
    L=mu+alpha*(I-a**3/6); fm=1+alpha*(K*K/4+mu)
    assert 1-alpha*c*K>F('.83') and fm<F('1.992')
    assert L-T>F('.00000020') and T>end
    assert (L-T)/F('.7')>F(1,4000000)
    assert 1-2*c*K>F('.76') and 1+2*(K*K/4+mu)<F('2.396')
    print(float(c),float(h),float(mu),float(L),float(fm),float(mu+2*(I-a**3/6)))
# Conditional CRT with rough restrictions (2,3) and eligible tilt primes >=5.
ct=0
for p,r in [(5,7),(5,11),(7,11)]:
    for q in range(1,32):
        if q%(p*r)==0: continue
        M=lcm(p,r,q,6)
        for rr in range(q):
            if gcd(rr,q)>1: continue
            labels=[ell for ell in range(rr,M,q) if gcd(ell,6)==1]
            for N in (0,1,2,5,11,18):
                total=sum(((p*(int((N-ell)%p==0))-1)*(r*int((N-ell)%r==0)-1) for ell in labels))
                assert total==0,(q,p,r,N,rr,total)
                ct+=1
print('rough conditional CRT exact zeros',ct)
# Complete-period covariance of a centered pair and uncentered pair.
cov=0
for d in combinations([5,7,11,13],2):
    for e in combinations([5,7,11,13],2):
        p,r=d; x,y=e; M=lcm(p,r,x,y)
        num=sum((p*int(n%p==0)-1)*(r*int(n%r==0)-1)*int(n%x==0)*int(n%y==0) for n in range(M))
        result=F(num,M*p*r)
        expected=F((p-1)*(r-1),p*p*r*r) if d==e else F(0)
        assert result==expected
        cov+=1
print('pair covariance checks',cov)
# One-sided exact deletion, with a harmless finite toy density and broadened angular region.
random.seed(270101)
P=30007; m=3000; m1=3400
Z=[n for n in range(P//5,P+1) if gcd(n,30)==1]
assert len(Z)>m1
# Toy weights use mild rational periodic perturbation on small prime pair, not asymptotic regime.
N=215454242
a=[F(1)+F(1,5)*(int((N-l)%7==0)-F(1,7))*(int((N-l)%11==0)-F(1,11)) for l in Z]
tot=sum(a); probs=[F(m1)*x/tot for x in a]
assert max(probs)<1
S=[l for l,p in zip(Z,probs) if random.random()<float(p)]
assert len(S)>=m
R=set(S[:m]); S=set(S)
checks=0
for q in range(1,151):
    old=[0]*q; new=[0]*q
    for n in S:old[n%q]+=1
    for n in R:new[n%q]+=1
    assert all(x<=y for x,y in zip(new,old)); checks+=q
assert len(R)==m and all(gcd(n,30)==1 for n in R)
print('toy exact unit labels',m,'from oversample',len(S),'AP monotonic checks',checks)
