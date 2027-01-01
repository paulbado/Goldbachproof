from fractions import Fraction as F
from math import isqrt, log, sqrt
from itertools import combinations, product
import random

def integ(a,b,A,B): return A*(b*b-a*a)/2+B*(b-a)
area2=integ(F(1,4),F(1,3),F(2),F(-1,2))+integ(F(1,3),F(1,2),F(1,2),F(0))
area3=integ(F(1,4),F(1,3),F(2,3),F(-1,6))
assert area2==F(1,24) and area3==F(1,432)
delta=F(1,315)
def c(d): return (d/F(35)-F(9,2)*d*d)/8
assert c(delta)==F(1,176400)
target=F(4911,100000)
assert area2 < target and area3 < target
# theta=1-sqrt(.05356) bracket, direct ideal area formula exactly
A=lambda t: F(1,16)-(1-t)**2/4
assert A(F(76856,100000))<target<A(F(76857,100000))
print('areas (k2 k3)',area2,area3,'Maynard optimum',c(delta),'ideal threshold',1-sqrt(float(4*(F(1,16)-target))))
print('conditional Pouly maximum',F(1,2*6105*19926),float(F(1,2*6105*19926)))

def primes(n):
    a=bytearray(b'\x01')*(n+1); a[:2]=b'\0\0'
    for i in range(2,isqrt(n)+1):
        if a[i]: a[i*i:n+1:i]=b'\0'*((n-i*i)//i+1)
    return [i for i in range(2,n+1) if a[i]]

def ok(caps,p,r):
    ordered=sorted(caps,reverse=True)
    return ordered[0]>=p*r or (ordered[0]>=r and ordered[1]>=p)

rng=random.Random(42)
ps=primes(60)
neg=pos=0
for p,r in combinations(ps,2):
  for k in (2,3,4):
    rpow=r**k; prpow=p**k*r
    T=max(rpow,prpow)
    for Q in sorted({rpow-1,rpow,rpow+1,prpow-1,prpow,prpow+1,T-1,T,T+1,T*2}):
      compatible=Q>=T
      if Q<rpow:
        # equal splitting real caps all Q^(1/k) cannot contain r
        assert Q<r**k; neg+=1; continue
      if not compatible:
        assert Q<prpow
        for j in range(1,100):
          v=F(p)-F(1,2**j)
          last=F(Q)/v**(k-1)
          if last < p*r:
            caps=[v]*(k-1)+[last]
            assert all(x>1 for x in caps)
            assert not ok(caps,p,r)
            neg+=1
            break
        else: raise AssertionError('witness not found')
      else:
        # rational random split; product Q by construction
        for _ in range(20):
          caps=[]; left=F(Q)
          for _ in range(k-1):
            v=1+(left-1)*F(rng.randrange(1,500),500)
            caps.append(v); left/=v
          caps.append(left)
          assert all(v>1 for v in caps)
          assert ok(caps,p,r); pos+=1
print('finite incompatible certificates',neg,'compatible rational-split diagnostics',pos)

def floor_power(P,a,b):
    n=P**a; lo=0; hi=P**(a//b+1)
    while lo+1<hi:
        mid=(lo+hi)//2
        if mid**b<=n: lo=mid
        else: hi=mid
    return lo
for P in (10007,1000003,100000007):
    pp=primes(isqrt(P)); L=log(P)
    cases=[(2,4,7),(2,3,5),(2,2,3),(2,1,1),(3,3,5),(3,66,107),(3,5,8),(3,9,10),(3,1,1),(4,1,1)]
    Qs=[floor_power(P,a,b) for k,a,b in cases]
    counts=[0]*len(cases); mass=[0.]*len(cases); tot=0; tm=0.
    W={p:log(p)/((p-1)*L) for p in pp}
    for p,r in combinations(pp,2):
        if (p*r)**2<=P: continue
        tot+=1; weight=W[p]*W[r]; tm+=weight
        for i,((k,a,b),Q) in enumerate(zip(cases,Qs)):
            if max(r**k,p**k*r)<=Q:
                counts[i]+=1; mass[i]+=weight
                assert F(a,b)>F(k*k,2*(2*k-1))
    assert all(counts[i]==0 for i in (0,1,2,4,5,6,7,9))
    print('P',P,'all pairs',tot,'harmonic total',round(tm,8),'k2-level1',counts[3],round(mass[3],8),'k3-level1',counts[8],round(mass[8],8))
