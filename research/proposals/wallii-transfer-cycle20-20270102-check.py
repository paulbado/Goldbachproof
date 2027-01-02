from math import gcd,isqrt
from collections import Counter
from itertools import product

def tau(n): return sum(1+(d*d!=n) for d in range(1,isqrt(n)+1) if n%d==0)
def primes(n): return [q for q in range(2,n+1) if all(q%d for d in range(2,isqrt(q)+1))]
D=49
# Finite variant n<=10^4 gives generous block count M0=6.
for n in range(1,10001):
    original=n; fs=[];d=2
    while d*d<=n:
        while n%d==0:fs.append(d);n//=d
        d+=1
    if n>1:fs.append(n)
    blocks=[1]; big=0
    for p in fs:
        if p>isqrt(D): big+=1;continue
        if blocks[-1]*p>D:blocks.append(1)
        blocks[-1]*=p
    assert all(original%b==0 and b<=D for b in blocks)
    assert tau(original)<=2**big*max(map(tau,blocks))**len(blocks)
print("10000 divisor extraction cases")
for e in range(9):
 for a in range(1,5):
    keys=set()
    for ex in product(range(e+1),repeat=a):
        bins=Counter(sum(1<<i for i,x in enumerate(ex) if x>=j)
                     for j in range(1,e+1))
        key=tuple(bins[i] for i in range(2**a))
        assert sum(key)==e
        assert key not in keys
        keys.add(key)
print("prime-power composition injections exact")
for P in (101,251,1009):
  high=[q for q in primes(P) if q*q>P]
  for Z in range(2,isqrt(P)+1):
    for G in range(2,2*Z+1):
      cnt=sum(gcd(a,b)>G for a in range(Z+1,2*Z+1) for b in range(Z+1,2*Z+1))
      assert cnt*(G-1)<=4*Z*Z
  for h in range(1,100):
    for N in range(2,100,2):
      for q in high:
        if N%q==0:continue
        hits=[z for z in range(isqrt(P)+1,2*isqrt(P)+1) if (N-h*z)%q==0]
        assert len(hits)<=1
print("finite gcd counts and common-prime exclusion passed")
