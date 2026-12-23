"""Check rational powers and finite moving-cutoff incidence identities."""
from fractions import Fraction as F
from math import isqrt
from collections import Counter
from random import Random
from bisect import bisect_right
bands=[(1668,650),(1690,660),(1710,666),(1750,690),(1800,720),(1850,750),
       (1900,780),(1950,810),(2000,840),(2025,850),(2050,875),(2075,910),
       (2100,940),(2125,965),(2150,980),(2170,990)]
lo=F(5,3)
peak=F(0)
for end,m in bands:
    peak=max(peak,F(m,1000)/lo)
    if end==1668:assert peak==F(39,100)
    if end==2000:assert peak==F(28,65)
    lo=F(end,1000)
assert peak==F(196,425)
assert F(4,1000)-(F(1001,1000)*F(2001,2000)-F(999,1000))>F(14,10000)
assert (1+F(3,5)*F(217,100))*F(4,10000)<F(1,1000)

def sieve(y):
    a=bytearray([1])*(y+1)
    a[:2]=bytes(2)
    for i in range(2,isqrt(y)+1):
        if a[i]:a[i*i::i]=bytes((y-i*i)//i+1)
    return [i for i in range(y+1) if a[i]]
pr=sieve(8000)
lpf=[1]*8001
for q in pr:
    for i in range(q,8001,q):lpf[i]=q
checks=0
for N in range(300,8001,2):
    labels=[l for l in pr if 2<l and l**5<=N**3]
    for p in range(10,labels[-1]+1):
        if p**217<N**100:continue
        upper=(1001*p+999)//1000
        # A rounded anchor for the transfer inequality only.
        big=sum(lpf[N-l]>upper for l in pr[1:bisect_right(pr,upper)])
        small=sum(lpf[N-l]*1000>1001*p for l in labels if l*1000<=999*p)
        removed=bisect_right(pr,upper)-bisect_right(pr,999*p//1000)
        assert small>=big-removed
        checks+=1
print('rounded transfer tests',checks)
rng=Random(951)
tests=0
for Y in (53,101,149,251,401):
    ranks=[p for p in pr if Y<=p<=2*Y]
    for j in range(100):
        E=rng.sample(range(2,Y*Y,2),int(Y**.65)+j%11)
        a=[max(Counter(n%p for n in E).values()) for p in ranks]
        assert sum(b*(b-1) for b in a)<=len(E)*(len(E)-1)
        tests+=1
print('adversarial residue tests',tests)
