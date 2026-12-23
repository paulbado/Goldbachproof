"""Finite stress tests, standard library only. Run with assertions enabled."""
from random import Random
from collections import Counter
from fractions import Fraction as F
from math import isqrt, prod, log
assert __debug__
R=Random(901223)
D=21000000
d=D//1000
e=1  # larger safety margin than d/100000
cnt=Counter()
def trial(v,atoms):
    K=D+v
    S=sum(atoms)
    b=K-S
    assert min(atoms)>0 and 2*max(atoms)<=v+2*e
    assert b>=d
    sums={0:[]}
    for m in atoms:
        for a,A in list(sums.items()):sums.setdefault(a+m,A+[m])
    X=min(a for a in sums if 2*a>=S)
    Y=S-X
    V=v+3*e
    U=D-v//4-10*e
    W=K-U
    if Y>=V: cnt['ordinary']+=1;return
    if X<=U: cnt['cofactor']+=1;return
    A=sums[X]
    M=max(A)
    assert min(A)>=X-Y>D//20
    assert len(A)>=3
    if X>=W: assert X-M<=Y and K-X<=U;cnt['transfer']+=1;return
    if Y+M>=W: assert K-Y-M<=U;cnt['switch']+=1;return
    if len(A)>=4:
        a=sum(sorted(A)[:2])
        assert W<=Y+a and 100*a<45*D
        assert 100*min(Y,K-Y-a)>54*D
        cnt['packet']+=1;return
    z=max(3*Y+4*b,3*Y+4*M,3*X+M)
    if z<=4*v+100*e:
        assert abs(b-2*D//7)<1000*e
        cnt['resonance']+=1
    else:cnt['localized']+=1
for _ in range(25000):
    v=4*R.randint(3500000,3750000)
    t=R.randint(D//2+d,v-5*e)
    u=R.randint(v+5*e,min(D-d,D+v-t-d))
    A=[]
    for p in (t,u):
        while p>v//2:
            m=R.randint(D//100,v//2)
            A.append(m)
            p-=m
        A.append(p)
    trial(v,A)
for i in range(500):
    trial(15000000,[6000000-i]*5)
    trial(15000000,[4500000-i]*7)
assert min(cnt['localized'],cnt['packet'],cnt['resonance'])>0
print('partitions',sum(cnt.values()),cnt)
# Integer inclusion-exclusion stopped at the first crossing
pr=[p for p in range(2,20001) if all(p%i for i in range(2,isqrt(p)+1))]
def factors(n):
    for p in pr:
        if p*p>n: break
        while n%p==0:
            yield p
            n//=p
    if n>1: yield n
def stopped(n,z,H):
    # small divisors and first crossing prefixes as subsets of the distinct primes
    ds=[1]
    signs=[1]
    cut=0
    for p in sorted(set(factors(n)),reverse=True):
        if p>z:continue
        for i in range(len(ds)):
            a=p*ds[i]
            if a<H:
                ds.append(a)
                signs.append(-signs[i])
            else:
                assert a<=z # H^2 <= z
                if all((n//a)%q for q in pr if q<p):cut-=signs[i]
    return sum(signs)+cut
for n in range(1,30001):
    z=R.randint(9,180)
    H=R.randint(2,isqrt(z))
    assert stopped(n,z,H)==int(all(p>z for p in factors(n)))
print('30000 ordered inclusion-exclusion tests')
v=F(5,7)
assert 14*(3*v-2)**3/(36*(1-v))*(2*v-1)/v**2==F(1,300)
# Five equal atoms obstruct a full split
for k in range(1,1001):
    K=F(5,3)+F(k,21000)
    assert all(not K-1<=i*K/5<=1 for i in range(6))
# Test deletion of the asymptotic remainder on individual cells.
total=0
peak=(0,)
for P in [101,211,307,401,503]:
    for N in range(2*((int(P**(5/3))+2)//2),int(P**(12/7))+1,2):
        if N**3<P**5 or N**7>P**12: continue
        L=log(P); K=log(N)/L
        bins=Counter()
        for l in pr:
            if l>P:break
            if l==2:continue
            ps=sorted({p for p in factors(N-l) if p*p>P and p<=P})
            for i,q in enumerate(ps):
                for r in ps[i+1:]:
                    bins[q.bit_length(),r.bit_length()]+=log(q)*log(r)/(P*L)
        for value in bins.values():
            peak=max(peak,(value/(14*(1+log(1.5))*(log(2)/L)**2),P,N))
        total+=1
print('heights, largest ratio against full-cell ceiling without o(1)',total,peak)
