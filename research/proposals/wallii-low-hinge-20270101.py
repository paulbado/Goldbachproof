from fractions import Fraction as Q
from itertools import combinations
from math import log,isqrt
c=Q(3,4); K0=Q(5,3); K1=Q(16687,10000); z=Q(92,100)
Delta=Q(1333,10**6); a0=K0-z
cap=Delta/4; mean=(1-c)**3/12
assert cap<mean*Q(256,1000)
assert 2*(c+a0)>Q(2993,1000)
assert Q(3,16)<z/4
assert z*(2*K0-z)>4*(c+K1-z)*Q(3,16)
# Rational grid with nonincreasing exponent tuples; includes triangle and stars.
def partitions(cap,top=10):
    yield ()
    for k in range(1,min(cap,top)+1):
        for t in partitions(cap-k,k):
            yield (k,)+t
n=0; star=triangle=0
for row in partitions(33): # grid step 1/20; total <=1.65 < K1
    w=Q(sum(row),20)
    xs=[Q(i,20) for i in row]
    edges=[(x,y) for x,y in combinations(xs,2) if x+y>c]
    e=sum(x+y-c for x,y in edges)
    h=sum(x*y*(x+y-c) for x,y in edges)
    if w<=K1-Q(1,2):
        assert e<=max(w-c,0)
        assert h<=max(w-c,0)/4
        for a in [K0-z,K1-z]:
            assert max(w*w-a*a,0)>=4*(c+a)*h
        if len(edges)==3:triangle+=1
        if len(edges)>=2:star+=1
    if w<=K1-1:assert h==0
    assert e<=3*(1-c)
    assert h<=Q(3,16)
    n+=1
print("exact grid configurations",n,"multi-edge singles",star,"3-edge singles",triangle)
print("cap",float(cap),"ordinary",float(mean),"deficit",float(1-cap/mean))
# Short truncation integral and margin
b=Q(84,100); d=b-c
mt=d*d*(1-c)/4-d**3/6
assert mt>cap
print("mean .75..84",float(mt),"margin",float(mt-cap))
# actual rows, compute low-factor graph and singleton/zero constraints
P=1009; L=log(P); primes=[n for n in range(2,P+1) if all(n%j for j in range(2,isqrt(n)+1))]
count=0
for N in range(2*(int(P**(5/3))//2+1),int(P**float(K1)),14):
    for ell in primes[1:]:
        n0=N-ell; v=n0; low=[]; high=[]
        for p in primes:
            if p*p>v: break
            if v%p==0:
                (low if p*p<=P else high).append(p)
                while v%p==0:v//=p
        if 1<v<=P:(low if v*v<=P else high).append(v)
        w=(log(n0)-sum(log(p) for p in high))/L
        xs=[log(p)/L for p in low]
        score=sum(x*y*max(x+y-.75,0) for x,y in combinations(xs,2))
        if len(high)>=2:assert score<1e-10
        if len(high)==1:assert score<=.25*max(w-.75,0)+1e-10
        if len(high)==0:assert score<=.1875+1e-10
        count+=1
print("actual prime-label rows",count)

