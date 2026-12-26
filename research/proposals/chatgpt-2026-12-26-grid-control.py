"""Exact constants, plus direct diagnostics of the bounded cubic test."""
from fractions import Fraction as F
from math import log,isqrt
assert __debug__
v=F('.2495')
c=F('.2503')
a=F('.9')
def poly(y):return y*(y-c)*(a-y)
def derivative(y):return -3*y*y+2*(a+c)*y-a*c
lo,hi=F('.65163'),F('.65164')
assert derivative(lo)>0>derivative(hi)
peak=hi*(hi-c)*(a-lo)
moment=(a+c)*F(3,2)*v*v-F(17,6)*v**3-a*c*v
assert peak<F('.065') and moment>F('.11')*peak
assert F(5,3)-F('.910')>3*v
assert 2*F('.751')+c>F(7,4)
y=F(910-751,910+751)
low=2*(y+y**3/3)
assert low>F('.192')
total=F('.11')*low-F('.000541')-F('.0005')
assert total>F('.0200')
u=F(1,100000)
assert 1-u+8*(1/(F(1,4)-u)-4)<F('.61')*F(5,3)
assert 2*(1-u)<1+F('.99999')
print('peak upper, cubic mean, final lower',*[float(x) for x in (peak,moment,total)])
# Finite analogue: no logarithmic lower cutoff on the small primes here.
# Enumerate all labels at every even height in each given band.
for p in (101,251,401,997):
    limit=int(p**1.75)+2
    spf=list(range(limit+1))
    for q in range(2,isqrt(limit)+1):
        if spf[q]==q:
            for i in range(q*q,limit+1,q):spf[i]=min(q,spf[i])
    ps=[i for i in range(3,p+1,2) if spf[i]==i]
    ls=log(p)
    count=0
    for m in range(1,limit+1,2):
        if m**4>p**7:break
        if (m+p)**3<p**5:continue
        n=m
        fs=set()
        while n>1:
            fs.add(spf[n]);n//=spf[n]
        s=sum(log(q) for q in fs if log(q)<=.2495*ls)/ls
        if s>.2503:
            qs=[q for q in fs if .751*ls<log(q)<=.910*ls]
            assert len(qs)<=1
            if qs:
                assert m//qs[0]<=p**.9998
                count+=sum((m+l)**3>=p**5 and (m+l)**4<=p**7 for l in ps)
        assert poly(float(s)) <= (.065 if s>.2503 else 0)
    print(p,'marked incidences',count)
# Split multiplicity and the exponent loss in the thinned graph.
assert F(99,100)*2*(F(1,3)+F(1,81))>F('.68')
assert (F(2)+F('.69'))*F('.015')+F('.055')<F('.099')
assert (F(2)+F('.69'))*F('.03')+F('.11')<F('.20')
# Exhaust a finite example of the forced-edge sampling identity.
from itertools import product,combinations
edges=list(product(range(2),range(3)))
N=len(edges)
# Exhaust 2^6 colorings of K_(2,3), test the forced-label identity in both colors.
pop=[0,0]
unused=[0,0]
for colors in product(range(2),repeat=N):
    for i in range(2):
        support={z for z,c0 in zip(edges,colors) if c0==i}
        for e0 in edges:
            rects=[set(product(range(2),cols)) for cols in combinations(range(3),2) if e0[1] in cols]
            pop[i]+=int(not any(r-{e0}<=support for r in rects))
            unused[i]+=int(e0 in support and not any(r<=support for r in rects))
assert pop==[2*x for x in unused]
print('forced failures, unused',pop,unused)
# Two exact grids. All primality tests below use trial division only.
from math import gcd
def prime(n):
    return n>=2 and all(n%d for d in range(2,isqrt(n)+1))
P,N=1000000007,1062626052213568
assert prime(P) and P**5<=N**3 and N**4<=P**7
assert prime(47) and prime(N-47) and N-47>P
labels=[]
for t in [[34500045,34500049,30800693,30800699],[48300063,48300071,22000495,22000507]]:
    assert all(gcd(x,y)==1 for x,y in combinations(t,2))
    for x in t:
        assert not prime(x) and x**10000<=P**9999
        y=x
        for d in range(2,8):
            while y%d==0:y//=d
        assert y>1 and 8**1000>P**99
    s={N-x*y for x,y in product(t[:2],t[2:])}
    assert len(s)==4 and all(prime(l) and 2<l<=P for l in s)
    print('grid',sorted(s))
    labels.append(s)
assert labels[0]&labels[1]=={757682383}
