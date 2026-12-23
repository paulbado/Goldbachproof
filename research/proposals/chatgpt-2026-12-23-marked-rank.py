"""Exact exponent checks, finite incidence and Fourier tests. No external packages."""
from fractions import Fraction as F
from math import isqrt, factorial
from collections import Counter
from itertools import product
from cmath import exp, pi
from random import Random
assert __debug__
h=F(1,3)
assert h-8*(h-F(29,100))<=-F(13,1000)
assert 5*(h+F(1,200))/(6000*h)<F(85,100000)
assert F(29,100)/56-F(29,4*56*28)-F(1,100000)>F(53,100000)
assert 2*53-85>20
assert F(7,18)-h==F(1,18)
zmin=F(5,3)-F(1332,1000)-F(6,1000)
assert zmin>F(322,1000)
assert F(322,1000)-7*(zmin-F(275,1000))<-F(5,100)
assert F(275,1000)/500-F(522,4*500**2)>F(25,1000000)
assert 110*F(3,1000)>F(322,1000)
assert F(2*25,1000000)-F(220,10000000)>F(2,10000000)
assert 116*F(3,1000)>F(5,3)-F(1322,1000)
assert 2*sum(F(1,(2*i+1)*3**(2*i+1)) for i in range(4))>F(69,100)
assert F(69,100)*F(10,1332)>F(116,25000)
assert sum(F(11**i,factorial(i)) for i in range(16))>26000
assert 11*8<100
M=500000
s=bytearray([1])*(M+1)
s[:2]=bytes(2)
for i in range(2,isqrt(M)+1):
    if s[i]:s[i*i::i]=bytes((M-i*i)//i+1)
# An endpoint test without the log factor, on intervals of length floor(P^(4/3)).
# Also check the exact marked identity using scaled-down odd marks 3,5,7.
cases=bad=weighted=missed=0
for P in [17,23,31,43,53,71,83,101,113,149,179,211,257,311,401]:
    p=max(i for i in range(2,P) if s[i])
    Q=int(P**(4/3))
    X=int(P**(5/3))
    assert Q**3<P**4<(Q+1)**3 and X**3<P**5<(X+1)**3
    assert X+Q<M and (Q+1)**2>X+Q
    rows=[i for i in range(3,P+1) if s[i]]
    qs=[q for q in range(Q+1,2*Q+2) if s[q] and q**3<=8*P**4]
    heights=[n for n in range(X+1,X+Q+1) if n%2==0]
    pairs={(n,l,q) for n in heights for l in rows for q in qs if (n-l)%q==0}
    direct=Counter({k:sum((k[0]-k[1])%(k[2]*v)==0 for v in (3,5,7)) for k in pairs})
    switched=Counter()
    for q,l,v in product(qs,rows,[3,5,7]):
        for w in range(1,(X+Q)//(q*v)+1,2):
            n=l+q*v*w
            if X<n<=X+Q:switched[n,l,q]+=1
    assert switched==direct
    assert max(switched.values(),default=0)<=3
    weighted+=sum(switched.values())
    for j in range(p):
        ns={n for n in heights if n%p==j}
        if not ns:continue
        cases+=1
        raw=sum(n in ns for n,l,q in pairs)
        marked=sum(m for (n,l,q),m in switched.items() if n in ns)
        assert 0<=marked<=3*raw<=3*len(ns)*len(rows)
        if not raw:
            if not bad:print('log-free small failure',P,p,j,sorted(ns),qs)
            bad+=1
        if raw and not marked:missed+=1
print('rank classes, empty, raw but no mark, weighted',cases,bad,missed,weighted)
# For each prime, in a finite multiplicative group, test moment partition including repeated factors.
for m in range(1,7):
    vals=[3,5,7,11]
    c=Counter()
    for t in product(vals,repeat=m):
        n=1
        for v in t:n*=v
        c[n]+=1
    assert sum(x*x for x in c.values())<=factorial(m)*len(vals)**m
rng=Random(1793)
for p in [11,17,19,23,29,31]:
    g=next(g for g in range(2,p) if len({pow(g,i,p) for i in range(p-1)})==p-1)
    logs={pow(g,i,p):i for i in range(p-1)}
    for rep in range(20):
        j=rng.randrange(p)
        groups=[[j-i for i in range(3,p+1,2) if s[i]],
                [i for i in range(p+1,4*p) if s[i]],[3,5,7],list(range(1,p,2))]
        raw=sum((a-b*c*d)%p==0 for a,b,c,d in product(*groups))
        def char(n,t):return exp(2j*pi*t*logs[n%p]/(p-1)) if n%p else 0
        def total(t):
            z=1
            for k,group in enumerate(groups):
                z*=sum(char(n,t if k else -t) for n in group)
            return z
        assert abs(sum(map(total,range(p-1)))/(p-1)-raw)<1e-7
print('6 factorial bounds and 120 character comparisons passed')

# Extra congruences, including parity and nonunits. Check each progression
# vector against an independent enumeration of the w classes using CRT.
from math import gcd,lcm
assert F(286,1000)/56-F(29,4*56*28)-F(1,100000)>F(47,100000)
assert F(322,1000)-8*(zmin-F(286,1000))<-F(19,1000)
assert 2*4700>222*42 and 42>4*10+F(1,2)
assert -F(3,2)+4*F(1,10)<-1
tests=nonunit=0
for p in [17,23,29]:
    for d in range(1,17):
        step=lcm(2,d)
        for _ in range(10):
            j=rng.randrange(p)
            k=rng.randrange(d)
            rows=[i for i in range(3,p+1) if s[i]]
            q=rng.choice([31,37,41])
            v=rng.choice([43,47,53])
            actual={(l,w) for l in rows for w in range(1,p,2)
                    if (l+q*v*w-j)%p==0 and (l+q*v*w-k)%d==0}
            predicted=set()
            for l in rows:
                if l%p==j:continue
                roots=[w for w in range(1,step+1,2) if (l+q*v*w-k)%d==0]
                assert len(roots)==int(k%gcd(2,d)==0)
                for w0 in roots:
                    off=w0*pow(step,-1,p)%p
                    for n in range((p-1-w0)//step+1):
                        w=step*n+w0
                        assert (step*(n+off)-w)%p==0
                        if (step*(n+off)*q*v+l-j)%p==0:predicted.add((l,w))
            assert predicted==actual
            nonunit+=sum(gcd(w,d)>1 for l,w in actual)
            tests+=1
assert nonunit
print(tests,'refined CRT comparisons with',nonunit,'nonunit w incidences')
