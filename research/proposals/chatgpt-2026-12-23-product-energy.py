"""Reproducible finite stress tests for #93 and the covariance supplement.
Python >=3.9, stdlib only. No test certifies an asymptotic estimate.
"""
from cmath import exp
from fractions import Fraction as F
from functools import lru_cache
from math import gcd, pi, sqrt, prod
from random import Random

rng = Random(931223)


def e(x):
    return exp(2j*pi*x)


def em(a, m):
    return e((a % m)/m)


@lru_cache(None)
def units(m):
    return [(x, pow(x, -1, m)) for x in range(m) if gcd(x, m) == 1]


@lru_cache(None)
def ram(m, h):
    return prod(p-1 if h % p == 0 else -1 for p in (3,5,7,11,13) if m % p == 0)


def kl(m, n, k, y):
    return sum(em(-n*k*u-y*x, m) for x, u in units(m))/sqrt(m)


def grouped(M, n, k, y):
    g = gcd(M, k)
    m = M//g
    r = (k//g)*y
    return ram(g, y)/sqrt(g)*kl(m, n, 1, r*pow(g, -1, m))


K, t, eta, delta = F(5, 3), F(49, 50), F(1, 1000), F(1, 20)
level = 1-K/6-t/2+delta
h = level+t-1
r = h+eta
u = r+h
m = 2*r+1-t-eta
j = K+u-2*t
v = K+u-m-t
d = F(122, 100)
assert (level,h,r,u,m,j,v) == (F(127,450),F(59,225),F(2369,9000),
                               F(4729,9000),F(4909,9000),F(2089,9000),F(2,3))
assert d-t-j == F(71,9000) and 2*h+j == F(6809,9000)
assert d+v-K > 0 and v-j > h+j/2 and j+u<t and m+j<K
print("savings", 2*h-t+F(78,100), 2*h-t-m+F(132,100), 2*h+j)

err = gram = 0.
count = rows = 0
for M in (3,5,7,15,21,35,77,105,195):
    tau = sum(M % a == 0 for a in range(1, M+1))
    for T in (F(1, 4), F(3), F(4*M,3)):
        partial = 2*sum(abs(ram(M, a))*(1+F(a)/T)**(-2) for a in range(1, 1201))
        assert partial <= 2*tau*T
        rows += 1
    for _ in range(25):
        k, y, b, z = (rng.randrange(1, 2*M+1) for _ in range(4))
        if _ % 2 == 0:
            b = k
        if _ % 5 == 0:
            k = M
        g = gcd(M, k)
        inner = 0j
        for n in range(M):
            x = kl(M, n, k, y)
            err = max(err, abs(x-grouped(M, n, k, y)))
            inner += x*kl(M, n, b, z).conjugate()
            count += 1
        target = 0
        if g == gcd(M, b):
            target = ram(g,y)*ram(g,z)*ram(M//g,(k*y-b*z)//g)/M
        gram = max(gram, abs(inner/M-target))
assert err < 1e-10 and gram < 1e-10
print("CRT",count,"max error",err,"Gram max error",gram,"exact rows",rows)

M = 77
assert max(abs(kl(M,n,6,10)-kl(M,n,10,6)) for n in range(M)) < 1e-10
print("opposite weights cancel for 6*10 and 10*6, M=77")
# Test motion on a true period with J=XU/Q^2 and a fixed inner interval.
X, U, Q = 12500000, 16, 5000
J = X*U//Q**2
ys = list(range(J+1, 2*J))
for mode in (0, 1, -3):
    frozen = moving = diff = 0.
    lower = 0.
    for k in range(U, 2*U):
        if gcd(k,M) != 1:
            continue
        lower += (len(ys)*len(units(M))-sum(abs(ram(M,y-z)) for y in ys for z in ys if y!=z))/M
        for n in range(X, X+M):
            def col(a):
                return sum(kl(M,n,k,y)*e(2*sqrt(a*k*y)/M+mode*y*Q**2/(a*U)) for y in ys)
            f, w = col(X), col(n)
            frozen += abs(f)**2/M
            moving += abs(w)**2/M
            diff += abs(w-f)**2/M
    assert frozen >= lower-1e-8 and sqrt(moving) >= sqrt(lower)-sqrt(diff)-1e-8
    print("mode",mode,"Gram lower",round(lower,4),"frozen",round(frozen,4),
          "moving",round(moving,4),"motion L2",round(sqrt(diff),5))

# Search the actual parity and stationary-centre identities for ALL signs.
groups = {}
a1, a2, s = 101, 103, 7
M = a1*a2*s
P, n = 150000, 1000003
for i in range(-46,47):
    for b in range(-46,47):
        k = i*a2-b*a1
        if not i*b or k<=0 or gcd(k,M)>1:
            continue
        for y in range(1, 82):
            p = k*y
            if p % 2 == 0:
                continue
            assert (i+b)%2 == 1
            assert F(k*k,1)/F(n*k,y) == F(p,n)
            qstar = sqrt(n*k/y)
            ph = (-1)**(i+b)*e(-P*(i/a1-b/a2)/(4*s*qstar))
            assert abs(ph+e(-P*sqrt(p/n)/(4*M)))<1e-10
            groups[p] = groups.get(p,0)+1
print("odd products",len(groups),"collisions",sum(t>1 for t in groups.values()),
      "largest multiplicity",max(groups.values()))
assert max(groups.values())>1

# Exhaustive small reduced-denominator checks, including composite factors.
from collections import defaultdict
from itertools import product
assert 2*m-1 == F(818,9000) and 2*m-1-F(19,1000) == F(647,9000)
assert 3*r+2*F(19,1000) == F(7449,9000)
def squarefree(x):
    return all(x%(i*i) for i in range(2, int(sqrt(x))+1))
R0, S0, H0 = 21, 5, 8
rs = [i for i in range(R0,2*R0) if i%2 and squarefree(i)]
ss = [i for i in range(S0,2*S0) if i%2 and squarefree(i)]
hs = [i for i in range(-H0,H0+1) if i]
seen = defaultdict(set)
private = defaultdict(set)
checks = 0
for A,a,s in product(rs,rs,ss):
    M = A*a*s
    if not squarefree(M):
        continue
    counts = defaultdict(int)
    ks = set()
    for i,b in product(hs,hs):
        k = i*a-b*A
        assert k and k not in ks
        ks.add(k)
        ga,gA,gs = gcd(a,b),gcd(A,i),gcd(s,k)
        g = gcd(k,M)
        assert g == ga*gA*gs
        d = M//g
        assert d//gcd(d,A) == a*s//(ga*gs)
        assert d//gcd(d,A*s) == a//ga
        counts[d] += 1
        assert counts[d] <= 4*H0**2//(ga*gA)
        seen[A,a,s].add(d)
        if a//ga >= R0:
            private[A,s,a//ga].add(a)
        checks += 1
assert all(v=={z} for (_,_,z),v in private.items())
print("denominator checks",checks,"triples",len(seen),"private classes",len(private))

assert t+m-1-2*h == eta and 4*h-t+j == F(301,1000)
assert (4*h-t+j-F(302,1000))/4 == -F(1,4000)

assert t+j == F(10909,9000)
assert 1-level-t+(t+1-t-eta)/2+(m+2*h+(t+j)/2-F(151,1000))/2 == F(3999,4000)
# Repeated determinants, all gcd classes and an independent q-phase check.
from collections import Counter
tested = zeros = repeat = 0
for A,a,s in product(rs,rs,ss):
    if gcd(A*a,s)>1:
        continue
    b = gcd(A,a)
    u1,v1 = A//b,a//b
    M = b*u1*v1*s
    assert squarefree(M)
    counts = Counter()
    for i,l in product(hs,hs):
        k = i*v1-l*u1
        assert F(i,A*s)-F(l,a*s) == F(k,M)
        if k == 0:
            zeros += 1
            assert i%u1==0 and l%v1==0 and i//u1 == l//v1
            continue
        g = gcd(M,k)
        assert g == gcd(u1,i)*gcd(v1,l)*gcd(b*s,k)
        for q in (47,53,59):
            assert (i*pow(A*s,-1,q)-l*pow(a*s,-1,q)-k*pow(M,-1,q))%q == 0
            assert (k*pow(M,-1,q)*M+k*pow(q,-1,M)*q-k)%(q*M) == 0
        counts[k] += 1
        tested += 1
    assert max(counts.values()) <= 1+2*H0//max(u1,v1)
    repeat += sum(c>1 for c in counts.values())
print("nonzero determinants",tested,"zero",zeros,"repeated classes",repeat)
assert repeat and zeros

from math import lcm
for level, expected in [(F(26,100),F(623,3000)), (F(127,450),F(341,1000)),
                        (F(32,100),F(1703,3000))]:
    jtop = 2*level-F(47,150)
    window = t+jtop
    E = 6*level-F(4057,3000)
    assert E == expected and window == F(2,3)+2*level
    for zindex in range(1001):
        r0 = level*zindex/1000
        h0 = r0+t-1
        assert K-2*r0-t >= F(7,150)
        assert h0+2*r0-t <= -F(4,100)
        assert window-2*r0 >= F(2,3)
        assert window+2*r0+t+2*h0+max(0,4*r0-1)-4*r0-2*t+F(1,1000)<=E
    print("level",level,"window",window,"local",E,"global",E+K-window)
assert E+K-window == F(2783,3000)

def primes_of(n):
    return [p for p in range(2,n+1) if n%p==0 and all(p%i for i in range(2,int(sqrt(p))+1))]

for zmax in (3,10,31,70,157):
    divs = [d for d in range(1,zmax+1,2) if squarefree(d)]
    phi = {d:prod(p-1 for p in primes_of(d)) for d in divs}
    mu = {d:(-1)**len(primes_of(d)) for d in divs}
    G = sum(F(1,phi[d]) for d in divs)
    y0 = {d:F(mu[d],phi[d])/G for d in divs}
    ell = {d:d*sum(mu[m//d]*y0[m] for m in divs if m%d==0) for d in divs}
    assert ell[1]==1
    assert all(abs(ell[d])<=F(d,phi[d]) for d in divs)
    assert all(sum(ell[d]/d for d in divs if d%m==0)==y0[m] for m in divs)
    coef = defaultdict(F)
    for d,f in product(divs,repeat=2):
        coef[lcm(d,f)] += ell[d]*ell[f]
    assert sum(x/d for d,x in coef.items()) == 1/G
    for a in range(1,701,2):
        val = sum(x for d,x in coef.items() if a%d==0)
        assert val == sum(ell[d] for d in divs if a%d==0)**2
        if a>zmax and len(primes_of(a))==1 and squarefree(a):
            assert val==1
print("Selberg square and normalization exact at 5 cutoffs, 1750 odd labels")
