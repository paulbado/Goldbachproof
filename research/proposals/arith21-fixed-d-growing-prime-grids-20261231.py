from fractions import Fraction as F
from math import isqrt, gcd, lcm, log
from itertools import combinations
from random import Random
from sympy import isprime, nextprime, mobius, totient, factorint
# exact exponent margins for both ends of t range, and all beta<=.001
for t in (F(".82"), F(".94")):
    u=F("1.6")-t
    lo=F(5,3)-F(".001")-(u+F(".0001"))-t-11*F(".00551")
    hi=F(5,3)-u-t-11*F(".00550")
    wlo=F(5,3)-u-F(".0001")-t
    assert lo>F(".0048") and hi<F(".0063")
    assert F(".025")*wlo>F(".001")
    assert u+F(".0001")<t
    assert F(5,3)-1-t<0
    assert 1-t-F(".001")>1-F(".945")-F(".003675")
# Selberg weights: exact inversion and quadratic form, sample intervals
rng=Random(20261231)
for z in range(2,26):
    R=[r for r in range(1,z+1) if mobius(r)]
    G=sum(F(1,int(totient(r))) for r in R)
    y={r:F(int(mobius(r)),int(totient(r)))/G for r in R}
    lam={d:d*sum((int(mobius(r//d))*y[r] for r in R if r%d==0),F(0)) for d in R}
    assert lam[1]==1
    assert all(abs(v)<=z for v in lam.values())
    assert sum((lam[d]*lam[e]/lcm(d,e) for d in R for e in R),F(0))==1/G
    for i in range(5):
        start=rng.randrange(1,100)
        H=rng.randrange(10,100)
        Q=sum(all(n%p for p in range(2,z+1) if isprime(p)) for n in range(start,start+H))
        S=sum((sum((v for d,v in lam.items() if n%d==0),F(0))**2 for n in range(start,start+H)),F(0))
        assert Q<=S<=F(H)/G+sum(abs(v) for v in lam.values())**2
# KST counting bound on K_{s,s}-free random finite graphs; only diagnostics
checked=0
for s in range(2,6):
    for _ in range(50):
        A=rng.randint(5,14); B=rng.randint(5,14)
        E=[{b for b in range(B) if rng.random()<.4} for a in range(A)]
        if any(sum(set(V)<=row for row in E)>=s for V in combinations(range(B),s)): continue
        checked+=1
        assert sum(map(len,E)) <=2*s*A+2*(s-1)**(1/s)*B*A**(1-1/s)+1e-9
# Exact finite canonical K2,2 toy, deliberately not at asymptotic exponent cuts.
d=3; M=5**12
# Choose P=10^22 and short twin-prime clusters just above sqrt(P).
def twin_after(x):
    while True:
        q=int(nextprime(x))
        if isprime(q+2): return q,q+2
        x=q
qs=twin_after(10**11)
vs=twin_after(qs[-1]+10000)
P=10**22
ns=[d*M*q*v for q in qs for v in vs]
assert max(ns)-min(ns)<P
base=max(ns)
ell=10**20
found=False
for j in range(500000):
    ell=int(nextprime(ell))
    N=base+ell
    labels=[N-n for n in ns]
    if max(labels)>P: break
    if all(isprime(lab) for lab in labels):
        for q in qs:
            for v in vs:
                n=d*M*q*v
                assert factorint(n)=={3:1,5:12,q:1,v:1}
                assert q>isqrt(P) and v>q
        print("canonical toy:",P,N,d,qs,vs,labels)
        found=True
        break
assert found, "toy search not completed within 500000 tries"
print("margins exact, 120 rough-interval checks, KST checks", checked)
# Certify toy primality via exact recursive full factorization certificates
from math import prod
cert={2:({},0)}
def prove(p):
    if p in cert: return
    fac={int(q):int(e) for q,e in factorint(p-1).items()}
    assert prod(q**e for q,e in fac.items())==p-1
    for q in fac: prove(q)
    for a in range(2,10000):
        if pow(a,p-1,p)==1 and all(gcd(pow(a,(p-1)//q,p)-1,p)==1 for q in fac):
            cert[p]=(fac,a)
            return
    raise ValueError(p)
for p in [d,5,*qs,*vs,*labels]: prove(p)
# Independent recursive verification (factor discovery may be untrusted)
for p,(fac,a) in sorted(cert.items()):
    if p==2:
        assert not fac
        continue
    assert prod(q**e for q,e in fac.items())==p-1 and all(q in cert and q<p for q in fac)
    assert pow(a,p-1,p)==1
    assert all(gcd(pow(a,(p-1)//q,p)-1,p)==1 for q in fac)
print("exact Lucas certificates",len(cert))
