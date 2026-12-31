from fractions import Fraction as F
from math import gcd, isqrt, log
from random import Random
rows=[(F(5,3),F(17,10),F(9076,10000)),(F(17,10),F(7,4),F(9052,10000)),(F(7,4),F(37,20),F(9021,10000)),(F(37,20),F(19,10),F(8974,10000)),(F(19,10),F(39,20),F(8958,10000)),(F(39,20),F(2),F(8948,10000))]
def g_lower(k,t):
    x=3*(1-t)/(3-k)
    assert 0<x<1
    return k-t-4*sum((-1)**(i+1)*x**i/i for i in range(1,8))
for a,b,t in rows:
    v=min(g_lower(a,t),g_lower(b,t))
    assert v>F(3,1000)
    print('band',str(a),str(b),'theta',str(t),'G lower',float(v),'local exp',float(2*t-1))
theta=rows[0][2]
assert min(g_lower(F(5,3),theta),g_lower(F(2),theta))>F(35,10000)
assert (2*theta-1)*F(3,5)==F(48912,100000)
delta=F(1,10000)
assert (theta-F(1,2)+F(1,1000))/(1+delta)-(theta-F(1,2))>F(9,10000)

# Check algebraic conditions on dense rational mesh, including endpoints t near 1.
for K in [F(5,3)+F(i,3000) for i in range(1001)]:
    for t in [F(.8948).limit_denominator(10000),F(9,10),F(95,100),F(9999,10000)]:
        tau=(1-t)/10
        lam=(6-K-3*t)/6-tau
        sigma=1-t-tau
        rho=lam-sigma
        assert rho>0 and sigma>0
        assert 5-K-2*t-(5*lam+rho)==5*tau
        assert K-(2*rho+sigma+t)>=F(2,9)
# Check exact CRT identities in the new (r,s) arrangement.
rng=Random(20261231)
Q=[101,103,107,109,113,127,131,137]
for _ in range(2000):
    q=rng.choice(Q)
    r1=rng.randrange(1,101,2); r2=rng.randrange(1,101,2); s=rng.randrange(1,101,2)
    if gcd(s,r1*r2*q)!=1 or gcd(q,r1*r2)!=1: continue
    n=rng.randrange(1,20000); h1=rng.randrange(-100,101); h2=rng.randrange(-100,101)
    g=gcd(r1,r2); u=r1//g; v=r2//g; m=g*u*v; M=m*s; k=h1*v-h2*u
    assert (h1*pow(r1*s,-1,q)-h2*pow(r2*s,-1,q)-k*pow(M,-1,q))%q==0
    residue=(q+2*n*pow(r1*s,-1,q))%(2*q)
    assert residue%2==1 and r1*s*residue%q==2*n%q
# Finite check of enlarged monotone grid bracket; not numerical evidence of Omega.
def primes(n):
    s=bytearray([1])*(n+1);s[:2]=b'\0\0'
    for p in range(2,isqrt(n)+1):
        if s[p]:s[p*p:n+1:p]=b'\0'*((n-p*p)//p+1)
    return [i for i in range(n+1) if s[i]]
pp=primes(1000)
def cap(N,rowmax,qlo,qhi):
    return sum(log(q)*sum(1 for l in pp if 3<=l<=rowmax and (N-l)%q==0) for q in pp if qlo<q<=qhi)
for a,b in [(100,123),(150,187),(200,280),(350,400)]:
    for N in range(10000,10050,2):
        upper=cap(N,b,a**.5,b**float(theta))
        for P in range(a,b+1):
            assert cap(N,P,P**.5,P**float(theta))<=upper+1e-9
print("exact rational arithmetic, CRT phase, and finite bracket tests passed")
# Exact preservation of additive frequency spacing after removing q | b.
for qlo,qhi in [(13,31),(17,47),(31,61)]:
    moduli=[q for q in pp if qlo<q<=qhi]
    for b in [1,2,19,23*29,3*37*41,23*47*59]:
        good=[q for q in moduli if b%q]
        fr=[F((2*b*a)%q,q) for q in good for a in range(1,q)]
        assert len(fr)==len(set(fr))
        if len(fr)>1:
            fr.sort()
            gaps=[c-d for d,c in zip(fr,fr[1:])]+[1+fr[0]-fr[-1]]
            assert min(gaps)>=F(1,qhi*qhi)
print("progression frequency-spacing checks passed")
