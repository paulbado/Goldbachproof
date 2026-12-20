"""Exact finite tests for the deterministic window note. Python 3 without -O."""
from fractions import Fraction as F
from math import gcd, isqrt, lcm, prod
from itertools import combinations

if not __debug__:
    raise RuntimeError("Run with assertions enabled")


def exponents():
    alpha, u, level = map(F, (".494", ".493", ".239"))
    margin = 1-u-(F(".6")**2-u**2)/level
    assert margin > F(".01766")
    assert margin/2 > F(".0087")
    assert F(".6") < 1 and 2*F(".6")>1
    for t in (u, F(".6")):
        assert max(level+alpha-t, F(".492"), level+F(".508")/2,
                   t-F(".2"), level) <= F(".493") < alpha
    assert alpha*(F(1,20)+F(".0001")) < F(".025")
    assert alpha*(F(2,43)+F(".00001")) < F(".023")
    assert alpha*(F(2,15)+F(".0001")) < F(".066")
    beta = F(".911")
    assert F('.009')*(beta-F('.5'))+F('.0001')==F('.003799')<F('.0038')
    assert (2*beta-1)*F(".6") == F(".4932")
    assert 2*F(".4932") < F(".9865")
    assert beta + (beta-1)*F(21,2) < 0
    for K in [F(5,3), F(2)]:
        x = 1+2*(1-beta)/(3-K)
        z = (x-1)/(x+1)
        log_hi = 2*sum(z**j/j for j in range(1,18,2))+2*z**19/(19*(1-z*z))
        assert K-beta-6*log_hi > F(".0038")
    print("presieved margin", margin, float(margin), "strict exponents passed")


def primes(n):
    flag = bytearray([1])*(n+1)
    flag[0:2] = bytes(2)
    for p in range(2,isqrt(n)+1):
        if flag[p]:
            flag[p*p::p] = bytes((n-p*p)//p+1)
    return [p for p in range(n+1) if flag[p]]


def squarefree_divisors(ps):
    return [prod(comb) for k in range(len(ps)+1) for comb in combinations(ps,k)]


def density():
    ps = [2,3,5,7]
    W = prod(ps)
    ds = squarefree_divisors(ps)
    omega = {d:sum(d%p==0 for p in ps) for d in ds}
    for a in range(1,W+1):
        for k in [2,4]:
            v = sum((-1)**omega[d] for d in ds if a%d==0 and omega[d]<=k)
            assert v >= int(gcd(a,W)==1)
    for e in ds:
        main = prod(2*F(1,p)-F(1,p*p) for p in ps if e%p==0)
        assert main == F(sum(gcd(a,e) for a in range(e)),e*e)
        for N in [0,2,21,101]:
            for D in [1,11,13]:
                cnt = sum((D*a*(N-D*a*m))%e==0
                          for a in range(e) for m in range(e))
                assert F(cnt,e*e) == main
    print("squarefree local densities and Bonferroni passed")


def selberg():
    Z = 180
    for W in [2,6,30]:
        ps = primes(Z)
        mu = {}
        phi = {}
        for d in range(1,Z+1):
            if gcd(W,d)>1 or any(d%(p*p)==0 for p in ps):
                continue
            fs = [p for p in ps if d%p==0]
            mu[d] = (-1)**len(fs)
            phi[d] = prod(p-1 for p in fs)
        G = sum(F(1,f) for f in phi.values())
        ld = {d: d*sum(F(mu[r//d]*mu[r],phi[r]) for r in mu if r%d==0)/G
              for d in mu}
        assert ld[1] == 1 and all(abs(v)<=1 for v in ld.values())
        assert sum(ld[d]*ld[e]/lcm(d,e) for d in ld for e in ld) == 1/G
        harmonic = sum(F(1,n) for n in range(1,Z+1) if gcd(n,W)==1)
        B = prod(F(p,p-1) for p in ps if W%p==0)
        assert G >= harmonic and B*harmonic >= sum(F(1,n) for n in range(1,Z+1))
    print("Selberg squares and denominator passed")


def floor_exp(x,a,b):
    y = int(x**(a/b))
    bound = x**a
    while y**b>bound:
        y -= 1
    while (y+1)**b<=bound:
        y += 1
    return y


def translation(X):
    Y = floor_exp(X,247,500)//4
    # The remaining part after sieving to sqrt(X) is either 1 or prime.
    rem = [X-i for i in range(Y+1,2*Y+1)]
    for p in primes(isqrt(X)):
        for j in range((X-Y-1)%p,Y,p):
            while rem[j]%p==0:
                rem[j] //= p
    starts = {i:q for i,q in enumerate(rem,Y+1) if i%2 and q**5>3**5*X**3}
    assert len(set(starts.values()))==len(starts)
    ps = set(primes(3*Y))
    # Finite illustration uses a fixed horizon of 100, not asymptotic bounds.
    counts = []
    for h in range(101):
        pairs = [(n+h,q) for n,q in starts.items() if n+h in ps]
        for ell,q in pairs:
            assert h%2==0 and ell**2<=X+h and q**5>(X+h)**3
            assert (X+h-ell)%q==0
        counts.append(len(pairs))
    assert sum(counts)==sum(sum(n<=p<=n+100 for p in ps) for n in starts)
    print("X",X,"Y",Y,"odd starts",len(starts),"h=0",counts[0],
          "successful even shifts through 100",sum(c>0 for c in counts))


def residue_tail(P):
    # Test (6) on finite prime lists. Only the printed logarithms use floats.
    from math import log
    ps = primes(P)[1:]
    m = len(ps)
    cutoff = floor_exp(P,911,1000)
    val = 0
    terms = 0
    for q in ps:
        if q*q<=P or q>cutoff:
            continue
        counts = [0]*q
        for p in ps:
            counts[p%q] += 1
        assert sum(counts)==m
        excess = max(F(0),max(counts)-F(1009*m,1000*q))
        for n in (P*P-2, P*P-12):
            assert counts[n%q] <= F(1009*m,1000*q) + excess
        val += log(q)*float(excess)/P
        terms += int(excess>0)
    print("P",P,"positive classes by modulus",terms,"tail (6) approx",f"{val:.8f}")


if __name__=="__main__":
    exponents()
    density()
    selberg()
    for X in (10**6,10**7,10**8):
        translation(X)
    for P in (1009,5003,30011,100003):
        residue_tail(P)
