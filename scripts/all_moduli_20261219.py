"""Tests for the all-moduli extension. Complex sums are floating-point tests.
Ramanujan coefficients, divisor identities and exponent margins are exact.
"""
from cmath import exp
from fractions import Fraction as F
from math import gcd, isqrt, pi


def prime(n):
    return n > 1 and all(n % j for j in range(2, isqrt(n)+1))


def divisors(n):
    return [d for d in range(1, n+1) if n % d == 0]


def mu(n):
    values = [d for d in divisors(n) if prime(d)]
    return 0 if any(n % (d*d) == 0 for d in values) else (-1)**len(values)


def phi(n):
    return sum(gcd(d, n) == 1 for d in range(n))


def ram(d, t):
    return sum(r*mu(d//r) for r in divisors(d) if t % r == 0)


def check_arithmetic(p, N):
    I = [i for i in range(3, p+1) if prime(i)]
    aa = {}
    for d in range(1, p):
        aa[d] = sum(F(r*mu(d//r), phi(r)) for r in divisors(d) if gcd(N,r) == 1)
        assert aa[d] == F(mu(d)*ram(d,N), phi(d))
        assert sum(aa[r] for r in divisors(d)) == F(d*int(gcd(N,d)==1), phi(d))
        assert sum(ram(d,i-N) for i in I) == sum(
            r*mu(d//r)*sum((i-N) % r == 0 for i in I) for r in divisors(d))
    print("p", p, "N", N, "exact Ramanujan identities", p-1)


def close(a, b):
    assert abs(a-b) < 1e-8*(1+abs(a)+abs(b)), (a,b)


def check_modes(p, Q, R, b, u):
    assert prime(p) and 2*Q < p and R*R < Q*4
    N = p*b+u
    I = {i % p for i in range(3,p+1) if prime(i)}
    f = [int((u-x) % p in I) - len(I)/p for x in range(p)]
    roots = [exp(2j*pi*h/p) for h in range(p)]
    e = lambda k: roots[k % p]
    hat = [sum(f[x]*e(-x*k) for x in range(p)) for k in range(p)]
    seen = set()
    comparisons = shifts = 0
    for d in range(1, R+1):
        for c in range(d):
            if gcd(c,d) != 1:
                continue
            v = [exp(2j*pi*(c*i % d)/d) for i in range(p+1)]
            target = sum(f[(u-i) % p]*v[i] for i in range(1,p+1))
            B = [sum(e(k*(u-i))*v[i] for i in range(1,p+1))/p for k in range(p)]
            close(sum(hat[k]*B[k] for k in range(p)),target)
            def remainder(k):
                return (k*d-c*p+p*d//2) % (p*d) - p*d//2
            modes = {k for k in range(p) if abs(remainder(k))*8*Q <= p}
            assert not seen.intersection(modes)
            seen.update(modes)
            for k in modes:
                w = remainder(k)
                for q in range(Q+1, 2*Q+1):
                    if q % d:
                        continue
                    J = range((N-p+q-1)//q, (N-1)//q+1)
                    direct = sum(e(k*q*n) for n in J)
                    reference = exp(-2j*pi*(c*N % d)/d)*p*B[k]/q
                    grid = sum(exp(2j*pi*(w*(N-i) % (p*d))/(p*d))
                               for i in range(1,p+1))/q
                    close(reference,grid)
                    assert abs(direct-reference) < 5
                    comparisons += 1
                    for a in range(1,R+1):
                        shifted = sum(e(k*q*(n+a)) for n in J)
                        allowance = min(R, p*d/(Q*abs(w))) if w else R
                        assert abs(shifted-direct) <= 2.01*allowance
                        shifts += 1
    print("p", p, "removed", len(seen), "grid tests", comparisons,
          "shift tests", shifts)


def check_witness_constants():
    cases = [(F(".05"),F(1,3),F(1,3)),
             (F(".20"),F(1,3),F(".10")),
             (F(".24"),F(1,3),F(".01")),
             (F(".245"),F(".32"),F(".002"))]
    for a,eps,target in cases:
        x = a/(1-2*a)
        assert 0 < x < 1
        # Odd truncation gives an upper bound for log(1+x).
        upper = sum((-1)**(i+1)*x**i/i for i in range(1,22))
        c = 1-2*upper
        delta = a*eps
        lower = c-F(3,5)*(c+(2-c)*delta)
        assert 0 < c < 1 and 0 < delta < F(1,6)
        assert lower > target
        if a >= F(".24"):
            assert lower > (F(".0119") if a == F(".24") else F(".0022"))
            assert F(5,3)*lower > F(".0035")
        print("alpha",a,"density exceeds",target,"by at least",
              (10**7*(lower-target))//1,"units of 1e-7 before o(1)")
    assert delta == F(".0784")
    assert F(".68")-delta == F(".6016")
    assert 20 > 1+2**4+2


def check_multiplicities():
    from collections import Counter
    from math import lcm
    cutoff = 192
    counts = Counter()
    for k in range(1, cutoff+1):
        support = [d for d in range(1,cutoff//k+1) if mu(d)]
        for d in support:
            for e in support:
                s = k*lcm(d,e)
                if s <= cutoff:
                    counts[s] += 1
    for s in range(1,cutoff+1):
        omega = sum(prime(q) for q in divisors(s))
        assert counts[s] == 4**omega <= len(divisors(s))**2
    print("exact lcm multiplicities passed through",cutoff)


def check_one_dimensional_square(N, k, z):
    from math import lcm, prod
    assert N%2 == 0 and gcd(k,N) == 1
    primes = [p for p in range(2,z+1) if prime(p)]
    support = [d for d in range(1,z+1) if gcd(d,N) == 1 and mu(d)]
    def g(p):
        if not N%p:
            return F(0)
        return F(1,p if k%p == 0 else p-1)
    for p in primes:
        G = (1-g(p))/(1-F(1,p))
        S = (1-F(1 if N*k%p == 0 else 2,p))/(1-F(1,p))**2
        assert G == S*(1-F(1,p) if k%p == 0 else 1)
        assert (1+g(p)/(1-g(p)))*(1-F(1,p)) == 1/G
    def alpha(d):
        return prod((g(p) for p in primes if d%p == 0),start=F(1))
    W = {d: prod((g(p)/(1-g(p)) for p in primes if d%p == 0),start=F(1))
         for d in support}
    total = sum(W.values())
    lam = {d: sum(mu(e//d)*mu(e)*W[e] for e in support if e%d == 0)
           /alpha(d)/total for d in support}
    assert lam[1] == 1
    for d in support:
        assert alpha(d) == F(phi(k),phi(k*d))
        assert abs(lam[d]) <= 1
    assert sum(lam[d]*lam[e]*alpha(lcm(d,e)) for d in support
               for e in support) == 1/total
    print("Selberg square passed",N,k,z)


def check_balanced_rows():
    P,N = 4261,1123608
    S,T = {17,4253},{2131,2143}
    assert prime(P) and N%2 == 0 and P**5 <= N**3 and N**25 <= P**42
    assert not S & T and len(S) == len(T)
    assert all(i <= P and prime(i) for i in S|T)
    assert (N-17)*(N-4253) == (N-2131)*(N-2143) == 1257697203805
    factors = {17:(7,151,1063),4253:(5,211,1061),
               2131:(7,151,1061),2143:(5,211,1063)}
    for i,(a,b,c) in factors.items():
        assert a*b*c == N-i and len({a,b,c}) == 3
        assert all(prime(t) and t<P for t in (a,b,c))
    for t in set().union(*factors.values()):
        assert sum((N-i)%t == 0 for i in S) == sum((N-i)%t == 0 for i in T) == 1
    assert N-5 == 13*19*4549 and prime(4549) and 4549>P
    print("balanced four-row example and outside witness passed")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Use Python without -O for assertions")
    for delta,t in [(F(".0994"),F(".49")), (F(".15"),F(".495")), (F(1,6), F(".49"))]:
        assert -t+2*delta < 0 and 2*delta < F(1,2)
        assert 2*delta <= t and delta <= F(1,2) and F(2,3)-delta >= F(1,2)
    for args in [(83, 7, 4, 15, 3), (173, 8, 5, 16, 173), (293, 12, 6, 12, 41)]:
        p,Q,R,b,u = args
        check_arithmetic(p,p*b+u)
        check_modes(*args)
    check_witness_constants()
    check_balanced_rows()
    check_multiplicities()
    for n,k in [(2,1),(70,27),(210,11),(216,35),(154,45)]:
        check_one_dimensional_square(n,k,64)
