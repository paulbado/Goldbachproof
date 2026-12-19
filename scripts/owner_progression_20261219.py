"""Finite tests for the fixed predecessor progression estimate.

The Fourier tests compare direct sums with independent transforms using complex
floating point. The finite-field permutations, interval identities, spacing
tests, and exponent checks use integer or rational arithmetic.
"""
import cmath
from fractions import Fraction as F
from math import gcd, isqrt, lcm, pi, prod


def prime(n):
    return n >= 2 and all(n % r for r in range(2, isqrt(n) + 1))


def close(x, y):
    assert abs(x - y) <= 1e-8 * (1 + abs(x) + abs(y)), (x, y)


def exponents():
    lower, upper, split = F(2, 3), F(".68"), F(".78")
    for theta in (F(".911"), F(".9006")):
        shift = 1-theta
        assert 0 < shift < split < theta < 1
        assert 1 + upper - split < 1
        assert lower-shift > 2*split-1 > F(1, 2)
        assert shift + 1 - split < 1
        print("theta", theta, "relative saving", shift,
              "absolute exponent", upper - shift)


def check(p, Q, R, M, u):
    assert prime(p) and 2 * Q < p and R + M < p and 2 <= R < Q
    I = {j for j in range(3, p + 1) if prime(j)}
    ts = {j % p for j in I}
    f = [int((u-x) % p in ts) - len(I)/p for x in range(p)]
    roots = [cmath.exp(2j*pi*j/p) for j in range(p)]
    def e(a):
        return roots[a % p]

    def dist(a):
        return min(a % p, (-a) % p)

    A = {k for k in range(p) if any(8*Q*dist(d*k) <= p for d in range(1, R+1))}
    Fhat = [sum(f[x]*e(-k*x) for x in range(p)) for k in range(p)]
    Ghat = [0 if k in A else Fhat[k] for k in range(p)]
    g = [sum(Ghat[k]*e(k*x) for k in range(p))/p for x in range(p)]
    close(Fhat[0], 0)
    close(sum(abs(t)**2 for t in g)*p, sum(abs(t)**2 for t in Ghat))
    assert sum(abs(t)**2 for t in g) <= p+1e-10
    for k in range(p):
        if k not in A:
            assert all(8*Q*dist(k*(a-b)) > p
                       for a in range(R) for b in range(a))

    qq = list(range(Q+1, 2*Q+1))
    c = [sum(e(-h*q) for q in qq)/p for h in range(p)]
    for q in range(p):
        close(sum(c[h]*e(q*h) for h in range(p)), int(q in qq))
    for q in qq:
        occupied = set()
        for b in range(1, 4):
            J = {n for n in range(1, 5*p//Q+1) if p*b+u-p <= q*n <= p*b+u-1}
            assert not (occupied & J)
            occupied |= J
            idx = {i for i in range(1, p+1) if (p*b+u-i) % q == 0}
            assert {p*b+u-q*n for n in J} == idx
            assert abs(len(J)*q-p) < q
            close(sum(f[(q*n) % p] for n in J), len(I & idx)-len(J)*len(I)/p)
            if prime(q):
                for k in A - {0}:
                    d = next(j for j in range(1, R+1) if 8*Q*dist(k*j) <= p)
                    a = (d*k + p//2)//p
                    value = abs(sum(e(k*q*(n+R)) for n in J))
                    if d == 1:
                        assert value <= 2+1e-8
                    else:
                        v = min((a*q) % d, (-a*q) % d)
                        assert v > 0 and value * v <= 2*d+1e-8

    # Discrete orthogonality on the multiplicative group, with all coefficients
    # expanded for three distinct completions.
    gen = next(a for a in range(2, p) if len({pow(a, j, p) for j in range(p-1)}) == p-1)
    units = [pow(gen, j, p) for j in range(p-1)]
    logs = {x: j for j, x in enumerate(units)}
    mult = [cmath.exp(2j*pi*j/(p-1)) for j in range(p-1)]
    def chi(j, x):
        return mult[j*logs[x % p] % (p-1)]

    corr_count = spectral_count = 0
    for a in range(1, R+1):
        for b in range(1, R+1):
            if a == b:
                continue
            z, inv = b-a, pow(b-a, -1, p)
            ratio = lambda n: (n+b)*pow(n+a, -1, p) % p
            assert {ratio(n) for n in range(p) if (n+a) % p} == set(range(p)) - {1}
            direct = sum(g[q*(n+a) % p]*g[q*(n+b) % p].conjugate()
                         for n in range(1, M+1) for q in qq)
            corr = [0j]*p
            for n in range(1, M+1):
                for q in units:
                    x, y = q*(n+a) % p, q*(n+b) % p
                    assert (y-x)*inv % p == q and y == ratio(n)*x % p
                    corr[q] += g[x]*g[y].conjugate()
                    corr_count += 1
            close(direct, sum(corr[q] for q in qq))
            for h in (0, 1, p//2):
                G = [g[x]*e(-h*x*inv) for x in range(p)]
                close(sum(G[1:]), Ghat[h*inv % p] - g[0])
                left = sum(corr[q]*e(h*q) for q in units)
                right = 0j
                for j in range(p-1):
                    coef = sum(G[x]*chi(j, x).conjugate() for x in units)
                    lam = sum(chi(j, ratio(n)).conjugate() for n in range(1, M+1))
                    right += abs(coef)**2*lam/(p-1)
                    spectral_count += 1
                close(left, right)
    print("p", p, "owner", u, "field identities", corr_count,
          "character coefficients", spectral_count)


def check_constants():
    e = F(1, 3)
    terminal = lambda epsilon, delta: 8*delta/(epsilon*(epsilon-delta))
    assert terminal(e,e**2/16) == F(24,47)
    assert terminal(e,e**2/80) == F(24,239)
    assert terminal(F(".32"),F(".008")) == F(25,39)
    assert (F(5,3) - 1 - F(".001") - F(24,47))/2 > F(".05")
    assert (F(5,3) - F(".992") - F(".001") - F(25,39))/F("1.68") > F(".01")
    assert 1 + F(".001") + F(24,239) < F(10,9)
    assert F(5,3) > F(1,2) + F(24,47)
    assert F(".78") - F(".5") > F(".008")
    print("All rational margins passed")


def check_sieve(N, k, z):
    assert N % 2 == 0 and gcd(N,k) == 1
    primes = [q for q in range(2, z+1) if all(q%d for d in range(2, isqrt(q)+1))]
    divisors = {d: [q for q in primes if d % q == 0] for d in range(1, z+1)
                if all(d % (q*q) for q in primes)}
    rho = lambda q: 1 if N*k % q == 0 else 2
    for q in primes:
        assert rho(q) == sum(x*(N-k*x) % q == 0 for x in range(q))
    alpha = lambda d: prod((F(rho(q),q) for q in primes if d % q == 0), start=F(1))
    w = {d: prod((F(rho(q),q-rho(q)) for q in factors), start=F(1))
         for d, factors in divisors.items()}
    G = sum(w.values())
    mu = {d: (-1)**len(factors) for d, factors in divisors.items()}
    weights = {d: sum(mu[l//d]*mu[l]*w[l] for l in divisors if l%d == 0)/G/alpha(d)
               for d in divisors}
    assert weights[1] == 1
    for d, factors in divisors.items():
        assert abs(weights[d]) <= 3**len(factors)
        assert sum(weights[l]*alpha(l) for l in divisors if l%d == 0) == mu[d]*w[d]/G
    assert sum(weights[d]*weights[l]*alpha(lcm(d,l)) for d in divisors
               for l in divisors) == 1/G
    for q in primes:
        s = F(1-alpha(q))/(1-F(1,q))**2
        assert (1+w[q])*(1-F(1,q))**2 == 1/s
        s0 = (1-F(1 if N%q == 0 else 2,q))/(1-F(1,q))**2
        if N%q == 0:
            assert s0*(1-F(1,q)) == 1
        else:
            assert s0*(1+F(1,q*(q-2))) == 1
        if k % q == 0:
            assert s == s0*(1+F(1,q-2))
    print("N", N, "k", k, "cutoff", z, "Selberg and local-factor checks passed")


def check_extended_exponents():
    for theta in (F('.9006'), F('.911'), F('.99'), F('.9999')):
        assert 2*(1-theta)+F('.22') < 1
        assert F(2,3)-(1-theta) > F('.56')

    def upperlog(x):
        assert 0 < x < 1
        return sum((-1)**(i+1)*x**i/i for i in range(1,12))

    for theta, density, margin in [(F('.911'), F('.002'), F('.00026')),
                                   (F('.911'), F('.0021'), F('.00010')),
                                   (F('.99'), F('.35'), F('.003'))]:
        for K in (F(5,3), F(2)):
            x = 2*(1-theta)/(3-K)
            assert (1-density)*K-theta-6*upperlog(x)-F('.0002') > margin

    print("extended exponents and density margins passed")


def check_period(p, R):
    tests = 0
    for a in range(1, R+1):
        for b in range(1, R+1):
            if a == b:
                continue
            wanted = set(range(2,p))
            data = [0]*(p+1)
            for n in range(1,p+1):
                if (n+a)*(n+b) % p == 0:
                    continue
                data[n] = (n+b)*pow(n+a,-1,p) % p
            assert len([t for t in data if t]) == p-2
            assert {t for t in data if t} == wanted
            for M in (p-R, p-1, p, p+2, 3*p-1, 5*p+2):
                periods, final = divmod(M,p)
                hist = [0]*p
                for n in range(1,M+1):
                    if (n+a)*(n+b) % p:
                        hist[(n+b)*pow(n+a,-1,p) % p] += 1
                assert M - sum(hist) <= 2*(periods+1)
                assert all(hist[t] == periods + int(t in data[1:final+1])
                           for t in range(2,p))
                assert hist[0] == hist[1] == 0
                tests += 1
    print("p", p, "complete-period checks", tests)


if __name__ == '__main__':
    if not __debug__:
        raise SystemExit("Run without -O to enable the checks.")
    exponents()
    for args in [(83, 8, 4, 38, 3), (127, 11, 4, 61, 47), (157, 9, 4, 87, 157)]:
        check(*args)
    check_constants()
    for n, k in [(2,1), (30,77), (154,195), (70,27), (180,143)]:
        check_sieve(n,k,91)
    check_extended_exponents()
    for p in (83,127,157):
        check_period(p,6)
