"""Finite checks of the lifted prime-pair Fourier identity. Python 3.10+.

Toy cutoffs illustrate both prime and composite lifts. No spectral assumption
or infinite-range prime estimate is checked by this program.
"""
from cmath import exp
from math import gcd, isclose, isqrt, log, pi, sin, sqrt
from random import Random


def primes(n):
    v = bytearray([1])*(n+1)
    v[:2] = bytes(2)
    for p in range(2, isqrt(n)+1):
        if v[p]:
            v[p*p::p] = bytes((n-p*p)//p+1)
    return v


def sequences(p, n, v):
    a, b = [0.]*(p+1), [0.]*(p+1)
    for k in range(1, p+1, 2):
        t = k/p
        s = sqrt(t)
        f = s*(1-s)*(31-5*s-5*s**2-5*s**3+4*s**4)
        g = 89*t/21-124*t**2*s/15+6*t**3-4*t**4*s/7+t**5/5
        a[k] = v[k]*log(k)*f
        b[k] = v[n-k]*log(n-k)*(0.8+g/2)-v[n+k]*log(n+k)*(0.8-g/2)
    return a, b


def coefficients(p, a, b, q):
    # Group by n-m = k q. Return the coefficients of q C_q / P^2.
    co = {}
    for n in range(1, p+1, 2):
        if not a[n]:
            continue
        for m in range(n % q, p+1, q):
            k = (n-m)//q
            co[k] = co.get(k, 0.)+q*a[n]*b[m]/p**2
    return co


def integral(co, p, q, bound):
    def sinc(x):
        return sin(x)/x if x else 1.
    return bound/pi * sum(c*sinc(bound*k*q/p) for k,c in co.items())


def check(p, a, b, r):
    q = 2*r
    co = coefficients(p, a, b, q)
    true = sum(x*y for x,y in zip(a,b))/p
    edge = pi*p/q
    assert isclose(integral(co,p,q,edge), true, abs_tol=1e-8)
    # A second inversion by discrete orthogonality at a complete mesh.
    length = 2*(p//q)+1
    val = sum(c*exp(2j*pi*k*j/length)
              for k,c in co.items() for j in range(length))*p/(q*length)
    assert abs(val-true) < 1e-8
    # Independent additive-character computation of the same lifted sum.
    t = 1.371
    direct = sum(c*exp(1j*t*k*q/p) for k,c in co.items())
    def fold(v):
        w = [0j]*r
        for n, x in enumerate(v):
            w[(n//2)%r] += x*exp(1j*t*n/p)
        return w
    aa,bb = fold(a),fold(b)
    def tr(v,j):
        return sum(x*exp(2j*pi*j*n/r) for n,x in enumerate(v))
    alternate = (2/p**2)*sum(tr(aa,j)*tr(bb,j).conjugate() for j in range(r))
    assert abs(direct-alternate) < 1e-8
    middle = integral(co,p,q,log(p)**0.25)
    return true, middle, true-middle


def finite():
    cases = composite = negative = cancelling = 0
    rng = Random(51022)
    a,b = sequences(17,128,primes(145))
    total,mid,tail = check(17,a,b,5)
    assert mid > 0 > total > tail
    print("sign reversal at P=17, N=128, r=5:",total,mid,tail)
    for p in (137,401,1291,4201):
        n = 2*int(p**(5/3)/2)+2
        assert n**3 >= p**5 and 5*p < n
        v = primes(n+p)
        a,b = sequences(p,n,v)
        cutoff = max(5, int(p/(2*log(p)**1.25)))
        lifts = [r for r in range(cutoff+1,2*cutoff+1) if gcd(r,6)==1]
        for r in lifts:
            total, mid, tail = check(p,a,b,r)
            cases += 1
            composite += not v[r]
            negative += tail < 0
        print("P, N, r, signed diagonal, center, tail:",p,n,r,
              *(round(x,6) for x in (total,mid,tail)))
        # Two disjoint random supports. The full integral is exactly zero.
        a, b = [0.]*(p+1), [0.]*(p+1)
        for k in range(1,p+1,2):
            y = rng.random()*log(p)
            if y < 2:
                a[k] = log(p)
            elif y < 4:
                b[k] = log(p)
        total, mid, tail = check(p,a,b,r)
        assert total == 0 and mid == -tail
        cancelling += mid > 0
    print("lifts, composite lifts, negative prime-data tails, positive toy centers:",
          cases, composite, negative, cancelling)


def finite_local_factors():
    """Independent CRT checks of section 5 for prime, composite and shared factors."""
    from fractions import Fraction
    from math import prod
    small = [2,3,5,7]
    B = prod(small)
    units = [i for i in range(B) if gcd(i,B)==1]
    def factor(p, k, m):
        count = sum((m+2*k*u)%p != 0 for u in range(1,p))
        return Fraction(p*count, (p-1)**2)
    def cb(k,m):
        return prod(factor(p,k,m) for p in small[1:])
    checked = 0
    for m in (1,3,7,11,13,15,21,25,33,105,143,165):
        assert sum(cb(k,m) for k in range(B)) == B
        for k in (1,2,3,5,7,9,11,13,15,16,21,22,33,77,105,121,143):
            for sign in (-1,1):
                mod = 2*k*B
                good = sum(gcd(m+sign*2*k*u,mod)==1 for u in units)
                phiratio = prod(Fraction(p,p-1) for p in small+[11,13] if mod%p==0)
                actual = phiratio*Fraction(good,len(units))
                expected = 2*cb(sign*k,m)*prod(
                    Fraction(p,p-1)*int(m%p!=0) for p in [11,13] if k%p==0)
                assert actual == expected
                checked += 1
    print("local factors verified, complete periods:", checked, 12)


if __name__ == "__main__":
    finite_local_factors()
    finite()
