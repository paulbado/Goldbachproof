"""Continuum bounds for K=5/3. Run with Python 3, no dependencies.

All inequalities use fractions. Float conversions are for display only.
See research/proposals/chatgpt-2026-12-19-pairs.md for the error bounds.
"""
from fractions import Fraction as Q

K = Q(5, 3)
N = 2048
scale = 10**12

def log_approx(x):
    assert 1 <= x <= 2
    z = (x - 1)/(x + 1)
    y = z*z
    v = Q(0)
    for j in range(19, 0, -2):
        v = Q(1, j) + y*v
    return 2*z*v

def integral(pieces, second):
    total = error = Q(0)
    for lo, hi, func in pieces:
        step = (hi-lo)/N
        floors = sum((scale*func(lo + (2*i+1)*step/2)) // 1 for i in range(N))
        total += step*floors/scale
        error += (hi-lo)*(second*step*step/24 + Q(1, 10**10))
    return total-error, total+error

def f(t):
    s = K-t
    return log_approx(1/(s-1) if t <= Q(1,6) else 2*s-1)/s

def tri(x):
    return log_approx((K-2*x)/x)/(K-x)

def split(fun):
    return [(Q(0), Q(1,6), fun), (Q(1,6), Q(2,3), fun)]

def check(label, coeffs, r, k_lo, k_hi, a):
    num, den, slope = coeffs
    def C(u):
        return num/(den-slope*u)
    # Supremum of C and its first two derivatives on the upper interval.
    assert Q(num, den-slope) <= 9
    assert Q(num*slope,(den-slope)**2) <= 21
    assert Q(2*num*slope**2,(den-slope)**3) <= 92
    assert Q("1.34") < r < Q("1.36")
    b = K-1/r
    assert Q(".92") < b < Q(".93") and Q(".92") < a < Q(".93")
    assert 19*r/36 - Q(2,3) > 0

    def high(t):
        return (1-r*t)*f(t)
    def low(t):
        return (Q(1,3) + r/2*(K/3-t))*f(t)
    def singles(u):
        return r*(u-b)/u * C(u)
    def correction(u):
        return r*(u-b)/u * log_approx(2*(K-u))

    parts = [(Q(0),Q(1,6),high), (Q(1,6),Q(1,2),high), (Q(1,2),Q(2,3),low)]
    s = r/2+integral([(b,Q(1),singles)],200)[1]
    v = integral(parts,20)[1]
    w = integral([(b,Q(1),correction)],20)[0]
    cost = s + k_lo*(v-w)
    assert cost < Q(".999999")

    def d(u):
        return (C(u)-k_hi*log_approx(2*(K-u)))/u
    d0, d1 = integral([(a,Q(1),d)],400)
    r0, r1 = integral([(a,Q(1),lambda u:(K-u)*d(u))],400)
    assert r1 > r0 > 0 and d0 > 0
    l0 = (Q(1,2)-k_hi*(e1-K*b0))/r1
    l1 = (Q(1,2)-k_hi*(e0-K*b1))/r0
    assert Q(".9999") < l0 < l1 < 1 and l0*d0 > Q(".55")
    mass = l0*d0 + k_hi*(j0-2*b1)
    assert mass > Q("1.000001")
    print(f"{label}: {float(k_lo)} to {float(k_hi)}")
    print(f"  upper enclosures S={float(s):.11f}, Jc={float(v-w):.11f}, cost={float(cost):.11f}")
    print(f"  lower enclosure for dual mass={float(mass):.11f}")

if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Use Python without -O to retain the rational assertions")
    j0, j1 = integral(split(f),10)
    e0, e1 = integral(split(lambda t:t*f(t)),13)
    b0, b1 = integral([(Q(1,2),K/3,tri)],50)
    check("F", (36,13,9), Q("1.3535"), Q("2.29138"), Q("2.2945"), Q(".928204"))
    check("L", (108,34,21), Q("1.3449"), Q("2.30764"), Q("2.3107"), Q(".923494"))
