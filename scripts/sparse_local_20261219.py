"""Power margins, rational log bounds, and finite phase identities for the local argument."""
from fractions import Fraction as F
from math import gcd, lcm, isqrt

def upper_log1p(z):
    """Alternating upper bound on log(1+z) for 0<z<1."""
    assert 0 < z < 1
    return sum((-1)**(i+1) * z**i/i for i in range(1, 12))



def check_margins(A=F(".289")):
    theta, T, r0 = F(".911"), F(".68"), F(".205")
    force = min(k - theta - 6*upper_log1p(2*(1-theta)/(3-k))
                for k in (F(5, 3), 1+T))
    assert force > F(".0038")
    cut, delta = F(".842"), F(".06")
    cap = theta-cut
    exps = {
        "small Type I": A/2-r0,
        "Vaughan length": A-F(1, 3),
        "diagonal": theta-1+max(A-r0, 2*A-F(1, 2)),
        "first derivative": A+2*(A+theta-1)+theta-F(5, 3),
        "second derivative": 2*A-1+T/2,
        "inverse term before cut": 2*A+cut/2-1,
        "residual range has bounded number of partners": cap+theta-1,
        "derivative approximation": T+cap-cut+delta,
        "first derivative at nonresonant points": 2*delta-(cut-cap)/2,
        "resonant contribution from interval lengths": 2*A+theta/2-1-delta,
        "resonant contribution from rounding": 2*A+T-3*cut/2,
        "extra j term": 3*A/2+3*r0/2+theta-2+T/2,
        "extra j inverse term": 2*A+3*theta/2-2,
    }
    print("A", float(A), "force >", round(float(force)-1e-8, 8))
    for name, exp in exps.items():
        print(name, float(exp))
        assert exp < 0


def prime(n):
    return n >= 2 and all(n % r for r in range(2, isqrt(n) + 1))


def check_identities(P):
    R, X = 10*P, 5*P**2//2
    I = [i for i in range(3, P+1) if prime(i)]
    Q = [q for q in I if q*q>P]
    f = {x % R: sum(1 for q in Q if x % q == 0)
         for x in range(X-3*P, X+3*P+1)}
    assert len(f) == 6*P+1
    for N in range(X-P, X+P+1):
        assert sum(f[(N-i) % R] for i in I) == sum(
            sum((N-i) % q == 0 for i in I) for q in Q)
    nchecks = 0
    for q in Q:
        for k in range(R):
            alpha = F(k, R)
            h = (2*q*k+R)//(2*R)
            if h % q == 0 or abs(P*(alpha-F(h,q))) > 1:
                continue
            for d in range(1, isqrt(isqrt(P))+1):
                a = (2*d*k+R)//(2*R)
                if gcd(a, d) != 1:
                    continue
                v = P*(alpha-F(a, d))
                j = d*h-a*q
                assert j and gcd(j, d) == 1
                assert abs(v-F(P*j,d*q)) <= 1
                assert alpha-F(h,q) == v/P - F(j,d*q)
                nchecks += 1
        for d in range(1, isqrt(isqrt(P))+1):
            for b in range(1, isqrt(isqrt(P))+1):
                for a in range(d):
                    for c in range(b):
                        if gcd(a,d) != 1 or gcd(c,b) != 1:
                            continue
                        j, u = (-a*q) % d, (-c*q) % b
                        if j*b == u*d:
                            assert (a,d) == (c,b)
                        else:
                            assert abs(F(j,d)-F(u,b)) >= F(1, lcm(d,b))
    print("P", P, "cyclic convolution and frequency identities", nchecks)
    assert nchecks > 0


if __name__ == "__main__":
    check_margins()
    for P in [83, 269]:
        check_identities(P)
