"""Claude audit check 3 (PR #121, 2026-12-31 12:00 UTC run).
Exact local (prime-by-prime) identities behind the switched Selberg sieve of 684e5e0 Sec. A
and the harmonic reference measure of 37d1b13 Sec. 1, plus the scalar margins quoted in the notes.
"""
import sys
from fractions import Fraction as Q

ok = True
def check(c, m):
    global ok
    print(('PASS ' if c else 'FAIL ') + m); ok = ok and c

primes = [p for p in range(2, 400) if all(p % q for q in range(2, int(p ** .5) + 1))]
# (i) 1/(phi(v) C_v) = R_N(v) for gcd(v,N)=1, i.e. phi(v)*C_v*R_N(v) = 1.  As an Euler product:
#     2*prod_{p>2} c2(p) * prod_{p|N,p>2} (p-1)/(p-2) * prod_{p|v} (1-1/p)(p-1)/(p-2) * prod_p (1+g(p))(1-1/p)
#     with g(p)=0 (p|N), 1/(p-1) (p|v), 1/(p-2) otherwise.  Check that every local factor is 1.
good = (2 * (1 - Q(1, 2)) == 1)                                   # p = 2 divides N
for p in primes[1:]:
    c2 = 1 - Q(1, (p - 1) ** 2)
    good &= (c2 * Q(p - 1, p - 2) * (1 - Q(1, p)) == 1)                                   # p | N
    good &= (c2 * (1 - Q(1, p)) * Q(p - 1, p - 2) * (1 + Q(1, p - 1)) * (1 - Q(1, p)) == 1)  # p | v
    good &= (c2 * (1 + Q(1, p - 2)) * (1 - Q(1, p)) == 1)                                  # p not | vN
check(good, '1/(phi(v)C_v)=R_N(v): all local factors equal 1 for p<400')
# (ii) S(N) * sum_d g_N(d)/d = 1 locally (37d1b13 Sec. 1)
good = True
for p in primes:
    if p == 2:
        good &= ((1 - Q(1, 2)) * 2 == 1); continue
    c2 = 1 - Q(1, (p - 1) ** 2)
    good &= ((1 + Q(1, p * (p - 2))) * c2 == 1)            # good odd p
    good &= ((1 - Q(1, p)) * c2 * Q(p - 1, p - 2) == 1)     # bad odd p (p | N)
check(good, 'S(N) sum g_N(d)/d = 1: local factors agree for p<400')
# (iii) Selberg weights: f_v(p)=1/p (p|v) or 1/(p-1); g=f/(1-f) = 1/(p-1) or 1/(p-2); g/f<=2
good = True
for p in primes[1:]:
    for f in (Q(1, p), Q(1, p - 1)):
        g = f / (1 - f); good &= (g / f <= 2) and (1 / f == 1 + 1 / g)
check(good, 'Selberg local weights: 1/f = 1 + 1/g and g/f <= 2')
# (iv) scalar margins
A0 = Q(1000, 1161); K0 = Q(5, 3); b = Q(223, 600); a = Q(379, 1500)
check(K0 - Q('1.414') == a and K0 - Q('1.295') == b, 'a = 5/3-1.414, b = 5/3-1.295')
d = Q(1, 15000)
check(2 * d / (Q(1, 2) - b - d) == Q(2, 1924) and Q('.86021') + Q(2, 1924) < A0, '37d1b13 (7): .86021+2/1924 < 1000/1161')
check(A0 - Q('.861290') > Q('.0000364') and A0 - Q('.8602012626373282') > Q('.00112'), 'count margins .0000364 and .00112')
check(Q(7, 6) - Q('1.1652807206967972') > Q('.00138'), 'weighted margin at K=5/3 > .00138')
check(Q(7, 6) - Q('1.1661562441938724') > Q('.00050'), 'weighted uniform margin > .00050 (K-1/2 >= 7/6)')
check(Q('1.1670335101458047') > Q(7, 6) + Q(2, 10000), 'delta_max=.0002 envelope FAILS (1.16703 > K-1/2 for all K<=5/3+.0002)')
check(abs(float(Q('.002561') / Q('340.099022')) - 7.53e-6) < 1e-8 and Q('.002561') / Q('.14') > Q('.01829'), 'TV and cap-excess thresholds')
print('ALL PASS' if ok else 'SOME FAIL')
sys.exit(0 if ok else 1)
