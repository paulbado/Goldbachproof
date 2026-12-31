"""Claude audit check 4: growing coprime grids (1b9dcdf/3eb61c5), full-cofactor
K_(2,k) grids (2fb743b) and mark-split six-cycles (38dc790).
Exponent/constant checks at the stated thresholds, independent enumeration of
the C6 colour dichotomy, the X,Y,Z identity, and random KST-bound tests."""
import math, random, itertools
from fractions import Fraction as F
random.seed(7)
out = {}
# --- growing grids, at T = 10^4 and a range of larger T
for T in [1e4, 3e4, 1e5, 1e6, 1e8]:
    lT = math.log(T); d = math.floor(T/(100*lT)); sig = 1/lT
    assert d >= 10
    # Rankin tail: T^-100 * exp(64 log T + 64/T) <= 2 T^-36
    assert -100*lT + 8*math.e**2*lT + 8*math.e**2/T <= math.log(2) - 36*lT
    # conflict count B0
    assert (4/3)/(T**2*lT) + 8*T**-36 <= 2/(T**2*lT)
    # factor (kT/(64 Delta))^(1/d) <= T^-3 : (-.035T + log T)/d <= -3 log T
    assert (-0.035*T + lT)/d <= -3*lT
    # sigma*u >= 1/4 with u = log(2(d+1))
    assert sig*math.log(2*(d + 1)) >= 0.25
    # 46(d+1) <= T/log T ; 6(d+1) <= T/log T
    assert 46*(d + 1) <= T/lT
    # tail root comparison: ((K+1)d + d(d-1)/2)/(3T^2 log T) <= 1/(30000 (log T)^3)
    assert ((1.68 + 1)*d + d*(d - 1)/2)/(3*T**2*lT) <= 1/(30000*lT**3)
out['first d at T=1e4'] = math.floor(1e4/(100*math.log(1e4)))
# dyadic prime-sum bound: sum_{p>=x} p^{-1-sigma} <= 3/u + (3/log2) e^{-sigma u}/(sigma u) < 20 when sigma u >= 1/4, u >= 4
for T in [1e4, 1e6]:
    lT = math.log(T); d = math.floor(T/(100*lT)); u = math.log(2*(d + 1)); sig = 1/lT
    out[f'prime-sum bound T={T:g}'] = 3/u + 3/math.log(2)*math.exp(-sig*u)/(sig*u)
    assert out[f'prime-sum bound T={T:g}'] < 20
# KST with conflicts: random bipartite graphs, check z <= (d-1)B0 M + L M^(1-1/d)(k-1)^(1/d) whenever no compatible K_(d,k)
def has_Kdk(adj, L, d, k, conflict):
    cols = {}
    for r, nb in adj.items():
        for tup in itertools.combinations(sorted(nb), d):
            if any(conflict(a, b) for a, b in itertools.combinations(tup, 2)): continue
            cols[tup] = cols.get(tup, 0) + 1
            if cols[tup] >= k: return True
    return False
tests = 0
for _ in range(300):
    L, M, d, k = random.randint(4, 9), random.randint(3, 9), random.randint(2, 3), random.randint(2, 4)
    pr = random.random()*0.7
    adj = {r: [l for l in range(L) if random.random() < pr] for r in range(M)}
    conf = {(a, b) for a in range(L) for b in range(L) if a < b and random.random() < 0.15}
    cf = lambda a, b: (min(a, b), max(a, b)) in conf
    deg = [1]*L
    for a, b in conf: deg[a] += 1; deg[b] += 1
    B0 = max(deg)
    if has_Kdk(adj, L, d, k, cf): continue
    z = sum(len(v) for v in adj.values())
    assert z <= (d - 1)*B0*M + L*M**(1 - 1/d)*(k - 1)**(1/d) + 1e-9
    tests += 1
out['KST conflict tests (no K_dk)'] = tests
# --- full-cofactor K_(2,k): exponents
assert F(745, 1000) + 1 - F(168, 100) == F(65, 1000)
assert 1 - F(65, 1000)/2 + F(3, 100)/2 == F(9825, 10000)
# --- mark split: integer balance exponent at j=16, girth exponent, crossed C6
W = F(19, 100)
out['lifted balance exponent j=16'] = 1 - F(5, 3) + 16*W/5
assert out['lifted balance exponent j=16'] < F(-58, 1000)
assert 16*2**(-1000*0.0587) < 1
out['girth exponent K/2+.935/16'] = F(84, 100) + F(935, 1000)/16
assert out['girth exponent K/2+.935/16'] == F(8984375, 10**7)
assert 3*2**(-1000*float(F(5, 3) - 1 - 3*W)) < 1
assert F(93, 100) + F(4, 5)*(F(5, 3) - F(156, 100)) > 1
# colour dichotomy: all 4^6 colourings of e1..e6, r-proper (e1!=e2,e3!=e4,e5!=e6), odd multiset == even multiset
typeA = typeB = other = 0
for c in itertools.product(range(4), repeat=6):
    if c[0] == c[1] or c[2] == c[3] or c[4] == c[5]: continue
    if sorted(c[0::2]) != sorted(c[1::2]): continue
    a = (c[0] == c[5] and c[2] == c[1] and c[4] == c[3]); b = (c[0] == c[3] and c[2] == c[5] and c[4] == c[1])
    assert a != b
    if a: typeA += 1
    elif b: typeB += 1
    else: other += 1
assert other == 0 and typeA == typeB == 24
out['C6 balanced r-proper colourings (A,B)'] = (typeA, typeB)
# X,Y,Z identity with random integers satisfying d1 d3 d5 = d2 d4 d6
for _ in range(2000):
    q1, q2, q3, p1, p2, p3 = (random.randint(2, 10**6) for _ in range(6))
    d1, d3, d5, d4 = (random.randint(1, 50) for _ in range(4))
    d2 = random.choice([x for x in range(1, 51) if (d1*d3*d5) % x == 0])
    rest = d1*d3*d5//d2
    if rest % d4: continue
    d6 = rest//d4
    X = q1*p1*d1 - q2*p3*d2; Y = q2*p2*d3 - q3*p1*d4; Z = q3*p3*d5 - q1*p2*d6
    assert p2*d3*d5*X + p3*d2*d5*Y + p1*d2*d4*Z == 0
# crossed-C6 constant: (1+H)(2H+1)(1+8x)^2 <= 486 H^2 x^2 for H,x >= 1
for H in [1, 1.5, 2, 10, 1e3]:
    for x in [1, 1.2, 3, 1e3]:
        assert (1 + H)*(2*H + 1)*(1 + 8*x)**2 <= 486*H*H*x*x + 1e-9
out['crossed vs walk exponents (K=5/3,s0=1.5,W=1/6)'] = (float(5 - 2*F(5, 3) + F(4, 10)*F(1, 6)), float(6 - 3*F(3, 2)))
for k, v in out.items():
    print(f'{k:48s} {v if not isinstance(v, F) else float(v)}')
print('check4 OK')
