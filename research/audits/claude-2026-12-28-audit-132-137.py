#!/usr/bin/env python3
"""Independent checks for Claude Code audit audit-132-137 (PRs #132-#137), 2026-12-28.
Re-implements every numeric claim from the notes' formulas (not from their scripts).
Run: python3 -I claude-2026-12-28-audit-132-137.py
"""
import math
from fractions import Fraction as Fr
from scipy.integrate import quad
import sympy as sp
from sympy import primerange, isprime, factorint, nextprime, prevprime, mobius

RES = []
def check(name, cond, info=""):
    RES.append(bool(cond))
    print(("PASS " if cond else "FAIL ") + name + ((" | " + info) if info else ""))

EG = math.exp(0.5772156649015329)
LOG2 = math.log(2)

# ---------------------------------------------------------------- #132
print("== #132 near-linear private collapse")
check("#132 exp(gamma)<1.79", EG < 1.79, "%.6f" % EG)
v = 8 * 1.79 * .06 / .94 ** 2
check("#132 Wall-I proxy 8*1.79*.06/.94^2<.973", v < .973, "%.10f" % v)
v_true = 8 * EG * .06 / .94 ** 2
check("#132 true normalized limit at delta=.06 (<1)", v_true < 1, "%.6f -> D/m >= %.4f" % (v_true, 1 - v_true))
# local Euler factor 1 + h(s) sum s^-a = (s-1)/(s-2)
ok = all(1 + Fr(s - 1, s - 2) * Fr(1, s - 1) == Fr(s - 1, s - 2) for s in primerange(3, 2000))
check("#132 Euler factor identity", ok)
# singular series of forms t, N-kt equals 2*C2*h(k)h(N): local factor check
def hfun(n):
    r = Fr(1)
    for s in factorint(n):
        if s > 2:
            r *= Fr(s - 1, s - 2)
    return r
ok = True
for s in primerange(3, 400):
    # rho=1 local factor (1-1/s)/(1-1/s)^2 ; rho=2 factor (1-2/s)/(1-1/s)^2
    f1 = Fr(1) / (1 - Fr(1, s)); f2 = (1 - Fr(2, s)) / (1 - Fr(1, s)) ** 2
    ok &= (f1 / f2 == Fr(s - 1, s - 2))
check("#132 S_N(k)=2C2 h(N)h(k) local ratio", ok)
# finite harmonic prefix inequality, exact rationals
import random
random.seed(1)
ok = True; cnt = 0
for _ in range(300):
    N = 2 * random.randint(10, 10 ** 6); X = random.randint(3, 400)
    lhs = sum(hfun(k) / k for k in range(1, X + 1) if math.gcd(k, 2 * N) == 1)
    rhs = Fr(1)
    for s in primerange(3, X + 1):
        if N % s:
            rhs *= Fr(s - 1, s - 2)
    ok &= lhs <= rhs; cnt += 1
check("#132 harmonic prefix sum<=Euler product (%d exact cases)" % cnt, ok)
# 2*C2*prod_{2<s<=X}(s-1)/(s-2) ~ exp(gamma) log X
X = 10 ** 6
lg = 0.0; lc = 0.0
for s in primerange(3, X + 1):
    lg += math.log((s - 1) / (s - 2))
C2 = 0.6601618158468696
val = 2 * C2 * math.exp(lg) / math.log(X)
check("#132 2C2 prod(s-1)/(s-2)/log X -> e^gamma", abs(val / EG - 1) < .01, "ratio %.5f at X=1e6" % (val / EG))

# brute force Lean definitions
def labels(P):
    return [i for i in primerange(3, P + 1)]
def private_count(P, N):
    L = labels(P); B = 0
    for i in L:
        a = N - i; priv = False
        for r, e in factorint(a).items():
            pe = r ** e
            if all((N - j) % pe for j in L if j != i):
                priv = True; break
        B += priv
    return B, len(L)
def badfamily(P, N):
    if not (P < N and N % 2 == 0):
        return False
    for i in labels(P):
        a = N - i
        if isprime(a): return False
        if max(factorint(a)) >= P: return False
    return True
# small-base lemma: each prime base owns at most one private row
ok = True; cases = 0
for P in [53, 101, 211]:
    for N in range(P + 1 + (P % 2 == 0), 6 * P, 2):
        if N % 2: continue
        L = labels(P); owners = {}
        for i in L:
            for r, e in factorint(N - i).items():
                pe = r ** e
                if all((N - j) % pe for j in L if j != i):
                    owners.setdefault(r, set()).add(i)
        # a base can only own one row with its minimal private power; check the lemma as stated:
        for r, s in owners.items():
            # if q^a private on i and q^b private on j, smaller power divides both -> contradiction
            ok &= len(s) <= 1
        cases += 1
check("#132 at most one private owner per prime base (%d heights)" % cases, ok)
# gap-window equivalence: for 3p+3<=N<3P+3, BadFamily <=> no prime N-i
ok = True; cases = 0
for p in primerange(5, 1200):
    P = nextprime(p)
    for N in range(3 * p + 3, 3 * P + 3, 2):
        if N % 2: continue
        nb = all(not isprime(N - i) for i in labels(P))
        ok &= (badfamily(P, N) == nb); cases += 1
check("#132 gap-window equivalence (%d heights)" % cases, ok)
# N=3p+3: PreviousRankConditions (N%p == 3%p) and MultipleDeficits at moderate p
ok = True; md = True
for p in [101, 211, 401, 809]:
    P = nextprime(p); N = 3 * p + 3
    ok &= (N % p == 3 % p)
    B, m = private_count(P, N)
    md &= (m - B >= 2)
check("#132 N=3p+3 prev-rank congruence", ok)
check("#132 N=3p+3 MultipleDeficits at p in {101,211,401,809}", md)

# ---------------------------------------------------------------- #133
print("== #133 joint capped excess")
k0, k1 = 5 / 3, 12 / 7
def CK(K): return 4 / (2 - K)
def Uprof(K, h, prof):
    if prof == 'none' or h >= 1: return 0.0
    A, B = (5 - K, 2) if prof == 'H' else (6 - K, 3)
    num = quad(lambda t: 12 * (t - h) / (t * (A - B * t)), h, 1, limit=200)[0]
    closed = (12 / A) * (-h * math.log(1 / h) + (A / B - h) * math.log((A - B * h) / (A - B)))
    assert abs(num - closed) < 1e-9
    return closed
def C2_133(K, h, v):
    def inner(s):
        a = max(s - 1, v, .5); b = s / 2
        if b <= a: return 0.0
        return quad(lambda t: max(0.0, min(t - v, s - h - v)) / (t * (s - t)), a, b, limit=200,
                    points=[x for x in [s - h] if a < x < b])[0]
    if h + v >= K: return 0.0
    return CK(K) * quad(inner, h + v, K, limit=200)[0]
def C3_133(K, h, v):
    if K <= 1.5: return 0.0
    return (2 * CK(K) / 3) * quad(lambda b: max(0.0, 1.5 + b - h - v) * b * b / (1 + 2 * b), 0, K - 1.5,
                                  points=[max(0, h + v - 1.5)])[0]
targ = {'none': (.2645, 1.12), 'H': (.3165, .97), 'F': (.3176, .97)}
ncell = 120
mins = {}
for prof in ['none', 'H', 'F']:
    mm = 1e9; wmax = 0
    for c in range(ncell):
        k = k0 + (k1 - k0) * c / ncell; kk = k0 + (k1 - k0) * (c + 1) / ncell; d0 = k - k0
        if prof == 'none': h, v = 1.0, k - 1 - .075 - .3 * d0
        elif prof == 'H': h, v = .911 + .112 * d0, .649 + .665 * d0
        else: h, v = .908 + .114 * d0, .651 + .666 * d0
        assert h + v > max(2 * (kk - 1), 1.5) and h + v < k and h > kk - 1 and h >= kk / 2 and v > .5
        low = (k - .5 - h - Uprof(kk, h, prof) - C2_133(kk, h, v) - C3_133(kk, h, v)) / v
        a, sl = targ[prof]
        mm = min(mm, low - (a + sl * (kk - k0)))
        wmax = max(wmax, (kk - h) / v)
        if c == 0:
            print("   %s cell0: U=%.6f C2=%.6f C3=%.6f lower=%.6f" % (prof, Uprof(kk, h, prof), C2_133(kk, h, v), C3_133(kk, h, v), low))
    mins[prof] = mm
    check("#133 %s affine lower certified on 120 cells" % prof, mm > 0, "min margin %.6f" % mm)
    check("#133 %s witness cost (K-h)/v<1.18" % prof, wmax < 1.18, "max %.4f" % wmax)
# pointwise inequality (2) on random configurations
random.seed(2); ok = True
for _ in range(20000):
    h = random.uniform(.85, 1); v = random.uniform(.5, .8)
    j = random.choice([0, 1, 2, 3]); ts = sorted(random.uniform(.5, 1) for _ in range(j))
    T = sum(ts); W = sum(min(t, h) for t in ts) - h
    rhs = h + sum(max(0, t - h) for t in ts) + ((v + max(0, W - v)) if j >= 2 else 0)
    ok &= T <= rhs + 1e-12
check("#133 pointwise clipping inequality (2), 20000 random rows", ok)
check("#133 tuz>=(1+2b)/8 random", all((.5 + x) * (.5 + y) * (.5 + z) >= (1 + 2 * (x + y + z)) / 8 - 1e-15
      for x, y, z in [(random.random() * .3, random.random() * .3, random.random() * .3) for _ in range(5000)]))

# ---------------------------------------------------------------- #134
print("== #134 crowded star budget")
def Cprof(K, t, prof):
    return 12 / (5 - K - 2 * t) if prof == 'H' else 12 / (6 - K - 3 * t)
res134 = {}
for prof, d0, rs, deb, claim in [('H', .3165, .321, .012, .2733), ('F', .3176, .322, .01215, .2763)]:
    big = 4 * rs ** 3 / LOG2 ** 2
    Kcap = k0 + (rs - d0) / .97
    M1 = (5 / 3) * (1 - rs) - .5
    h = .925
    I = quad(lambda t: (1 / h - 1 / t) * Cprof(1.672, t, prof), h, 1)[0]
    U1 = .5 * ((1 / h - 1) * M1 - I)
    star = 4 * d0 ** 3 / (LOG2 - deb) ** 2
    check("#134 %s large-r branch 4r^3/log2^2 > claim" % prof, big > claim, "%.5f" % big)
    check("#134 %s small-r branch forces K<=1.672" % prof, Kcap <= 1.672, "K<=%.5f" % Kcap)
    check("#134 %s U1 > chosen debit" % prof, U1 > deb, "U1=%.8f" % U1)
    check("#134 %s 4d0^3/(log2-debit)^2 > claim" % prof, star > claim, "%.6f" % star)
v = 4 * .2645 ** 3 / LOG2 ** 2
check("#134 no-profile 4*.2645^3/log2^2>.1540", v > .1540, "%.6f" % v)
v = 4 * .3176 ** 3 / LOG2 ** 2
check("#134 plain Jensen at F = .26671", abs(v - .26671) < 5e-5, "%.6f" % v)
# Mertens: sum_{sqrt P<q<=P}1/q -> log 2 ; finite value
P = 10 ** 7
s = sum(1 / q for q in primerange(int(P ** .5) + 1, P + 1))
check("#134 sum_{sqrtP<q<=P}1/q ~ log2 at P=1e7", abs(s - LOG2) < .01, "%.5f" % s)

# finite inequality (1) of #134 and (1) of #135 on genuine heights
def row_data(P, N):
    L = labels(P); m = len(L)
    J = [q for q in primerange(int(math.isqrt(P)) + 1, P + 1)]
    n = {q: sum(1 for i in L if (N - i) % q == 0) for q in J}
    rows = {}
    for i in L:
        a = N - i; fac = factorint(a)
        priv = any(all((N - j) % (r ** e) for j in L if j != i) for r, e in fac.items())
        hi = [q for q in fac if q in n]
        rows[i] = (priv, hi, fac)
    return L, m, n, rows
random.seed(3); ok1 = ok2 = True; nh = 0; mx = 0
for P in [101, 211, 503, 1009]:
    for _ in range(25):
        lo = int(P ** (5 / 3)); hi_ = int(P ** (12 / 7))
        N = random.randrange(lo, hi_) // 2 * 2
        L, m, n, rows = row_data(P, N)
        RD = 0.0; A = []
        for i, (priv, hi, fac) in rows.items():
            if priv: continue
            qs = sorted(hi)
            for x in range(len(qs)):
                for y in range(x + 1, len(qs)):
                    RD += qs[x] * qs[y] * (n[qs[x]] - 1) * (n[qs[y]] - 1)
            if len(qs) >= 2: A.append(qs)
        RD /= m ** 3; mx = max(mx, RD)
        if not A: continue
        nh += 1
        # #134 (1)
        c = {}
        for qs in A:
            for q in qs[:2]: c[q] = c.get(q, 0) + 1
        Bp = sum(c[q] / (q * (n[q] - 1)) for q in c)
        ok1 &= RD >= 4 * (len(A) / m) ** 3 / Bp ** 2 * (1 - 1e-12)
        # #135 (1)
        G = X = 0.0
        for qs in A:
            t = [math.log(q) / math.log(P) for q in qs]; j = len(qs)
            G += (j - 1) ** (-2 / 3) * sum(t[x] * t[y] for x in range(j) for y in range(x + 1, j))
            X += sum(t[x] ** 3 / (qs[x] * (n[qs[x]] - 1) / m) for x in range(j))
        G /= m; X /= m
        ok2 &= RD >= 4 * G ** 3 / X ** 2 * (1 - 1e-12)
check("#134 finite Jensen inequality (1) on %d genuine heights" % nh, ok1, "max R_D %.4f" % mx)
check("#135 finite cubic Holder inequality (1) on %d genuine heights" % nh, ok2)

# ---------------------------------------------------------------- #135 weighted-all-arms
print("== #135 weighted all arms")
check("#135 sum t^3/q density: int_.5^1 t^2 dt = 7/24", abs(quad(lambda t: t * t, .5, 1)[0] - 7 / 24) < 1e-14)
P7 = 10 ** 7
s = sum((math.log(q) / math.log(P7)) ** 3 / q for q in primerange(int(P7 ** .5) + 1, P7 + 1))
check("#135 finite sum t^3/q at P=1e7 ~ 7/24", abs(s - 7 / 24) < .01, "%.5f" % s)
c = .6299
check("#135 c=.6299<4^(-1/3)", c < 4 ** (-1 / 3))
def C2_135(K, h, l):
    def inner(u):
        b = min(u, K - u)
        if b <= .5: return 0.0
        return quad(lambda t: max(0.0, (1 - l * u) * t + min(u, h) - h) / (t * u), .5, b, limit=200)[0]
    return CK(K) * quad(inner, .5, min(1, 1 / l), limit=200, points=[h, K / 2])[0]
def C3_135(K, h, l):
    return (8 / (3 * (2 - K))) * quad(lambda b: max(0.0, (1 - l * c) * b + 1.5 - h - .75 * l * c) * b * b / (1 + 2 * b), 0, K - 1.5)[0]
def f(t): return t * t * (1 - t)
for (h, l) in [(1, .96), (.914, 1.076)]:
    vv = 5 / 7
    check("#135 AP2 separation 2v-h-lv^2<0, lv<1 at (h,l)=(%s,%s)" % (h, l), 2 * vv - h - l * vv * vv < 0 and l * vv < 1,
          "%.5f" % (2 * vv - h - l * vv * vv))
def Gmin(prof, h, l, w0):
    out = 1e9
    for cc in range(ncell):
        k = k0 + (k1 - k0) * cc / ncell; kk = k0 + (k1 - k0) * (cc + 1) / ncell
        U = Uprof(kk, h, prof)
        g = (k - .5 - h - w0 * (kk - h) - U - C2_135(kk, h, l) - C3_135(kk, h, l)) / l
        out = min(out, g)
    return out
g_none0 = Gmin('none', 1.0, .96, 0); g_none5 = Gmin('none', 1.0, .96, .005)
v0 = 4 * g_none0 ** 3 / (7 / 24) ** 2; v5 = 4 * g_none5 ** 3 / (7 / 24) ** 2
check("#135 no-profile w=0 lower > .229", v0 > .229, "%.6f (G=%.6f)" % (v0, g_none0))
check("#135 no-profile w=.005 lower > .215", v5 > .215, "%.6f" % v5)
hd = .937
check("#135 f(.5)>f(hd), f unimodal max 2/3", f(.5) > f(hd))
for prof, w0, S0, rbar, d0 in [('F', 0, .410, .367, .0078), ('H', 0, .406, .366, .0077),
                               ('F', .005, .389, .361, .0079), ('H', .005, .385, .360, .0078)]:
    rmax = (S0 * LOG2 ** 2 / 4) ** (1 / 3)
    M1 = (5 / 3) * (1 - rbar - w0) - .5
    I = quad(lambda t: (f(hd) - f(t)) * Cprof(12 / 7, t, prof), hd, 1)[0]
    deb = .5 * (f(hd) * M1 - I)
    G = Gmin(prof, .914, 1.076, w0)
    val = 4 * G ** 3 / (7 / 24 - d0) ** 2
    nodeb = 4 * G ** 3 / (7 / 24) ** 2
    check("#135 %s w0=%s: r<=%.5f<rbar, debit %.6f>d0, 4G^3/(7/24-d0)^2=%.6f>S0" % (prof, w0, rmax, deb, val),
          rmax < rbar and deb > d0 and val > S0, "no-debit %.6f" % nodeb)

# ---------------------------------------------------------------- #135 crt-top-tail
print("== #135 supplement crt-top-tail")
p = sp.symbols('p', positive=True)
Delta1 = 3 / (p - 3) - 1 / (p - 1)
expr = sp.simplify((1 + Delta1) * (1 - 1 / p) ** 2 - (1 + 1 / p ** 2 + 4 / (p * (p - 3))))
check("#135tt (1+Delta_p)(1-1/p)^2 = 1+1/p^2+4/(p(p-3)) at p|N", expr == 0)
ok = all(1 + Fr(1, q * q) + Fr(4, q * (q - 3)) <= 1 + Fr(11, q * q) for q in primerange(5, 5000))
check("#135tt <=1+11/p^2 for p>=5", ok)
ok = True
for q in primerange(5, 5000):
    for rho in (1, 2):
        D = Fr(3, q - 3) - Fr(rho, q - rho)
        ok &= 0 <= D <= Fr(7, q)
check("#135tt 0<=Delta_p<=7/p for rho in {1,2}", ok)
check("#135tt (1+7/p)/(1-1/p)<=1+10/p, p>=5", all((1 + Fr(7, q)) / (1 - Fr(1, q)) <= 1 + Fr(10, q) for q in primerange(5, 5000)))
check("#135tt A*_N A_N(k): (1-2/p)/(1-1/p)^2<=1", all((1 - Fr(2, q)) / (1 - Fr(1, q)) ** 2 <= 1 for q in primerange(5, 5000)))
# local roots of q(N-bq)(N-b'q) mod p
ok = True
for pp in [5, 7, 11, 13]:
    for N in range(pp):
        for b in range(pp):
            for bp in range(pp):
                if math.gcd(b * bp, 1) != 1: pass
                if (N % pp == 0 and (b % pp == 0 or bp % pp == 0)): continue  # excluded by gcd(bb',N)=1
                if N % pp and (b * bp) % pp == 0 and False: pass
                roots = sum(1 for x in range(pp) if (x * (N - b * x) * (N - bp * x)) % pp == 0)
                if N % pp == 0: ok &= roots == 1
                elif (b * bp * (b - bp)) % pp: ok &= roots == 3
                else: ok &= 1 <= roots <= 3
check("#135tt local roots rho(p)", ok)
check("#135tt eta=.18 admissible at h=.9", .9 - (12 / 7 - 1) > .18)

# ---------------------------------------------------------------- #136
print("== #136 crt product saturation")
Dsym = 1 / ((1 - 2 / p) * (1 - 1 / p) ** 2) - 1 / ((1 - 1 / p) * (1 - 1 / p) ** 2)
check("#136 Delta_p = (1-1/p)^-3/(p-2)", sp.simplify(Dsym - (1 - 1 / p) ** -3 / (p - 2)) == 0)
ok = all(((1 - Fr(1, q)) ** -3 / (q - 2)) <= Fr(1, q) + Fr(25, q * q) and
         (1 + (1 - Fr(1, q)) ** -3 / (q - 2)) * (1 - Fr(1, q)) <= 1 + Fr(25, q * q) for q in primerange(5, 20000))
check("#136 Delta_p<=1/p+25/p^2 and (1+Delta)(1-1/p)<=1+25/p^2", ok)
check("#136 g*_p>=4/p (1-2/p<=(1-1/p)^2)", all(1 / ((1 - Fr(2, q)) * (1 - Fr(1, q)) ** 2) - 1 >= Fr(4, q) for q in primerange(5, 3000)))
check("#136 (1+p/(p-1)^2)(1-1/p) = 1+1/(p(p-1))", all((1 + Fr(q, (q - 1) ** 2)) * (1 - Fr(1, q)) == 1 + Fr(1, q * (q - 1)) for q in primerange(2, 3000)))
# local densities by brute force
ok3 = ok4 = True
for pp in [5, 7]:
    for N in range(pp):
        for r in range(1, pp):
            for b in range(pp):
                if N % pp == 0 and b % pp == 0: continue
                good = sum(1 for q in range(pp) for a in range(pp) for c_ in range(pp)
                           if q % pp and (N - b * r * q) % pp and (N - b * r * q - 2 * a * q) % pp and (N - b * r * q - 2 * c_ * r) % pp)
                sp_ = 1 if (N * b) % pp == 0 else 2
                ok3 &= Fr(good, pp ** 3) == (1 - Fr(sp_, pp)) * (1 - Fr(1, pp)) ** 2
            good4 = sum(1 for b in range(pp) for q in range(pp) for a in range(pp) for c_ in range(pp)
                        if q % pp and (N - b * r * q) % pp and (N - b * r * q - 2 * a * q) % pp and (N - b * r * q - 2 * c_ * r) % pp)
            ok4 &= Fr(good4, pp ** 4) == (1 - Fr(1, pp)) ** 4
check("#136 three-coordinate local density v_p", ok3)
check("#136 four-coordinate local density (1-1/p)^4", ok4)
# truncated cancellation (5): A_N * sum_{b<=X0,(b,N)=1} (b/phi(b))/b  vs log(2X0)+log(2L)
ok = True; worst = 0
for N in [2 * 3 * 5 * 7 * 11 * 13 * 17 * 19 * 23, 2 * 3 * 5 * 7 * 11 * 13 * 17 * 19 * 23 * 29 * 31, 10 ** 12 + 2, 2 ** 40]:
    AN = Fr(1)
    for s_ in factorint(N): AN *= Fr(s_, s_ - 1)
    L = math.log(N) / 1.7
    for X0 in [10, 100, 3000]:
        sm = sum(float(sp.totient(b)) ** -1 for b in range(1, X0 + 1) if math.gcd(b, N) == 1)
        ratio = float(AN) * sm / (math.log(2 * X0) + math.log(2 * L))
        worst = max(worst, ratio)
check("#136 truncated cancellation (5) bounded ratio on smooth N", worst < 3, "max ratio %.3f" % worst)
check("#136 H exponent (2-K-delta)/2 >= .1 at K=12/7, delta=.05", (2 - 12 / 7 - .05) / 2 >= .1, "%.4f" % ((2 - 12 / 7 - .05) / 2))

# ---------------------------------------------------------------- #137
print("== #137 primo-radius GRH signed")
# identity (8): 1_{(n,N)=1} mu(n)/phi(n) = (a0 * h_N)(n)
def hN(n, N):
    r = Fr(1)
    for q, e in factorint(n).items():
        r *= Fr(1, q ** e) if N % q == 0 else Fr(-1, (q - 1) * q ** e)
    return r
ok = True
for N in [12, 3 * 354140, 2 * 3 * 5 * 7 * 11]:
    for n in range(1, 400):
        lhs = Fr(int(mobius(n)), int(sp.totient(n))) if math.gcd(n, N) == 1 else Fr(0)
        rhs = sum(Fr(int(mobius(d)), d) * hN(n // d, N) for d in sp.divisors(n))
        ok &= lhs == rhs
check("#137 convolution identity (8)", ok)
# F_N(D) small (truncated Mobius/phi sum), numerically
Dd = 200000
mu = [0] * (Dd + 1); phi = list(range(Dd + 1)); mu[1] = 1
isc = [True] * (Dd + 1); primes = []
for i in range(2, Dd + 1):
    if isc[i]:
        primes.append(i); mu[i] = -1
    for q in primes:
        if i * q > Dd: break
        isc[i * q] = False
        if i % q == 0: mu[i * q] = 0; break
        mu[i * q] = -mu[i]
for q in primes:
    for k in range(q, Dd + 1, q): phi[k] -= phi[k] // q
for N in [3 * (prevprime(10 ** 9) + 1), 2 * 3 * 5 * 7 * 11 * 13 * 17 * 19]:
    F1 = sum(mu[d] / phi[d] for d in range(1, Dd // 10 + 1) if mu[d] and math.gcd(d, N) == 1)
    F = sum(mu[d] / phi[d] for d in range(1, Dd + 1) if mu[d] and math.gcd(d, N) == 1)
    check("#137 F_N(D) decays (D=2e4 -> 2e5), N=%d" % N, abs(F) < abs(F1) and abs(F) < .05, "F=%.2e -> %.2e" % (F1, F))
# sign classification and identity (1) on actual heights with a diagnostic D
def LD(a, D):
    ps = list(factorint(a))
    s_ = 0
    from itertools import combinations
    for k in range(len(ps) + 1):
        for cmb in combinations(ps, k):
            d = math.prod(cmb)
            if d <= D: s_ += (-1) ** k
    return s_
ok_id = ok_sign = True; neg = {}; nh = 0
for p0 in [10007, 20011, 30011, 50021, 70001]:
    P0 = nextprime(p0); N = 3 * p0 + 3
    D = int(round(N ** (1 / 3))) + 2
    while D * D >= N - P0: D -= 1
    assert D ** 3 > N and D < math.isqrt(N)
    nh += 1; G = 0; tot = 0
    for i in primerange(3, P0 + 1):
        if N % i == 0: continue
        a = N - i
        fac = factorint(a); Om = sum(fac.values())
        l = LD(a, D)
        T = (1 if Om == 1 else 0) - l
        G += isprime(a); tot += l + T
        if Om == 1: ok_sign &= (T == 0)
        if Om == 3:
            ok_sign &= T >= 0
            if len(fac) == 3 and max(fac) <= D:
                ps = sorted(fac); pairs = [ps[0] * ps[1], ps[0] * ps[2], ps[1] * ps[2]]
                ok_sign &= T >= 1 and (T == 2 if min(pairs) > D else True)
        if Om in (2, 4) and T < 0:
            # must be one of the three exceptional types
            ps = sorted(fac)
            if Om == 2: typ = 'semi'; ok_sign &= ps[0] > D
            else:
                small = [q for q in ps if q <= D]
                ok_sign &= len(small) == 3 and T == -1
                typ = 'rep' if len(fac) == 3 else 'four'
            neg[typ] = neg.get(typ, 0) + 1
        if Om == 4 and T < 0 and len(fac) == 4:
            ok_sign &= max(fac) > D
    ok_id &= (tot == G)
check("#137 identity (1) G=sum(L_D+T_D) on %d heights 3p+3" % nh, ok_id)
check("#137 sign classification Omega<=4 (neg types %s)" % neg, ok_sign)
pE, PE, NE, iE, DE = 354139, 354143, 1062420, 73, 500
aE = NE - iE
check("#137 five-factor example", isprime(pE) and nextprime(pE) == PE and NE == 3 * pE + 3 and isprime(iE)
      and math.gcd(iE, NE) == 1 and aE == 11 * 13 * 17 * 19 * 23 and LD(aE, DE) == 6 and DE ** 2 < aE and DE ** 3 > NE
      and DE < math.isqrt(NE) and DE ** 2 < NE - PE)
# D=sqrt(P)/L^6 is < 1 until P is astronomically large
Pt = 10.0 ** 22
check("#137 asymptotic D=sqrt(P)/L^6 < 1 for P<=1e18 (vacuous below ~1e20)", math.sqrt(1e18) / math.log(1e18) ** 6 < 1,
      "D(1e18)=%.3f D(1e20)=%.2f D(1e22)=%.1f" % (1e9 / math.log(1e18) ** 6, 1e10 / math.log(1e20) ** 6, math.sqrt(Pt) / math.log(Pt) ** 6))

print("SUMMARY: %d/%d PASS" % (sum(RES), len(RES)))
