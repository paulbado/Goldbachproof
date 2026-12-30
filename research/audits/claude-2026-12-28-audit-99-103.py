#!/usr/bin/env python3
"""Independent checks for PRs #99-#103 (Claude Code audit, 2026-12-28).
Run: python3 -I claude-2026-12-28-audit-99-103.py   (prints PASS/FAIL lines)."""
import math, random, itertools
from fractions import Fraction as Fr
from math import comb, log, ceil, floor, sqrt

FAILS = 0
def check(name, cond, info=""):
    global FAILS
    print(("PASS " if cond else "FAIL ") + name + ((" :: " + str(info)) if info != "" else ""))
    if not cond:
        FAILS += 1

def grid(a, b, n):
    return [a + (b - a) * i / n for i in range(n + 1)]

# ---------------------------------------------------------------- #99
print("== #99 cubic band")
# curvature: log_P(H^3 Y / Q^2) = 2u+K-3 and log_P(H^2/Q) = 2u+t-2, H=UQ/P, Y=X/(UQ)
ok = True
for _ in range(2000):
    u, t, K = random.random() / 2, random.random(), 1.5 + 1.5 * random.random()
    h = u + t - 1; y = K - u - t
    ok &= abs((3 * h + y - 2 * t) - (2 * u + K - 3)) < 1e-12 and abs((2 * h - t) - (2 * u + t - 2)) < 1e-12
check("99 (1): H^3Y/Q^2 = P^(2u+K-3), H^2/Q = P^(2u+t-2)", ok)
# summed Fejer bound B(Q/J + sqrt(JY) + Q/sqrt(JY)) <= BQ/H when J~H, H^3Y<=Q^2, Y>=H
ok = True
for _ in range(5000):
    Q = 10 ** random.uniform(3, 8); H = 10 ** random.uniform(0, math.log10(Q) / 2)
    Ymax = Q * Q / H ** 3; Y = 10 ** random.uniform(math.log10(H), max(math.log10(H), math.log10(Ymax)))
    if Y > Ymax * (1 + 1e-12): continue
    ok &= sqrt(H * Y) <= Q / H * (1 + 1e-9) and Q / sqrt(H * Y) <= Q / H * (1 + 1e-9)
check("99 (1): both curvature terms <= Q/H under the stated conditions", ok)

# upper band  s=(3-K)/3
mx_cost9 = mx_cost10 = -1; ok8 = True; worst_slack = 9
for s in grid(1e-4, 1 / 3, 4000):
    K = 3 - 3 * s; m = 1 - 1.02 * s; a = 1 - .511 * s
    assert abs(m - (.34 * K - .02)) < 1e-12
    ok8 &= 2 * a < 1 + m
    # dense: z = 1+.665s-t on t in [a,1]
    zmax = 1 + .665 * s - a
    ok8 &= zmax < .5 and abs(zmax - 1.176 * s) < 1e-12 and 2 * zmax + K <= 3 - .648 * s + 1e-12 and 1 + .665 * s < K
    # direct integration of 2/z
    n = 400; cost = a + sum(2 / (1 + .665 * s - (a + (1 - a) * (i + .5) / n)) for i in range(n)) * (1 - a) / n
    cf = a + 2 * log(1.176 / .665)
    ok8 &= abs(cost - cf) < 1e-4
    mx_cost9 = max(mx_cost9, cf - .99 * K)
    # sparse: z=.9s, c0=1-1.69s, d=ceil(1.3 c0/s)
    z = .9 * s; c0 = 1 - 1.69 * s; d = ceil(1.30 * c0 / s)
    ok8 &= 1.30 * c0 <= d * s <= 1.30 - 1.197 * s + 1e-12
    for c in grid(c0, m, 40):
        loss = max(c / (2 * d), z + (c + 1 - K) / d)
        ok8 &= z < m and 2 * z < 2 - K + m and loss < c
        sl = 2 - (z + K - c + loss)
        ok8 &= sl >= .01 * s - 1e-12
        worst_slack = min(worst_slack, sl / s)
    mx_cost10 = max(mx_cost10, a + 2 * .511 / .9 - .99 * K)
check("99 upper band: conditions (8), z<1/2, 2z+K<=3, t+z<K on 4001 s-values", ok8, "min (2-lhs)/s = %.5f" % worst_slack)
check("99 (9) dense cost < .99K for s<=1/3", mx_cost9 < 0, "max cost-.99K = %.6f (at s=1/3)" % mx_cost9)
check("99 (10) sparse cost < .99K", mx_cost10 < 0, "max = %.6f" % mx_cost10)

# lower band K in [7/4,2]
ok = True; mxc11 = -9; mxc7 = -9; e11 = []; e7 = []
for K in grid(1.75, 2.0, 2000):
    m = .35 * K; a = .4999 + .175 * K; r0 = 1.21 - .5 * K
    ok &= 2 * a < 1 + m
    v = max(a, .499 + r0)
    c11 = a + 4 * (v - a) + 2 * log((1 + r0 - .001 - v) / (r0 - .001))
    # direct integration
    n = 2000; tot = a
    for i in range(n):
        t = a + (1 - a) * (i + .5) / n
        zz = min(.5, 1 + r0 - .001 - t); tot += 2 / zz * (1 - a) / n
        ok &= t + zz <= 1.334 + 1e-9 and t + zz < K
    ok &= abs(tot - c11) < 1e-4
    mxc11 = max(mxc11, c11 - .99 * K); e11.append(c11)
    z = .999 - .325 * K; c0 = .85 * K - 1.21
    ok &= z < m and 2 * z < 2 - K + m
    for c in grid(c0, m, 60):
        loss = max(c / 4, (3 * c - (K - 1)) / 4, c + z + 1 - K)
        ok &= loss < c and z + K - c + loss < 2
    c7 = a + 2 * (1 - a) / z; e7.append(c7); mxc7 = max(mxc7, c7 - .99 * K)
check("99 lower band: (8) and t+z<=1.334 on 2001 K-values, closed form (11) = integral", ok)
check("99 (11) endpoints <1.725, <1.933 and cost<.99K", e11[0] < 1.725 and e11[-1] < 1.933 and mxc11 < 0,
      "%.6f %.6f max-.99K=%.5f" % (e11[0], e11[-1], mxc11))
check("99 sparse lower endpoints <1.708, <1.711", e7[0] < 1.708 and e7[-1] < 1.711 and mxc7 < 0, "%.6f %.6f" % (e7[0], e7[-1]))
ok = all(.34 - .02 / (3 - e) < 1 / 3 for e in grid(1e-3, .999, 999))
check("99 §6 adaptive exponent .34-.02/(3-eps) < 1/3; K=2 -> .660, K=2.17 -> .7178", ok and abs(.34 * 2 - .02 - .66) < 1e-12 and abs(.34 * 2.17 - .02 - .7178) < 1e-12)

# ---------------------------------------------------------------- #100
print("== #100 period shifts")
def C100(K):
    return 48 / (3 - K) ** 2 if K <= 9 / 4 else 168 / (4 - K) ** 2
ok = True
for K in grid(5 / 3, 3.1, 3000):
    if K <= 9 / 4:
        al = (3 - K) / 4; be = 2 * al / 3
        # max of u+3v/2 over u/al+v/be<=2 at vertices
        ok &= max(2 * al, 1.5 * 2 * be) + (K - 1) / 2 <= 1 + 1e-12
        ok &= K - 1 - 2 * be >= 2 / 9 - 1e-12
    else:
        al = (4 - K) / 6; be = 3 * al / 7
        ok &= .5 + max(al, 7 / 6 * 2 * be) + (K - 1) / 6 <= 1 + 1e-12
        ok &= 1 + 5 / 6 * 2 * be - (K - 1) / 6 <= 1 + 1e-12      # second term at t=1
        ok &= 3 * 2 * be < K - 1                                     # 3v<K-t at t=1
    ok &= abs(2 / (al * be) - C100(K)) < 1e-9 * C100(K)          # (1-a^2)/(alpha beta) = C(K)(1-a^2)/2
check("100 C(K) = 2/(alpha beta); summed exponents <1 on vertices; 3v<K-1", ok)
# (5) algebra: J=B/(RA)^(1/3): B^2/J + B sqrt(AJR/B) + B^2/sqrt(AJR/B)  ~  B(RA)^(1/3) + B^2 (RA)^(-1/3)
ok = True
for _ in range(1000):
    B = 10 ** random.uniform(3, 9); RA = 10 ** random.uniform(0, 3 * math.log10(B))
    J = B / RA ** (1 / 3)
    lhs = B * B / J + B * sqrt(RA * J / B) + B * B / sqrt(RA * J / B)
    rhs = B * RA ** (1 / 3) + B * B / RA ** (1 / 3)
    ok &= .99 < lhs / rhs < 2.01
check("100 (5): squared van der Corput bound with J=B/(RA)^(1/3)", ok)
# exact Bernoulli-dummy identity (2): E U_s V_r = 1_{s|x} 1_{R|l}/g, enumerated exactly
primes = [2, 3, 5, 7]
ok = True
for x in range(1, 60):
    for l in range(0, 40):
        for r_sub in range(1, 16):
            r = 1
            for i, p in enumerate(primes):
                if r_sub >> i & 1: r *= p
            # E prod_{b|r} V_b, V_b = 1_{b|l} if b∤x else Bernoulli(1/b)
            E = Fr(1)
            for p in primes:
                if r % p == 0:
                    E *= Fr(1, p) if x % p == 0 else (1 if l % p == 0 else 0)
            g = math.gcd(x, r); R = r // g
            ok &= E == (Fr(1, g) if l % R == 0 else 0)
check("100 (2): dummy-indicator density 1_{R|l}/g (exact enumeration)", ok)
tab = [(5 / 3, 9 / 4, .989), (9 / 4, 3.01, .989), (3.01, 3.1, .9906)]
vals = []; ok = True; mn = 9
for (lo, hi, a) in tab:
    for K in grid(lo, hi, 500):
        w = C100(K) * (1 - a * a) / 2
        ok &= 1 + w < .97 * K
        mn = min(mn, K - 1 - w)
    vals.append(max(C100(lo + 1e-12) * (1 - a * a) / 2, C100(hi - 1e-12) * (1 - a * a) / 2))
check("100 table: .933504, <1.876, <1.941; 1+cost<.97K", abs(vals[0] - .933504) < 1e-6 and vals[1] < 1.876 and vals[2] < 1.941 and ok,
      ["%.6f" % v for v in vals])
check("100 min K-1-cost > .134 and .134/3.1 > .03", mn > .134 and .134 / 3.1 > .03, "min=%.5f" % mn)
check("100 2a<1+m (.989/.9781, .9906/.9813)", 2 * .989 < 1.9781 and 2 * .9906 < 1.9813)
check("100 a=.989 costs .2954 at 5/3, 1.8378 at 3", abs(C100(5 / 3) * (1 - .989 ** 2) / 2 - .29537) < 1e-4 and abs(168 * (1 - .989 ** 2) / 2 - 1.83783) < 1e-4)
check("100 adaptive: .9781/3,.9813/3.01<.3261; .9781/2.94, .34-.02/2.94 <.3332",
      .9781 / 3 < .3261 and .9813 / 3.01 < .3261 and .9781 / 2.94 < .3332 and .34 - .02 / 2.94 < .3332,
      "%.6f %.6f %.6f %.7f" % (.9781 / 3, .9813 / 3.01, .9781 / 2.94, .34 - .02 / 2.94))
check("100 critical: 27(1-.98^2)/2<.535, .9745+27(1-.9745^2)/2<5/3", 27 * (1 - .98 ** 2) / 2 < .535 and .9745 + 27 * (1 - .9745 ** 2) / 2 < 5 / 3,
      "%.5f" % (.9745 + 27 * (1 - .9745 ** 2) / 2))

# ---------------------------------------------------------------- #101
print("== #101 periodic VMVT")
# lcm regrouping identity for squarefree odd indices
def sqf_odd(n):
    if n % 2 == 0: return False
    p = 3
    while p * p <= n:
        if n % (p * p) == 0: return False
        p += 2
    return True
idx = [i for i in range(1, 80) if sqf_odd(i)]
lam = {i: random.uniform(-1, 1) for i in idx}; lam[1] = 1.0
f = {}
def F(d):
    if d not in f: f[d] = random.uniform(-1, 1)
    return f[d]
lhs = sum(lam[i] * lam[j] * F(i * j // math.gcd(i, j)) for i in idx for j in idx)
rhs = 0
for s in idx:
    for a in idx:
        if math.gcd(s, a) != 1: continue
        inner = sum(lam.get(g * a, 0) for g in range(1, s + 1) if s % g == 0 and g * a in lam)
        rhs += lam[s] * inner * F(s * a)
check("101 §2 regrouping sum lam_i lam_j f([i,j]) = sum_{(s,a)=1} lam_s sum_{g|s} lam_{ga} f(sa)", abs(lhs - rhs) < 1e-8, "%.3e" % abs(lhs - rhs))
# (2) exponent bookkeeping: H^-1 X^(1-1/s) (X+lam X^2+lam^(-2/k))^(1/2s) (m H^(2s))^(1/2s) = X[m(1/X+lam+lam^(-2/k)/X^2)]^(1/2s)
ok = True
for _ in range(500):
    k = random.randint(3, 12); s2 = k * (k - 1); s = s2 // 2
    X = 10 ** random.uniform(3, 8); lm = 10 ** random.uniform(-20, -1); m = random.randint(1, 50); H = 10 ** random.uniform(0, 2)
    L = X ** (1 - 1 / s) * (X + lm * X * X + lm ** (-2 / k)) ** (1 / s2) * (m * H ** s * H ** s) ** (1 / s2) / H
    R = X * (m * (1 / X + lm + lm ** (-2 / k) / X ** 2)) ** (1 / s2)
    ok &= abs(L / R - 1) < 1e-6
check("101 (2): Holder bookkeeping reproduces X[m(1/X+lam+lam^(-2/k)X^-2)]^(1/k(k-1))", ok)
bands = [int(x) for x in "970 971 973 975 980 985 990 995 1000 1005 1010 1015 1020 1030 1050 1075 1100 1120 1150 1200 1250 1300 1400 1530 1600 1800 2000 2200 2500".split()]
e0 = 1e-6; tau = 1e-9
min_exc = 9; min_gap = (9, None); ok = True; maxr = 0; minfmin = 99
for bi in range(len(bands) - 1):
    A_, B_ = bands[bi] / 100, bands[bi + 1] / 100
    fmax = B_ - 1 + e0
    logZ = 0.0
    for j in range(1, 1201):
        U = j / 4000; t0 = 1 - U; c = 2.0 if j <= 23 else 1.5
        fbase = A_ - 1 - 2 * U - e0
        best = None
        for k in range(8, 46):
            w = k * (k - 1) + c
            r = .4999 * min((t0 - c * U - e0) / w, (k * t0 - fmax - c * U - e0) / w, (2 * fbase / k - c * U - e0) / (w + 4 / k))
            if best is None or r > best[0]: best = (r, k)
        r, k = best
        fmin = fbase - 2 * r
        # savings (4) over worst u in cell (u<=U, t>=t0); G-2r
        G = min(t0 - c * (U + r), k * t0 - fmax - c * (U + r), 2 * fmin / k - c * (U + r)) / (k * (k - 1))
        G = min(G, fmin / k)
        ok &= r > 0 and r < .0056 and fmin > 8 and k * t0 - fmax > 0
        if j >= 24: ok &= (U - 1 / 4000 + r) / 2 < (U - 1 / 4000) - .00005 or j == 24 and (23 / 4000 + r) / 2 < 23 / 4000 - .00005
        min_exc = min(min_exc, G - 2 * r); maxr = max(maxr, r); minfmin = min(minfmin, fmin)
        logZ += log((U + r) / (U - 1 / 4000 + r))
    budget = .5002 + 2 * (log(5 / 3) + logZ)
    gap = A_ - budget
    if gap < min_gap[0]: min_gap = (gap, (A_, B_))
check("101 33,600 cells: 0<r<.0056, fmin>8, split diagonal (u+r)/2<u-.00005 for j>=24", ok, "max r=%.5f min fmin=%.3f" % (maxr, minfmin))
check("101 G-2r > 1e-9 on all cells (G = min saving incl. boundary term)", min_exc > 1e-9, "min G-2r = %.3e" % min_exc)
check("101 narrowest budget gap > .005 (claimed >.00692 on [9.70,9.71])", min_gap[0] > .005, "gap %.6f on %s" % min_gap)
check("101 tail K>=25: .5+2log(50K^2)+16/9 < K-.005, endpoint (1600/9)25^2 tau<.0002",
      all(.5 + 2 * log(50 * K * K) + 16 / 9 < K - .005 for K in grid(25, 1000, 5000)) and 1600 / 9 * 625 * tau < .0002,
      "at 25: %.4f" % (.5 + 2 * log(50 * 625) + 16 / 9))

# ---------------------------------------------------------------- #102
print("== #102 common modulus")
def r_cell(U0, t0, F0):
    c1 = min(t0 / 8, (3 * t0 - F0 - U0) / 13)
    c2 = min(t0 / 16, (4 * t0 - F0 - U0) / 29)
    best = (max(c1, c2), 'i' if c1 >= c2 else 'ii', 0)
    for k in range(4, 16):
        v = min(t0 - U0, k * t0 - F0 - U0) / (2 * k * (k - 1) + 1)
        if v > best[0]: best = (v, 'iii', k)
    return best
def verify_cell(U0, t0, F0, r, kind, k):
    """Re-derive G>2r over all f in (0,F0], v<=U0+r, t>=t0 directly from the four bullet bounds."""
    v = U0 + r; t = t0
    if not (v < t / 4): return False
    worst = 9
    for f in [i * F0 / 3000 for i in range(1, 3001)]:
        w0 = f + v  # worst-case w0 is the largest; also test small v
        cands = []
        for vv in (0.0, v):
            w = f + vv; G = []
            if w <= 1.5 * t: G.append(t - w / 2)
            if 1.5 * t <= w < 3 * t: G.append(min(3 * t - w, w) / 6)
            if 2.25 * t <= w < 4 * t: G.append(min(4 * t - w, w - t / 2) / 14)
            for kk in range(4, 16):
                if f >= kk * t / 2 and kk * t - f > vv:
                    G.append(min(t - vv, kk * t - f - vv) / (kk * (kk - 1)))
            cands.append(max(G) if G else -1)
        worst = min(worst, min(cands))
    return worst > 2 * r
rows = [(2.32, 3.95, .885, .7701), (3.95, 9.70, .895, .7901)]
for (lo, hi, a, m) in rows:
    nstrip = ceil(round((hi - lo) / .02, 9)); cells = 0; mingap = 9; ok = True; ok_direct = True
    for si in range(nstrip):
        A_ = lo + .02 * si; B_ = min(hi, A_ + .02)
        F0 = B_ - 1 + .00001; logZ = 0
        for j in range(1, int(round(1000 * (1 - a))) + 1):
            U0 = j / 1000; t0 = 1 - U0
            rr, kind, k = r_cell(U0, t0, F0); r = floor(rr * .9996 * 1e6) / 1e6
            ok &= .003 < r <= .125 and U0 + r < t0 / 4
            if si % 12 == 0 and j % 23 == 1:
                ok_direct &= verify_cell(U0, t0, F0, r, kind, k)
            logZ += log((U0 + r) / (U0 - .001 + r)); cells += 1
        gap = (A_ - .002 * B_ - .01) - (a + .0002 + 2 * logZ)
        mingap = min(mingap, gap + .01)
    check("102 row [%.2f,%.2f]: %d cells, .003<r<=.125, v<t/4, budget gap>0" % (lo, hi, cells), ok and mingap > .01 and 2 * a < 1 + m,
          "min gap before .01 reserve = %.5f" % mingap)
    check("102 row [%.2f,%.2f]: G>2r re-derived from the bullets on sampled cells for all f<=F0" % (lo, hi), ok_direct)
# 4th-order shift algebra: J=(Q^4/(UF))^(1/7)
ok = True
for _ in range(1000):
    Q = 10 ** random.uniform(4, 9); UF = 10 ** random.uniform(math.log10(Q) * 2.25, math.log10(Q) * 4)
    J = (Q ** 4 / UF) ** (1 / 7); T = UF * J / Q
    terms = [1 / J, Q ** -.5 * T ** (1 / 6), T ** (-1 / 6)]
    ok &= abs(terms[0] / terms[1] - 1) < 1e-6 and abs(terms[2] / (Q ** (1 / 14) / UF ** (1 / 7)) - 1) < 1e-6
check("102 §3 extra differencing: 1/J = Q^-1/2 T^1/6, T^-1/6 = Q^(1/14)/(UF)^(1/7)", ok)
ok = all((w - t / 2) / 14 >= t / 8 - 1e-15 for t in grid(.8, 1, 50) for w in grid(2.25 * t, 4 * t, 50))
check("102 (w0-t/2)/14 >= t/8 on w0>=9t/4", ok)
# near-unique h' and gcd sum bound
ok = True
for _ in range(3000):
    C = random.randint(1, 1000); n = random.randint(2 * C + 1, 5000); x = random.randint(-10 ** 6, 10 ** 6)
    hs = [h for h in range(x // n - 3, x // n + 4) if abs(x - h * n) <= C]
    ok &= len(hs) <= 1
check("102 §2 at most one h' with |hn-h'n'|<=C when n'>2C", ok)
def tau(n):
    return sum(1 for d in range(1, int(n ** .5) + 1) if n % d == 0 for _ in ((0,) if d * d == n else (0, 0)))
mx = 0
for D in random.sample(range(1, 10 ** 5), 300):
    for U in (50, 300, 1000):
        S_ = sum(math.gcd(D, d) / d for d in range(U, 2 * U))
        mx = max(mx, S_ / tau(D))
check("102 sum_{d~U} gcd(D,d)/d <= C tau(D)", mx < 2.0, "max ratio %.3f" % mx)
check("102 transfers: .34*2.32-.02=.7688<.7901; .7701/3=.2567; .7901/3.95<.2567; 1/9.70<.2567",
      .34 * 2.32 - .02 < .7901 and abs(.7701 / 3 - .2567) < 1e-4 and .7901 / 3.95 < .2567 and 1 / 9.70 < .2567,
      "%.5f %.5f" % (.7701 / 3, .7901 / 3.95))

# ---------------------------------------------------------------- #103
print("== #103 packing grids")
h = .9998; g = .2495; c = 7 / 4 - 1.5 * h
mom = 1.5 * g * g - c * g
tail = 8 / h * (1 / (1 + h - 1.75) - 1 / (2 - 1.75))
chg_big = (1.75 - h) * (1.75 - h - c)
split = (mom - chg_big * (.005 + tail)) / (1.75 * 1.5)
eta = .099
smooth = eta ** 5 / math.prod(.666 - i * eta for i in range(5))
check("103 §3 c=.2503, moment .030925525, g+7/4<2h, 2g<.5", abs(c - .2503) < 1e-12 and abs(mom - .030925525) < 1e-12 and g + 1.75 < 2 * h and 2 * g < .5)
check("103 (2) tail at K=7/4 <= .02563 and monotone in K", tail < .02563 and all(8 / h * (1 / (1 + h - K) - 1 / (2 - K)) <= tail for K in grid(5 / 3, 1.75, 100)), "%.6f" % tail)
check("103 big-row charge <= .7502/2", chg_big <= .7502 / 2, "%.6f" % chg_big)
check("103 splittable > .00740, smooth cost < .000541, eligible > .0068, anchors > .006",
      split > .0074 and smooth < .000541 and split - smooth > .0068 and split - smooth - .0005 > .006, "%.6f %.7f %.6f" % (split, smooth, split - smooth))
check("103 5/3-h>.666 and 5*eta<.5", 5 / 3 - h > .666 and 5 * eta < .5)
check("103 grid exponents: min((2-7/4)/2,.099)-2*.020 > .055", min(.125, .099) - .04 > .055)
# packing example and randomized packing lemma
check("103 example 14744-5 = 3*17^3, 17^2 > 251^.9998", 14744 - 5 == 3 * 17 ** 3 and 17 ** 2 > 251 ** .9998)
ok = True
for _ in range(20000):
    hh = 1.0; gg = random.uniform(.01, .5)
    big = [random.uniform(gg, hh) for _ in range(random.randint(0, 6))]
    big = [w for w in big if w <= hh]
    if sum(1 for w in big if w > hh / 2) > 2 or sum(big) > 1.5 * hh: continue
    small = [random.uniform(0, gg) for _ in range(random.randint(0, 30))]
    if sum(big) + sum(small) > 2 * hh - gg: continue
    large = sorted([w for w in big if w > hh / 2], reverse=True)
    A = [large[0]] if large else [0]; B_ = [large[1]] if len(large) > 1 else [0]
    a_, b_ = sum(A), sum(B_)
    for w in [w for w in big if w <= hh / 2] + small:
        if a_ <= b_: a_ += w
        else: b_ += w
    ok &= a_ <= hh + 1e-12 and b_ <= hh + 1e-12
check("103 §1 greedy two-box packing (20000 random instances)", ok)
# three items just above h/2 cannot be packed
check("103 §1 sharpness: 3 items >h/2 do not fit in two boxes", not any(x + y <= 1 for x, y in itertools.combinations([.501] * 3, 2)))
ok = True; info = []
for e in [1 / 3, .25, .2, .1, .05, .02]:
    j = ceil(2 / e); a = (.5 - .5 * e) / j; b = (.5 - .25 * e) / j; et = e / 5
    # log-space: rho underflows for small e
    logA = j * log(log(b / a)) - math.lgamma(j + 1); logD = log(comb(floor(2 / a), j))
    logrho = logA - log(2) - logD
    dl_ub = e / 4  # only delta <= rho e^2/256 << e/4 is used below
    K = 2 - e; gg = e / 2
    conds = [logrho < 0, K + gg <= 2 * (1 - e * e / 256), gg <= (1 - dl_ub) / 2, b <= gg,
             j * a > K - 1.5 * (1 - e * e / 256), j * b < .5, j * b + et < .5,
             5 / 3 - 1 - j * b - .001 > .16, et / .16 < .5,
             # strip (2) with delta: 8/h * delta/((2-K-delta)(2-K)) <= 32 delta/e^2 needs h>=1/2, 2-K-delta>=e/2
             8 / .5 / ((e / 2) * e) <= 32 / e ** 2 + 1e-9,
             .11 * e + .08 * e < et]
    ok &= all(conds); info.append("e=%.3g log10(rho)=%.1f" % (e, logrho / log(10)))
check("103 §4 all constant inequalities for eps in {1/3,...,.02}", ok, "; ".join(info[:3]))

print("== summary: %s" % ("ALL PASS" if FAILS == 0 else "%d FAIL" % FAILS))
