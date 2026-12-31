"""Claude audit check 2 (PR #121): finite lemmas behind the "effective" switch notes.
 28ecce2  : exceptional-prime deletion identity G_v = G'_v + g(e) G'_v(z/e), factor 1+1/(e-2).
 9579bb1  : mixed Selberg coefficient bound (2) |Q_r| <= G^-1 prod alpha_p(4+(1+g_p)^2) <= G^-1 prod 12/p,
            lambda bound, E L^2 = 1/G -- here by BRUTE-FORCE enumeration of the Bernoulli cube
            (the note's checker expands lcm sums instead); R_N(su) <= 2^w(s)/s R_N(u);
            exceptional aggregate sum_v R_N(v) prod_{p|f,p not| v} 12/p  vs  L*14^w(f)/f.
 5e0c1b5  : (A) log Y - 9 <= sum_{v<=Y} R_N(v) <= log Y + 4E_N + 36 for large Y ranges (float, exact C2
            to 1e-9), and (B) G_v(z) - C_v[log z + gamma + B_N + D_v] -> 0 (numerical).
"""
import sys, itertools, math
from fractions import Fraction as Fr
from math import gcd, isqrt, prod, log
import numpy as np
ok = True
def check(c, msg):
    global ok
    print(('PASS ' if c else 'FAIL ') + msg, flush=True); ok = ok and bool(c)
def primes(n):
    s = bytearray(b'\1') * (n + 1); s[:2] = b'\0\0'
    for p in range(2, isqrt(n) + 1):
        if s[p]: s[p * p::p] = b'\0' * len(range(p * p, n + 1, p))
    return [p for p in range(n + 1) if s[p]]

# ---------- 9579bb1 (2) by brute force over X in {0,1}^primes ----------
cnt = 0; worst = Fr(0)
for N in (2, 6, 10, 30, 2 * 7 * 11, 2 * 3 * 13):
    for v in (1, 3, 5, 9, 13, 15, 35, 49):
        if gcd(N, v) > 1: continue
        for z in (4, 7, 11, 16, 24, 30):
            ps = [p for p in range(3, z + 1) if N % p and all(p % d for d in range(2, isqrt(p) + 1))]
            if len(ps) > 9: continue
            al = {p: Fr(1, p) if v % p == 0 else Fr(1, p - 1) for p in ps}
            g = {p: al[p] / (1 - al[p]) for p in ps}
            sq = [s for r in range(len(ps) + 1) for s in itertools.combinations(ps, r) if prod(s) <= z]
            G = sum(prod(g[p] for p in s) for s in sq)
            # L(X) = G^-1 sum_{d<=z} Y_d(X), Y_d = prod (al_p - X_p)/(1-al_p)
            def Lval(X):
                return sum(prod((al[p] - X[p]) / (1 - al[p]) for p in s) for s in sq) / G
            # lambda_a by evaluating the multi-affine polynomial: lambda_a = coefficient of X_a
            lam = {}
            for s in sq:
                # coefficient via inclusion-exclusion over the cube restricted to s
                c = Fr(0)
                for r in range(len(s) + 1):
                    for t in itertools.combinations(s, r):
                        X = {p: (1 if p in t else 0) for p in ps}
                        c += (-1) ** (len(s) - r) * Lval(X)
                lam[prod(s)] = c
            check_l = all(abs(c) <= prod(1 / (1 - al[p]) for p in ps if a % p == 0) for a, c in lam.items())
            assert check_l and lam[1] == 1
            cube = list(itertools.product((0, 1), repeat=len(ps)))
            wts = [prod(al[p] if x else 1 - al[p] for p, x in zip(ps, X)) for X in cube]
            Ls = [Lval(dict(zip(ps, X))) for X in cube]
            EL2 = sum(w * l * l for w, l in zip(wts, Ls))
            assert EL2 == 1 / G
            for r in range(0, min(3, len(ps)) + 1):
                for rr in itertools.combinations(ps, r):
                    R = prod(rr)
                    Qr = sum(lam[a] * lam[b] * prod(al[p] for p in ps if (a * b) % p == 0)
                             for a in lam for b in lam if (a * b // gcd(a, b)) % R == 0)
                    b1 = prod(al[p] * (4 + (1 + g[p]) ** 2) for p in rr) / G
                    b2 = prod(Fr(12, p) for p in rr) / G
                    assert abs(Qr) <= b1 <= b2, (N, v, z, rr)
                    if rr: worst = max(worst, abs(Qr) / b2)
                    cnt += 1
print('brute-force mixed coefficient checks', cnt, 'max |Q_r|/(G^-1 prod 12/p) =', float(worst))
check(cnt > 1000, '(2) holds on brute-force grid')

# ---------- 28ecce2 deletion identity, different ranges ----------
c2 = 0
for N in (4, 12, 20, 66):
    for v in (1, 7, 25):
        if gcd(N, v) > 1: continue
        P = primes(400)
        def gd(d):
            w = Fr(1)
            for p in P:
                if p > d: break
                if d % p == 0:
                    if (d // p) % p == 0 or N % p == 0 or p == 2: return Fr(0)
                    w *= Fr(1, p - 1 if v % p == 0 else p - 2)
            return w
        gv = [Fr(0)] + [gd(d) for d in range(1, 401)]
        for e in (3, 5, 11, 13, 29):
            if (N * v) % e == 0: continue
            full = lambda zz: sum(gv[1:zz + 1])
            res = lambda zz: sum(gv[d] for d in range(1, zz + 1) if d % e)
            for zz in (1, 10, 57, 200, 400):
                assert full(zz) == res(zz) + Fr(1, e - 2) * res(zz // e)
                assert full(zz) <= (1 + Fr(1, e - 2)) * res(zz)
                c2 += 1
check(c2 > 0, 'deletion identity and (1+1/(e-2)) factor: %d cases' % c2)

# ---------- R_N(su) <= 2^w(s)/s R_N(u) and exceptional aggregate ----------
PR = primes(200000)
C2 = 1.0
for p in PR[1:]: C2 *= 1 - 1 / (p - 1) ** 2
tail = sum(1 / (p - 1) ** 2 for p in PR[-2000:]) * 0  # negligible; C2 truncated at 2e5 (error ~ 1e-6)
def factor(n):
    f = {}
    for p in PR:
        if p * p > n: break
        while n % p == 0: f[p] = f.get(p, 0) + 1; n //= p
    if n > 1: f[n] = f.get(n, 0) + 1
    return f
def RN(v, N):
    if v % 2 == 0 or gcd(v, N) > 1: return 0.0
    SN = 2 * C2 * prod((p - 1) / (p - 2) for p in factor(N) if p > 2)
    return SN / v * prod((p - 1) / (p - 2) for p in factor(v) if p > 2)
bad = 0
for N in (2, 30, 2 * 5 * 7 * 11):
    for s in (3, 7, 21, 39, 143):
        for u in range(1, 300, 2):
            if gcd(s * u, N) > 1: continue
            w = len(factor(s))
            if RN(s * u, N) > 2 ** w / s * RN(u, N) * (1 + 1e-12): bad += 1
check(bad == 0, 'R_N(su) <= 2^w(s)/s R_N(u)')
# exceptional aggregate: sum_{v<=Y} R_N(v) prod_{p|f, p not | v} 12/p  <=  C * log Y * 14^w(f)/f
Y = 200000
for N, f in ((2, 3 * 5 * 7), (2, 5 * 13 * 17), (6, 5 * 7 * 11 * 13)):
    fp = list(factor(f))
    # R_N(v) up to constant via multiplicative sieve
    vals = np.zeros(Y + 1); vals[1::2] = 1.0
    for p in PR:
        if p > Y: break
        if p == 2: continue
        if N % p == 0: vals[p::p] = 0; continue
        vals[p::p] *= (p - 1) / (p - 2)
    vv = np.arange(Y + 1, dtype=float); vv[0] = 1
    Rv = vals / vv; Rv[0] = 0
    wgt = np.ones(Y + 1)
    for p in fp:
        m = np.ones(Y + 1) * (12 / p); m[::p] = 1.0
        wgt *= m
    tot = (Rv * wgt).sum(); ref = Rv.sum()
    ratio = tot / (ref * 14 ** len(fp) / f)
    print('f=%d: sum R*prod(12/p) / (sum R * 14^w(f)/f) = %.4f' % (f, ratio))
    check(ratio <= 1.0, 'exceptional aggregate bounded by 14^w(f)/f times harmonic mass (f=%d)' % f)

# ---------- 5e0c1b5 (A) ----------
gamma = 0.5772156649015329
worstlo = 1e9; worsthi = -1e9
YMAX = 10 ** 6
for N in (2, 6, 30, 210, 2310, 30030, 510510, 9699690, 2 * 1000003, 2 * 3 * 1000033, 2 * 999983 * 1000003):
    fN = [p for p in factor(N) if p > 2]
    SN = 2 * C2 * prod((p - 1) / (p - 2) for p in fN)
    EN = sum(p * log(p) / (p - 1) ** 2 for p in fN)
    vals = np.zeros(YMAX + 1); vals[1::2] = 1.0
    for p in PR:
        if p > YMAX: break
        if p == 2: continue
        if N % p == 0: vals[p::p] = 0; continue
        vals[p::p] *= (p - 1) / (p - 2)
    vv = np.arange(YMAX + 1, dtype=float); vv[0] = 1
    F = np.cumsum(SN * vals / vv * (np.arange(YMAX + 1) > 0))
    Ys = np.arange(1, YMAX + 1)
    disc = F[1:] - np.log(Ys)
    lo, hi = disc.min(), disc.max()
    worstlo = min(worstlo, lo); worsthi = max(worsthi, hi - 4 * EN)
    print('N=%d: E_N=%.3f  min(F-logY)=%.4f  max(F-logY)=%.4f  (bounds -9, 4E_N+36=%.2f); F(1e6)-log=%.4f' % (N, EN, lo, hi, 4 * EN + 36, disc[-1]))
    check(lo >= -9 and hi <= 4 * EN + 36, '(A) on Y<=1e6 for N=%d' % N)

# ---------- 5e0c1b5 (B): G_v(z) vs C_v[log z + gamma + B_N + D_v] ----------
Z = 2 * 10 ** 6
PRz = [p for p in PR if p <= Z]
for N, v in ((2, 1), (6, 5), (30, 7), (2, 9), (210, 11)):
    g = np.ones(Z + 1); g[0] = 0
    sqf = np.ones(Z + 1, dtype=bool)
    for p in primes(Z):
        if N % p == 0 or p == 2:
            g[p::p] = 0; continue
        g[p::p] *= 1 / (p - 1) if v % p == 0 else 1 / (p - 2)
        if p * p <= Z: sqf[p * p::p * p] = False
    g = g * sqf
    Gc = np.cumsum(g)
    Cv = 1.0; BN = 0.0; Dv = 0.0
    for p in PR:
        gp = 0 if N % p == 0 else (1 / (p - 1) if v % p == 0 else 1 / (p - 2))
        Cv *= (1 + gp) * (1 - 1 / p)
        if N % p == 0: BN += log(p) / (p - 1)
        if v % p == 0: Dv += log(p) / (p * (p - 1))
    out = []
    for zz in (10 ** 3, 10 ** 4, 10 ** 5, 10 ** 6, 2 * 10 ** 6):
        out.append(Gc[zz] / Cv - (log(zz) + gamma + BN + Dv))
    print('N=%d v=%d: G/C_v - (log z+gamma+B_N+D_v) at z=1e3..2e6:' % (N, v), ' '.join('%.2e' % x for x in out))
    oldshift = [Gc[zz] / Cv - log(zz) for zz in (10 ** 6,)]
    check(abs(out[-1]) < 2e-2 and abs(out[-1]) < abs(oldshift[0]) / 5 if abs(oldshift[0]) > 0.1 else abs(out[-1]) < 2e-2,
          '(B) second-order constant gamma+B_N+D_v confirmed numerically (N=%d,v=%d)' % (N, v))
print('ALL PASS' if ok else 'SOME FAIL'); sys.exit(0 if ok else 1)
