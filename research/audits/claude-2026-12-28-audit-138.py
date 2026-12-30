#!/usr/bin/env python3
"""Independent checks for the Claude audit of PR #138 (audit-138), 2026-12-28.
Standard library only. Run: python3 -I claude-2026-12-28-audit-138.py
Prints PASS / FAIL / FLAG lines. FLAG = a stated intermediate inequality that is
false as written, while the downstream claim still holds (needs a text fix)."""
import math, random
from fractions import Fraction as Fr
from itertools import combinations
from math import comb, log, sqrt, exp, pi

res = {"PASS": 0, "FAIL": 0, "FLAG": 0}
def rep(tag, ok, msg, flag=False):
    t = "PASS" if ok else ("FLAG" if flag else "FAIL")
    res[t] += 1
    print(f"{t} [{tag}] {msg}")

def primes_upto(n):
    s = bytearray([1]) * (n + 1); s[0:2] = b"\x00\x00"
    for i in range(2, int(n ** .5) + 1):
        if s[i]: s[i*i::i] = bytearray(len(s[i*i::i]))
    return [i for i in range(n + 1) if s[i]]
PR = primes_upto(200000)

def factor(n):
    f = {}
    for p in PR:
        if p * p > n: break
        while n % p == 0: f[p] = f.get(p, 0) + 1; n //= p
    if n > 1: f[n] = f.get(n, 0) + 1
    return f

def sqf_divisors(ps):
    out = [(1, 1)]
    for p in ps: out += [(d * p, -m) for d, m in out]
    return out  # (d, mu(d))

def U(a, D):
    return sum(m for d, m in sqf_divisors(list(factor(a))) if d <= D)

def Ccount(a, D):
    f = factor(a); ds = [1]
    for p, e in f.items(): ds = [d * p**k for d in ds for k in range(e + 1)]
    return sum(1 for d in ds if d > D and a // d > D)

rng = random.Random(13800)

# ---------------- headline note: growing parity ----------------
z = 7 / 40; beta = 2 * z - 0.35 * log(z)
rep("GP beta", abs(beta - 0.9600392567705179) < 1e-12 and beta < 0.9601,
    f"beta=2z-.35 log z={beta:.13f}<.9601; 1-beta={1-beta:.4f}>.0399; 1-beta-.01={1-beta-.01:.4f}>.0299")
al = 0.35
rep("GP 2^m loss", al * (1 + log(4 / al)) > 1 and abs(al * (1 + log(2 / al)) - beta) < 1e-12,
    f"alpha(1+log(2/alpha))={al*(1+log(2/al)):.4f}=beta; with extra 2^m: alpha(1+log(4/alpha))={al*(1+log(4/al)):.4f}>1 (note's claim)")
# Sathe-Selberg share of rows covered by Theorem A
ex = al - 1 - al * log(al)
rep("GP coverage", ex < -0.28, f"rows with Omega<=.35 ell have density L^({ex:.4f}) (Sathe-Selberg heuristic): Theorem A never touches the bulk")
for R in (3, 5, 7):
    ell = R / 0.35
    print(f"INFO [GP] R=floor(.35 ell)>={R} needs log log P>={ell:.2f}, i.e. log P>={exp(ell):.3g}")
# exact identities on random integers
bad = 0; n_id = 0
for _ in range(4000):
    a = rng.randrange(10**4, 10**7) | 1
    D = rng.randrange(2, int(sqrt(a)))
    f = factor(a)
    for q, e in f.items():
        b0 = a // q**e
        rhs = sum(m for d, m in sqf_divisors(list(factor(b0))) if D / q < d <= D)
        n_id += 1; bad += (rhs != U(a, D))
rep("GP (11)", bad == 0, f"finite difference U(a)=sum_(d|b0, D/q<d<=D) mu(d): {n_id} cases")
bad = 0; ne = 0; nl = 0; nt = 0; n5 = 0; jset = set(); badj = 0
for _ in range(30000):
    a = rng.randrange(10**5, 10**8) | 1
    f = factor(a); ps = sorted(f)
    D = rng.randrange(2, int(sqrt(a - 1)) + 1)
    if D * D >= a: continue
    u = U(a, D); C = Ccount(a, D)
    sqf = all(e == 1 for e in f.values())
    if sqf and len(ps) % 2 == 0 and len(ps) >= 2:
        ne += 1
        cen = sum(m for d, m in sqf_divisors(ps) if d > D and a // d > D)
        bad += (2 * u != -cen) or (abs(u) > C / 2)
    if ps[-1] > D and len(f) >= 1 and a != ps[-1]:
        nl += 1; bad += (u != U(a // ps[-1], D)) or (abs(u) > C)
    if sqf and len(ps) == 3 and ps[-1] <= D:
        nt += 1; bad += (u != -2)
    if sqf and len(ps) == 5 and ps[-1] <= D and C == 0:
        n5 += 1
        j = sum(1 for x, y in combinations(ps, 2) if x * y > D); jset.add(j)
        bad += (u != 6 - 2 * j); badj += (j > 4)
rep("GP (13),(14),triprime,(16)", bad == 0 and badj == 0,
    f"even-sqf {ne}, qmax>D {nl}, triprime U=-2 {nt}, five-factor U=6-2j {n5} (j seen {sorted(jset)})")
# five-factor shapes on the log simplex: all j in 0..4 realizable, never 5
js = set()
for _ in range(20000):
    x = sorted(rng.random() for _ in range(5)); s = sum(x); x = [t / s for t in x]
    th = rng.uniform(max(x), 0.5) if max(x) < 0.5 else None
    if th is None: continue
    if any(x[i] + x[j] > th and 1 - x[i] - x[j] > th for i, j in combinations(range(5), 2)): continue
    js.add(sum(1 for i, j in combinations(range(5), 2) if x[i] + x[j] > th))
rep("GP j<=4", js <= {0, 1, 2, 3, 4} and len(js) >= 4, f"five-factor central-free shapes realize j in {sorted(js)}")
rep("GP binomial", all(sum((-1)**j * comb(2*k+1, j) for j in range(k + 1)) == (-1)**k * comb(2*k, k) for k in range(1, 40)),
    "balanced (2k+1)-shape score (-1)^k binom(2k,k), k<40")
# weighted multiset bound (8) on a truncated prime set
ps = [p for p in PR if 3 <= p <= 200]
h = lambda r: (r - 1) / (r - 2)
for Rp in (2, 3, 4):
    # generating poly sum over pairs (b,c) with Omega(b)+Omega(c)<=Rp of h*(b)h*(c)/(bc)
    coef = [0.0] * (Rp + 1); coef[0] = 1.0
    for r in ps:
        w = h(r) / r
        for _ in range(2):
            new = coef[:]
            for k in range(Rp + 1):
                acc = 0.0; pw = 1.0
                for e in range(1, k + 1):
                    pw *= w; acc += coef[k - e] * pw
                new[k] += acc
            coef = new
    lhs = sum(coef); K = 1.0
    for r in ps: K *= (1 - z * h(r) / r) ** -2
    rep("GP (8)", lhs <= z ** (-Rp) * K, f"R'={Rp}: multiset sum {lhs:.4f} <= z^-R' K(z) = {z**(-Rp)*K:.4f}")

# ---------------- central compact cutoff ----------------
def Vparts(xi, T, n=3000):
    s1 = sum(4 * math.sin(xi * ((k + .5) / n) / (2 * T))**2 / ((k + .5) / n)**2 for k in range(n)) / n
    a = -log(T); m = max(n, int(60 * xi) + 1); hh = -a / m
    s2 = sum(4 * math.sin(xi * exp(a + (k + .5) * hh) / 2)**2 for k in range(m)) * hh / sqrt(2)
    return s1, s2
p1max = 0; okV = True; okA = True
for j in range(0, 13):
    T = 2.0**j; Uu = 1 + sqrt(2) * log(T); vmax = 0
    for i in range(21):
        s1, s2 = Vparts(T * (1 + i / 20), T); p1max = max(p1max, s1); vmax = max(vmax, s1 + s2)
    okV &= vmax <= 2 + sqrt(2) * (log(T) + 2); okA &= sqrt(Uu * vmax) <= 3 + sqrt(2) * log(T)
rep("CC V part1", p1max <= 2, f"sup of first part of V over the band = {p1max:.3f} (note says <=2; crude bound gives 4)", flag=True)
rep("CC V total", okV and okA, "V <= 2+sqrt2(log T+2) and sqrt(UV) <= 3+sqrt2 log T hold numerically for T=2^0..2^12")
lam = 2 * sqrt(2) / 3
c68 = 2**1.5 * exp(4.5 / sqrt(2)) / (1.5 * log(2))
rep("CC 68", c68 < 68 and abs(sqrt(7 / (24 * pi)) - 0.3047) < 1e-3, f"band-sum constant {c68:.3f}<68; sqrt(7/(24pi))={sqrt(7/(24*pi)):.4f}<.31")
rep("CC 120", 16 / 3 * (1 + 0.31 * 68) <= 120, f"(16/3)(1+.31*68)={16/3*(1+.31*68):.2f}<=120")
t6 = 8 * 120 * 9 * (8 / 9)**120
geo = 1 / (1 - 2**(-11 / 12)) + 1 / (1 - 2**(-1 / 12))
b = 240e-90; t7 = 8 * (16 / 3) * (3 + 0.31 * 21 * 21) * 1e-7
rep("CC (6),(7)", t6 < 0.006283637 and geo <= 21 and exp(3) <= 21 and (2 * b)**(1 / 12) < 1e-7 and abs(t7 - 0.000596096) < 1e-9,
    f"(6)={t6:.9f}, geometric coeff {geo:.3f}<=21, (2b)^(1/12)={(2*b)**(1/12):.3e}, (7)={t7:.9f}; total {t6+t7:.9f}<.007")
alpha = 1.5 - sqrt(2)
rep("CC alpha", alpha > 1 / 12, f"alpha=3/2-sqrt2={alpha:.5f}>1/12")
def bk(k, n=20000):
    s = 0.0
    for i in range(n):
        v = (i + .5) * pi / n; s += exp((k - 1) * log(v) - math.lgamma(k)) / math.tan(v / 2)
    return (-1)**(k // 2 + 1) * s * pi / n / (2 * pi)
bks = [bk(k) for k in range(2, 241, 2)]
rep("CC b_k", abs(bks[0] - log(2)) < 1e-6 and abs(sum(bks) - 0.5) < 1e-6,
    f"b_2={bks[0]:.7f}=log2, sum_(k<=240) b_k={sum(bks):.8f}=1/2, b_4={bks[1]:.5f}<0")
rep("CC (8)", 1 - 0.006879733 - sum(bks) > 120 * 0.0041, f"excess {1-0.006879733-sum(bks):.6f} > 120*.0041=.492")
def fk(x):
    k = len(x); return sum((-1)**len(J) * max(0.0, 0.5 - sum(x[j] for j in J)) for r in range(k + 1) for J in combinations(range(k), r))
neg4 = all(fk(sorted(y / s for y in yy)) <= 1e-12 for yy in ([rng.random() for _ in range(4)] for _ in range(3000)) for s in [sum(yy)])
odd0 = all(abs(fk([y / s for y in yy])) < 1e-12 for yy in ([rng.random() for _ in range(k)] for k in (3, 5, 7) for _ in range(300)) for s in [sum(yy)])
rep("CC f_4<=0, f_odd=0", neg4 and odd0, "f_4<=0 on 3000 random points; f_k=0 for odd k (so odd composites score 0)")
bad = 0
for _ in range(3000):
    n = rng.randrange(10**4, 10**8); f = factor(n)
    if any(e > 1 for e in f.values()): continue
    F = sum(m * max(0.0, 0.5 * log(n) - log(d)) for d, m in sqf_divisors(list(f)))
    mu = (-1)**len(f); Lam = log(n) if len(f) == 1 else 0.0
    bad += abs((1 - mu) * F - Lam) > 1e-8
rep("CC Lambda=(1-mu)F", bad == 0, "divisor pairing identity on random squarefree n")

# ---------------- accessible lcm ----------------
def lamD(m_ps, D):
    m = math.prod(m_ps); tot = 0.0
    divs = sqf_divisors(m_ps)
    for d, md in divs:
        if d > D: continue
        for e, me in divs:
            if e > D or math.lcm(d, e) != m: continue
            tot += md * me * log(D / e) / log(D)
    return tot
def lam6(m_ps, D):
    m = math.prod(m_ps); s = m / D; mu = (-1)**len(m_ps); t = mu
    divs = sqf_divisors(m_ps)
    for u, mu_u in divs:
        if u < s and len(factor(m // u)) == 1 and (m // u) in PR_set: t += mu_u * log(m / u) / log(D)
    for u, mu_u in divs:
        for v, mu_v in divs:
            if u < s and v < s and math.gcd(u, v) == 1 and (m % (u * v) == 0):
                t += mu_u * mu_v * log(v / s) / log(D)
    return t
PR_set = set(PR)
bad = 0; cnt = 0
for _ in range(1500):
    k = rng.randrange(2, 6); m_ps = sorted(rng.sample(PR[1:60], k)); m = math.prod(m_ps)
    D = rng.uniform(sqrt(m), m * 0.999)
    if m <= D: continue
    cnt += 1; bad += abs(lamD(m_ps, D) - lam6(m_ps, D)) > 1e-9
rep("AL (6)", bad == 0, f"lambda_D(m) inclusion-exclusion formula vs definition: {cnt} squarefree m>D")
A3 = log(3) - 0.25 * log(3)**2; A5 = log(5) - log(5)**2 / 6
rep("AL (4)", A3 >= 0.796875 and A5 >= 1.177722 and 2 * A5 > 2.35, f"A(3)>={A3:.6f}, A_(6|N)(5)>={A5:.6f}, 2A(5)={2*A5:.4f}>2.35")
def J0(Q, X):
    return sum(mob(n) / n * log(X / n) for n in range(1, int(X) + 1) if math.gcd(n, Q) == 1)
MOB = {}
def mob(n):
    if n not in MOB:
        f = factor(n) if n > 1 else {}
        MOB[n] = 0 if any(e > 1 for e in f.values()) else (-1)**len(f)
    return MOB[n]
ok = True
for N, T in ((2, 23.5), (6, 31.7), (10, 19.2)):
    # (9): sum over coprime squarefree u,v<=T with (uv,N)=1 of mu mu/(uv) int_{max}^T log(v/s) ds/s
    S9 = 0.0
    for u in range(1, int(T) + 1):
        if mob(u) == 0 or math.gcd(u, N) > 1: continue
        for v in range(1, int(T) + 1):
            if mob(v) == 0 or math.gcd(v, N) > 1 or math.gcd(u, v) > 1: continue
            lo = log(max(u, v)); hi = log(T)
            S9 += mob(u) * mob(v) / (u * v) * (log(v) * (hi - lo) - (hi**2 - lo**2) / 2)
    S10 = -0.5 * sum(mob(k) / k**2 * J0(N * k, T / k)**2 for k in range(1, int(T) + 1) if math.gcd(k, N) == 1 and mob(k) != 0)
    ok &= abs(S9 - S10) < 1e-9
rep("AL (10)", ok, "gcd-square identity (9)=(10) for (N,T)=(2,23.5),(6,31.7),(10,19.2)")
C2 = 1.0
for q in PR[1:]: C2 *= 1 - 1 / (q - 1)**2
ok = True
for N in (6, 30, 210, 2310):
    lhs = N / math.prod(p - 1 for p in factor(N)) * math.prod(p for p in factor(N)) / N
    MN = math.prod(p / (p - 1) for p in factor(N)); prod = 1.0
    for q in PR[1:]:
        if N % q: prod *= 1 - 1 / (q - 1)**2
    rhs = 2 * C2 * math.prod((q - 1) / (q - 2) for q in factor(N) if q > 2)
    ok &= abs(MN * prod - rhs) < 1e-9
rep("AL (13)", ok, "M_N prod_(q not|N)(1-1/(q-1)^2) = 2C2 H(N), N=6..2310")

# ---------------- all-odd giant sector ----------------
def Ulog(bb, delta, wc=1875 / 28):
    s = 0.5 - delta; B0 = 1 - 4 * delta**2; terms = []
    for l in range(2, 2 * bb + 1, 2):
        r = l - 1
        lH = r * log(2 * bb) + (bb - r) * log(B0) if r <= bb else bb * log(4) + r * log(bb)
        terms.append(l * log(2 * s) + lH - 2 * math.lgamma(l + 1))
    mx = max(terms); tot = mx + log(sum(exp(t - mx) for t in terms))
    return 128 * wc / (1 - s)**2 * exp(tot)
tab = [(256, .20, .001564), (512, .18, 4e-8), (768, .16, 1.101e-7), (1024, .14, .005728), (2048, .12, .000137)]
for bb, d, cl in tab:
    u = Ulog(bb, d); rep("GS table", u < cl, f"b={bb}, delta={d}: U={u:.4e} < {cl}")
bad = 0; nt = 0
for bb in (2, 3, 5):
    co = {2*j+1: (-1)**(j+1) * comb(bb, j) / (2*j+1) for j in range(1, bb + 1)}
    f = lambda s: s + sum(c * s**p for p, c in co.items())   # f(0)=0, f'=1-(1-s^2)^b
    for l in range(2, 2 * bb + 1, 2):
        for _ in range(200):
            delta = rng.uniform(0.02, 0.45)
            t = [rng.random() for _ in range(l)]; sc = rng.uniform(0, 0.5 - delta) / sum(t); t = [x * sc for x in t]
            A = rng.uniform(2 * delta, 1 - 2 * sum(t)); uu = A + 2 * sum(t)
            val = sum((-1)**len(I) * f(uu - 2 * sum(t[i] for i in I)) for r in range(l + 1) for I in combinations(range(l), r))
            r = l - 1; B0 = 1 - 4 * delta**2
            H = (2 * bb)**r * B0**(bb - r) if r <= bb else 4**bb * bb**r
            nt += 1; bad += abs(val) > 2**l * math.prod(t) * H * (1 + 1e-9) + 1e-12
rep("GS (3)", bad == 0, f"giant-row finite-difference bound |Score|/L <= 2^l prod t H_(l-1): {nt} random shapes")
hw = Fr(1)
for j in range(1, 769): hw *= Fr(2 * j, 2 * j + 1)
hnum = sum((1 - ((i + .5) / 200000)**2)**768 for i in range(200000)) / 200000
rep("GS h", abs(float(hw) - hnum) < 1e-6 and abs(float((Fr(1, 2) + hw - Fr(1, 1538)) / 5) - 0.106262632084) < 1e-11,
    f"h=int(1-s^2)^768={float(hw):.12f} (Wallis = quadrature), (1/2+h-1/1538)/5={float((Fr(1,2)+hw-Fr(1,1538))/5):.12f}")

# ---------------- one-sided window / erdos note ----------------
ok = all((7/12 + min(e, 1/12)) * (1/3 + e/3) < 7/36 + e for e in [k / 1000 for k in range(1, 806)])
rep("OW exponent", ok and 7/12 - 11/20 - 1/100 > 0, "a(1/3+eta/3)<7/36+eta for eta in (0,29/36); Timofeev margin 7/12-.56>0")
c0 = (-1/3 + 13/32 - 3/64) / log(16)
okw = all(((u := 16**(-t)) * (u - 1/16) * (0.75 - u)) <= (1 if log(4/3)/log(16) < t <= 1 else 0) + 1e-15 for t in [k / 1000 for k in range(0, 3000)])
rep("ER minorant", abs(c0 - 5 / (192 * log(16))) < 1e-15 and okw and log(4/3)/log(16) > 0.1,
    f"w(t)<=1_(b<t<=1), integral={c0:.6f}=5/(192 log16), b={log(4/3)/log(16):.4f}>1/10")

print(f"SUMMARY PASS={res['PASS']} FLAG={res['FLAG']} FAIL={res['FAIL']}")
