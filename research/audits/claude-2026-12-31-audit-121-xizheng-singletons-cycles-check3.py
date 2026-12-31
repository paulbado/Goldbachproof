#!/usr/bin/env python3
"""Audit check 3 (Claude audit lane, 2026-12-31 20:00 UTC run): finite objects, toys and
adversarial pointwise tests for PR #121 05266bd..b74d11f.

 (1) arith18 toy four-cycle (13b1601/963e09f): independent verification of primality, height,
     factorisations, common residual d=3 and balance.
 (2) arith19 toy 2x3 prime grid (b74d11f): independent verification, incl. modular
     admissibility |H_p|+|V_p| <= p for small p.
 (3) Stick-breaking / PD(1) Monte Carlo: residual after top r vs the gamma tail F_r(lambda);
     Markov bound P(residual <= delta) <= 2^(r+2) sqrt(delta); Dickman rho(3) and rho(k)<=rho(k-1)/k.
 (4) Adversarial synthetic rows (exact rationals) for the 185e49e mark-charging inequality and
     for the 05266bd/9b310e0 Xi-Zheng row price (boundary-biased exponents).
 (5) KST counting inequality and the Hoelder edge bound on random K_{r,s}-free bipartite graphs
     (own generator, own K_{r,s} detection).
 (6) Smooth split lemma (58821bd §4) on random sqrt(P)-smooth v at P = 10^8.
 (7) Unique (q,r,d) tuple of 185e49e on actual rows at P = 10007 for several heights.
Prints PASS/FAIL; exit 1 on FAIL.
"""
import sys, math, random
from fractions import Fraction as Fr
from itertools import combinations
from sympy import isprime, factorint, primerange

FAILS = 0
def check(cond, msg):
    global FAILS
    print(('PASS ' if cond else 'FAIL ') + msg)
    if not cond:
        FAILS += 1

# ---------- (1) arith18 toy ----------
P, N, d, q, qq = 1000003, 10017257300, 3, 50021, 66749
labels = [702113, 401987, 1481, 301619]
ns = [d * q * qq, d * q * (qq + 2), d * (q + 2) * (qq + 2), d * (q + 2) * qq]
ok = isprime(P) and N % 2 == 0 and all(isprime(x) for x in (q, q + 2, qq, qq + 2))
ok &= all(isprime(l) and 3 <= l <= P for l in labels) and len(set(labels)) == 4
ok &= sorted(N - n for n in ns) == sorted(labels)
ok &= ns[0] * ns[2] == ns[1] * ns[3]
ok &= all(min(f for f in (q, qq)) ** 2 > P for _ in [0])  # high primes > sqrt P
K = math.log(N) / math.log(P)
check(ok and 5 / 3 <= K <= 1.68, f'arith18 toy 4-cycle verified: K={K:.5f}, labels prime, residual 3 on all four edges, balanced')

# ---------- (2) arith19 toy grid ----------
P2, N2 = 10 ** 6, 10406527740
aa, bb = (90017, 90019), (115597, 115601, 115603)
lbl = [[N2 - a * b for b in bb] for a in aa]
ok = all(isprime(x) for x in aa + bb) and all(min(aa + bb) ** 2 > P2 for _ in [0])
ok &= all(isprime(x) and 3 <= x <= P2 for row in lbl for x in row) and len({x for row in lbl for x in row}) == 6
ok &= all(len([p for p in factorint(N2 - x) if p * p > P2]) == 2 for row in lbl for x in row)
K2 = math.log(N2) / math.log(P2)
check(ok and 5 / 3 <= K2 < 1.67, f'arith19 toy 2x3 grid verified: K={K2:.5f}, six distinct prime labels, exactly two high primes each')
adm = True
for p in primerange(3, 60):
    if N2 % p == 0 or any(b % p == 0 for b in bb):
        continue
    H = {(a - aa[0]) % p for a in aa}; V = {b % p for b in bb}
    x = aa[0] % p
    forb = {(N2 * pow(b, -1, p)) % p for b in bb}
    adm &= all(((x + hh) % p) not in forb for hh in H) and len(H) + len(V) <= p
check(adm, 'arith19 admissibility: x+H_p avoids N V_p^{-1} and |H_p|+|V_p| <= p for all small p (toy)')

# ---------- (3) stick breaking ----------
rng = random.Random(20261231)
def pd_sample(nmax=60):
    rem, pieces = 1.0, []
    for _ in range(nmax):
        u = rng.random(); pieces.append(rem * u); rem *= (1 - u)
    return pieces, rem
def Ftail(r, lam):
    x = math.log(1 / lam)
    return 1 - lam * sum(x ** j / math.factorial(j) for j in range(r))
Ns = 200000
samples = [pd_sample() for _ in range(Ns)]
for r, lam in ((2, 0.2), (3, 0.1), (6, 0.2), (4, 0.05)):
    emp_top = sum(1 for pc, rem in samples if (1 - sum(sorted(pc, reverse=True)[:r])) >= lam) / Ns
    emp_first = sum(1 for pc, rem in samples if (1 - sum(pc[:r])) >= lam) / Ns
    check(abs(emp_first - Ftail(r, lam)) < 0.006 and emp_top <= Ftail(r, lam) + 0.003,
          f'PD: r={r}, lam={lam}: P(first-r residual>=lam) MC {emp_first:.4f} vs F_r {Ftail(r, lam):.4f}; top-r residual {emp_top:.4f} <= F_r')
for r, dl in ((1, 1e-2), (2, 1e-3), (3, 1e-3)):
    emp = sum(1 for pc, rem in samples if (1 - sum(sorted(pc, reverse=True)[:r])) <= dl) / Ns
    emp_any = sum(1 for pc, rem in samples if min(pc[:r + 1]) <= dl) / Ns
    check(emp <= emp_any + 1e-12 and emp_any <= 2 ** (r + 2) * math.sqrt(dl), f'Markov: r={r}, delta={dl}: P(residual<=delta) {emp:.5f} <= P(some first r+1 piece<=delta) {emp_any:.5f} <= {2**(r+2)*math.sqrt(dl):.4f}')
rho_mc = {k: sum(1 for pc, rem in samples if max(pc) <= 1 / k) / Ns for k in (2, 3, 4)}
check(abs(rho_mc[2] - (1 - math.log(2))) < 0.005 and abs(rho_mc[3] - 0.0486084) < 0.003 and rho_mc[4] <= rho_mc[3] / 4 + 0.002,
      f'Dickman via PD: rho(2) {rho_mc[2]:.4f} (1-log2={1-math.log(2):.4f}), rho(3) {rho_mc[3]:.4f}, rho(4) {rho_mc[4]:.5f} <= rho(3)/4')

# ---------- (4a) adversarial rows: 185e49e mark charging ----------
K0, K1 = Fr(5, 3), Fr('1.6687')
u, z, T, a, g = Fr('0.072'), Fr('0.92'), Fr('0.932'), Fr('0.38035'), Fr('0.012')
def edge(lo, hi):
    c = rng.random()
    if c < 0.15: return lo
    if c < 0.30: return hi
    return lo + (hi - lo) * Fr(rng.randrange(10 ** 6), 10 ** 6)
viol = 0; tested = 0
for _ in range(150000):
    K = edge(K0, K1)
    j = rng.randrange(4)
    ts = [edge(Fr(1, 2) + Fr(1, 10 ** 9), Fr(1)) for _ in range(j)]
    s = sum(ts, Fr(0))
    if s > K:
        continue
    w = K - s - (Fr(rng.randrange(1000), 10 ** 7) if rng.random() < 0.5 else 0)
    if w < 0:
        continue
    kmax = int(w / a)
    k = rng.randrange(kmax + 1) if rng.random() < 0.5 else kmax
    if j == 1 and ts[0] > T and k > 1:   # impossible: T+2a > K1
        continue
    charge = Fr(0)
    if j >= 2: charge = max(Fr(0), w - u) / g
    elif j == 0: charge = z / g
    elif ts[0] > T: charge = Fr(k)          # counted in X
    else: charge = 1 + max(Fr(0), z - ts[0]) / g
    tested += 1
    viol += (k > charge)
check(viol == 0 and tested > 50000, f'185e49e pointwise mark charge: {tested} adversarial exact rows, {viol} violations')

# ---------- (4b) adversarial rows: Xi-Zheng row price ----------
rows = [('count', '0.001', '0.6294941', '0.9382981', '0.6766874'), ('count', '0.044', '0.6666', '0.9707177', '0.6905122'),
        ('mass', '0.001', '0.6288295', '0.9378924', '0.4191066'), ('mass', '0.044', '0.6666', '0.9706992', '0.4156666'),
        ('count', '0.02', '0.6512597', '0.9469869', '0.6800704'), ('mass', '0.02', '0.650727', '0.9466322', '0.4180513')]
viol = 0; tested = 0
for kind, kap, b_, z_, m_ in rows:
    kap, A_, Z_, mu = map(Fr, (kap, b_, z_, m_))
    for _ in range(25000):
        Hc = edge(K0, Fr('1.67')); K = edge(Hc - Fr(1, 300), Hc) if rng.random() < 0.7 else Hc
        s0 = Hc - Fr(1, 2) + kap
        beta = (s0 - Z_) / (2 * A_ - s0)
        j = rng.randrange(4)
        ts = [edge(Fr(1, 2) + Fr(1, 10 ** 9), Fr(1)) for _ in range(j)]
        if j == 2 and rng.random() < 0.5:
            t1 = edge(Fr(1, 2), Fr(1)); ts = [t1, edge(max(Fr(1, 2), s0 - t1 - Fr(1, 100)), min(Fr(1), K - t1))]
        s = sum(ts, Fr(0))
        if s > K:
            continue
        w = K - s
        Aa = sum(max(Fr(0), A_ - t) for t in ts)
        Tz = sum(max(Fr(0), t - Z_) for t in ts)
        X = (1 if kind == 'count' else s) if (j == 2 and s > s0) else 0
        if j >= 2:
            g2 = (Hc - w - Z_ - mu) if kind == 'count' else (1 - mu) * (Hc - w) - Z_
            G = max(Fr(0), (1 + beta) * (Hc - w) - Z_ - 3 * beta * A_, g2)
        else:
            G = Fr(0)
        tested += 1
        viol += (s > Z_ + beta * Aa + Tz + mu * X + G)
check(viol == 0, f'Xi-Zheng row price s <= z + beta A_a + T_z + mu X + G(w): {tested} adversarial exact rows, {viol} violations')

# ---------- (5) KST ----------
def has_krs(adj, r, s):
    for R in combinations(range(len(adj)), r):
        if len(set.intersection(*(adj[i] for i in R))) >= s:
            return True
    return False
tests = 0; bad = 0
for r, s in ((2, 2), (2, 3), (3, 2), (3, 3)):
    for _ in range(150):
        A, B = rng.randrange(6, 14), rng.randrange(6, 16)
        adj = [set() for _ in range(A)]
        order = [(i, j) for i in range(A) for j in range(B)]; rng.shuffle(order)
        for i, j in order:          # greedy maximal K_{r,s}-free graph
            adj[i].add(j)
            if has_krs(adj, r, s):
                adj[i].discard(j)
        e = sum(map(len, adj))
        lhs = sum(math.comb(len(x), s) for x in adj)
        ok = lhs <= (r - 1) * math.comb(B, s)
        ok &= e <= 2 * s * A + 2 * (r - 1) ** (1 / s) * B * A ** (1 - 1 / s) + 1e-9
        tests += 1; bad += (not ok)
check(bad == 0, f'KST: sum C(deg,s) <= (r-1)C(B,s) and e <= 2sA + 2(r-1)^(1/s) B A^(1-1/s) on {tests} maximal K_(r,s)-free graphs')

# ---------- (6) smooth split lemma ----------
P6 = 10 ** 8; R6 = math.isqrt(P6)
ps = list(primerange(2, R6 + 1))
cnt = 0; bad = 0
while cnt < 3000:
    # random sqrt(P)-smooth v with P^(2/3) <= v <= P^.7287
    v = 1
    target = P6 ** (2 / 3 + 0.0617 * rng.random())
    while v < target:
        v *= rng.choice(ps) if rng.random() < 0.7 else rng.choice(ps[:200])
    if not (P6 ** (2 / 3) <= v <= P6 ** 0.7287):
        continue
    cnt += 1
    w = math.log(v) / math.log(P6)
    lowb = P6 ** (w - 0.5)
    f = sorted([p for p, e in factorint(v).items() for _ in range(e)])
    mid = [p for p in f if lowb <= p <= R6]
    if mid:
        dd = mid[0]
    else:
        dd = 1
        for p in f:
            dd *= p
            if dd >= lowb:
                break
    ee = v // dd
    bad += not (v % dd == 0 and dd <= R6 and ee <= R6 and dd >= lowb * 0.999999 and ee >= lowb * 0.999999)
check(bad == 0, f'smooth split d,e in [P^(w-1/2), P^(1/2)] on {cnt} random smooth v at P=1e8')

# ---------- (7) unique tuple on actual rows ----------
P7 = 10007
labels7 = list(primerange(3, P7 + 1))
Tq = P7 ** 0.932; ra = P7 ** 0.38035; half = math.sqrt(P7)
Nlo = int(P7 ** (5 / 3)) + 1; Nlo += Nlo % 2
found = 0; bad = 0
for N7 in range(Nlo, Nlo + 40, 2):
    assert math.log(N7) / math.log(P7) < 1.6687
    for ell in labels7:
        n = N7 - ell
        fac = factorint(n)
        Q = [p for p in fac if p > Tq and p <= P7]
        Rr = [p for p in fac if ra < p <= half]
        if Q and Rr:
            found += 1
            hi = [p for p in fac if half < p <= P7]
            dd = n // (Q[0] * Rr[0])
            bad += not (len(Q) == 1 and len(Rr) == 1 and fac[Q[0]] == 1 and fac[Rr[0]] == 1 and hi == Q and dd < Rr[0])
check(bad == 0 and found > 0, f'185e49e tuples at P=10007 (20 heights): {found} marked rows, all with unique q, unique simple r, d<r, exact singleton')

print('\nRESULT:', 'ALL PASS' if FAILS == 0 else f'{FAILS} FAIL')
sys.exit(1 if FAILS else 0)
