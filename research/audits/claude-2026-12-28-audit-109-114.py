#!/usr/bin/env python3
"""Independent checks for PRs #109-#114 (Claude Code audit, 2026-12-28).
Standard library only. Run: python3 -I claude-2026-12-28-audit-109-114.py
Prints PASS/FAIL lines; exit code 1 if any FAIL."""
import math, random, itertools, sys
from fractions import Fraction as F

FAILS = 0
def check(name, ok, info=""):
    global FAILS
    if not ok:
        FAILS += 1
    print(("PASS " if ok else "FAIL ") + name + ((" : " + info) if info else ""))

# ---------- arithmetic helpers ----------
def is_prime(n):
    if n < 2: return False
    for p in (2,3,5,7,11,13,17,19,23,29,31,37,41):
        if n % p == 0: return n == p
    d, s = n-1, 0
    while d % 2 == 0: d//=2; s+=1
    for a in (2,3,5,7,11,13,17,19,23,29,31,37,41):   # deterministic below 3.3e24
        x = pow(a, d, n)
        if x in (1, n-1): continue
        for _ in range(s-1):
            x = x*x % n
            if x == n-1: break
        else: return False
    return True

def factor(n):
    f = {}; d = 2
    while d*d <= n and d < 2_000_000:
        while n % d == 0: f[d] = f.get(d,0)+1; n//=d
        d += 1 if d == 2 else 2
    if n > 1:
        assert is_prime(n), "incomplete factorization"
        f[n] = f.get(n,0)+1
    return f

def primes_upto(n):
    s = bytearray([1])*(n+1); s[0]=s[1]=0
    for i in range(2,int(n**.5)+1):
        if s[i]: s[i*i::i] = bytearray(len(s[i*i::i]))
    return [i for i in range(n+1) if s[i]]

# ================= #109 =================
print("--- #109 simultaneous grid packing")
eta = F(99,1000)
rows109 = [  # h0, h, alpha, g, a
    (F(999999,10**6), F(9999991,10**7), F(33,1000), F(8,10**7), F(436,10**4)),
    (F(9995,10**4), F(9996,10**4), F(33,1000), F(3,10**4), F(436,10**4)),
    (F(9975,10**4), F(9976,10**4), F(30,1000), F(23,10**4), F(396,10**4))]
c = F(1315,1000)
ok = all(c*al < a and g < 1-h and F(55,1000)+g+a < eta and eta < F(27,200) for h0,h,al,g,a in rows109)
check("#109 scalar inequalities c*alpha<a, g<1-h, .055+g+a<eta<.135 (3 rows)", ok)
check("#109 .999 log 2 > .69 (allocation count L^.69)", .999*math.log(2) > .69, "%.5f" % (.999*math.log(2)))
check("#109 at most 17 primes > P^.099 on a row of size <= P^1.73", math.floor(1.73/.099) == 17)
# fifth factorial moment ratio
prod = 1.0
for i in range(5): prod *= (.666 - i*.099)
check("#109 .099^5 / prod(.666-i*.099) < .000541", .099**5/prod < .000541, "%.7f" % (.099**5/prod))
def elig(h0, B0=1.667, eps=0.0):
    v = B0-h0; r = 2*h0-B0
    T = 8/h0*(1/(1+h0-B0) - 1/(2-B0))
    U = math.log(.5/r) + 2*math.log(v/(1-v))
    return 1 - T - U/3 - .000541, T, U
for h0, claim in ((.9995, .36222), (.9975, .20613)):
    val, T, U = elig(h0)
    check("#109 eq.(1) at h0=%s: %.6f > %s" % (h0, val, claim), val > claim + 1e-9, "T=%.5f U/3=%.5f" % (T, U/3))
# T equals Theorem S (docs/switched-sieve.md) at theta0=h0, divided by h0
K = 1.667; h0 = .9995
thS = 8*(1/(1+h0-K) - 1/(2-K))
check("#109 top-strip cost T = Theorem S(theta0=h0)/h0 (duplication of docs/switched-sieve.md)",
      abs(thS/h0 - elig(h0)[1]) < 1e-12)
# packing: greedy lemma by brute force on random item lists
random.seed(1)
okp = True
for _ in range(20000):
    B0 = 1.667; h0 = random.choice([.9995,.9975,.98]); v = B0-h0; r = 2*h0-B0
    items = []
    tot = random.uniform(1.6, B0)
    while sum(items) < tot - 1e-9:
        items.append(min(random.uniform(0, v*0.999), tot-sum(items)))
    if any(x > h0 for x in items): continue
    big = [x for x in items if x > r]
    if len(big) <= 2:
        A = sorted(big, reverse=True); s1 = A[0] if A else 0; s2 = A[1] if len(A) > 1 else 0
        for x in sorted([x for x in items if x <= r], reverse=True):
            if s1 <= s2: s1 += x
            else: s2 += x
        if max(s1, s2) > h0 + 1e-12: okp = False
check("#109 packing lemma: <=2 items in (r,v) => fits two bins of h0 (20000 random lists)", okp)
# finite example: independent verification
P = 1000000000039; N = 100128797861668087786; l0 = 602538330241
splits = [((9973000995,10039986691), [(9973001049,10039986653),(9973001009,10039986705)]),
          ((3324333665,30119960073), [(3324333661,30119960253),(3324333671,30119960125)])]
labels = []; nonanchor = []
for (x0,y0), others in splits:
    assert x0*y0 == N - l0
    for (x1,y1) in others:
        for x in (x0,x1):
            for y in (y0,y1):
                labels.append(N - x*y)
        nonanchor += [x1, y1]
lab = set(labels)
ok = is_prime(P) and all(is_prime(t) and 3 <= t <= P for t in lab) and len(lab) == 13 and l0 in lab
big = P**.099
supp = [set(p for p in factor(z) if p > big) for z in nonanchor]
anchor_supp = set(p for z in splits[0][0] for p in factor(z) if p > big)
disj = all(not (supp[i] & supp[j]) for i in range(len(supp)) for j in range(i)) and all(not (s & anchor_supp) for s in supp)
check("#109 finite example: 13 distinct prime labels <= P, one shared anchor", ok)
check("#109 finite example: nonanchor large supports pairwise disjoint, avoid anchor", disj)
check("#109 finite example: N-83 prime > P (witness)", is_prime(N-83) and N-83 > P)

# ================= #110 =================
print("--- #110 exact-double bicliques")
rows110 = [  # B, h0, alpha, beta, g, a, c0 claimed lower bound
    (1.667, .980, .025, .110, .0198, .0330, .0155),
    (1.667, .985, .030, .110, .0148, .0396, .0437),
    (1.667, .990, .040, .100, .0098, .0528, .0708),
    (1.69,  .995, .040, .095, .0048, .0528, .0537),
    (12/7,  .999, .040, .085, .0008, .0528, .0152)]
def costs(K, h0):
    C = 4/(2-K); b = K-h0; lb = math.log(2*b)
    D = C*((b-.5)*lb - lb*lb/2)
    v = K-1; s = 3*v-2
    E = 0.0 if s <= 0 else min(1/300, C*4*(2*v-1)*math.log((2*v-1)/(1-v))*s*s/12)
    T = C*((K-.5)*math.log(1/h0) - (1-h0))
    tri = C*(K-1.5)**3/9
    return D+E+T+tri
# check lower-square integral formula by numerical quadrature at one point
K0, h00 = 5/3, .985; b0 = K0-h00; n = 600; acc = 0.0
for i in range(n):
    for j in range(n):
        t = .5+(b0-.5)*(i+.5)/n; u = .5+(b0-.5)*(j+.5)/n
        if t <= u: acc += (t+u-1)/(t*u)
acc *= ((b0-.5)/n)**2
lb = math.log(2*b0)
check("#110 lower-square integral (b-.5)log 2b - log^2(2b)/2 (quadrature)", abs(acc - ((b0-.5)*lb-lb*lb/2)) < 2e-4,
      "%.6f vs %.6f" % (acc, (b0-.5)*lb-lb*lb/2))
for B, h0, al, be, g, a, c0 in rows110:
    h = h0+.0001
    ineq = 1.315*al < a and g < 1-h and a+be+g < (2-B)/2
    lo = 5/3; ncell = math.ceil((B-lo)*50000); worst = 1e9
    for i in range(ncell):
        A = lo+(B-lo)*i/ncell; D0 = lo+(B-lo)*(i+1)/ncell
        val = ((A-1.5) - costs(D0, h0))/(D0-1)
        worst = min(worst, val)
    check("#110 row h0=%.3f: (4) inequalities" % h0, ineq)
    check("#110 row h0=%.3f: uniform lower bound (3) %.5f > %.4f on [5/3,%.4f]" % (h0, worst, c0, B), worst > c0 - 1e-12)
val = math.log(.64/.51)*math.log(.88/.75)
check("#110 witness-rich mean log(.64/.51)log(.88/.75) > .03629", val > .03629, "%.6f" % val)
check("#110 .601*5/3 > 1.0016 and .031+.005 < .03629", .601*5/3 > 1.0016 and .031+.005 < .03629)
# finite example
P = 1000000000039; N = 100760429942010541132; l0 = 607781133067
splits = [((9983353515,10092843971), [(9983353573,10092843933),(9983353489,10092843959)]),
          ((3327784505,30278531913), [(3327784521,30278531815),(3327784515,30278531857)])]
labels = set(); hp = []; okexact = True; rank1 = True
for (x0,y0), others in splits:
    assert x0*y0 == N-l0
    for (x1,y1) in others:
        xs, ys = (x0,x1), (y0,y1)
        cof = {}
        for x in xs:
            for y in ys:
                t = N-x*y; labels.add(t)
        for z in xs+ys:
            f = factor(z); big = [p for p in f if p*p > P]
            okexact &= (len(big) == 1 and f[big[0]] == 1)
        a_ = [x//max(p for p in factor(x)) for x in xs]; b_ = [y//max(p for p in factor(y)) for y in ys]
        m = [[a_[i]*b_[j] for j in range(2)] for i in range(2)]
        rank1 &= m[0][0]*m[1][1] == m[0][1]*m[1][0]
        hp += [max(factor(x1)), max(factor(y1))]
anch = [p for z in splits[0][0] for p in factor(z) if p*p > P]
check("#110 finite example: 13 distinct prime labels, axes with exactly one prime > sqrt P",
      len(labels) == 13 and all(is_prime(t) and t <= P for t in labels) and okexact)
check("#110 finite example: nonanchor high primes distinct, avoid anchor primes; cofactor rank one",
      len(set(hp)) == len(hp) and not (set(hp) & set(anch)) and rank1 and len(anch) == 2)
check("#110 finite example: N-71 prime > P", is_prime(N-71))

# ================= #111 =================
print("--- #111 shifted-cofactor obstruction")
okb = True; pairs = 0
for P in (11, 17, 29, 53, 101):
    ls = [p for p in primes_upto(P) if p >= 3]
    lo, hi = math.ceil(P**(5/3)), math.floor(P**1.69)
    for N in range(lo + (lo % 2), hi+1, 2):
        for i in range(len(ls)):
            for j in range(i+1, len(ls)):
                l, lp = ls[i], ls[j]
                hh = math.gcd(N-l, N-lp)
                for h in (d for d in range(1, hh+1) if hh % d == 0):
                    a, b = (N-lp)//h, (N-l)//h; d = math.gcd(a, b); a2, b2 = a//d, b//d
                    pairs += 1
                    if not (min(a2,b2)*(P-3) >= 2*(N-P) and max(a2,b2)*(P-3) >= 2*(N-3)):
                        okb = False
check("#111 bound (1) on all common factors h, P<=101, N in [P^5/3,P^1.69]", okb, "%d (pair,h) cases" % pairs)
P, N = 149, 4456
check("#111 sharp example P=149,N=4456: reduced marks 59,61 attain both bounds",
      math.gcd(N-3, N-149) == 73 and (N-149)//73 == 59 == 2*(N-P)//(P-3) and (N-3)//73 == 61 == 2*(N-3)//(P-3)
      and 2*(N-P) % (P-3) == 0 and 2*(N-3) % (P-3) == 0 and 5/3 <= math.log(N)/math.log(P) <= 1.69)
check("#111 benchmark log(160/101)=0.4600532984", abs(math.log(160/101) - 0.4600532984) < 1e-10)

# ================= #112 =================
print("--- #112 Smith jumps and Chebyshev filter")
def det(M):
    M = [r[:] for r in M]; n = len(M); sign = 1; prev = 1
    for k in range(n-1):
        if M[k][k] == 0:
            for r in range(k+1, n):
                if M[r][k] != 0:
                    M[k], M[r] = M[r], M[k]; sign = -sign; break
            else: return 0
        for i in range(k+1, n):
            for j in range(k+1, n):
                M[i][j] = (M[i][j]*M[k][k] - M[i][k]*M[k][j]) // prev
        prev = M[k][k]
    return sign*M[n-1][n-1]
def vq(x, q):
    if x == 0: return 10**9
    e = 0
    while x % q == 0: x//=q; e+=1
    return e
def smith_local(M, q):
    n = len(M); dk = [0]
    for k in range(1, n+1):
        best = 10**9
        for R in itertools.combinations(range(n), k):
            for Cc in itertools.combinations(range(n), k):
                best = min(best, vq(det([[M[i][j] for j in Cc] for i in R]), q))
        dk.append(best)
    return sorted(dk[k]-dk[k-1] for k in range(1, n+1))
random.seed(7); nsm = 0; oks = True
for _ in range(60):
    P = random.choice([29, 31, 37, 41, 43])
    ls = random.sample([p for p in primes_upto(P) if p >= 3], 5)
    q = random.choice([p for p in primes_upto(P) if p*p > P])
    # pick N even with N-l divisible by q for >=2 labels sometimes
    N = random.randrange(P+1, 4*P*P) * 2
    if random.random() < .7:
        base = ls[0]; N = base + q*random.randrange(1, P)
        if N % 2: N += q
    xs = [N-l for l in ls]
    V = [[x**j for j in range(5)] for x in xs]; Vp = [[x**(j+1) for j in range(5)] for x in xs]
    s, sp = smith_local(V, q), smith_local(Vp, q)
    u = sum(vq(x, q) for x in xs)
    pred = sorted(s[:]);
    if u > 0: pred.remove(0); pred.append(u); pred.sort()
    nsm += 1; oks &= (pred == sp)
check("#112 Smith identity (A): V^+ exponents = V exponents with one 0 -> u_q (60 random 5x5 cases)", oks)
# Chebyshev filter
def cheb(d, x):  # exact rational T_d(x)
    a, b = F(1), x
    if d == 0: return a
    for _ in range(d-1): a, b = b, 2*x*b - a
    return b
okf = True
for P in (101, 1009, 10007):
    for M in (3, 4, 7, 12, 30):
        d = math.ceil(math.sqrt(M-1)*math.log(P)); z0 = F(M, M-2); Tz = cheb(d, z0)
        lam = 1/(Tz*Tz)
        okf &= lam <= F(4, P**4)
        f = [n*cheb(d, F(M+2-2*n, M-2))**2*lam for n in range(M+1)]
        okf &= f[0] == 0 and f[1] == 1 and all(0 <= f[n] <= lam*n for n in range(2, M+1))
        for j in range(1, M+1):
            aj = sum((-1)**(j-i)*math.comb(j, i)*f[i] for i in range(j+1))
            okf &= abs(aj - (-1)**(j-1)*j) <= lam*j*2**(j-1)
check("#112 filter (2): f(0)=0,f(1)=1, 0<=f(n)<=lam n, lam<=4/P^4, Newton bound", okf)
check("#112 arcosh(M/(M-2)) = 2 atanh(1/sqrt(M-1))", all(abs(math.acosh(M/(M-2)) - 2*math.atanh(1/math.sqrt(M-1))) < 1e-12 for M in range(3, 200)))
# scope correction: PreviousRankConditions forces a private prime p < P
okprc = True; cnt = 0
for P in primes_upto(400):
    if P < 11: continue
    p = max(t for t in primes_upto(P-1))
    ls = [t for t in primes_upto(P) if t >= 3]
    for N in range(max(3*p+3, P+1) + ((max(3*p+3, P+1)) % 2), 3*P*P, 14):
        if N % 2: continue
        if not any(N % p == j % p for j in ls if j <= p): continue
        cnt += 1
        if sum(1 for l in ls if (N-l) % p == 0) != 1: okprc = False
check("#112/#113 PRC => previous prime p divides exactly one row (private, p<P)", okprc, "%d (P,N) cases" % cnt)

# ================= #113 =================
print("--- #113 quantitative top range (conditional on Prop 16.2chi)")
d = F(1, 760)
ex = [2*d-3*d, 4*d-F(1,3), (3+F(1,31))*d - F(1,248), -F(1,2)+3*d, 2*d-1]
check("#113 five error exponents negative; third = -1/23560", all(e < 0 for e in ex) and ex[2] == -F(1,23560))
check("#113 threshold a > 752 = 248*94/31", F(248*94, 31) == 752)
check("#113 |Y| range: 3/760 + 12/7 < 2", F(3,760)+F(12,7) < 2)

# ================= #114 / Theorem S =================
print("--- #114 vs docs/switched-sieve.md Theorem S")
c53, c127 = 8/(2-5/3)**2, 8/(2-12/7)**2
check("#114 coefficient 8/(2-K)^2 = 72 at 5/3, 98 at 12/7", abs(c53-72) < 1e-9 and abs(c127-98) < 1e-9)
# Theorem S with theta0 = 1 - log T / L reproduces (1): ratio -> 8/(2-K)^2
for K in (5/3, 12/7):
    L = 1e6; T = L; th = 1 - math.log(T)/L
    main = 8*(1/(1+th-K) - 1/(2-K)) / (math.log(T)/L)
    check("#114 = Theorem S consequence 1 at K=%.4f (ratio %.4f vs %.4f)" % (K, main, 8/(2-K)**2), abs(main/(8/(2-K)**2)-1) < 1e-4)
# local Euler identities
okE = True
for p in primes_upto(500)[1:]:
    okE &= (1 - F(1, (p-1)**2))*(1 + F(1, p*(p-2))) == 1
    okE &= F(p-1, p-2)*(1 - F(1, p)) * (1 - F(1, (p-1)**2)) == (1 - F(1,(p-1)**2)) * F(p-1,p-2)*F(p-1,p)  # trivial form
    okE &= (1+F(1,p-1))/(1+F(2,p-2)) == F(p-2, p-1)
check("#114 Euler-factor identities C2 cancellation and (p-2)/(p-1) ratio, p<500", okE)
# numeric sanity of (1) at moderate P
random.seed(3)
P = 200003
while not is_prime(P): P += 1
pr = primes_upto(P); prs = set(pr); L = math.log(P)
worst = 0
for _ in range(4):
    K = random.uniform(5/3, 12/7); N = int(P**K); N -= N % 2
    S = 0.0
    for q in pr:
        if q <= P/L: continue
        r = N % q
        l = r
        while l <= P:
            if l >= 3 and l in prs: S += math.log(q)
            l += q
    bound = 8/(2-K)**2*P*math.log(L)/L
    worst = max(worst, S/bound)
check("#114 numeric: top mass / (8/(2-K)^2 P logL/L) < 1 at P~2e5, 4 random N", worst < 1, "max ratio %.3f" % worst)

print("SUMMARY:", "ALL PASS" if FAILS == 0 else "%d FAIL" % FAILS)
sys.exit(1 if FAILS else 0)
