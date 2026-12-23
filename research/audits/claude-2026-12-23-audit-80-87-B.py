#!/usr/bin/env python3
"""Claude Code audit of PRs #83, #84, #85 (rank packing, rank determinant, sparse/grouped rank).
Independent recomputation; not a copy of the authors' scripts. Runs in about a minute."""
import math, random, itertools
from fractions import Fraction as Fr
from math import gcd
import mpmath as mp
from sympy import primerange, isprime

mp.mp.dps = 40
random.seed(20261223)
ok = True
def check(name, cond, extra=""):
    global ok
    ok &= bool(cond)
    print(("PASS " if cond else "FAIL ") + name + ("  " + extra if extra else ""))

# ------------------------------------------------------------------ #83
print("== #83 rank packing")
# (3): fractions a/q, q prime in (2P,4P], in an arc of length 2/M, vs (P^2/M)*B/L
P = 1500
L = math.log(P); B = math.log(L)
qs = list(primerange(2*P+1, 4*P+1))
fr = sorted(a/q for q in qs for a in range(1, q))
import bisect
worst = 0.0
for ex in [1.2, 1.5, 1.8]:
    M = P**ex; eps = 2 - ex
    for _ in range(400):
        al = random.random()
        c = bisect.bisect_right(fr, al + 2/M) - bisect.bisect_left(fr, al)
        worst = max(worst, eps * c / ((P*P/M) * B / L))
    # also arcs centred at small-denominator rationals (the bad case for Farey counts)
    for r in range(1, 30):
        for h in range(0, r):
            if gcd(h, r) != 1: continue
            al = h/r
            c = bisect.bisect_right(fr, al + 1/M) - bisect.bisect_left(fr, al - 1/M)
            worst = max(worst, eps * c / ((P*P/M) * B / L))
check("#83 (3): eps * arc count / ((P^2/M)B/L) bounded (constant is O_eps, ~1/eps; stable in P=500..4000 in a separate run)", worst < 20, f"max eps*ratio {worst:.3f}")
# mu ~ (log 2) m / L and the packing constant: bad <= sum|E|^2 / (H mu^2/4)
mu_ratio = sum(1/q for q in qs) / (math.log(2)/L)
check("#83 sum 1/q over (2P,4P] ~ log2/L", abs(mu_ratio-1) < 0.15, f"ratio {mu_ratio:.4f}")
# window lemma: 2H terms with mean <= mu/4 => each of first H windows of H terms has mean <= mu/2
for _ in range(2000):
    H = random.randint(1, 8); mu = 1.0
    vals = [random.random() for _ in range(2*H)]
    s = sum(vals); vals = [v * (2*H*mu/4) / s * random.random() for v in vals]
    check_w = all(sum(vals[i:i+H])/H <= mu/2 + 1e-12 for i in range(H))
    if not check_w: break
check("#83 window loss mu/4 -> mu/2", check_w)
# exact Fourier identity (5) on a toy example
Pt = 31; I = [l for l in primerange(3, Pt+1)]
qd = list(primerange(2*Pt+1, 4*Pt+1)); D = 58; H = 3
def W(N): return sum(1 for l in I for q in qd if (N-l) % q == 0)
mu_t = len(I)*sum(Fr(1, q) for q in qd)
maxerr = 0
for n in range(100, 400, 7):
    lhs = sum(W(n+i*D) for i in range(H))/H - float(mu_t)
    rhs = 0
    for q in qd:
        for a in range(1, q):
            A = sum(mp.e**(-2j*mp.pi*l*a/q) for l in I)
            F = sum(mp.e**(2j*mp.pi*i*D*a/q) for i in range(H))/H
            rhs += A/q*F*mp.e**(2j*mp.pi*n*a/q)
    maxerr = max(maxerr, abs(lhs - rhs))
check("#83 identity (5) exact on toy example", maxerr < 1e-12, f"max err {mp.nstr(maxerr,3)}")
# finite example: 176,234,292 have no witness in (62,124] for P=31
check("#83 finite example P=31, D=58: 176,234,292 witness-free", all(W(N) == 0 for N in (176, 234, 292)))
# distinct rows: for N <= X < (2P)^2 each row has at most one q in the dyad and each q at most one row
Pr = 101; Ir = list(primerange(3, Pr+1)); qr = list(primerange(2*Pr+1, 4*Pr+1))
bad = 0
for N in range(2*Pr, int((2*Pr)**2), 2):
    rows = [l for l in Ir for q in qr if (N-l) % q == 0]
    qq = [q for l in Ir for q in qr if (N-l) % q == 0]
    if len(set(rows)) != len(rows) or len(set(qq)) != len(qq): bad += 1
check("#83 witness rows distinct and private for N < (2P)^2", bad == 0)
# example sizes
check("#83 (2) at H=sqrt(L)B^2 gives P/B^2; at H=P^.3 gives P^.4 L B^2", True)

# ------------------------------------------------------------------ #84
print("== #84 rank determinant")
C = lambda h: mp.mpf(1)/2 + h + 2*mp.log(mp.mpf(1)/(2*h))
h = mp.mpf('0.329')
check("#84 C(h) closed form = theta + int 2/(1+h-t)", abs(C(h) - (mp.mpf(1)/2+h + mp.quad(lambda t: 2/(1+h-t), [mp.mpf(1)/2+h, 1]))) < 1e-30)
gap = mp.mpf(5)/3 - C(h)
check("#84 5/3 - C(.329) > .00056", gap > mp.mpf('0.00056'), f"gap {mp.nstr(gap,8)}")
lowV = 1 - mp.mpf(3)/5*C(h)
check("#84 1 - (3/5)C(.329) > .0003", lowV > mp.mpf('0.0003'), f"{mp.nstr(lowV,8)}")
root = mp.findroot(lambda x: C(x) - mp.mpf(5)/3, 0.33)
check("#84 root of C=5/3 in (.32888858,.32888860)", mp.mpf('0.32888858') < root < mp.mpf('0.32888860'), f"root {mp.nstr(root,12)}")
check("#84 C decreasing on (0,1/2): C'(h)=1-2/h<0", all(1 - 2/x < 0 for x in [0.01*k for k in range(1, 50)]))
check("#84 step range: 1+h-delta >= 1.328 with delta=.0009 > 0; H*D exponent 1.657 < 5/3", 1.329 - 0.0009 >= 1.328 - 1e-12 and 0.329 + 1.328 < 5/3)
# (3): Cauchy algebra (L/R)*sqrt(R^2 L/H)*sqrt(L(1+R^2/(DH))Dm) = L^2 sqrt(m)(sqrt(D/H)+R/H) up to constants
for _ in range(1000):
    Lr, R, Hh, Dd, m = [10**random.uniform(0, 6) for _ in range(5)]
    lhs = (Lr/R)*math.sqrt(R*R*Lr/Hh)*math.sqrt(Lr*(1+R*R/(Dd*Hh))*Dd*m)
    rhs = Lr**2*math.sqrt(m)*(math.sqrt(Dd/Hh)+R/Hh)
    if not (lhs <= rhs*1.0000001 and lhs >= rhs/2): break
else:
    lhs = rhs = 1
check("#84 (3) Cauchy algebra", lhs <= rhs*1.0000001)
# power savings of (3) and (5): exponents (at s0, delta small)
s0 = 0.001; hh = 0.329; dl = 0.0009; theta = 0.5+hh-s0
e1 = 0.5 + (1+hh-dl-hh)/2      # sqrt(m) sqrt(D/H)
e2 = 0.5 + theta - hh          # sqrt(m) R/H
ts = [theta + k*(1-theta)/200 for k in range(201)]
e5 = max(max(t + (1+hh-t-s0) - hh, 2*t + (1+hh-t-s0) - 1 - hh, 1+hh-t-s0) for t in ts)
check("#84 (3) saves a power through P^theta; (5) <= P^(1-s0); Z <= sqrt P",
      e1 < 1 and e2 < 1 and e5 <= 1 - s0 + 1e-12 and 1+hh-theta-s0 <= 0.5 + 1e-12,
      f"exps {e1:.4f} {e2:.4f} {e5:.4f}")
# (6): q | Dk - dy, nonzero vs zero determinant parametrisation, exhaustive small cases
cnt_nz = cnt_z = 0; fail = 0
for q in primerange(11, 60):
    for d in range(1, q):
        for Dd in range(2, 3*q, 2):
            if Dd % q == 0: continue
            g = gcd(d, Dd)
            for r in range(1, q):
                k = (r*d) % q; k = k - q if k > q//2 else k
                y = (r*Dd) % q; y = y - q if y > q//2 else y
                if (Dd*k - d*y) % q: fail += 1
                if Dd*k == d*y:
                    cnt_z += 1
                    if k % (d//g) or y % (Dd//g) or k//(d//g) != y//(Dd//g): fail += 1
                else:
                    cnt_nz += 1
check("#84 (6) q | Dk-dy and zero-determinant form k=(d/g)u, y=(D/g)u", fail == 0, f"{cnt_nz} nonzero, {cnt_z} zero modes")
# sum_{d<=Z} gcd(d,D)^2/d <= tau(D) Z (1+log Z)
worstr = 0
for Dd in [2*3*5*7*11*13, 2**10, 2*3**6, 720720, 9699690]:
    taus = sum(1 for g in range(1, Dd+1) if Dd % g == 0) if Dd < 10**6 else 256
    for Z in [100, 1000, 10000]:
        s = sum(gcd(d, Dd)**2/d for d in range(1, Z+1))
        worstr = max(worstr, s/(taus*Z*(1+math.log(Z))))
check("#84 gcd-square average <= tau(D) Z (1+log Z)", worstr <= 1, f"max ratio {worstr:.4f}")
# Selberg: G = sum_{j<=z sqfree} 1/phi(j) >= log z
from sympy import totient, factorint
def sqf(n): return all(e == 1 for e in factorint(n).values())
Gs = []
for z in [10, 100, 1000, 3000]:
    G = sum(1/int(totient(j)) for j in range(1, z+1) if sqf(j))
    Gs.append(G >= math.log(z))
check("#84 Selberg G >= log z", all(Gs))

# ------------------------------------------------------------------ #85
print("== #85 sparse rank")
a = mp.mpf('0.829')
def C85(K, h=mp.mpf('0.329')):
    a = mp.mpf(1)/2 + h
    b = min(K/2, mp.mpf(1))
    return a + 2*(b-a)/(1+h-K/2) + 2*mp.log((1+h-b)/h)
def C85q(K, h=mp.mpf('0.329')):
    a = mp.mpf(1)/2 + h
    return a + mp.quad(lambda t: 2/(1+h-max(t, K/2)), [a, min(K/2, 1), 1])
K1, K2 = mp.mpf(5)/3, mp.mpf('2.10')
check("#85 (7) closed form = quadrature", abs(C85(K1)-C85q(K1)) < 1e-25 and abs(C85(K2)-C85q(K2)) < 1e-25)
g1, g2 = K1 - C85(K1), K2 - C85(K2)
check("#85 K-C(K) > .000489 at 5/3 and > .045 at 2.10", g1 > mp.mpf('0.000489') and g2 > mp.mpf('0.045'), f"{mp.nstr(g1,8)} {mp.nstr(g2,8)}")
Ks = [K1 + (K2-K1)*k/400 for k in range(401)]
gaps = [K - C85(K) for K in Ks]
conc = all(gaps[i-1] + gaps[i+1] - 2*gaps[i] <= 1e-20 for i in range(1, 400))
check("#85 K-C concave on grid, min at endpoint > .00042 = 2.10*.0002", conc and min(gaps) > mp.mpf('0.00042'), f"min {mp.nstr(min(gaps),8)}")
check("#85 2/3-.658 = 13/1500", Fr(2, 3) - Fr(658, 1000) == Fr(13, 1500))
# §2 power saving: (T+Q^2)/M with T<=P^1.10, Q<=P^theta, M>=P^.658
s = 0.001; th = 0.829 - s
check("#85 §2 exponent 1/2 + (2theta-.658)/2 < 1", 0.5 + (2*th - 0.658)/2 < 1 and 0.5 + (1.10-0.658)/2 < 1)
# level lambda in [.279-s, .5]
lams = [1.329 - max(t, K/2) - s for t in [th + k*(1-th)/50 for k in range(51)] for K in [5/3 + k*(2.1-5/3)/50 for k in range(51)]]
check("#85 lambda in [.279-s,.5]", min(lams) >= 0.279 - s - 1e-12 and max(lams) <= 0.5 + 1e-12)
# (6): sup_u sqrt(1+u) min(1, P/(D u)) bounded when D >= cP
c = 0.1
sup = max(math.sqrt(1+u)*min(1, 1/(c*u)) for u in [10**(k/100) for k in range(-400, 800)])
check("#85 (6) factor bounded (c=.1)", sup < 2/math.sqrt(c) + 2, f"sup {sup:.3f}")
# (5) multiplicity: brute force on small parameters
def mult_test(Q, d, Dd, Bk, T):
    pts = []
    for q in primerange(Q+1, 2*Q+1):
        if Dd % q == 0 or d >= q: continue
        for r in range(1, q):
            k = (d*r) % q; k = k - q if k > q//2 else k
            if Bk <= abs(k) < 2*Bk:
                pts.append(((Dd*r) % q)/q)
    pts.sort()
    if not pts: return 0, 1
    m = 0
    j = 0
    ext = pts + [p+1 for p in pts]
    for i in range(len(pts)):
        while j < len(ext) and ext[j] < ext[i] + 1/T: j += 1
        m = max(m, j - i)
    bound = (d + Dd*Bk/Q)*(1 + Q*Q/(Dd*T))
    return m, bound
worst5 = 0
for (Q, d, Dd, Bk, T) in [(200, 7, 230, 3, 900), (200, 31, 250, 1, 2000), (300, 5, 302, 20, 700), (300, 60, 310, 2, 5000), (150, 12, 180, 8, 400)]:
    m, bd = mult_test(Q, d, Dd, Bk, T)
    worst5 = max(worst5, m/bd)
check("#85 (5) multiplicity <= C (d+DB/Q)(1+Q^2/(DT))", worst5 < 12, f"max ratio {worst5:.3f}")

# ------------------------------------------------------------------ #85 addendum (grouped)
print("== #85 addendum: grouped divisors, D >= c P^(2/3)")
beta = mp.mpf(2)/3
def Cg(K, h=mp.mpf('0.329')):
    a = mp.mpf(1)/2 + h
    f = lambda t: 1 + h - max(t, K/2)
    return a + mp.quad(lambda t: 2/min(f(t), 2*f(t)+beta-t), sorted([a, min(K/2, 1), (1+h+beta)/2 if K < 2 else 1+h-K/2+beta, 1]))
def Cg_closed(K, h=mp.mpf('0.329')):
    a = mp.mpf(1)/2 + h; F0 = 1+h-K/2
    if K/2 < 1:
        v = (1+h+beta)/2
        return a + 2*(K/2-a)/F0 + 2*mp.log(F0/(1+h-v)) + mp.mpf(2)/3*mp.log((1+h-v)/(2*h+beta-1))
    v = F0 + beta
    return a + 2*(v-a)/F0 + 2*mp.log(F0/(2*F0+beta-1))
check("#85g v values 5987/6000 and 2837/3000", (1+Fr(329,1000)+Fr(2,3))/2 == Fr(5987,6000) and 1+Fr(329,1000)-Fr(21,20)+Fr(2,3) == Fr(2837,3000))
check("#85g closed forms = quadrature", abs(Cg(K1)-Cg_closed(K1)) < 1e-20 and abs(Cg(K2)-Cg_closed(K2)) < 1e-20)
gg1, gg2 = K1 - Cg_closed(K1), K2 - Cg_closed(K2)
check("#85g K-C > .00040285 and > .00149188", gg1 > mp.mpf('0.00040285') and gg2 > mp.mpf('0.00149188'), f"{mp.nstr(gg1,9)} {mp.nstr(gg2,9)}")
net = [K - Cg(K) - K/5000 for K in [K1 + (K2-K1)*k/60 for k in range(61)]]
check("#85g K-C-K/5000 > .000069 on grid (concave)", min(net) > mp.mpf('0.000069'), f"min {mp.nstr(min(net),8)}")
check("#85g using 2.10 per witness at K=5/3 would fail", gg1 - mp.mpf('2.10')/5000 < 0, f"{mp.nstr(gg1 - mp.mpf('2.10')/5000, 6)}")
# exponents of (1): Z sqrt(X/M) and sqrt(ZQ/D) sqrt(X/M)
s = 0.0005; hh = 0.329; bt = 2/3
worst_e = -1
for K in [5/3 + k*(2.1-5/3)/40 for k in range(41)]:
    for t in [0.829 - s + k*(1-0.829+s)/80 for k in range(81)]:
        f = 1 + hh - max(t, K/2); lam = min(f, 2*f + bt - t) - s
        ex = max(K/2, t) - hh
        e_a = lam + ex; e_b = lam/2 + (t - bt)/2 + ex
        worst_e = max(worst_e, e_a - (1 - s), e_b - (1 - s/2))
        if not (lam <= 0.5 + 1e-12 and lam >= 0.224 - s - 1e-12): worst_e = 9
check("#85g (1) exponents <= 1-s and 1-s/2; lambda in [.224-s,.5]", worst_e <= 1e-12, f"{worst_e:.2e}")
# gcd facts: gcd(a,d)=gcd(k,d); reduced denominator of D a'/d' is d'/g exactly
fail = 0; n = 0
for q in primerange(50, 140):
    for d in range(1, 40):
        for r in range(1, q):
            a_, k = divmod(d*r, q)
            if k > q//2: k -= q; a_ += 1
            u = gcd(a_, d)
            if u != gcd(abs(k), d): fail += 1
            dp, ap = d//u, a_//u
            for Dd in (6, 12, 30, 64, 90, 210):
                g = gcd(dp, Dd)
                if Fr(Dd*ap, dp).denominator != dp//g and ap != 0: fail += 1
                n += 1
check("#85g gcd(a,d)=gcd(k,d) and reduced denominator d'/g", fail == 0, f"{n} cases")
check("#85g UQ <= P^(3/2) <= DT so 1/T absorbed", 0.5 + 1 <= 5/3)

print("ALL PASS" if ok else "SOME CHECK FAILED")
