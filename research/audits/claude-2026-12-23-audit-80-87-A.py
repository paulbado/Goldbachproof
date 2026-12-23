#!/usr/bin/env python3
"""Independent checks for the audit of PR #80 (dual shifts), PR #81 (determinant
shifts) and the issue #1 follow-up of 23 Dec 2026 05:50 UTC (optimized Delta).

Written from the derivations in the audit, not copied from the authors' scripts.
Exact rational arithmetic (fractions) for affine margins; mpmath for logs.
"""
from fractions import Fraction as Fr
from itertools import product
from math import gcd, pi, sqrt
from cmath import exp
from random import Random
import mpmath as mp

mp.mp.dps = 40
ok = lambda c, msg: (_ for _ in ()).throw(AssertionError(msg)) if not c else None
K0, K1 = Fr(5, 3), Fr(168, 100)
RNG = Random(20261223)

# ---------------------------------------------------------------- #80
print("== PR #80: dual shifts ==")
cells = [(680, 700, 3650, "ssm"), (700, 720, 3200, "ssm"), (720, 740, 2750, "ssm"),
         (740, 760, 2300, "ssm"), (760, 780, 1850, "ssm"), (780, 800, 1380, "mss"),
         (800, 820, 1150, "abss"), (820, 840, 950, "abss"), (840, 860, 680, "abss"),
         (860, 880, 410, "abss"), (880, 900, 340, "abss1"), (900, 910, 265, "abss1"),
         (910, 920, 185, "abss1"), (920, 922, 170, "abss1")]
eta, xi = Fr(1, 10**5), Fr(1, 10**6)
worst10 = Fr(1); worstV = Fr(1)
for l, r, D6, per in cells:
    D = Fr(D6, 10**6)
    for K, t in product((K0, K1), (Fr(l, 1000), Fr(r, 1000))):
        lam = 1 - K/6 - t/2 + D
        sig = 1 - t - eta
        rho = lam - sig
        j0 = K + lam + rho - 1 - t + xi
        G = 6*D + 30*xi
        rr = len(per)
        c = {"s": sig, "m": 2*rho, "a": rho, "b": rho, "1": Fr(0)}
        m = [j0 - c[p] - 2**(i+1)*G for i, p in enumerate(per)]
        m.append((rr+1)*j0 - 1 + eta - (4*2**rr - 2)*G)
        m.append(1 - eta - G/4 - (rr-1)*j0 - 2*G)
        m.append(sig - G/4 - G)
        worst10 = min(worst10, min(m))
        ok(rho > 0 and lam < t, "rho>0, lam<t")
        V = K - 2*rho - sig - t
        worstV = min(worstV, V)
        # exponent bookkeeping (9): 4*(exponent-1) == 6D+eta+5xi-4b0-l0-e0
        for b0, l0, e0 in [(Fr(0), Fr(0), G), (G/8, G/2, G/2), (Fr(1, 100), Fr(0), Fr(0))]:
            lhs = 4*((lam - b0) + xi + 3*t/4 + (j0 - l0 - e0)/4 - 1)
            ok(lhs == 6*D + eta + 5*xi - 4*b0 - l0 - e0, "#80 (9) identity")
print("  (10) min slack over all 56 cell corners:", float(worst10))
ok(worst10 > Fr(18, 10000), "#80 slack > .0018")
print("  min K-2rho-sigma-t:", float(worstV)); ok(worstV > Fr(29, 100), ".29")
print("  off-diagonal saving with e0=G-l0, b0<G/4:", float((25*xi - eta) / 4), "(=15xi/4)")
# integrated saving over F on [theta,.922] at K=5/3 (lower bound per cell, z0 at left end)
theta = Fr(90704, 10**5)
sav = Fr(0)
for l, r, D6, _ in cells:
    lo, hi = max(Fr(l, 1000), theta), Fr(r, 1000)
    if hi <= lo: continue
    D = Fr(D6, 10**6); z0 = 1 - Fr(5, 18) - lo/2
    sav += 2*D*(hi - lo)/(z0*(z0 + D))
# exact integral of 2/z-2/(z+D) for comparison
exact = mp.mpf(0)
for l, r, D6, _ in cells:
    lo, hi = max(mp.mpf(l)/1000, mp.mpf(90704)/10**5), mp.mpf(r)/1000
    if hi <= lo: continue
    D = mp.mpf(D6)/10**6; z = lambda t: 1 - mp.mpf(5)/18 - t/2
    exact += 4*(mp.log(z(lo)/z(hi)) - mp.log((z(lo)+D)/(z(hi)+D)))
print("  saving over F on [.90704,.922]: lower sum", float(sav), " exact", float(exact))
ok(sav > Fr(83, 10**6), ".000083")
Fcost = lambda K, th: 4*mp.log(1 + 3*(1-th)/(3-K))
for K in (mp.mpf(5)/3, mp.mpf(168)/100):
    g = K - mp.mpf(90704)/10**5 - Fcost(K, mp.mpf(90704)/10**5)
    print("  F-only gap at K=%.4f: %.7f ; with saving: %.7f" % (K, g, g + float(sav)))
    ok(g > -mp.mpf(77)/10**6, "-.000077")
print("  2theta-1 =", float(2*theta - 1))
# full-profile saving claimed in 'Quantitative gain' (>.00622 on [.68,.922])
sav_all = sum(2*Fr(D6, 10**6)*Fr(r-l, 1000)/((1-Fr(5, 18)-Fr(l, 2000))*(1-Fr(5, 18)-Fr(l, 2000)+Fr(D6, 10**6)))
              for l, r, D6, _ in cells)
print("  saving over F on [.68,.922] (lower sum):", float(sav_all)); ok(sav_all > Fr(622, 10**5), ".00622")
# limiting obstruction t<25/27 from j0>rho at K=5/3, Delta,eta,xi->0
t = mp.mpf(25)/27; K = mp.mpf(5)/3
lam = 1-K/6-t/2; rho = lam-(1-t); j0 = K+lam+rho-1-t
print("  j0-rho at t=25/27 (Delta,eta,xi=0):", float(j0-rho))

# ---------------------------------------------------------------- #81
print("== PR #81: determinant shifts ==")
th81 = Fr(9045, 10**4)
def lam81(K, t): return 1 - K/6 - t/2 + Fr(34, 10**4) + (t - Fr(91, 100))/20
mins = [Fr(1)]*5; auxV = Fr(1)
for K, t, et in product((K0, K1), (th81, Fr(1)), (Fr(0), Fr(1, 10**5))):
    x = et/10; lam = lam81(K, t); D = lam - (1 - K/6 - t/2)
    sig = 1 - t - et; rho = lam - sig
    u0 = lam + rho + t - 1 + x; j0 = K + u0 - 2*t; G = 6*D + Fr(3, 10**5)
    ok(u0 == t - K/3 + 2*D + et + x and j0 == 2*K/3 - t + 2*D + et + x, "u0/j0 closed forms")
    c = [u0-lam-2*G, u0-rho-4*G, j0-G, 3*u0-(K-t)-14*G, K-t-u0-2*G]
    mins = [min(a, b) for a, b in zip(mins, c)]
    auxV = min(auxV, K - 2*rho - sig - t); ok(rho > 0 and lam < t, "aux")
    for a, b in product((Fr(0), G/3, G), (Fr(0), Fr(1, 20))):
        e0 = G - a
        lhs = 4*((lam - b) + x + 3*t/4 + (j0 - a + et + b - e0)/4 - 1)
        ok(lhs == 6*D + 2*et + 5*x - 3*b - a - e0, "#81 (7) identity")
        ok(2*et + 5*x - Fr(3, 10**5) - 3*b <= -Fr(5, 10**6), "saving 1.25e-6")
print("  (8) margins:", [round(float(v), 5) for v in mins], " min", float(min(mins)))
print("  K-2rho-sigma-t min:", float(auxV)); ok(auxV > Fr(1, 5), ".20")
for K in (mp.mpf(5)/3, mp.mpf(168)/100):
    l = lambda t: 1 - K/6 - t/2 + mp.mpf(34)/10**4 + (t - mp.mpf(91)/100)/20
    C = mp.quad(lambda t: 2/l(t), [mp.mpf(9045)/10**4, 1])
    Cc = mp.mpf(40)/9*mp.log(l(mp.mpf(9045)/10**4)/l(1))
    print("  K=%.4f: C=%.7f (closed %.7f) gap K-theta-C=%.7f, improvement over F %.6f"
          % (K, C, Cc, K - mp.mpf(9045)/10**4 - C, Fcost(K, mp.mpf(9045)/10**4) - C))
print("  limiting coefficient at K=5/3,t=1: 2/(2/9+.0079) =", float(2/(Fr(2, 9)+Fr(79, 10**4))))
# determinant multiplicity (3): brute force
for _ in range(300):
    Rr = RNG.randint(2, 60); a1 = RNG.randrange(Rr, 2*Rr); a2 = RNG.randrange(Rr, 2*Rr); H = RNG.randint(1, 15)
    g = gcd(a1, a2); u, v = a1//g, a2//g
    cnt = {}
    for h1, h2 in product(range(-H, H+1), repeat=2):
        if h1 and h2:
            k = h1*v - h2*u; cnt[k] = cnt.get(k, 0) + 1
    ok(max(cnt.values()) <= 1 + 2*H*g/Rr, "multiplicity")
    U = max(abs(k) for k in cnt)
    ok(U <= 4*H*Rr/g + 1e-9, "|k|<=4RH/g")
print("  (3) multiplicity and range checks: 300 random tuples ok")

# Kloosterman: normalized |Kl(A,B;p)|/sqrt p <= 2, or <= sqrt p when p|A and p|B,
# and twisted multiplicativity in the variable k (periodic factors).
def e(x, m): return exp(2j*pi*(x % m)/m)
def kl(A, B, M): return sum(e(A*pow(z, -1, M) + B*z, M) for z in range(M) if gcd(z, M) == 1)
for p in (3, 5, 7, 11, 13, 17, 19, 23):
    for A, B in product(range(p), repeat=2):
        val = abs(kl(A, B, p))/sqrt(p)
        bound = sqrt(p) if (A % p == 0 and B % p == 0) else 2
        ok(val <= bound + 1e-9, "Weil/Ramanujan")
for d1, d2 in ((15, 7), (21, 11), (35, 13)):
    M = d1*d2
    for _ in range(40):
        n, k, y = (RNG.randrange(1, 3*M) for _ in range(3))
        f1 = lambda kk: kl(-n*kk*pow(d2, -1, d1), -y*pow(d2, -1, d1), d1)
        f2 = lambda kk: kl(-n*kk*pow(d1, -1, d2), -y*pow(d1, -1, d2), d2)
        ok(abs(kl(-n*k, -y, M) - f1(k)*f2(k)) < 1e-7, "CRT")
        ok(abs(f1(k) - f1(k+d1)) < 1e-7 and abs(f2(k) - f2(k+d2)) < 1e-7, "periods")
print("  Weil/Ramanujan bound and CRT period split: ok")

# F_h scale in #81 §3: second derivative of double difference of
# f(x)=2 sqrt(n x)(sqrt y1-sqrt y2)/M with steps d1 h1, d2 h2, d1 d2 = M, J=nU/Q^2.
for _ in range(20):
    n = mp.mpf(10)**RNG.uniform(20, 30); Q = mp.mpf(10)**RNG.uniform(6, 9)
    U = mp.mpf(10)**RNG.uniform(10, 14); J = n*U/Q**2
    y1, y2 = J*mp.mpf(RNG.uniform(1, 2)), J*mp.mpf(RNG.uniform(1, 2))
    d1, d2 = mp.mpf(10)**RNG.uniform(2, 4), mp.mpf(10)**RNG.uniform(1, 3); M = d1*d2
    h1, h2 = RNG.randint(1, 50), RNG.randint(1, 50)
    f4 = lambda x: 2*mp.sqrt(n)*(mp.sqrt(y1)-mp.sqrt(y2))/M*(-mp.mpf(15)/16)*x**(-mp.mpf(7)/2)
    approx = d1*h1*d2*h2*abs(f4(U))*U**2
    Fh = n/(Q*U)*abs(y1-y2)/J*h1*h2
    r = approx/Fh
    ok(0.1 < r < 2, "F_h scale")
print("  F_h = (n/QU)(|y1-y2|/J)h1h2 matches d1h1d2h2|f''''|U^2 up to the constant 15/32: ok")

# ---------------------------------------------------------------- 05:50 follow-up
print("== issue #1 05:50 follow-up ==")
def Aof(K, t): return (Fr(3, 2)*t - 1 - K/6 - Fr(1, 10**4))/11
def Bof(K, t): return (4*t - 2*K - Fr(5, 10**4))/78
def conds(K, t, et):
    x = et/10; D = min(Aof(K, t), Bof(K, t)); lam = 1 - K/6 - t/2 + D
    sig = 1 - t - et; rho = lam - sig; u0 = lam + rho + t - 1 + x; j0 = K + u0 - 2*t
    G = 6*D + Fr(3, 10**5)
    return D, G, [u0-lam-2*G, u0-rho-4*G, j0-G, 3*u0-(K-t)-14*G, K-t-u0-2*G], \
        [rho, t - lam, K - 2*rho - sig - t - Fr(1, 5)], lam
mins = [Fr(1)]*5; auxm = [Fr(1)]*3; Dmin = Fr(1); Gmax = Fr(0)
pts = []
for K in (K0, K1):
    tstar = (78*(1 + K/6 + Fr(1, 10**4)) - 11*(2*K + Fr(5, 10**4)))/73
    ok(Aof(K, tstar) == Bof(K, tstar), "intersection")
    print("  intersection t* at K=%.4f: %.5f" % (K, tstar))
    pts += [(K, t) for t in (Fr(86, 100), tstar, Fr(1))]
# also a fine rational grid (min of affine pieces => vertices suffice, grid is a cross-check)
pts += [(K0 + (K1-K0)*i/10, Fr(86, 100) + Fr(14, 100)*j/200) for i in range(11) for j in range(201)]
for (K, t), et in product(pts, (Fr(0), Fr(1, 10**5))):
    D, G, c, aux, lam = conds(K, t, et)
    mins = [min(a, b) for a, b in zip(mins, c)]; auxm = [min(a, b) for a, b in zip(auxm, aux)]
    Dmin = min(Dmin, D); Gmax = max(Gmax, G)
print("  five margins:", [round(float(v), 5) for v in mins])
print("  aux (rho, t-lam, K-2rho-sig-t-.20):", [round(float(v), 5) for v in auxm])
print("  Delta min %.6f, G max %.6f" % (Dmin, Gmax))
ok(min(mins) > 0 and min(auxm) > 0, "follow-up margins")
D1 = Bof(K0, Fr(1)); print("  Delta(5/3,1) =", float(D1), " coefficient 2/(2/9+D):", float(2/(Fr(2, 9)+D1)))
# B active on [.9041,1]
for K in (K0, K1):
    ok(Bof(K, Fr(9041, 10**4)) <= Aof(K, Fr(9041, 10**4)), "B active")
th = mp.mpf(9041)/10**4
def lamB(K, t): return 1 - 5*K/26 - mp.mpf(35)/78*t - mp.mpf(1)/156000
gaps = []
for K in [mp.mpf(5)/3 + (mp.mpf(168)/100 - mp.mpf(5)/3)*i/20 for i in range(21)]:
    C = mp.mpf(156)/35*mp.log(lamB(K, th)/lamB(K, 1))
    Cq = mp.quad(lambda t: 2/lamB(K, t), [th, 1])
    ok(abs(C - Cq) < mp.mpf(10)**-25, "closed form")
    gaps.append(K - th - C)
print("  gap K-theta-C at K=5/3: %.8f, at 1.68: %.8f, min on grid %.8f" % (gaps[0], gaps[-1], min(gaps)))
ok(all(gaps[i+1]-gaps[i] <= gaps[i]-gaps[i-1] + mp.mpf(10)**-20 for i in range(1, 20)), "concave")
print("  2theta-1 =", float(2*th - 1), "; rows: (gap-.0001)/1.68 =", float((gaps[0]-mp.mpf(1)/10**4)/mp.mpf(1.68)))
K = mp.mpf(5)/3; ls = lambda t: 1 - 5*K/26 - mp.mpf(35)/78*t
ceil = mp.mpf(156)/35*mp.log(ls(mp.mpf(5)/6)/ls(1))
print("  ceiling cost on [5/6,1]: %.6f ; minus budget 5/6: %.6f" % (ceil, ceil - mp.mpf(5)/6))
# which inequality yields Delta < (4t-2K)/78 in the limit?  It is 3u0 > K-t+14G (4th in display order)
t, K, D = mp.mpf(1), mp.mpf(5)/3, mp.mpf("0.0085")
print("  limit of 3u0-(K-t)-14G with eta=xi=0:", float(3*(t-K/3+2*D)-(K-t)-84*D), "= 4t-2K-78Delta =", float(4*t-2*K-78*D))
# compare top profiles of #80 and #81-followup on [.86,.922] at K=5/3
print("  Delta on overlap at K=5/3 (#80 table vs follow-up):")
for l, r, D6, _ in cells:
    if l >= 860:
        print("    t=%.3f: #80 %.6f  follow-up %.6f" % (l/1000, D6/1e6, float(min(Aof(K0, Fr(l, 1000)), Bof(K0, Fr(l, 1000))))))
print("ALL CHECKS PASSED")

# ---------------------------------------------------------------- combined effect
print("== combined top-profile saving at K=5/3 (limits, conditional on #80 and #81) ==")
K = mp.mpf(5)/3
zF = lambda t: 1 - K/6 - t/2
s80 = mp.mpf(0)
for l, r, D6, _ in cells:
    if r <= 860:
        D = mp.mpf(D6)/10**6; lo, hi = mp.mpf(l)/1000, mp.mpf(r)/1000
        s80 += mp.quad(lambda t: 2/zF(t) - 2/(zF(t)+D), [lo, hi])
Dfu = lambda t: min((mp.mpf(3)/2*t-1-K/6-mp.mpf(1)/10**4)/11, (4*t-2*K-mp.mpf(5)/10**4)/78)
sfu = mp.quad(lambda t: 2/zF(t) - 2/(zF(t)+Dfu(t)), [mp.mpf(86)/100, mp.mpf(8630)/10**4, 1])
print("  #80 on [.68,.86]: %.6f ; follow-up on [.86,1]: %.6f ; total %.6f" % (s80, sfu, s80+sfu))
print("  F proposed 3.008 -> about %.4f (budget 7/6 = %.4f)" % (3.008 - (s80+sfu), 7/6.))
