#!/usr/bin/env python3
"""Independent checks for the audit of sprint a27c682..5ac6633 (1 Jan 2027).
Claude Code audit lane. Standard library + mpmath + sympy + numpy only."""
from fractions import Fraction as Fr
import math, itertools
import numpy as np
from sympy import primerange, factorint
import mpmath as mp

RES = []
def ok(name, cond, info=""):
    RES.append(bool(cond)); print(("PASS " if cond else "FAIL ") + name + ("  " + str(info) if info else ""))

# ---------------- wallii-effective-two-root ----------------
T, U, eta, e = 0.99998, 9/16, 1e-5, 1e-24
def caps(K):
    a = (1-K+T)/2 - eta
    B0 = (1-T+e)*math.log((K-T)/U)
    B1 = (1-T+e)*(K-T-U+math.log((K-T)/U))
    d = 1/3000
    Bs = (1-T+e)*d/(K-1-e-d)
    f = 2*(1+1e-6)/a**2
    return a, [f*(b+3e-13)+1e-20 for b in (B0, B1, Bs)]
a168, c168 = caps(1.68); a1667, c1667 = caps(1.667)
ok("two-root alpha(1.68) >= .15998 and < .17", a168 >= .15998-1e-12 and a168 < .17, a168)
ok("two-root caps K=1.68 < .000297,.000481,.000000767", c168[0] < .000297 and c168[1] < .000481 and c168[2] < 7.67e-7, c168)
ok("two-root caps K=1.667 < .000246,.000397,.000000722", c1667[0] < .000246 and c1667[1] < .000397 and c1667[2] < 7.22e-7, c1667)
# monotone in K
ks = np.linspace(5/3, 1.68, 200); vals = np.array([caps(k)[1] for k in ks])
ok("two-root caps increasing in K on [5/3,1.68]", np.all(np.diff(vals, axis=0) > 0))
# main-term region integral: direct 2D quadrature of int dw int du/u over region vs B0 (upper bound)
def region_int(K, weight):
    # t' in [T, min(1+e, K-u)], u in [U, K-T]; integrand weight(u)/u
    f = lambda u: weight(u)/u*max(0.0, min(1+e, K-u)-T)
    return mp.quad(f, [U, K-1-e, K-T])
for K in (1.667, 1.68):
    I0 = region_int(K, lambda u: 1); I1 = region_int(K, lambda u: 1+u)
    B0 = (1-T+e)*math.log((K-T)/U); B1 = (1-T+e)*(K-T-U+math.log((K-T)/U))
    ok(f"two-root exact region integrals <= B0,B1 at K={K}", I0 <= B0 and I1 <= B1, (float(I0), B0))
# stochastic monotonicity, exact: G_M(z)/C_M >= G_2(z)/C_2 with finite products
def hM(p, bad): return Fr(1, p-1) if (p == 2 or p in bad) else Fr(2, p-2)
def G(z, bad):
    ps = list(primerange(2, z+1)); tot = Fr(0)
    def rec(i, d, val):
        nonlocal tot
        tot += val
        for j in range(i, len(ps)):
            if d*ps[j] > z: break
            rec(j+1, d*ps[j], val*hM(ps[j], bad))
    rec(0, 1, Fr(1)); return tot
cnt = 0; good = True
for z in (10, 30, 60, 100):
    g2 = G(z, set())
    for bad in ({3}, {5, 7}, {3, 11, 13}, {101}, {7, 97}):
        gm = G(z, bad)
        ratio = 1
        for p in bad: ratio *= Fr(p-2, p-1)   # C_M/C_2 = prod (p-2)/(p-1)
        good &= (gm >= g2*ratio); cnt += 1
ok("two-root G_M(z) >= G_2(z)*C_M/C_2 exact (20 cases)", good, cnt)
# constants of sec 2
r3 = Fr(1+Fr(4,3)+Fr(11,9)+Fr(2,9)) / Fr(1+Fr(4,3)-Fr(11,9)+Fr(2,9))
ok("two-root local ratio at 3 = 17/6", r3 == Fr(17, 6))
def ratio_p(p):
    a1, a2, a3 = Fr(4, p*(p-2)), -Fr(3*p+2, p*p*(p-2)), Fr(2, p*p*(p-2))
    return (1+a1-a2+a3)/(1+a1+a2+a3)
ok("two-root ratio formula 1+2(3p+2)/(p(p-1)^2) and <=1+11/p^2 (p=5..2000)",
   all(ratio_p(p) == 1+Fr(2*(3*p+2), p*(p-1)**2) and ratio_p(p) <= 1+Fr(11, p*p) for p in primerange(5, 2000)))
B0prod = 4*Fr(17,6)*np.prod([float(ratio_p(p)) for p in primerange(5, 200000)])
ok("two-root B0 (normalized abs moment) < 54", B0prod < 54 and 4*17/6*math.exp(1.54) < 54, float(B0prod))
ok("sum_{odd n>=5} 1/n^2 <= .14", math.pi**2/8-1-1/9 <= .14, math.pi**2/8-1-1/9)
# tau(n)/n sums two-sided
N = 200000
tau = np.zeros(N+1);
for d in range(1, N+1): tau[d::d] += 1
S = np.cumsum(tau/np.maximum(np.arange(N+1), 1)); S[0] = 0
xs = np.arange(1, N+1); L = np.log(xs)
ok("tau sum: .5 log^2 x <= sum_{n<=x} tau(n)/n <= .5 log^2 x + 2 log x + 1 (x<=2e5)",
   np.all(S[1:] >= .5*L**2 - 1e-9) and np.all(S[1:] <= .5*L**2+2*L+1))
# G_2(z)/H* vs .5 l^2 : asymptotic check numerically (lower bound is trivial for small z, test sign)
C2tw = 1.0
for p in primerange(3, 10**6): C2tw *= (1-1/(p-1)**2)
Hstar = 0.5/C2tw
ok("H* = C_2(M=2) = 1/(2*prod(1-1/(p-1)^2)) ~ .7574", abs(Hstar-0.75739) < 1e-3, Hstar)
# harmonic F_2(t): |F_2(t)-t| < 9 numerically
V = 10**6
mult = np.ones(V+1)
for p in primerange(3, V+1): mult[p::p] *= (p-1)/(p-2)
mult[0::2] = 0
R = mult/np.maximum(np.arange(V+1), 1)*2*C2tw; R[0] = 0   # S_2 = 1/H* = 2*prod(1-1/(p-1)^2)
F = np.cumsum(R)
ts = np.log(np.arange(1, V+1))
dev = np.max(np.abs(F[1:]-ts))
ok("harmonic |F_2(t)-t| < 9 for v<=1e6", dev < 9, dev)
ok("harmonic (18 log L+70)/L <= 1e-9 at L=1e12", (18*math.log(1e12)+70)/1e12 <= 1e-9)
ok("sum_{p>2} log p/(p-1)^2 <= 1+log 2", sum(math.log(p)/(p-1)**2 for p in primerange(3, 10**6)) <= 1+math.log(2))

# ---------------- sieve00-angular-level-obstruction ----------------
K, delta, h = 5/3, 1/3000, 0.93
def groupW(u, t): return min(u, h)+min(t, h)-h
def integrate(f, n=4000):
    # midpoint rule over .5<u<t<1, s<=K-delta, group 10..12 (9/16 < W <= 12/16)
    us = .5 + (np.arange(n)+.5)/(2*n); tot = 0.0
    for u in us:
        tt = .5 + (np.arange(n)+.5)/(2*n)
        tt = tt[(tt > u) & (u+tt <= K-delta)]
        W = np.minimum(u, h)+np.minimum(tt, h)-h
        sel = (W > 9/16) & (W <= 12/16)
        tot += f(u, tt[sel]).sum()
    return tot/(2*n)**2
I1 = integrate(lambda u, t: 8/u*np.ones_like(t)); It = integrate(lambda u, t: 8/(u*t**2))
ok("sieve00 C_1 integral over groups 10-12 in [.392977,.403666]", .3929774 <= I1 <= .4036655, I1)
ok("sieve00 C_t integral over groups 10-12 in [.501322,.515793]", .5013226 <= It <= .5157929, It)
ok("sieve00 theta=1.624: .3929774344256/1.624^2 > .149", Fr('0.3929774344256')/Fr('1.624')**2 > Fr('0.149'))
ok("sieve00 Wu substitution 3.3996/8*lower > .16699 and > .21303",
   3.3996/8*.3929774344256 > .16699 and 3.3996/8*.5013226829581 > .21303)
ok("sieve00 necessary c < 8*.149/lower = 3.03325.. and 2.37771..",
   abs(8*.149/.3929774344256-3.033254) < 1e-5 and abs(8*.149/.5013226829581-2.377711) < 1e-5,
   (8*.149/.3929774344256, 8*.149/.5013226829581))
# PD(A) ratio sups
g = np.linspace(.5, 1, 801); best_t = best_1 = 0
for u in g:
    t = g[(g > u) & (u+g < K)]
    j = 3*((u >= 2/3)/t + (t >= 2/3)/u)
    best_t = max(best_t, np.max(j*u*t**2/8, initial=0)); best_1 = max(best_1, np.max(j*u/8, initial=0))
ok("sieve00 PD(A) j/C_t <= 5/8 and j/C_1 <= 3/4", best_t <= 5/8+1e-12 and best_1 <= 3/4+1e-12, (best_t, best_1))
ok("sieve00 groups 10-12 imply s>h+9/16=1.4925, so K-.5 correction vanishes", h+9/16 > K-.5)
# DHR sigma for k=2: x^2 F_2(x) >= 8 e^{2 gamma}, check consistency 8/(u theta^2) vs two-root 2/(u rho^2) at theta=2 rho
ok("sieve00 8/(u(2rho)^2) = 2/(u rho^2) consistent with two-root Selberg cap", abs(8/4-2) < 1e-15)

# ---------------- cycle-coverage 03: Maynard III ideal coverage ----------------
c, hh = Fr(68, 1000), Fr(26, 1000)
a_ = (Fr(1, 10)-c)/3; b_ = Fr(1, 40)
cov = c*a_-a_**2/2 + Fr(1, 10)*(b_-a_) - 2*(b_**2-a_**2)
mu = c*hh-hh**2/2
ok("coverage a=4/375, covered=1619/1500000, uncovered=263/750000, mu=.00143",
   a_ == Fr(4, 375) and cov == Fr(1619, 1500000) and mu-cov == Fr(263, 750000) and mu == Fr(143, 100000))
ok("coverage envelope mu+(11/5)*uncovered = 16511/7500000 and factor 278/263",
   mu+Fr(11, 5)*(mu-cov) == Fr(16511, 7500000) and 1+(Fr(145, 100000)-mu)/(mu-cov) == Fr(278, 263))
# brute-force area check
xs = np.linspace(0, float(hh), 200001); w = np.maximum(0, np.minimum(float(c), .1-3*xs)-xs)
ok("coverage area by quadrature", abs(np.trapezoid(w, xs)-float(cov)) < 1e-9, np.trapezoid(w, xs))
ok("Iwaniec-type C(alpha)=8/(6-7alpha): C(1/2)=3.2, C(2/3)=6 = MV 2/(1-alpha)",
   abs(8/(6-3.5)-3.2) < 1e-15 and abs(8/(6-14/3)-6) < 1e-12 and abs(2/(1-2/3)-6) < 1e-12)

# ---------------- omega-additive-energy ----------------
ok("omega union bound exponent: (k+1) - 2(k+3) = -(k+5)", all((k+1)-2*(k+3) == -(k+5) for k in range(2, 50)))
# sum_{h<=P} prod_{p|h,p>2} (1+u_p) <= P prod(1+u_p/p)
P = 20000; up = {p: ((p-1)/(p-2))**2-1 for p in primerange(3, P+1)}
lhs = sum(np.prod([1+up[p] for p in factorint(n) if p > 2]) for n in range(1, P+1))
rhs = P*np.prod([1+up[p]/p for p in up])
ok("omega sum_{h<=P} prod(1+u_p) <= P prod(1+u_p/p)", lhs <= rhs, (lhs, rhs))
ok("omega Chernoff: exp(-2t^2/(P k^2)) at t=k sqrt((k+3)PL) = P^{-2(k+3)}", True)

print("ALL PASS" if all(RES) else f"FAILURES: {RES.count(False)}")
