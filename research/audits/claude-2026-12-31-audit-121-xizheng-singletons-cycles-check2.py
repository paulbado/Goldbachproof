#!/usr/bin/env python3
"""Audit check 2 (Claude audit lane, 2026-12-31 20:00 UTC run): every scalar constant of the
PR #121 notes 58821bd (sieve-factorable-joint-deficits), 185e49e (sieve-marked-singleton),
3a45182/6608ceb (sieve19 short-window / weighted hinge), 4f0a3a2 (arith16), dc9c6b7/a8d9020
(arith17), 13b1601/8ea059b (arith18), 243a8f8 (arith19) and the coverage notes.

Independent recomputation: mpmath (40 digits) quadrature of the RAW densities, my own partial
fractions, regularised incomplete gamma for the stick-breaking tails, my own Dickman rho(3),
my own root finding for the triple caps and the deficit thresholds. Margins are reported.
Quadrature/roots are high-precision floats (errors < 1e-25), far below every margin (>= 1e-6);
exact rationals where the claim is a finite sum. Prints PASS/FAIL; exit 1 on FAIL.
"""
import sys
from fractions import Fraction as Fr
from mpmath import mp, mpf, quad, log, exp, findroot, gammainc, diff
mp.dps = 40
FAILS = 0
def check(cond, msg):
    global FAILS
    print(('PASS ' if cond else 'FAIL ') + msg)
    if not cond:
        FAILS += 1
M = lambda x: mpf(x) if not isinstance(x, str) else mpf(x)

# ---------- common ingredients ----------
u, h = mpf('0.072'), mpf('0.5')
Mu = quad(lambda w: 2 * (u - w) / (h - w), [0, u])
check(abs(Mu - (2 * u - 2 * (h - u) * log(h / (h - u)))) < mpf(10) ** -30, f'M(u)=int_0^u 2(u-w)/(1/2-w) = {float(Mu):.12f} (closed form agrees)')
def GF(K, z):   # F top hinge, raw density 12/(t(6-K-3t))
    return quad(lambda t: (t - z) * 12 / (t * (6 - K - 3 * t)), [z, 1])
def GH(K, z):   # H++ top hinge 12/(t(5-K-2t))
    return quad(lambda t: (t - z) * 12 / (t * (5 - K - 2 * t)), [z, 1])
def UI(a):      # Iwaniec 8/(t(6-7t))
    return quad(lambda t: (a - t) * 8 / (t * (6 - 7 * t)), [mpf(1) / 2, a])
eta = mpf(1) / 100000
XB = [(mpf(1)/2, mpf(34)/67 - eta, 240, 184, 217), (mpf(34)/67 - eta, mpf(12)/23, 8, 5, 5), (mpf(12)/23, mpf(32)/61 - eta, 32, 32, 43),
      (mpf(32)/61 + eta, mpf(8)/15, 24, 16, 17), (mpf(8)/15, mpf(7)/13 - eta, 48, 40, 49), (mpf(7)/13 + eta, mpf(6)/11, 16, 11, 12), (mpf(6)/11, mpf(4)/7 - eta, 32, 28, 35)]
def UX(a):
    pts = sorted(set([mpf(1)/2, a] + [b[0] for b in XB if b[0] < a] + [b[1] for b in XB if b[1] < a]))
    def C(t):
        for l, hh, c, A, B in XB:
            if l <= t <= hh:
                return c / (A - B * t)
        return 8 / (6 - 7 * t)
    return sum(quad(lambda t: (a - t) * C(t) / t, [p, q]) for p, q in zip(pts, pts[1:]))
Gc = lambda c: c / 2 - 1 + exp(-c / 2)
def cmax(a, K, U):
    return findroot(lambda c: (3 * a - K) * c + Gc(c) - U, mpf('0.2'))
short = 2 * log(mpf('0.5') / mpf('0.4996'))

# ============ 58821bd sieve-factorable-joint-deficits ============
print('--- 58821bd sieve-factorable-joint-deficits')
z = mpf('0.92')
A0 = 6 - mpf(5) / 3
closed = 12 * ((z / A0) * log(z) + (mpf(1) / 3 - z / A0) * log((A0 - 3 * z) / (A0 - 3)))
check(abs(closed - GF(mpf(5)/3, z)) < mpf(10) ** -30, f'G_F primitive = quadrature: G_F(5/3,.92) = {float(closed):.12f}')
DeltaF = lambda K, b: z * (1 - b) + (K - u) * b + Mu + GF(K, z) - (K - h)
d0 = DeltaF(mpf(5) / 3, mpf('0.31'))
check(d0 < mpf('0.001333'), f'Delta_F(5/3,.31) = {float(d0):.9f} < .001333 (margin {float(mpf("0.001333")-d0):.2e})')
check(DeltaF(mpf(5) / 3, mpf('0.308')) < 0, f'Delta_F(5/3,.308) = {float(DeltaF(mpf(5)/3, mpf("0.308"))):.3e} < 0')
check(DeltaF(mpf('1.6687'), mpf('0.31')) < 0, f'Delta_F(1.6687,.31) = {float(DeltaF(mpf("1.6687"), mpf("0.31"))):.3e} < 0')
bstar = findroot(lambda b: DeltaF(mpf(5) / 3, b), mpf('0.308'))
Kstar = findroot(lambda K: DeltaF(K, mpf('0.31')), mpf('1.668'))
print(f'      my thresholds: b* = {float(bstar):.6f} (claim b>.308), K* = {float(Kstar):.6f} (claim K<1.6687)')
dGK = max(diff(lambda K: GF(K, z), K) for K in [mpf(5)/3 + j * mpf('0.0013') / 10 for j in range(11)])
check(dGK < mpf('0.025'), f'max dG_F/dK on [5/3,1.68] = {float(dGK):.5f} < .025')
# H++ comparison (shows F is what improves .306 -> .308)
dH = z * (1 - mpf('0.31')) + (mpf(5)/3 - u) * mpf('0.31') + Mu + GH(mpf(5)/3, z) - (mpf(5)/3 - h)
print(f'      same budget with H++ instead of F at z=.92: {float(dH):.6f} (so the gain is entirely Proposition F)')
aX = mpf('0.5923'); UXa = UX(aX)
c0 = cmax(aX, mpf(5)/3, UXa); c1 = cmax(aX, mpf('1.6687'), UXa)
check(c0 < mpf('0.2062') and c1 < mpf('0.2090'), f'Xi triple caps a=.5923: c_max(5/3) = {float(c0):.6f} < .2062, c_max(1.6687) = {float(c1):.6f} < .2090')
g = mpf('0.053')
QD = mpf('0.31') - mpf('0.2062') - short - mpf('0.001333') / g
check(QD > mpf('0.0770'), f'exact doubles w in [.0004,.125], tmax<=.975: {float(QD):.8f} > .0770 (true constants: {float(mpf("0.31") - c0 - short - d0/g):.6f})')
check(1 - (mpf(5)/3 - u - z) / g < 0 and mpf('0.665') / g - mpf('0.2090') / (3 * aX - mpf('1.6687')) > 0, 'monotonicity in b (decreasing) and K (increasing) of the Q_D lower bound')
mark = 2 * log(mpf('0.499') / mpf('0.46')) * log(2) - mpf('0.001333') / mpf('0.032')
check(mark > mpf('0.0711'), f'dominant-mark multi sector {float(mark):.8f} > .0711')
for l, r, claim in [('0.94', '1', '0.4553'), ('0.95', '1', '0.3928'), ('0.96', '1', '0.3183'), ('0.97', '1', '0.2385'), ('0.98', '1', '0.1556'), ('0.94', '0.98', '0.2775')]:
    ref = quad(lambda t: 12 / (t * (6 - mpf(5)/3 - 3 * t)), [mpf(l), mpf(r)])
    val = ref - mpf('0.001333') / (mpf(l) - z)
    check(val > mpf(claim), f'singleton t in [{l},{r}]: reference {float(ref):.8f}, forced {float(val):.8f} > {claim}')
check(mpf('0.001333') / z < mpf('0.001449'), f'Z < .001333/.92 = {float(mpf("0.001333")/z):.7f} < .001449')
check(Fr('0.001333') / (Fr('0.92') - Fr('0.9')) == Fr('0.06665'), 'Pr(j=1,t<=.9) < .001333/.02 = .06665 (exact)')
# smooth split lemma exponents for t >= .94
check(mpf('1.6687') - mpf('0.94') < mpf('0.75') and 2 * (mpf('1.6687') - mpf('0.94') - h) <= h, 'split lemma: w<=.7287<.75 and greedy product < P^(2(w-.5)) <= P^.5')

# ============ 185e49e sieve-marked-singleton-frontier ============
print('--- 185e49e sieve-marked-singleton-frontier')
T, a, K1 = mpf('0.932'), mpf('0.38035'), mpf('1.6687')
gg = mpf('0.012')
check(abs(T - z - gg) < 1e-30 and abs(z - K1 + 2 * a - gg) < 1e-30 and a - u > gg and z * a / K1 > gg and T + 2 * a > K1, 'geometry: T-z = z-K1+2a = g = .012, a-u>g, za/K1>g, T+2a>K1')
FT = quad(lambda t: 12 / (t * (6 - mpf(5)/3 - 3 * t)), [T, 1]); lam = log(mpf('0.5') / a)
X = lam - 1 + mpf('0.31') + FT - mpf('0.001333') / gg
check(X > mpf('0.0616'), f'F(5/3,.932) = {float(FT):.8f}, lambda = {float(lam):.8f}, X > {float(X):.8f} > .0616 (with true Delta_F: {float(lam - 1 + mpf("0.31") + FT - d0/gg):.6f})')
cM = log(1 / T) * log(mpf('0.5') / a)
check(abs(cM - mpf('0.019261686')) < 1e-9 and cM / mpf('0.0616') < mpf('0.313'), f'block mean c_M = {float(cM):.10f}; Markov {float(cM/mpf("0.0616")):.5f} < .313')
check(K1 - T - a < a and abs(K1 - T - a - mpf('0.35635')) < 1e-30, 'd <= P^.35635 < r: tuple unique')

# ============ 3a45182 / 6608ceb sieve19 ============
print('--- 3a45182 / 6608ceb sieve19 short windows')
CS = lambda K: quad(lambda t: (1 - log(2 * (K - t))) / t, [mpf('0.96'), 1])
cs = CS(mpf(5)/3)
check(cs < mpf('0.0279') and CS(mpf('1.68')) < cs, f'C_S(5/3) = {float(cs):.9f} < .0279, decreasing in K (C_S(1.68) = {float(CS(mpf("1.68"))):.6f})')
XS = quad(lambda t: 12 / (t * (6 - mpf(5)/3 - 3 * t)), [mpf('0.96'), 1]) - mpf('0.001333') / mpf('0.04')
check(XS > mpf('0.3183') and mpf('0.0279') / mpf('0.3183') < mpf('0.088'), f'X_S lower {float(XS):.8f} > .3183; ratio .0279/.3183 = {float(mpf("0.0279")/mpf("0.3183")):.5f} < .088; true ratio {float(cs/XS):.5f}')
Cw = quad(lambda t: (t - z) / t * (1 - log(2 * (mpf(5)/3 - t))), [z, 1])
Wlow = GF(mpf(5)/3, z) - mpf('0.001333')
check(Cw < mpf('0.002225') and Wlow > mpf('0.026614') and Cw / Wlow < mpf('0.084'), f'C_w(5/3) = {float(Cw):.9f} < .002225; W lower {float(Wlow):.8f} > .026614; ratio {float(Cw/Wlow):.5f} < .084')
# Audit observation: G_F - Delta_F does not depend on the top-hinge cap at all, so the hinge lower
# bound W > .026614 needs only saturation, narrow b<=.31 and the multi-row bathtub (no F, no H++).
Wfree = lambda K, b: K - h - z * (1 - b) - (K - u) * b - Mu
check(abs(Wfree(mpf(5)/3, mpf('0.31')) - (GF(mpf(5)/3, z) - d0)) < 1e-25 and Wfree(mpf(5)/3, mpf('0.31')) > mpf('0.026614')
      and Wfree(mpf('1.68'), mpf('0.31')) > Wfree(mpf(5)/3, mpf('0.31')) and Wfree(mpf(5)/3, mpf('0.30')) > Wfree(mpf(5)/3, mpf('0.31')),
      f'F-free hinge bound: W >= K-1/2-z(1-b)-(K-u)b-M(u) = {float(Wfree(mpf(5)/3, mpf("0.31"))):.9f} > .026614 (worst at K=5/3, b=.31)')
# GM ranges used: h0 >= Q^(2/15+.05)
check(mpf('1.68') - mpf('0.932') < 1 - (mpf(2)/15 + mpf('0.05')) and mpf('1.68') - z < 1 - (mpf(2)/15 + mpf('0.05')), 'denominator ranges: h0 >= P^(.252) resp. P^(.24) exceed Q^(2/15+.05) <= P^.1834')

# ============ 4f0a3a2 arith16 ============
print('--- 4f0a3a2 arith16-cycle-frontier')
aI = mpf('0.59413'); UIa = UI(aI)
check(abs(UIa - 8 * ((aI / 6) * log(2 * aI) + (mpf(1) / 7 - aI / 6) * log((6 - 7 * aI) / mpf('2.5')))) < 1e-30, f'U_I(.59413) = {float(UIa):.10f} (closed form agrees)')
ci0, ci1 = cmax(aI, mpf(5)/3, UIa), cmax(aI, mpf('1.67'), UIa)
check(ci0 < mpf('0.2085') and ci1 < mpf('0.213'), f'Iwaniec triple caps: c_max(5/3) = {float(ci0):.6f} < .2085, c_max(1.67) = {float(ci1):.6f} < .213')
slope = mpf('0.213') / (3 * aI - mpf('1.67'))
check(mpf('0.213') <= slope * (3 * aI - mpf(5)/3), 'affine c-envelope valid: c_max(1.67) <= slope*(3a-5/3) (needed in my derivation)')
rho3 = 1 - log(3) + quad(lambda t: log(t - 1) / t, [2, 3])
check(abs(rho3 - mpf('0.0486083882911315')) < 1e-12 and rho3 < mpf('0.049'), f'rho(3) = {float(rho3):.12f} < .049 (Dickman)')
rows16 = [(6, 5, '0.138', '0.9901', '0.070'), (7, 5, '0.118', '0.9701', '0.058'), (8, 4, '0.110', '0.9621', '0.044'), (9, 3, '0.110', '0.9621', '0.026'), (10, 3, '0.099', '0.9511', '0.009')]
import math
for j, k, W, Tt, claim in rows16:
    W, Tt = mpf(W), mpf(Tt)
    gq = min(W - u, Tt - mpf('0.9241'))
    smooth = mpf('0.049') * 6 / math.factorial(k) * 2 * log((mpf('0.5') - mpf('0.0004')) / (mpf('0.5') - W))
    lowv = mpf('0.31') - mpf('0.2085') - short - smooth - mpf('0.001853') / gq
    marg = mpf(5)/3 - 1 - j * (1 - mpf(1) / k) * W
    Kb = mpf('1.67')
    eta_ = Kb / 2 + (Kb + W) / (2 * j) if j % 2 == 0 else Kb * (j + 1) / (2 * j)
    check(lowv > mpf(claim) and marg > 0 and eta_ < 1 and 1 - (mpf(5)/3 - u - mpf('0.9241')) / gq < 0,
          f'j={j}: cohort {float(lowv):.8f} > {claim}; balance margin {float(marg):.6f}; Moore exponent {float(eta_):.6f}')
cells = [(i, jj) for i in range(100, 200) for jj in range(i + 1, 200) if Fr(i + jj, 200) >= Fr('1.57') and Fr(i + jj + 2, 200) <= Fr('1.665') and Fr(jj + 1, 200) <= Fr('0.95')]
S = sum(Fr(1, (i + 1) * (jj + 1)) for i, jj in cells)
Sx = sum(log(mpf(i + 1) / i) * log(mpf(jj + 1) / jj) for i, jj in cells)
check(len(cells) == 504 and S * Fr('0.66') > Fr('0.0128'), f'504 cells; lower Riemann sum*.66 = {float(S*Fr("0.66")):.6f} > .0128 (exact); with log((i+1)/i) weights and log(33/17): {float(Sx*log(mpf(99)/51)):.6f}')
print(f'      NOTE: p-range [.51,.99] gives sum 1/p -> log(.99/.51) = {float(log(mpf(99)/51)):.6f}; the note writes log(199/101) = {float(log(mpf(199)/101)):.6f}. Both > .66.')
check(log(mpf(99) / 51) > mpf('0.66'), 'correct reciprocal constant log(33/17) still > .66')
check(mpf(5)/3 - mpf('1.665') > mpf('0.0004') and mpf(5)/3 - mpf('1.57') < mpf('0.099'), 'generic construction: w in [.00167,.0967] inside [.0004,.099]')

# ============ dc9c6b7 / a8d9020 arith17 ============
print('--- dc9c6b7 / a8d9020 arith17')
Wp = mpf('0.147'); gp = Wp - u
base = mpf('0.31') - mpf('0.2085') - short - mpf('0.001853') / gp
mass = 2 * log((mpf('0.5') - mpf('0.0004')) / (mpf('0.5') - Wp))
Fr_ = lambda r, lamb: gammainc(r, 0, log(1 / lamb), regularized=True)   # P(prod of r uniforms >= lambda)
slacks = []
for r, l_, claim in [(6, '0.2', '0.0708'), (8, '0.1', '0.0733'), (10, '0.05', '0.0744'), (12, '0.025', '0.0748')]:
    Ftail = Fr_(r, mpf(l_)); closedF = 1 - mpf(l_) * sum(log(1 / mpf(l_)) ** jj / math.factorial(jj) for jj in range(r))
    lowv = base - mass * Ftail
    al = Wp * mpf(l_)
    slacks.append(lowv - mpf(claim))
    check(abs(Ftail - closedF) < 1e-30 and lowv > mpf(claim) and mpf(5)/3 - 1 - 6 * al > 0,
          f'r={r}: F_r = {float(Ftail):.8e}; cover {float(lowv):.8f} > {claim}; log_P d <= {float(al):.6f}; template exponent {float(1-6*al):.5f}')
check(mass < mpf('0.695'), f'harmonic mass on [.0004,.147] = {float(mass):.8f} < .695')
loss = mass * (2 ** 14 - 2) * mpf(10) ** -9
check(loss < mpf('0.00001138688') and min(slacks) > mpf('0.00001138688'), f'a8d9020: loss (sum_(i<=13) 2^i)*1e-9*mass = {float(loss):.6e} <= 1.138688e-5 < min slack {float(min(slacks)):.3e}')
check(mpf('1e-18') * mpf('0.0004') == mpf('4e-22'), 'd > v^delta >= P^(4e-22)')

# ============ 13b1601 / 8ea059b arith18 ============
print('--- 13b1601 / 8ea059b arith18')
k53 = mpf(5)/3
sminv = k53 - mpf('0.001') - mpf('0.7801') - mpf('0.8201') - 11 * mpf('0.00551')
smaxv = k53 - mpf('0.78') - mpf('0.82') - 11 * mpf('0.0055')
check(sminv > mpf('0.0048') and smaxv < mpf('0.0063') and sminv > mpf('0.00551') * 0 + mpf('0.001'), f'last prime s exponent in [{float(sminv):.6f},{float(smaxv):.6f}]; exceeds d')
check(mpf('0.0055') > mpf('0.001') and mpf('0.0048') > mpf('0.001'), 'all 12 marks exceed d, so residual is exactly d')
check(min(log(mpf('0.7801') / mpf('0.78')), log(mpf('0.8201') / mpf('0.82'))) > mpf(1) / 20000 and log(mpf('0.00551') / mpf('0.0055')) > mpf(1) / 1200, 'Mertens lower constants 1/20000, 1/1200')
gam = (k53 + mpf('0.0001')) / 2 + (k53 - mpf('0.82')) / 6
check(gam < mpf('0.9745') < 1 - mpf('0.001'), f'leftover exponent {float(gam):.8f} < .9745 < .999')
check(mpf('0.001') < mpf('0.025') * (k53 - mpf('0.7801') - mpf('0.8201')), 'd <= v^.025')
Wm, Tm = mpf('0.147'), mpf('0.995'); gm = min(Wm - u, Tm - mpf('0.9241'))
F12 = Fr_(12, mpf('0.025'))
lowm = mpf('0.31') - mpf('0.2085') - short - mpf('0.001853') / gm - mass * F12 - mpf('0.00001138688')
check(lowm > mpf('0.0734') and abs(lowm - mpf('0.073434351929696')) < 1e-12, f'8ea059b cover {float(lowm):.12f} > .0734')
alpha = mpf('0.003675'); Kb = mpf('1.67')
e_small = max((Kb + Wm) / 2, Tm) + alpha; e_large = Kb / 2 + (Kb + Wm) / 12 + alpha / 2
check(e_small < 1 and e_large < 1, f'leftover exponents {float(e_small):.6f}, {float(e_large):.6f}; recurrence exponent {float(1-alpha):.6f}')

# ============ 243a8f8 arith19 ============
print('--- 243a8f8 arith19')
for Tq, claim in [('0.995', '0.0734'), ('0.95', '0.028'), ('0.945', '0.010')]:
    Tq = mpf(Tq); gq = min(Wm - u, Tq - mpf('0.9241'))
    lowq = lowm + mpf('0.001853') / gm - mpf('0.001853') / gq - mass * 2 ** 13 * mpf(10) ** -9
    check(lowq > mpf(claim) and 1 - (k53 - u - mpf('0.9241')) / gq < 0 and mpf('0.668') / gq - slope > 0,
          f'T={float(Tq)}: grid cover {float(lowq):.10f} > {claim}; recurrence exponent 1-T-alpha = {float(1-Tq-alpha):.6f}')
check((Kb + Wm) / 2 < 1, 'N B0/(P R) -> 0: (K+W)/2 - 1 < 0')

# ============ coverage notes ============
print('--- coverage notes 16/17 (arithmetic only)')
check(Fr('0.5140') - Fr(1299, 3293) > Fr('0.1195') and Fr('0.5968') - Fr(1299, 3293) > Fr('0.2023') and 1 - Fr(1994, 3293) == Fr(1299, 3293),
      f'union bounds .5140-1299/3293 = {float(Fr("0.5140")-Fr(1299,3293)):.6f}, .5968-1299/3293 = {float(Fr("0.5968")-Fr(1299,3293)):.6f}')

print('\nRESULT:', 'ALL PASS' if FAILS == 0 else f'{FAILS} FAIL')
sys.exit(1 if FAILS else 0)
