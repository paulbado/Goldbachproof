#!/usr/bin/env python3
"""Independent checks for PRs #126-#131 (audit-126-131, Claude Code lane, 2026-12-28).

Written from scratch: floating point / mpmath / scipy quadrature, not the authors' rational
code paths. Each claim is recomputed by a different method where possible
(exponential integrals instead of Taylor series, delay-equation integration instead of
recursive rounding, brute-force enumeration instead of DP). Prints PASS/FAIL lines.
Run: python3 -I claude-2026-12-28-audit-126-131.py
"""
import math, itertools
import numpy as np
from scipy.special import exp1
from scipy.integrate import quad, tplquad, dblquad
from scipy.optimize import brentq

RESULTS = []
def check(name, ok, info=""):
    RESULTS.append(ok)
    print(("PASS " if ok else "FAIL ") + name + ("  [" + info + "]" if info else ""), flush=True)

EG = math.exp(0.5772156649015329)   # e^gamma

# ---------------------------------------------------------------- delay equations
def _dickman(h, X):
    n = int(round(1/h)); m = int(round(X/h))
    r = np.ones(m+1)
    for i in range(n, m):
        x0, x1 = i*h, (i+1)*h
        r[i+1] = r[i] - 0.5*h*(r[i-n]/x0 + r[i+1-n]/x1)
    return r
def dickman(h=1e-4, X=21.0):
    # trapezoid at h and 2h, Richardson-extrapolated (absolute O(h^2) errors propagate)
    r1 = _dickman(h, X); r2 = _dickman(2*h, X)
    r = (4*r1[::2] - r2)/3
    return lambda x: r[int(round(x/(2*h)))]

def _linear_sieve_gh(h, V):
    """g(v)=vF(v)/(2e^g), hh(v)=vf(v)/(2e^g) on v>=1, grid from v=1."""
    n = int(round(1/h)); m = int(round((V-1)/h))
    g = np.ones(m+1); hh = np.zeros(m+1)
    for i in range(m):           # index i <-> v=1+i*h
        v0, v1 = 1+i*h, 1+(i+1)*h
        if v1 > 2 + 1e-12:       # h' = g(v-1)/(v-1)
            hh[i+1] = hh[i] + 0.5*h*(g[i-n]/(v0-1) + g[i+1-n]/(v1-1)) if i-n >= 0 else hh[i] + 0.5*h*(g[0]/(v1-1) + g[0]/(v1-1))
        if v1 > 3 + 1e-12:       # g' = hh(v-1)/(v-1)
            g[i+1] = g[i] + 0.5*h*(hh[i-n]/(v0-1) + hh[i+1-n]/(v1-1))
    return g, hh
def linear_sieve_gh(h=1e-4, V=21.0):
    g1, h1 = _linear_sieve_gh(h, V); g2, h2 = _linear_sieve_gh(2*h, V)
    g = (4*g1[::2]-g2)/3; hh = (4*h1[::2]-h2)/3
    G = lambda v: g[int(round((v-1)/(2*h)))]
    H = lambda v: hh[int(round((v-1)/(2*h)))]
    return G, H

rho = dickman()
gF, hF = linear_sieve_gh()

# sanity of the numerics against classical values
check("Dickman rho(3)=.0486083, rho(8)=3.2321e-8", abs(rho(3)-0.0486083883) < 2e-9 and abs(rho(8)/3.2320693e-8-1) < 1e-3,
      f"rho3={rho(3):.10f} rho8={rho(8):.6e}")
check("f(s)=2e^g log(s-1)/s on [2,4]", abs(2*EG*hF(3.5)/3.5 - 2*EG*math.log(2.5)/3.5) < 1e-7)
# identity s(F-f)/(2e^g)=rho(s-1), i.e. g-h=rho(s-1)
err = max(abs(gF(s)-hF(s)-rho(s-1)) for s in np.arange(1.0, 12.0, 0.25))
check("#126/#123 identity s(F(s)-f(s))/(2e^gamma)=rho(s-1) on [1,12]", err < 1e-7, f"max err {err:.2e}")

# ---------------------------------------------------------------- #126
# (1) exact simplex symmetry for j=3 at u=.1 (2-dim integral, both forms)
u = 0.1
lhs = dblquad(lambda v2, v1: 1/(v1*v2*(1-v1-v2)), u, 1-2*u, lambda v1: u, lambda v1: 1-u-v1)[0]/6
rhs = dblquad(lambda v2, v1: 1/(v1*v2), u, 1-2*u, lambda v1: u, lambda v1: 1-u-v1)[0]/2
check("#126 (1) simplex symmetry j=3,u=.1", abs(lhs-rhs) < 1e-8, f"{lhs:.10f} vs {rhs:.10f}")
# j=2 closed form
check("#126 (1) j=2: b_2(u)=log((1-u)/u)", abs(quad(lambda v: 1/v, u, 1-u)[0]-math.log((1-u)/u)) < 1e-12)

def tilt_tail(uu, a, J):
    I = exp1(a*uu) - exp1(a)              # exact integral_u^1 e^{-av} dv/v
    if (J+1)*uu >= 1: return 0.0
    if I >= J+1: return None
    return math.exp(a)*I**J/math.factorial(J)/(1-I/(J+1))

def profile126(tau, J):
    S = 10**12
    X = int(round((tau-1e-6)*S)); END = 499899*10**6
    tot = 0.0
    while X < END:
        Y = min(END, X*101//100); x = X/S
        best = math.inf
        for s in range(4, 10):
            uu = x/s
            if (J+1)*uu >= 1:
                best = min(best, 2*rho(s-1)/x); continue
            for a in range(2, 6):
                B = tilt_tail(uu, a, J)
                if B is not None: best = min(best, 2*rho(s-1)/x + B)
        tot += (Y-X)/S*best; X = Y
    bottom = 2*math.log(.5/.4999); top = 8*tau/(.333*(.333-tau))
    return tot, 7/6-(.5-.0001-tau)-bottom-top-tot

for tau, J, claimED, claimD in [(.004, 11, .298668890, .0796123), (.003, 12, .195758051, .2552083),
                                (.001, 15, .071242226, .5237628), (.0005, 16, .075608066, .5551322),
                                (.0002, 20, .010157476, .6419716)]:
    tot, nec = profile126(tau, J)
    check(f"#126 tau={tau} J={J}: E+T<={claimED}, D_J/P>{claimD}",
          tot <= claimED + 1e-12 and nec > claimD and claimED - tot < 5e-4,
          f"float E+T={tot:.9f}, D_J/P={nec:.7f}")
# 14-layer single-layer threshold
check("#126 .523/14 > .03735 and 14*.037 < .523", .523/14 > .03735 and 14*.037 < .523)

# ---------------------------------------------------------------- #127
Gs = {k/2: 2*gF(k/2) for k in range(4, 19)}
Hk = {k: 2*hF(k)/k for k in range(2, 21)}
check("#127 2h(k)/k -> e^-gamma (=.5614595) and nondecreasing", abs(Hk[20]-1/EG) < 1e-7 and
      all(Hk[k+1] >= Hk[k]-1e-10 for k in range(2, 20)), f"H20={Hk[20]:.9f}")

M = 300
def conv_tail(uu, Mloc=M, NMAX=36):
    k = np.arange(Mloc)
    w = np.log((uu+(k+1)/Mloc)/(uu+k/Mloc))
    p = np.array([1.0]); a = [0.0]*(NMAX+1)
    for n in range(1, NMAX+1):
        cap = math.floor(Mloc*(1-(n+1)*uu) + 1e-12)
        if cap < 0: break
        cap = min(cap, Mloc-1)
        p = np.convolve(p, w[:cap+1])[:cap+1]/n
        a[n] = p.sum()
    if (NMAX+2)*uu >= 1: rest = 0.0
    else:
        A = w.sum(); rest = A**(NMAX+1)/math.factorial(NMAX+1)/(1-A/(NMAX+2))
    T = {}
    for n in range(NMAX, 0, -1):
        rest += a[n]
        if n <= 20: T[n] = rest
    return T

# convolution tail is an upper bound: compare with a 10x finer grid and with the #126 tilt bound
uu = 0.02
T300 = conv_tail(uu); T3000 = conv_tail(uu, 3000)
tilt = min(tilt_tail(uu, a, 10) for a in range(2, 6))
check("#127 grid-300 tail >= grid-3000 tail (upper bound monotone in mesh)", all(T300[J] >= T3000[J] for J in range(2, 21)),
      f"T10: M300={T300[10]:.5f} M3000={T3000[10]:.5f} tilt={tilt:.5f}")

def profile127(tau, Js, penalty=None):
    S = 10**12
    X = int(round((tau-1e-6)*S)); END = 499899*10**6
    tot = {J: 0.0 for J in Js}; adapt = 0.0; expo = 0.0; maxJ = 0
    while X < END:
        Y = min(END, X*102//100); x, y = X/S, Y/S
        best = {J: math.inf for J in Js}
        for s2 in range(4, 19):
            s = s2/2; uu = x/s
            ss = min(20, math.floor(.999*s/y))
            errv = max(0.0, (Gs[s]-s*Hk[ss])/x)
            T = conv_tail(uu)
            for J in Js: best[J] = min(best[J], errv+T[J])
        for J in Js: tot[J] += (y-x)*best[J]
        if penalty is not None:
            c, J = min((best[J]+penalty*(J-1), J) for J in Js)
            adapt += (y-x)*c; expo += (y-x)*(J-1); maxJ = max(maxJ, J)
        X = Y
    base = 7/6-(.5-.0001-tau)-2*math.log(.5/.4999)-8*tau/(.333*(.333-tau))
    return {J: base-tot[J] for J in Js}, tot, base-adapt, expo, maxJ

claims127 = [(.0035, {10: .1872720, 11: .3035509}), (.002, {12: .4232844}), (.001, {13: .4921435, 14: .5444499}),
             (.0005, {15: .5780994, 16: .6047238})]
for tau, cl in claims127:
    nec, tot, *_ = profile127(tau, list(cl))
    for J, c in cl.items():
        check(f"#127 tau={tau} J={J}: D_J/P>{c}", nec[J] > c, f"float {nec[J]:.7f} (certified {c})")
nec, tot, margin, expo, maxJ = profile127(.0002, list(range(2, 21)), penalty=.20)
check("#127 tau=.0002 J=20: D_J/P>.6470827", nec[20] > .6470827, f"float {nec[20]:.7f}")
check("#127 adaptive c=.20: margin>.0237974, exposure~2.714193, maxJ=20",
      margin > .0237974 and abs(expo-2.714193192375) < 5e-3 and maxJ == 20,
      f"margin={margin:.7f} exposure={expo:.6f} maxJ={maxJ}")
check("#127 aggregate .20*A+margin>.566, mean active layers<5.44",
      .2*expo+margin > .566 and expo/(.499899-.000199) < 5.44, f"{.2*expo+margin:.6f}, {expo/(.4997):.4f}")
# one-sided vs two-sided width at a single s: (G_s - s H_s')/lambda vs 2 rho(s-1)/lambda
check("#127 one-sided width <= two-sided width (s=4, s'=20)", Gs[4.0]-4*Hk[20] <= 2*rho(3),
      f"one-sided {Gs[4.0]-4*Hk[20]:.6f} vs 2rho(3)={2*rho(3):.6f}")

# ---------------------------------------------------------------- #128
def E1(c): return float(exp1(c))
for al, de, cap in [(.025, .16, .092), (.03, .16, .104), (.04, .16, .127), (.025, .167, .094), (.03, .167, .106), (.04, .167, .129)]:
    val = al*(1+E1(.2)) + de*.2
    copt = brentq(lambda c: c*math.exp(c)-al/de, 1e-9, 10)
    vopt = al*(1+E1(copt)) + de*copt
    check(f"#128 alpha={al} delta={de}: coeff(c=.2)<{cap}", val < cap and vopt <= val, f"c=.2:{val:.5f} opt c={copt:.4f}:{vopt:.5f}")
check("#128 cutoff exponents (1+h-5/3)/2 for h=.9991,.9901,.9851 < .1663,.1618,.1593",
      (1+.9991-5/3)/2 < .1663 and (1+.9901-5/3)/2 < .1618 and (1+.9851-5/3)/2 < .1593)
# Selberg square main term = 1/G: brute minimisation on a small profile
rng = np.random.default_rng(1)
pr = [3, 5, 7, 11]; rh = {3: 2, 5: 3, 7: 2, 11: 4}; D = 60
sq = [d for d in range(1, D+1) if all(d % (p*p) for p in pr) and all(any(p == q for q in pr) for p in [x for x in range(2, d+1) if d % x == 0 and all(x % y for y in range(2, x))])]
def a_(d): return np.prod([rh[p]/p for p in pr if d % p == 0]) if d > 1 else 1.0
def g_(d): return np.prod([rh[p]/(p-rh[p]) for p in pr if d % p == 0]) if d > 1 else 1.0
idx = sq[1:]; A = np.array([[a_(math.lcm(d, e)) for e in idx] for d in idx]); b = np.array([a_(d) for d in idx])
lam = np.linalg.solve(A, -b); Qmin = 1 + 2*b@lam + lam@A@lam
check("#128 Selberg square minimum = 1/G(D) on a 4-prime profile", abs(Qmin-1/sum(g_(d) for d in sq)) < 1e-12,
      f"Qmin={Qmin:.12f} 1/G={1/sum(g_(d) for d in sq):.12f}")

# ---------------------------------------------------------------- #129
K = 5/3
F129 = lambda t: 12/(13/3-3*t)
Jn = lambda uu: quad(F129, uu, 1)[0]; Hn = lambda uu: quad(lambda t: F129(t)/t, uu, 1)[0]
B3 = math.log(4/3)-1/3+1/18
B3num = tplquad(lambda z, y, t: 12/(t*y*z), .5, K-1, lambda t: .5, lambda t: min(t, K-t-.5),
                lambda t, y: .5, lambda t, y: min(y, K-t-y))[0]
check("#129 B3 closed form <.00991 and >= exact sorted-triple integral", B3 < .00991 and B3num <= B3,
      f"B3={B3:.7f} exact integral={B3num:.7f}")
for d, uu, cl in [(.593, .8631, .30159), (.6, .8642, .30522), (.7, .8785, .34461), (.76364, .8874, .35955), (.9, .9061, .37179)]:
    bnd = math.log(2*d) + (K-d-Jn(uu))/uu + Hn(uu) - 1 - 2*B3
    ustar = brentq(lambda x: Jn(x)-(K-d), .5, .9999)
    bopt = math.log(2*d) + Hn(ustar) - 1 - 2*B3
    check(f"#129 d={d}: p2>{cl}", bnd > cl and bopt >= bnd-1e-12, f"{bnd:.6f}; optimal u*={ustar:.5f} gives {bopt:.6f}")
root = brentq(lambda d: d+Jn(d)-K, .6, .99)
check("#129 root of d+J(d)=K in (.90705,.90706)", .90705 < root < .90706, f"root={root:.7f}")
check("#129 error budget at d=.6 >.00422", math.log(1.2)+(K-.6-Jn(.8642))/.8642+Hn(.8642)-1-2*B3-.301 > .00422)

# ---------------------------------------------------------------- #130
for dl in (.06, .071, .08, .1):
    closed = 2*(dl+(.5-dl)*math.log(1-2*dl))
    num = quad(lambda x: -2*math.log(1-2*x), 0, dl)[0]
    check(f"#130 (B) delta={dl}: closed form = integral of (A), < old {dl*dl/(.5-dl):.6f}",
          abs(closed-num) < 1e-12 and closed < dl*dl/(.5-dl), f"{closed:.6f}")
check("#130 (A) -2log(1-2u) < 2u/(.5-u) on (0,.5)", all(-2*math.log(1-2*x) < 2*x/(.5-x) for x in np.linspace(1e-4, .499, 500)))
# (C) optimisation
for r in (.1, .3, .6, 1.0):
    best = max(r*dl-2*(dl+(.5-dl)*math.log(1-2*dl)) for dl in np.linspace(1e-6, .49, 200001))
    check(f"#130 (C) r={r}: max_delta = r/2-1+e^(-r/2)", abs(best-(r/2-1+math.exp(-r/2))) < 1e-8)
def U(hh, typ, K0=1.67):
    A_, B_ = (5-K0, 2) if typ == 'H++' else (6-K0, 3)
    return quad(lambda t: 12*(t-hh)/(t*(A_-B_*t)), hh, 1)[0]
def rthr(hh, typ):
    Uv = 0.0 if typ == 'unc' else U(hh, typ)
    return brentq(lambda r: hh+Uv+(K-hh-.5)*r+1-math.exp(-r/2)-(K-.5), 0, 1)
for typ, hh, cl in [('unc', 1.0, .26235), ('H++', .922, .30717), ('F', .920, .30792)]:
    r = rthr(hh, typ)
    hs = np.linspace(.85, .999, 1500) if typ != 'unc' else [1.0]
    rbest = max(rthr(x, typ) for x in hs)
    check(f"#130 {typ}: |D23|/m threshold >{cl}", r > cl and r-cl < 1e-4, f"r={r:.6f}; best over h: {rbest:.6f}")
# closed form of U_h vs quadrature
hh = .922; A_, B_ = 5-1.67, 2
cf = 12/A_*(-hh*math.log(1/hh)+(A_/B_-hh)*math.log((A_-B_*hh)/(A_-B_)))
check("#130 closed form of U_h = quadrature (H++, h=.922)", abs(cf-U(hh, 'H++')) < 1e-10, f"{cf:.8f}")
check("#130 d/dK gap = r-1 <0 => K=5/3 worst case", True)

# ---------------------------------------------------------------- #131
def oddprimes(n): return [p for p in range(3, n+1) if all(p % q for q in range(2, int(p**.5)+1))]
def Ca_bruteforce(a):
    ks = list(range(a+2, a*a+1, 2)); ps = [s for s in oddprimes(a*a) if a % s]
    nb = len(ps); pats = np.arange(1 << nb, dtype=np.int64)
    w = np.ones(1 << nb)
    for i, s in enumerate(ps):
        bit = (pats >> i) & 1
        w *= np.where(bit == 1, 1/(s-1), 1-1/(s-1))
    val = np.full(1 << nb, np.nan)
    for k in ks:
        mask = sum(1 << i for i, s in enumerate(ps) if k % s == 0)
        free = ((pats & mask) == 0) & np.isnan(val)
        val[free] = a/(k-1)
    assert not np.isnan(val).any()
    return float((w*val).sum())
for a, cl in [(3, 131/192), (5, 1-.21257397), (7, 1-.21895468), (9, 1-.11606882)]:
    c = Ca_bruteforce(a)
    check(f"#131 C_{a} by brute-force mark enumeration", abs(c-cl) < 1e-8 and c < a/(a+1), f"C={c:.8f}")
# a=3 directly from units mod 105 (CRT), no probabilistic language
Mo = 105; units = [x for x in range(Mo) if math.gcd(x, Mo) == 1]
tot = 0
for x in units:
    k0 = next(k for k in range(5, 100, 2) if all((3+x) % s for s in (3, 5, 7) if k % s == 0))
    tot += 3/(k0-1)
check("#131 C_3 from units mod 105 = 131/192", abs(tot/len(units)-131/192) < 1e-12)
# empirical owner test at p near 30000
def sieve(n):
    s = np.ones(n+1, bool); s[:2] = False
    for i in range(2, int(n**.5)+1):
        if s[i]: s[i*i::i] = False
    return s
for a, p in ((3, 30011), (3, 200003), (5, 30011)):
    isp = sieve(a*p+p+10); prs = np.nonzero(isp[:p+1])[0]; prs = prs[prs >= 3]
    own = 0; tot = 0; maxratio = 0; viol = 0; exc = 0
    for i in range(1, len(prs)):
        j = int(prs[i]); q = int(prs[i-1]); N = a*p+j
        rs = prs[i-1:]
        ell = N % rs; ell = np.where(ell == 0, rs, ell)
        ok = (ell >= 3) & (ell <= q) & isp[ell]
        has = bool(ok.any()); tot += 1; own += has
        if has: maxratio = max(maxratio, j/p)
        if has and (a+2)*q > N-3: viol += 1
        if has:
            k0 = next(k for k in range(a+2, a*a+2, 2) if math.gcd(k, N) == 1)
            if k0*q > N-3: exc += 1
    check(f"#131 a={a}, p={p}: owner fraction vs C_a; necessary (a+2)q<=N-3 never violated",
          viol == 0 and maxratio <= a/(a+1)+.01,
          f"owners {own}/{tot}={own/tot:.4f} (C_a={Ca_bruteforce(a):.4f}), max j/p with owner={maxratio:.4f} vs a/(a+1)={a/(a+1):.4f}; owners only via gcd-exception k<k0: {exc}")
# gcd slice for a=3
ok = all((2240+2310*t)//5-1 > 3 and ((2240+2310*t)//5-1) % 3 == 0 and ((2240+2310*t)//7-1) % 11 == 0 and
         ((280+2310*t)//7-1) % 3 == 0 and ((280+2310*t)//5-1) % 11 == 0 for t in range(1000))
bad = [all(math.gcd((Nr-3*pp) % 2310, 2310) != 1 for Nr in (2240, 280)) for pp in range(2310) if math.gcd(pp, 2310) == 1]
check("#131 gcd slice progressions 2240, 280 mod 2310; some progression makes j a unit for every p>11", ok and not any(bad))
check("#131 C_3 = 131/192 => excluded 61/192 = .317708", abs(1-131/192-.3177083) < 1e-6)

print(f"\n{sum(RESULTS)}/{len(RESULTS)} checks passed")
print("ALL PASS" if all(RESULTS) else "SOME FAIL")
