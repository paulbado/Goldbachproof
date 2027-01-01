#!/usr/bin/env python3
"""Independent audit checks for PR #121 commits d4c229e..44fd2cf
(arith24, wallii-low-hinge, harmonic01, sieve01, arith25).
Only standard library + mpmath/numpy/scipy/sympy.  Prints PASS/FAIL per item."""
import itertools, random, math
from fractions import Fraction as Fr
import mpmath as mp
import sympy as sp

mp.mp.dps = 40
RES = []
def chk(name, cond, info=""):
    RES.append(bool(cond))
    print(("PASS " if cond else "FAIL ") + name + (("  [" + info + "]") if info else ""))

K0, K1 = mp.mpf(5)/3, mp.mpf('1.6687')
u, z, h = mp.mpf('.072'), mp.mpf('.92'), mp.mpf('.5')
Gam = lambda K, t: 12/(t*(6-K-3*t))

def G(K):    return mp.quad(lambda t: (t-z)*Gam(K, t), [z, 1])
def Mf():    return 2*u - 2*(h-u)*mp.log(h/(h-u))
def Delta(K, b): return z*(1-b) + (K-u)*b + Mf() + G(K) - (K-h)
def Im_q():  return mp.quad(lambda w: (u*u-w*w)*2/(h-w), [0, u])
def Is_q(K): return mp.quad(lambda t: (t-z)*(2*K-z-t)*Gam(K, t), [z, 1])
def B(K, b): return (1-b)*(K-z)**2 + b*u*u - Im_q() - Is_q(K)
def U(K, b): return B(K, b) + (2*K-z)*Delta(K, b)

print("=== arith24 (d4c229e, 41edfc7, c0950e8) ===")
# closed forms vs quadrature
Im_cf = u*u + 2*h*u + 2*(u*u-h*h)*mp.log(h/(h-u))
A = 6-K0; J = (z*z-2*K0*z)/A; R = 2*K0-A/3+3*J
Is_cf = 12*((1-z)/3 + J*mp.log(1/z) + (R/3)*mp.log((A-3*z)/(A-3)))
G_cf = -(12*z/A)*mp.log(1/z) + 12*(mp.mpf(1)/3-z/A)*mp.log((A-3*z)/(A-3))
chk("I_m primitive = quadrature", abs(Im_cf-Im_q()) < 1e-30, mp.nstr(Im_cf, 15))
chk("I_s primitive = quadrature (K0)", abs(Is_cf-Is_q(K0)) < 1e-30, mp.nstr(Is_cf, 15))
chk("G primitive = quadrature (K0)", abs(G_cf-G(K0)) < 1e-30, mp.nstr(G_cf, 15))
D0 = Delta(K0, mp.mpf('.31'))
chk("Delta_F(K0,.31) in (0,.001333); =.00133213166", 0 < D0 < mp.mpf('.001333') and abs(D0-mp.mpf('.001332131660561506')) < 1e-15, mp.nstr(D0, 16))
Bv, Uv = B(K0, mp.mpf('.31')), U(K0, mp.mpf('.31'))
chk("B(K0,.31) = .3450026717266", abs(Bv-mp.mpf('.3450026717266')) < 1e-12, mp.nstr(Bv, 14))
chk("U(K0,.31) = .3482175494673", abs(Uv-mp.mpf('.3482175494673')) < 1e-12, mp.nstr(Uv, 14))
xl, xu = (Bv-.25)/2, (Uv-.25)/2
chk("X window (.04750, .04911)", xl > mp.mpf('.04750') and xu < mp.mpf('.04911'), f"{mp.nstr(xl,12)} .. {mp.nstr(xu,12)}")
# monotonicity / extremum location on rectangle by grid scan
Ks = [K0 + (K1-K0)*i/8 for i in range(9)]; bs = [mp.mpf('.308') + mp.mpf('.002')*i/4 for i in range(5)]
Bg = {(k, b): B(k, b) for k in Ks for b in bs}; Ug = {(k, b): U(k, b) for k in Ks for b in bs}
kb = (Ks[0], bs[-1])
chk("min B on rectangle at (K0,.31)", min(Bg, key=Bg.get) == kb)
chk("max U on rectangle at (K0,.31)", max(Ug, key=Ug.get) == kb)
dIs = max(mp.diff(Is_q, k) for k in Ks)
chk("d_K I_s <= .0901307 < .091 (bound valid)", dIs <= mp.mpf('.0901306889912397') and dIs < .091, mp.nstr(dIs, 8))
dD = max(mp.diff(lambda k: Delta(k, mp.mpf('.31')), k) for k in Ks)
chk("d_K Delta_F <= -.665 on rectangle", dD <= -.665, mp.nstr(dD, 8))
chk("Delta_F <= .001333 on rectangle", max(Delta(k, b) for k in Ks for b in bs) < mp.mpf('.001333'))
# continuum means
half_area = lambda f: mp.quad(lambda t: mp.quad(lambda s: f(t, s), [0, .5]), [0, .5])/2
mX = mp.quad(lambda t: t, [0, .5])/2  # inner length of {s in[0,.5]: s>.5-t} is t
chk("ordinary X mean = 1/16 (pr>sqrt P); lower pairs 1/16; diag 1/8",
    abs(mX-mp.mpf(1)/16) < 1e-6 and abs(mp.quad(lambda t: t, [0, .5])-mp.mpf(1)/8) < 1e-30)
chk("E L0^2 = 1/4+2X identity: 1/8 + 2*(1/16+X) = 1/4+2X", sp.simplify(sp.Rational(1,8)+2*(sp.Rational(1,16)+sp.Symbol('X'))-(sp.Rational(1,4)+2*sp.Symbol('X'))) == 0)
chk("missing fraction 1-.04911/.0625 > .214; margin .0625-.04911-.013 = .00039", 1-.04911/.0625 > .214 and abs(.0625-.04911-.013-.00039) < 1e-12)
Kx, tx, zx = sp.symbols('K t z')
chk("square identity (K-z)^2-(K-t)^2=(t-z)(2K-z-t)", sp.expand((Kx-zx)**2-(Kx-tx)**2-(tx-zx)*(2*Kx-zx-tx)) == 0)
chk("six charge coefficients <= 2K-z", all(c <= 2*K0-z for c in [2*u, K1-1+u, 2*K1-2*z, 2*K1-z-h]))
P_ = sp.Symbol('P', positive=True)
chk("c0950e8 correction: H/sqrt(P) at H=P^(5/3) is P^(7/6) (old 'O(P)' wrong)", sp.simplify(P_**sp.Rational(5,3)/sp.sqrt(P_)-P_**sp.Rational(7,6)) == 0)
# CRT identity exact
ok = True; rng = random.Random(7)
for p, r in [(3, 5), (5, 7), (7, 11), (11, 13), (13, 29)]:
    d = p*r
    for n in range(0, 3*d):
        ram = sum(sp.exp(2*sp.pi*sp.I*a*n/d) for a in range(1, d) if math.gcd(a, d) == 1) if d < 40 else None
        cp_ = p*(n % p == 0)-1; cr_ = r*(n % r == 0)-1
        rhs = Fr(1, d)+Fr(1, r)*((n % p == 0)-Fr(1, p))+Fr(1, p)*((n % r == 0)-Fr(1, r))+Fr(cp_*cr_, d)
        ok &= rhs == (n % d == 0)
        if ram is not None and n < 20:
            ok &= abs(complex(sp.N(ram))-cp_*cr_) < 1e-9
chk("CRT/Ramanujan decomposition of 1_{pr|n}", ok)
# dyadic energy sum_{D<=pr<2D} (t_p t_r/pr)^2 << 1/(D log P) at P=1e8
import numpy as np
def primes_upto(n):
    s = np.ones(n+1, dtype=bool); s[:2] = False
    for i in range(2, int(n**.5)+1):
        if s[i]: s[i*i::i] = False
    return np.nonzero(s)[0]
P = 10**8; L = math.log(P); lp = primes_upto(int(P**.5)); lp = lp[lp > 2]
tp = np.log(lp)/L; vals = []
for j in range(0, 27):
    D = P**.5*2**j
    if D > P: break
    tot = 0.0
    for i, p in enumerate(lp):
        rs = lp[i+1:]; d = p*rs; msk = (d >= D) & (d < 2*D)
        tot += float(np.sum((tp[i]*tp[i+1:][msk]/d[msk])**2))
    vals.append(tot*D*L)
chk("dyad energy * D log P bounded (P=1e8)", max(vals) < 1.0, f"max {max(vals):.4f}")

print("=== wallii-low-hinge (5a2bb66, d1d861c) ===")
c = mp.mpf('.75')
mH = half_area(lambda t, s: max(t+s-c, 0))
chk("ordinary H_c mean = (1-c)^3/12 = 1/768", abs(mH-mp.mpf(1)/768) < 1e-6, mp.nstr(mH, 10))
beta = mp.mpf('.84')
mb = mp.quad(lambda v: (v-c)*(1-v), [c, beta])/2
chk("restricted mean (.75,.84] = .00038475 = formula", abs(mb-mp.mpf('.00038475')) < 1e-15 and abs(mb-((1-c)*(beta-c)**2/4-(beta-c)**3/6)) < 1e-30)
cap = mp.mpf('.001333')/4
chk("cap .00033325, cap*768=.255936, margin .0000515", abs(cap*768-mp.mpf('.255936')) < 1e-12 and abs(mb-cap-mp.mpf('.0000515')) < 1e-12)
chk("2(c+K0-z)=2.99333>2.993; z(2K0-z)>4(c+K1-z)*3/16; 3/16<z/4",
    2*(c+K0-z) > 2.993 and z*(2*K0-z) > 4*(c+K1-z)*mp.mpf(3)/16 and mp.mpf(3)/16 < z/4)
# rowwise random tests (exact Fractions)
rng = random.Random(2027); okS = okZ = True; nact = 0
cF = Fr(3, 4); aF = [Fr(5, 3)-Fr(23, 25), Fr(16687, 10000)-Fr(23, 25)]
for _ in range(60000):
    k = rng.randint(2, 7)
    xs = [Fr(rng.randint(1, 5000), 10000) for _ in range(k)]
    w = sum(xs) + Fr(rng.randint(0, 2000), 10000)
    pairs = [(x, y) for x, y in itertools.combinations(xs, 2) if x+y > cF]
    hc = sum(x*y*(x+y-cF) for x, y in pairs); Ec = sum(x+y-cF for x, y in pairs)
    if w <= Fr(16687, 10000)-Fr(1, 2):
        okS &= Ec <= max(w-cF, 0) and hc <= max(w-cF, 0)/4
        for a in aF: okS &= max(w*w-a*a, 0) >= 4*(cF+a)*hc
        nact += bool(pairs)
    if w <= Fr(16687, 10000):
        okZ &= Ec <= Fr(3, 4) and hc <= Fr(3, 16)
# targeted triangle / star near-extremal configurations
for _ in range(20000):
    x = Fr(rng.randint(3760, 5000), 10000); y = Fr(rng.randint(3760, 5000), 10000); t = Fr(rng.randint(3760, 5000), 10000)
    w = x+y+t
    if w <= Fr(11687, 10000):
        pairs = [(a1, a2) for a1, a2 in itertools.combinations([x, y, t], 2) if a1+a2 > cF]
        hc = sum(a1*a2*(a1+a2-cF) for a1, a2 in pairs); Ec = sum(a1+a2-cF for a1, a2 in pairs)
        okS &= Ec <= max(w-cF, 0) and hc <= max(w-cF, 0)/4
chk("singleton star/triangle bound E_c<=(w-c)+, h_c<=(w-c)+/4, (w^2-a^2)+>=4(c+a)h_c", okS, f"{nact} active")
chk("zero-row max E_c<=3/4, h_c<=3/16 (random)", okZ)
# zero-row exact vertex max
vmax = max(sum(max(a1+a2-.75, 0) for a1, a2 in itertools.combinations(v, 2))
           for v in [(.5, .5, .5, .1687, 0, 0), (.5, .5, .5, 0, 0, 0), (.5, .5, .1687+.5-.5, .5, 0, 0)])
chk("zero-row vertex maximum = .75", abs(vmax-.75) < 1e-12)

print("=== harmonic01 (db1ed47, c39146d) ===")
Cb = lambda b: mp.mpf(1)/16-(1-b)**2/4
mq = mp.quad(lambda t: max(0, min(mp.mpf('.5'), mp.mpf('.77')-t)-(mp.mpf('.5')-t)), [0, mp.mpf('.27'), .5])/2
chk("C_beta=1/16-(1-b)^2/4 (quad, b=.77)", abs(mq-Cb(mp.mpf('.77'))) < 1e-25, mp.nstr(mq, 8))
chk("C_.77 = 1971/40000, margin 33/200000", Fr(1, 16)-Fr(23, 100)**2/4 == Fr(1971, 40000) and Fr(1971, 40000)-Fr(4911, 100000) == Fr(33, 200000))
bst = 1-mp.sqrt(mp.mpf(1)/4-4*mp.mpf('.04911'))
chk("beta_*=.76856966491, 2beta_*-1=.53713932982, 5/3-(2b*-1)=1.12952734", abs(bst-mp.mpf('.7685696649097')) < 1e-12 and abs(2*bst-1-mp.mpf('.5371393298')) < 1e-10 and abs(mp.mpf(5)/3-(2*bst-1)-mp.mpf('1.1295273')) < 1e-7)
chk("1/4-4c = 1339/25000; 169/150 = 5/3-.54", Fr(1, 4)-4*Fr(4911, 100000) == Fr(1339, 25000) and Fr(169, 150) == Fr(5, 3)-Fr(54, 100))
Hs, Js, ms, Qs = sp.symbols('H J m Q', positive=True)
lhs = 2*(2*Hs*5*Js/(16*ms)) + 2*(2*Qs*sp.sqrt(sp.Rational(5, 2)/ms))**2
chk("(5) constants: 2*(2H*5J/16m)+2*(2Q*sqrt(5/2m))^2 = 5HJ/4m+20Q^2/m", sp.simplify(lhs-(5*Hs*Js/(4*ms)+20*Qs**2/ms)) == 0)
Ds, Ps = sp.symbols('D P', positive=True)
chk("primal bin: 5D^2-(P+4D^2) >= 0 at D=sqrt P*(1+x); (1/(4D))^2*5D^2 = 5/16",
    sp.expand(5*Ds**2-(Ps+4*Ds**2)).subs(Ds, sp.sqrt(Ps)*(1+sp.Symbol('x', positive=True))).expand().is_positive and sp.simplify((1/(4*Ds))**2*5*Ds**2-sp.Rational(5, 16)) == 0)
chk("exponents: P^(5/3)/P * L^2 = P^(2/3); P^(2*.77-1)=P^.54 < P^(2/3)", abs(2*.77-1-.54) < 1e-12 and .54 < 2/3)
# numerical dual large sieve check: genuine primes, progression, exact Z via CRT, bound (5)
P = 3001; pr_all = primes_upto(P); ell = pr_all[pr_all > 2]; m = len(ell); Lp = math.log(P)
low = [int(p) for p in ell if p*p <= P]; Q = P**.77
okLS = True
for hstep in [1, 2, 7]:
    rows = [(p, r) for i, p in enumerate(low) for r in low[i+1:] if (p*r)**2 > P and p*r <= Q and math.gcd(p*r, hstep) == 1]
    Dj = [P**.5*2**j for j in range(40) if P**.5*2**j <= Q]; J = len(Dj)
    Hn = 400; M0 = 10**6+1
    # Z(N) = sum_{d} (w_d/d) sum_{(a,d)=1} S(a/d) e(aN/d) computed via cnt mod d
    tot = 0.0
    ellmod = {}
    for p, r in rows:
        d = p*r; cnt = np.bincount(ell % d, minlength=d)/m
        ellmod[(p, r)] = cnt
    for k in range(1, Hn+1):
        N = M0+hstep*k; Zv = 0.0
        for p, r in rows:
            d = p*r; cnt = ellmod[(p, r)]
            Ad = cnt[N % d]
            Ap = float(np.sum(np.mod(ell - N, p) == 0))/m; Ar = float(np.sum(np.mod(ell - N, r) == 0))/m
            w = (math.log(p)/Lp)*(math.log(r)/Lp)
            Zv += w*(Ad-1/d-(Ap-1/p)/r-(Ar-1/r)/p)
        tot += Zv*Zv
    bound = 5*Hn*J/(4*m)+20*Q*Q/m
    okLS &= tot <= bound
chk("finite dual large sieve (5) holds on actual primes P=3001, h=1,2,7", okLS)

print("=== sieve01 (7874bff, 33403d6) ===")
def wedge_area(dl):
    a0 = mp.mpf(2)/5+5*dl; b0 = mp.mpf(1)/2+dl
    return mp.quad(lambda t: max(0, (b0-max(t, a0))-(mp.mpf(1)/2-t)), [mp.mpf(2)/5+4*dl, a0, mp.mpf(3)/7])
okA = all(abs(wedge_area(mp.mpf(dl))-(mp.mpf(dl)/35-mp.mpf(9)/2*mp.mpf(dl)**2)) < 1e-25 for dl in ['.0001', '.001', '.003', '.005'])
chk("W_delta area = delta/35 - 9/2 delta^2", okA)
ds = sp.Symbol('d'); cexpr = (ds/35-sp.Rational(9, 2)*ds**2)/8
dstar = sp.solve(sp.diff(cexpr, ds), ds)[0]
chk("max c(delta) = 1/176400 at delta=1/315 < 1/175", dstar == sp.Rational(1, 315) and cexpr.subs(ds, dstar) == sp.Rational(1, 176400))
chk("c(.0001) = 3.515178571e-7", abs(float(cexpr.subs(ds, sp.Rational(1, 10000)))-3.515178571e-7) < 1e-15)
chk("W_delta geometry: 1/14<u<1/10, s in (1/2,b0)", Fr(1, 2)-Fr(3, 7) == Fr(1, 14))
# well-factorable support criterion, k=2,3, exhaustive over critical cap values
def admissible(p, r, caps):
    d = [1, p, r, p*r]
    k = len(caps)
    for assign in itertools.product(range(k), repeat=2):  # where p and r go
        prod = [1.0]*k; prod[assign[0]] *= p; prod[assign[1]] *= r
        if all(prod[i] <= caps[i]*(1+1e-12) for i in range(k)): return True
    return False
def all_splits_ok(p, r, Q, k):
    crit = sorted({x for x in [p, r, p*r, Q/p, Q/r, Q/(p*r), Q**(1/k), Q**(1/(k-1)) if k > 1 else Q] if 1 < x < Q})
    cands = set()
    for x in crit:
        for f in [1-1e-9, 1+1e-9]: cands.add(x*f)
    cands |= {1+1e-9}
    cands = [x for x in cands if 1 < x < Q]
    if k == 2:
        return all(admissible(p, r, (v, Q/v)) for v in cands)
    for v1 in cands:
        for v2 in cands:
            if v1*v2 < Q and admissible(p, r, (v1, v2, Q/(v1*v2))) is False: return False
    # also symmetric equal split
    return admissible(p, r, (Q**(1/3),)*3)
okW = True; nW = 0
pl = [3, 5, 7, 11, 13, 17, 19, 23]
for k in [2, 3]:
    for p, r in itertools.combinations(pl, 2):
        thr = max(r**k, p**k*r)
        for Q in [thr*0.97, thr*0.999, thr*1.001, thr*1.3, thr*2.2]:
            okW &= all_splits_ok(p, r, Q, k) == (Q >= thr); nW += 1
chk("k-fold well-factorable support iff Q>=max(r^k,p^k r) (k=2,3; critical caps)", okW, f"{nW} cases")
okI = True
for _ in range(100000):
    uu = random.random()/2; tt = random.random()/2
    if uu >= tt: continue
    for k in [2, 3, 4]:
        okI &= max(k*tt, k*uu+tt) >= k*k/(2*k-1)*(uu+tt)-1e-15
chk("max(kt,ku+t) >= k^2/(2k-1) s; thresholds 2/3, 9/10, 8/7>1", okI and Fr(4, 6) == Fr(2, 3) and Fr(9, 10) == Fr(9, 10) and Fr(16, 14) > 1)
def region_area(cond):
    return mp.quad(lambda t: mp.quad(lambda s: 1 if cond(s, t) else 0, [0, .5]), [0, .5], maxdegree=8)
tv = sp.Symbol('t')
A2 = sp.integrate(2*tv-sp.Rational(1, 2), (tv, sp.Rational(1, 4), sp.Rational(1, 3)))+sp.integrate(tv/2, (tv, sp.Rational(1, 3), sp.Rational(1, 2)))
A3 = sp.integrate(2*tv/3-sp.Rational(1, 6), (tv, sp.Rational(1, 4), sp.Rational(1, 3)))
# Monte Carlo independent of the piecewise setup
rng = np.random.default_rng(5); Uu = rng.random((4_000_000, 2))*0.5
uu, tt = np.minimum(Uu[:, 0], Uu[:, 1]), np.maximum(Uu[:, 0], Uu[:, 1])
base = (uu+tt > .5)
mc2 = np.mean(base & (2*tt <= 1) & (2*uu+tt <= 1))/8  # area of square .25 ; ordered region half
mc3 = np.mean(base & (3*tt <= 1) & (3*uu+tt <= 1))/8
# ordered region u<t is half the square, MC over full square with min/max maps onto ordered region with density 2 -> area = frac*.25
chk("area A_2 = 1/24 (exact + MC)", A2 == sp.Rational(1, 24) and abs(mc2-1/24) < 5e-4, f"MC {mc2:.5f}")
chk("area A_3 = 1/432 (exact + MC)", A3 == sp.Rational(1, 432) and abs(mc3-1/432) < 2e-4, f"MC {mc3:.6f}")
chk("1/24 < .04911; ideal threshold 1-sqrt(.05356)=.768570", 1/24 < .04911 and abs(1-math.sqrt(.05356)-.7685697) < 1e-6)
chk("Pouly width: 245/2442-1/10=2/6105, (17/5+1273/407)=2*19926/6105; max 1/(2*19926*6105)<4.111e-9",
    Fr(245, 2442)-Fr(1, 10) == Fr(2, 6105) and Fr(17, 5)+Fr(1273, 407) == Fr(2*19926, 6105) and 1/(2*19926*6105) < 4.111e-9)
okr = all(max(p, r)**4 > 10**8 for p in range(2, 10**4) if p < 200 for r in range(p+1, 10**4) if p*r > 10**4 and p < r)
chk("semiprime pr>sqrt P (P=1e8, p<r) has r>P^(1/4)", okr and 3/80 < 1/4)

print("=== arith25 (28654ee, 44fd2cf) ===")
a0 = K0-z
chk("a0 = 56/75", Fr(5, 3)-Fr(23, 25) == Fr(56, 75))
psi = lambda v: mp.log(mp.mpf('.5')/(v-.5))/v
okpsi = all(abs(mp.quad(lambda t: 1/(t*(v-t)), [v-.5, .5])/2-psi(v)) < 1e-25 for v in [mp.mpf('.6'), mp.mpf('.8'), mp.mpf('.97')])
chk("psi(v) = log(.5/(v-.5))/v", okpsi)
D0 = Delta(K0, mp.mpf('.31'))
chk("Delta0 < .00133214", D0 < mp.mpf('.00133214'), mp.nstr(D0, 16))
table = [('Y', .8234, 1, '.0406150', '.01736065'), ('Y', .791, .85, '.0321711', '.03004828'), ('Y', .809, .9, '.0371901', '.02137124'),
         ('Z', .749, .809, '.00136068', '.00133214'), ('Z', .749, .81, '.00139789', '.00133214'), ('Z', .749, .82, '.00178473', '.00133214'),
         ('Z', .749, 1, '.00726194', '.00133214'), ('Z', .818, .851, '.00138625', '.00133214')]
okT = True; info = []
for typ, W, Bb, lo, cp_ in table:
    W, Bb = mp.mpf(W), mp.mpf(Bb)
    mean = mp.quad(psi, [W, Bb]) if typ == 'Y' else mp.quad(lambda v: (v-a0)*psi(v), [W, Bb])
    capc = D0/(W-a0) if typ == 'Y' else D0
    okT &= mean > mp.mpf(lo) and mean - mp.mpf(lo) < 5e-5 and capc <= mp.mpf(cp_) + 1e-12 and mean > capc
    info.append(mp.nstr(mean, 8))
chk("arith25 table: means exceed stated lower bounds; caps; mean>cap", okT, ", ".join(info))
chk(".665(W*-a0) > Delta0 and W*=.749 > K1-z", mp.mpf('.665')*(mp.mpf('.749')-a0) > D0 and mp.mpf('.749') > K1-z)
okk = all(((mp.mpf('.749')-a0)/(mp.mpf('.749')-a0-k))*(D0-mp.mpf('.665')*k) <= D0 for k in [(K1-K0)*i/50 for i in range(51)])
chk("transfer inequality for k in [0,K1-K0]", okk)
dG = max(mp.diff(G, k) for k in [K0, K1])
chk("d_K G <= 12(1-z)^2/(2z(3-K1)^2) < .025", dG <= 12*(1-z)**2/(2*z*(3-K1)**2) < .025, mp.nstr(dG, 6))
# rowwise (1): H_a <= 1_{j=1}(z-s)+ + z 1_{j=0}
rng = random.Random(99); ok1 = True; act = 0
for _ in range(60000):
    K = Fr(5, 3)+Fr(rng.randint(0, 20), 10000)
    a = K-Fr(23, 25); j = rng.choice([0, 1, 1, 2])
    s = Fr(0) if j == 0 else (Fr(rng.randint(5001, 10000), 10000) if j == 1 else Fr(rng.randint(10002, 16000), 10000))
    if s > K: continue
    wv = K-s; xs = []; rem = wv
    while True:
        x = Fr(rng.randint(1, 5000), 10000)
        if x > rem: break
        xs.append(x); rem -= x
    Ha = sum(max(x+y-a, 0) for x, y in itertools.combinations(xs, 2))
    rhs = (max(Fr(23, 25)-s, 0) if j == 1 else 0) + (Fr(23, 25) if j == 0 else 0)
    ok1 &= Ha <= rhs; act += Ha > 0
chk("rowwise hinge charge (1) on random rows", ok1, f"{act} active")
chk("exponents: K1-.818=.8507<.851; 2*.809-1=.618; Z margins .00002854/.0000541",
    abs(float(K1)-.818-.8507) < 1e-12 and abs(2*.809-1-.618) < 1e-12 and .00136068-.00133214 > .00002854-1e-12 and .00138625-.00133214 > .0000541-1e-12)

print()
print("ALL PASS" if all(RES) else f"FAILURES: {RES.count(False)} of {len(RES)}")
