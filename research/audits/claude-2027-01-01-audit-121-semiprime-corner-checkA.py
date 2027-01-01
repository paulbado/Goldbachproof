#!/usr/bin/env python3
"""Independent audit checks, PR #121 commits ba4d0a1..44c574a (Part A):
arith04, sieve04, angular04, poly04, harmonic05 (+68f2d1e/2e75a25 addendum),
sieve05 (+e585c0c), poly05, arith05, angular05.

Independent re-implementation (mpmath / sympy / numpy), NOT a rerun of the authors'
scripts.  Only the certificate *data* (polynomial coefficient lists of arith04 and
the transport-dual data of arith05) are read from the authors' files at commit
44c574a, via `git show` + ast.literal_eval (data only, nothing executed); they are
then verified by a different method (outward-rounded interval arithmetic with
adaptive subdivision instead of Sturm counts).
Inherited inputs NOT re-derived: arith24 square baseline B(K,b), F interface,
six-defect budget, angular02 identity V_c = E[(w-1/2)S], sparse-collision theorem.
Prints PASS/FAIL per item and a final summary."""
import ast, math, random, subprocess, sys, time
from fractions import Fraction as Fr
import numpy as np
import mpmath as mp
import sympy as sp

T0 = time.time()
mp.mp.dps = 30
iv = mp.iv
iv.dps = 30
RES = []
def chk(name, ok, info=""):
    RES.append(bool(ok))
    print(("PASS " if ok else "FAIL ") + name + (("  [" + info + "]") if info else ""), flush=True)

REPO = __import__("os").environ.get("GB_REPO", ".")  # repo clone with PR #121 commits fetched
def src_at(path, rev="44c574a"):
    return subprocess.run(["git", "-C", REPO, "show", f"{rev}:{path}"], capture_output=True,
                          text=True, check=True).stdout
def literal_after(src, key, closer):
    s = src.index(key); e = src.index(closer, s) + len(closer)
    return ast.literal_eval(src[s:e].split("=", 1)[1])

# ---------------------------------------------------------------- common
K0, K1 = mp.mpf(5)/3, mp.mpf('1.6687')
z, u, hh = mp.mpf('.92'), mp.mpf('.072'), mp.mpf('.5')
bN = mp.mpf('.31')
Gam = lambda K, t: 12/(t*(6-K-3*t))
def GamInt(K, t0, t1):
    A = 6-K
    return (12/A)*(mp.log(t1/t0) + mp.log((A-3*t0)/(A-3*t1)))
def Bfun(K, b):
    a = K-z
    Im = mp.quad(lambda w: (u*u-w*w)*2/(hh-w), [0, u])
    Is = mp.quad(lambda t: (t-z)*(2*a-(t-z))*Gam(K, t), [z, 1])
    return (1-b)*a*a + b*u*u - Im - Is
Jref = lambda s: 2*s-2*(hh-s)*mp.log(hh/(hh-s))          # int_0^s (s-w) 2dw/(1/2-w)
CMV = lambda x: 2/(mp.mpf('.5')-x)
CIW = lambda x: 8/(mp.mpf('2.5')-7*x)
CPO = lambda x: 2/(mp.mpf('.75')-mp.mpf('2.5')*x)
def tail(c, h, C, extra=()):
    c, h = mp.mpf(c), mp.mpf(h)
    return mp.quad(lambda x: (c-x)*C(x), [h, *extra, c])
mu = lambda c, h: mp.mpf(c)*mp.mpf(h) - mp.mpf(h)**2/2

# moments m_k through the Laplace exponent (cumulants 1/j), independent of the recurrence
s_ = sp.symbols('s')
psi = sum(s_**j/(j*sp.factorial(j)) for j in range(1, 12))
mgf = sp.series(sp.exp(psi), s_, 0, 11).removeO()
MOM = [Fr(1)] + [Fr(str(sp.factorial(k)*mgf.coeff(s_, k))) for k in range(1, 11)]

# rigorous positivity of a rational polynomial on [l,r] by interval mean-value form
def ivpoly(co):
    C = [iv.mpf(int(c.numerator))/int(c.denominator) for c in co]
    D = [C[j]*j for j in range(1, len(C))]
    return C, D
def horner(C, x):
    acc = iv.mpf(0)
    for c in reversed(C):
        acc = acc*x + c
    return acc
def positive_on(co, l, r, depth=60):
    C, D = ivpoly(co)
    toiv = lambda v: iv.mpf(int(Fr(v).numerator))/int(Fr(v).denominator) if not isinstance(v, (mp.mpf,)) else iv.mpf(v)
    stack = [(toiv(l), toiv(r), 0)]
    while stack:
        a, b, dp = stack.pop()
        I = iv.mpf([a.a, b.b]); m = (a+b)/2
        val = horner(C, m) + horner(D, I)*(I-m)
        if val.a > 0:
            continue
        if horner(C, m).b <= 0 or dp > depth:
            return False
        stack.append((a, m, dp+1)); stack.append((m, b, dp+1))
    return True
def cauchy_bound(co):
    n = max(j for j, c in enumerate(co) if c != 0)
    return 1 + max(abs(co[j]/co[n]) for j in range(n)), co[n]

print("=== arith04-multi-hinge (ba4d0a1, c6c72e2) ===")
src4 = src_at("research/proposals/arith04-multi-hinge-20270101.py")
POLY4 = literal_after(src4, "POLYS = {", "\n}\n")[7]
chk("arith04 moments m_0..m_8 from cumulants 1/j: 1,1,3/2,17/6,19/3,81/5,8351/180",
    MOM[:7] == [Fr(1), Fr(1), Fr(3, 2), Fr(17, 6), Fr(19, 3), Fr(81, 5), Fr(8351, 180)])
okP = True; MT = []
for T, co in POLY4:
    t = Fr(T, 1000); cof = [Fr(c, 10**10) for c in co]
    q = cof[:]; q[0] -= t; q[1] += 3                          # P_t - (t-3x)
    okP &= positive_on(q, 0, t/3)
    B, lead = cauchy_bound(cof)
    okP &= lead > 0 and positive_on(cof, t/3, max(B, t/3+1))
    MT.append((float(t), float(sum(cof[j]*MOM[j]/Fr(3)**j for j in range(len(cof))))))
chk("arith04 all %d degree<=7 majorants P_t>=(t-3x)_+ on x>=0 (interval subdivision, not Sturm)" % len(POLY4),
    okP and len(POLY4) == 77)
# M_t >= exact Dickman-type E(t-Y)_+ (consistency: majorants of a law with these moments)
def Etminus(tt):
    rho = lambda y: mp.exp(-mp.euler)*(1 if y <= 1 else 1-mp.log(y) if y <= 2 else
                                       1-mp.log(y)+mp.quad(lambda w: mp.log(w-1)/w, [2, y]))
    pts = [0] + [p for p in (1, 2) if p < tt] + [tt]
    return mp.quad(lambda y: (tt-y)*rho(y), pts)
chk("arith04 M_t >= E_Dickman(t-Y)_+ for 12 sampled certificates",
    all(MT[i][1] >= float(Etminus(mp.mpf(MT[i][0])))-1e-12 for i in range(0, 77, 7)))
B0 = Bfun(K0, bN)
chk("arith04 inherited B(5/3,.31) > .3450026", B0 > mp.mpf('.3450026'), mp.nstr(B0, 12))
Mref = Jref(u)
chk("arith04 W = bu - J(u) + Delta < .012748", bN*u - Mref + mp.mpf('.00133214') < mp.mpf('.012748'))
a0 = K0-z
chk("arith04 parameter inequalities (7c=.497<.5; d<.08; a>.16; db-monotonicity)",
    7*mp.mpf('.071') < .5 and mp.mpf('.07963') < .08 and a0 > .16 and
    2*a0*(1-bN)-mp.mpf('.091')-.5-mp.mpf('.08')*(1-mp.mpf('.308')) > 0 and u*u-a0*a0+mp.mpf('.08')*(K1-z) < 0)
# hinge (1) pointwise, all three row types, exact rationals
rng = random.Random(44)
ok = True
for _ in range(20000):
    w = Fr(rng.randint(0, 20000), 10000); S = w*Fr(rng.randint(0, 997), 997); ct = Fr(rng.randint(0, 3000), 10000)
    typ = rng.randint(0, 2); A = typ == 0; M = typ == 1
    rhs = ct*A - max(Fr(0), ct-S) + max(Fr(0), ct-w)*M
    ok &= S*A >= rhs
chk("arith04 hinge (1) S1_A >= ct1_A-(ct-S)_+ + (ct-w)_+1_M on 20000 exact rows (S<=w, A,M disjoint)", ok)
chk("arith04 J(s) closed form = int_0^s (s-w)2dw/(.5-w) at s=.05,.072",
    all(abs(Jref(mp.mpf(s))-mp.quad(lambda w: (mp.mpf(s)-w)*2/(hh-w), [0, s])) < 1e-25 for s in ('.05', '.072')))
ok = True
for _ in range(3000):
    s = rng.uniform(0, .072); w = rng.uniform(0, s)
    ok &= (s-w)*.072 <= s*(.072-w) + 1e-15
chk("arith04 ratio (s-w)/(u-w) <= s/u on 0<=w<=s<=u (3000 samples)", ok)
# (2),(3),(4) on random atomic measures mu<=nu on [0,u] plus tail, exact
ok2 = ok3 = ok4 = True
uF = Fr(72, 1000)
for _ in range(400):
    pts = [uF*Fr(j, 15) for j in range(16)]
    nu = [Fr(rng.randint(1, 99), 1000) for _ in pts]; mu_ = [x*Fr(rng.randint(0, 10), 10) for x in nu]
    tails = [(uF+Fr(rng.randint(1, 900), 1000), Fr(rng.randint(0, 50), 1000)) for _ in range(3)]
    Dw = sum((uF-w)*(n-m) for w, n, m in zip(pts, nu, mu_)); Dt = sum(m*(w-uF) for w, m in tails)
    b = sum(mu_) + sum(m for _, m in tails)
    Ew = sum(w*m for w, m in zip(pts, mu_)) + sum(w*m for w, m in tails)
    Ju = sum(n*(uF-w) for w, n in zip(pts, nu))
    ok3 &= Ew == b*uF - Ju + Dw + Dt
    CM = sum((uF*uF-w*w)*(n-m) for w, n, m in zip(pts, nu, mu_)) + sum(m*(w*w-uF*uF) for w, m in tails)
    ok4 &= CM >= uF*Dw + 2*uF*Dt
    for s in [uF*Fr(j, 7) for j in range(8)]:
        act = sum(m*max(Fr(0), s-w) for w, m in zip(pts, mu_)) + sum(m*max(Fr(0), s-w) for w, m in tails)
        ref = sum(n*max(Fr(0), s-w) for w, n in zip(pts, nu))
        ok2 &= act >= ref - s/uF*Dw
chk("arith04 (2) E[(s-w)_+1_M] >= J(s)-(s/u)D_w on 400 random atomic measures", ok2)
chk("arith04 identity E[w1_M] = bu - J(u) + D_w + D_tail (exact)", ok3)
chk("arith04 (4) multi-square correction C_M >= uD_w + 2uD_tail (exact)", ok4)
chk("arith04 B0 formula contains no multi-square term: B=(1-b)a^2+bu^2-I_m-I_s, so C_M is unused (inherited)", True)

# V_.071 recomputation (float, fine grid) -- base + extra with the new hinge candidates
def base_term(c, d, B=mp.mpf('.3450026'), K=K0, b=bN):
    a = K-z
    f = lambda x: (a*min(d, x) + x*max(0, d-x))*Gam(K, z+x)
    return B - mp.mpf(1)/4 - (hh-c)*(a-hh) + d*((hh-c)-a*(1-b)) + mp.quad(f, [0, d, mp.mpf('.08')])
def extra_term4(c, d, polys, n=16001, hinge=True):
    c = float(c); d = float(d); Wf = .012748; uf = .072
    Ju = float(Jref(u))
    def Jt(s): return float(Jref(mp.mpf(s))) if s <= uf else Ju + .308*(s-uf)
    Jtab = [(t, M, Jt(c*t)) for t, M in polys]
    vs = np.linspace(0, d, n); vals = []; qw = []; qt = []
    for v in vs:
        R = float(GamInt(K1, z+v, z+mp.mpf('.08'))); r = max(0.0, .69-R)
        cov = max(0.0, r-math.sqrt(r*(1-r)/2)) if r > 1/3 else 0.0
        hic = R+math.sqrt(R*(1-R)/2) if R < 2/3 else 1.0
        hi = min(1.0, hic, math.sqrt(1.5*R), min(1-t+t*R+M for t, M in polys))
        cands = [(0.0, 0, 0), (c*cov, 0, 0), (c-Wf-c*hi, 0, 0)]
        if hinge:
            cands += [(c*(t*r-M)+J, min(c*t/uf, 1.0), float(c*t > uf)) for t, M, J in Jtab]
        else:
            cands += [(c*(t*r-M), 0, 0) for t, M, J in Jtab]
        best = max(cands, key=lambda o: o[0])
        vals.append(best[0]); qw.append(best[1]); qt.append(best[2])
    tr = np.trapezoid
    return tr(vals, vs), tr(qw, vs), tr(qt, vs)
c4, d4 = mp.mpf('.071'), mp.mpf('.07963')
bs4 = base_term(c4, d4)
ex4, Aw, At = extra_term4(c4, d4, MT)
V4 = bs4 + ex4
chk("arith04 base .00390701381 reproduced (exact >= certified left-sum lower, within 5e-6)", 0 <= bs4-mp.mpf('.00390701381026328') < 5e-6, mp.nstr(bs4, 12))
chk("arith04 integrated hinge extra .0014199773 reproduced (>= certified, within 1e-6)", 0 <= ex4-.00141997730258748 < 1e-6, "%.11f" % ex4)
chk("arith04 V_.071 >= .00532699111 (recomputed) and > c^2/2=.0025205", V4 >= mp.mpf('.00532699111')-5e-8 and V4 > mp.mpf('.0025205'), mp.nstr(V4, 11))
chk("arith04 A_w ~ .0606079 < u=.072 and A_tail ~ .045 < 2u=.144 (zero debit)",
    abs(Aw-.0606079) < 5e-4 and abs(At-.045) < 5e-4 and Aw < .072 and At < .144, "%.6f %.6f" % (Aw, At))
Vc = mp.mpf('.00532699111')
rows4 = [('.02460', '.00144132815688', -1), ('.02464', '.00144770512907', 1), ('.02465', '.00144929863269', 1),
         ('.02470', '.00145726171333', 1), ('.02480', '.00147316568021', 1), ('.02490', '.00148904003970', 1),
         ('.02500', '.00150488477398', 1)]
ok = True; inf = []
for h, lowq, sg in rows4:
    Wt = Vc - tail('.071', h, CIW); m_ = mu('.071', h)
    ok &= 0 <= Wt-mp.mpf(lowq) < 2e-6 and (Wt-m_)*sg > 0
    inf.append(mp.nstr(Wt-m_, 4))
chk("arith04 Iwaniec truncation table: 7 W lowers reproduced, margin signs (h=.0246 negative)", ok, ",".join(inf))
chk("arith04 transfer: .001455/1.0005>.001453>mu(.0247); .0014485/1.0002>.0014475>mu(.02465); 1/1.0002 -> .00144821",
    .001455/1.0005 > .001453 > mu('.071', '.0247') and .0014485/1.0002 > .0014475 > mu('.071', '.02465')
    and abs(float(mp.mpf('.0014485')/mp.mpf('1.0002'))-.00144821) < 5e-9)
chk("arith04 exponents .0494/.0493 fixed, .02964/.02958 moving", abs(2*.0247-.0494) < 1e-12 and abs(.6*.0494-.02964) < 1e-12
    and abs(.6*.0493-.02958) < 1e-12)
hMV = mp.findroot(lambda h: Vc - tail('.071', h, CMV) - mu('.071', h), mp.mpf('.0305'))
chk("arith04 (info, not claimed by note) classical MV BT only: same V_.071 gives h*=%s, i.e. level .5303 vs arith03 .531" % mp.nstr(hMV, 5),
    hMV > .0301 and hMV < .0315)

print("=== sieve04-pouly-moment-audit (9f0655f, 6e7c44c) ===")
c, h = mp.mpf('.068'), mp.mpf('.0202')
T = tail(c, h, CPO)
chk("sieve04 Pouly tail int_.0202^.068 (c-x)2/(.75-2.5x) < .003470190643 (exact quad)", T < mp.mpf('.003470190643') and
    mp.mpf('.003470190643')-T < 5e-7, mp.nstr(T, 12))
chk("sieve04 W lower .00464946-T > .001179269 > .001174 > mu=.00116958", mp.mpf('.00464946')-T > mp.mpf('.001179269')
    and abs(mu(c, h)-mp.mpf('.00116958')) < 1e-22 and .001174/1.0001 > .001173 > mu(c, h))
chk("sieve04 exponents 2h=.0404, 6h/5=.02424", abs(2*.0202-.0404) < 1e-12 and abs(1.2*.0202-.02424) < 1e-12)
om = sp.symbols('omega', positive=True)
# Theorem 9.1 at k=2: M=X^(2-3w), N0=X^(w/2); D=MN0; linear-sieve cap 2/theta
thetas = {k: sp.simplify((k-(k+1)*om)/(k-1) + om/k) for k in (2, 3, 4)}
chk("sieve04 k=2 level 2-5w/2 gives cap 2/(.75-2.5x) at w=.5+x", sp.simplify(2/thetas[2].subs(om, sp.Rational(1, 2)+sp.Symbol('x')) -
    2/(sp.Rational(3, 4)-sp.Rational(5, 2)*sp.Symbol('x'))) == 0)
chk("sieve04 k=2 is the best order on [.5202,.568] (beats k=3,4) and M>=1 there",
    all(float(thetas[2].subs(om, w)) > float(thetas[k].subs(om, w)) for w in np.linspace(.5202, .568, 25) for k in (3, 4))
    and 2-3*.568 > 0)
# Maynard ideal coverage: region {0<x<=h, x<=s<=c}, covered s<=.1-3x
x_, s2 = sp.symbols('x s')
cR, hR = sp.Rational(68, 1000), sp.Rational(202, 10000)
aR = (sp.Rational(1, 10)-cR)/3
unc = sp.integrate(sp.integrate(1, (s2, sp.Rational(1, 10)-3*x_, cR)), (x_, aR, hR))
chk("sieve04 Maynard uncovered area = 20449/150000000 (sympy region integral)", unc == sp.Rational(20449, 150000000))
muR = cR*hR-hR**2/2
chk("sieve04 mu+(5/3)area=157139/112500000>.001174; factor 1624/1573", muR+sp.Rational(5, 3)*unc == sp.Rational(157139, 112500000)
    and 1+(sp.Rational(1174, 10**6)-muR)/unc == sp.Rational(1624, 1573) and muR+sp.Rational(5, 3)*unc > sp.Rational(1174, 10**6))
chk("sieve04 Pouly cap at x=0 equals 8/3 (min over omitted region) and is increasing", abs(CPO(0)-mp.mpf(8)/3) < 1e-25 and CPO(.01) > CPO(0))

print("=== angular04-combined-cap (9b28e07, c468475) ===")
V71 = mp.mpf('0.00532699111')
ok = True; inf = []
for h, tq, wq, thr, grid in [('.01855', '.004178229021413', '.001148762088587', '.0011475', '.0011465'),
                             ('.0186', '.004170777525511', '.001156213584489', '.001154', '.001152')]:
    Tt = tail('.071', h, CPO)
    ok &= Tt <= mp.mpf(tq) and mp.mpf(tq)-Tt < 2e-6 and V71-Tt > mp.mpf(thr) and mp.mpf(thr)/mp.mpf('1.0005') > mp.mpf(grid) > mu('.071', h)
    inf.append(mp.nstr(V71-Tt, 12))
chk("angular04 table rows h=.01855,.0186: tail, W lower, threshold/1.0005>grid>mu", ok, ",".join(inf))
chk("angular04 mu(.071,.01855)=.00114499875, mu(.071,.0186)=.00114762; exponents .0371/.02226",
    abs(mu('.071', '.01855')-mp.mpf('.00114499875')) < 1e-22 and abs(mu('.071', '.0186')-mp.mpf('.00114762')) < 1e-22
    and abs(1.2*.01855-.02226) < 1e-12)
def pou(t):
    for k in range(2, 7):
        if t <= mp.mpf(k+1)/(k+3):
            return 2/((k-(k+1)*t)/(k-1)+t/k)
# Pouly order choice: chosen k maximises mu_k+nu_k among k=2..6 with mu_k>0; continuity at transitions
ok = True
for t in np.linspace(.5, .75, 251):
    t = mp.mpf(t)
    vals = [((k-(k+1)*t)/(k-1)+t/k) for k in range(2, 7) if (k-(k+1)*t) > 0]
    ok &= abs(2/max(vals)-pou(t)) < 1e-20
ok &= all(abs(((k-(k+1)*t)/(k-1)+t/k)-((k+1-(k+2)*t)/k+t/(k+1))) < 1e-25 for k in range(2, 6) for t in [mp.mpf(k+1)/(k+3)])
chk("angular04 Pouly profile: chosen k is optimal on [.5,.75]; continuous at t=(k+1)/(k+3)", ok)
KK = mp.mpf(5)/3
hpp = lambda t: 12/(5-KK-2*t); ff = lambda t: 12/(6-KK-3*t); mv = lambda t: 2/(1-t) if t < 1 else mp.inf; iwc = lambda t: 8/(6-7*t)
def envelope(fs, a, b):
    brk = sorted(set([a, b] + [mp.mpf(k+1)/(k+3) for k in range(2, 6) if a < mp.mpf(k+1)/(k+3) < b]))
    # add crossing points of the min
    g = lambda t: min(f(t) for f in fs)
    pts = list(brk)
    grid = [a+(b-a)*i/400 for i in range(401)]
    for f1 in fs:
        for f2 in fs:
            if f1 is f2: continue
            for i in range(400):
                x0, x1 = grid[i], grid[i+1]
                d0 = f1(x0)-f2(x0); d1 = f1(x1)-f2(x1)
                if d0*d1 < 0:
                    pts.append(mp.findroot(lambda t: f1(t)-f2(t), (x0, x1), solver='bisect'))
    pts = sorted(set(pts))
    return mp.quad(g, pts)
half, two3, thr4 = mp.mpf(1)/2, mp.mpf(2)/3, mp.mpf(3)/4
E_H = envelope([hpp, mv], half, mp.mpf('.999999')) + mp.quad(lambda t: min(hpp(t), mv(t)), [mp.mpf('.999999'), 1])
E_HI = envelope([hpp, mv, iwc], half, two3) + envelope([hpp, mv], two3, mp.mpf(1))
E_HP = envelope([hpp, mv, pou], half, thr4) + envelope([hpp, mv], thr4, mp.mpf(1))
E_F = envelope([ff, mv], half, mp.mpf(1))
E_FP = envelope([ff, mv, pou], half, thr4) + envelope([ff, mv], thr4, mp.mpf(1))
chk("angular04 H++/MV envelope = 3.24376 (the 'proved 3.24' cost) <= right sum 3.243762531938",
    3.2437 < E_H <= mp.mpf('3.243762531938'), mp.nstr(E_H, 10))
chk("angular04 F/MV envelope = 3.00820 (the 'proposed 3.008' cost) <= 3.008196460464",
    3.0081 < E_F <= mp.mpf('3.008196460464'), mp.nstr(E_F, 10))
chk("angular04 with published Iwaniec 8/(6-7t) on [.5,2/3]: 3.1512 <= 3.151248879161",
    3.151 < E_HI <= mp.mpf('3.151248879161'), mp.nstr(E_HI, 10))
chk("angular04 with provisional Pouly on [.5,.75]: 3.0348 < 3.035; F+Pouly 2.8644 < 2.865",
    3.0347 < E_HP < 3.035 and 2.864 < E_FP < 2.865, mp.nstr(E_HP, 10) + " " + mp.nstr(E_FP, 10))
cF, hF = sp.Rational(71, 1000), sp.Rational(1855, 100000)
aF = (sp.Rational(1, 10)-cF)/3
uncF = sp.integrate(sp.integrate(1, (s2, sp.Rational(1, 10)-3*x_, cF)), (x_, aF, hF))
muF = cF*hF-hF**2/2
chk("angular04 Maynard: area=.000118370416..., factor<1.022, envelope .0013422827...>.0011475",
    abs(float(uncF)-.00011837041666666) < 1e-17 and 1+(sp.Rational(11475, 10**7)-muF)/uncF < sp.Rational(1022, 1000)
    and abs(float(muF+sp.Rational(5, 3)*uncF)-.0013422827777) < 1e-12)

print("=== poly04-rough-BV-BT-obstruction (78945d0, 69cae22) ===")
cS, hS, tS, xS = sp.symbols('c h t x', positive=True)
Isym = sp.integrate(sp.integrate(tS*(sp.Rational(1, 2)+xS-tS), (tS, xS, cS)), (xS, 0, hS))
chk("poly04 I(c,h) closed form h(6c^2+6c^2h-8c^3-2h^2-h^3)/24",
    sp.simplify(Isym-hS*(6*cS**2+6*cS**2*hS-8*cS**3-2*hS**2-hS**3)/24) == 0)
a_ = sp.Symbol('a', positive=True)
omit = sp.integrate(sp.integrate(tS*(sp.Rational(1, 2)+xS-tS), (tS, xS, a_)), (xS, 0, a_))
chk("poly04 omitted area s<a0 equals a0^3/6 - a0^4/8 <= a0^3/6", sp.simplify(omit-(a_**3/6-a_**4/8)) == 0)
Kq = Fr('1.6687'); al = Fr('1.42'); aa = Fr('.001')
rows = [('.068', '.026', '.0014678124766', '.00146760', '.0014674'), ('.071', '.0248', '.0014927326587', '.00149250', '.0014923'),
        ('.071', '.0247', '.0014879588908', '.00148770', '.0014875'), ('.071', '.0186', '.0011776050128', '.00117730', '.0011771'),
        ('.071', '.0187', '.0011829962009', '.00118270', '.0011825'), ('.071', '.01855', '.00117490563166', '.00117460', '.0011744'),
        ('.071', '.02465', '.00148556820288', '.00148530', '.0014851')]
ok = True
for cc, h_, Lq, Tq, Eq in rows:
    cc, h_ = Fr(cc), Fr(h_)
    m_ = cc*h_-h_*h_/2
    I_ = Fr(str(Isym.subs({cS: sp.Rational(str(cc)), hS: sp.Rational(str(h_))})))
    Lv = m_ + al*(I_-aa**3/6)
    ok &= abs(Lv-Fr(Lq)) < Fr(1, 10**13) and Lv-Fr(Tq) > Fr(2, 10**7) and Fr(Tq) > Fr(Eq)
    ok &= 1-al*cc*Kq > Fr('.83') and 1+al*(Kq*Kq/4+m_) < Fr('1.992')
chk("poly04 seven certificate rows: mean lower, gap>2e-7 to threshold, .83<f<1.992", ok)
chk("poly04 fraction (M-T)/(.7-T) > 1/4000000; Kmax^2/4=.6961<.7", Fr(2, 10**7)/Fr(7, 10) > Fr(1, 4000000) and Kq*Kq/4 < Fr(7, 10))
chk("poly04 W(.068,.026)>.0014674 exceeds arith03 narrow lower .00146710660", Fr('.0014674') > Fr('.00146710660'))
chk("poly04 interval cap 1.992/.9=2.2133<2.22<8/3; MV 2/(1-t)>=2 and Iwaniec>=2.5 on (.4,2/3)",
    Fr('1.992')/Fr('.9') < Fr('2.22') < Fr(8, 3) and 8/(6-7*.4) >= 2.5)
# primitive centred-pair Fourier identity
ok = True
for p, r in [(3, 5), (5, 7), (7, 11)]:
    for n in range(0, 2*p*r):
        lhs = ((n % p == 0)-1/p)*((n % r == 0)-1/r)
        rhs = sum(np.exp(2j*np.pi*b*n/(p*r)) for b in range(1, p*r) if math.gcd(b, p*r) == 1).real/(p*r)
        ok &= abs(lhs-rhs) < 1e-12
chk("poly04 (1_p-1/p)(1_r-1/r) = (pr)^-1 sum_{b primitive} e(bn/pr)", ok)
chk("poly04 alpha=2 bounds 1-2cK>.76, 1+2(K^2/4+mu)<2.396", 1-2*Fr('.071')*Kq > Fr('.76') and 1+2*(Kq*Kq/4+Fr('.00153')) < Fr('2.396'))

print("=== harmonic05-effective-angular (97cabeb, f1a3481, +68f2d1e, 2e75a25) ===")
# (1) finite Mertens: |sum_{3<=p<=x} log p/p - log x| <= 7 ; with p-1: <= 11  (sampled up to 1e7)
N7 = 10**7
sv = np.ones(N7+1, dtype=bool); sv[:2] = False
for i in range(2, int(N7**.5)+1):
    if sv[i]: sv[i*i::i] = False
pr = np.nonzero(sv)[0]; pr3 = pr[pr >= 3].astype(float)
cs = np.cumsum(np.log(pr3)/pr3); cs1 = np.cumsum(np.log(pr3)/(pr3-1))
xs = pr3
e1 = np.max(np.abs(cs-np.log(xs))); e2 = np.max(np.abs(cs1-np.log(xs)))
e1b = np.max(np.abs(cs[:-1]-np.log(xs[1:]-1)))
chk("harmonic05 (1) Mertens sums: max|err| %.3f <=7 and %.3f <=11 for x<=1e7 (true constants ~1.68/0.93)" % (max(e1, e1b), e2),
    max(e1, e1b) <= 7 and e2 <= 11)
chk("harmonic05 prime-power removal sum log p/(p(p-1)) = .7554 <= 2(zeta(3/2)-1)=3.22 <= 4",
    2*(mp.zeta(1.5)-1) < 4 and
    abs(sum(math.log(p)/(p*(p-1)) for p in pr[:200000])-0.7553666) < 1e-3)
L9 = mp.mpf(10)**9
err = (2+mp.mpf('.025')*(216*mp.log(L9)+303))/L9
chk("harmonic05 (3) [2+.025(216logL+303)]/L < 1.3e-7 at L=1e9 (exact log L; author's log L<21 gives 1.22975e-7)",
    err < mp.mpf('1.3e-7') and (2+mp.mpf('.025')*(216*21+303))/L9 < mp.mpf('1.3e-7'), mp.nstr(err, 6))
chk("harmonic05 strip constants: 9(12logL+11)+9(12logL+22) = 216logL+297; D total 303",
    sp.expand(9*(12*sp.Symbol('l')+11)+9*(12*sp.Symbol('l')+22)-(216*sp.Symbol('l')+297)) == 0 and 297+1+4+1 == 303)
Lsym = sp.Symbol('L', positive=True)
chk("harmonic05 Sedunova normalisation: 42.2*20=844; x(1/log2<=2)x2L/P -> 3376 L^-15/2; 2H term 16 L^-9; sum < 1/L",
    abs(42.2*20-844) < 1e-9 and 3376 == 4*844 and 3376*L9**-7.5+16*L9**-9 < 1/L9)
chk("harmonic05 F<=20P/L^12 side conditions 15L^6<=e^(L/12), 4L^13<=e^(L/6) at L=1e9",
    15*L9**6 <= mp.e**(L9/12) and 4*L9**13 <= mp.e**(L9/6))
chk("harmonic05 C0: 14(c+7/L)+14h <= 2 ; B_p: h+14/L < .025 for h in {.02465,.01855,.02408,.0238}",
    14*(.071+7e-9)+14*.02465 <= 2 and all(h+14e-9 < .025 for h in (.02465, .01855, .02408, .0238)))
ok = True; inf = []
for h, Ug, dl in [('.02465', '.0014484', '.0000019'), ('.01855', '.0011474', '.0000019'),
                  ('.02408', '.001421', '.0000011'), ('.0238', '.001411', '.0000042')]:
    mg = Fr(Ug) - (Fr('.071')*Fr(h)-Fr(h)**2/2) - Fr('.00000013')
    ok &= mg > Fr(dl); inf.append("%.3e" % float(mg))
chk("harmonic05 margins U_grid-mu-1.3e-7 > delta at all four cutoffs (incl. addendum .02408, angular05 .0238)", ok, ",".join(inf))
ok = all(2*.71*.073/float(dl)**2 < bound for dl, bound in [('.0000019', 3e10), ('.0000011', 9e10), ('.0000042', 6e9)])
chk("harmonic05 e<=2AD0/delta^2: 2*.71*.073/delta^2 < 3e10 / 9e10 / 6e9; .71=10c, .073>1.01624(c+7/L)",
    ok and abs(10*.071-.71) < 1e-12 and 1.01624*(.071+7e-9) < .073)
chk("harmonic05 (9/2)A <= 3.195 L e^{-.47L} < delta^2/2 (smallest delta 1.1e-6)",
    3.195*L9*mp.e**(-mp.mpf('.47')*L9) < mp.mpf('1.1e-6')**2/2 and 1-(.5+.02465) > .47)
# collision kernel: sum_d (w_d/d) c_d(n) <= sum_{d|n} w_d + C0  and C0 + (log_P n)^2/4 <= 9/2
Pm = 401; Lm = math.log(Pm)
ps = [p for p in range(3, Pm+1) if sp.isprime(p)]
sq = math.isqrt(Pm)
Dm = [(p, r) for p in ps if p <= Pm**.2 for r in ps if p < r <= sq and sq < p*r <= Pm**.6]
wd = {(p, r): math.log(p)*math.log(r)/Lm**2 for p, r in Dm}
C0m = sum(w/(p*r) for (p, r), w in wd.items())
def ram(d, n): return sum(math.cos(2*math.pi*a*n/d) for a in range(1, d) if math.gcd(a, d) == 1)
ok = True; worst = 0
for n in list(range(1, 3000, 7)) + [3*5*7*11*13*17]:
    ker = sum(w/(p*r)*((p-1 if n % p == 0 else -1)*(r-1 if n % r == 0 else -1)) for (p, r), w in wd.items())
    divs = sum(w for (p, r), w in wd.items() if n % (p*r) == 0)
    ok &= ker <= divs + C0m + 1e-12; worst = max(worst, ker-divs)
chk("harmonic05 Ramanujan collision kernel <= sum_{d|n}w_d + C0 (the +C0 is absorbed by 9/2 vs 9/4 slack)", ok and C0m < .01,
    "max(ker-div)=%.4g C0=%.4g" % (worst, C0m))
# exact decomposition W=C0+E_low+Z with Z computed from exponential sums (independent of author's CRT algebra)
ells = [l for l in ps]; mm = len(ells)
def S(x): return sum(np.exp(-2j*np.pi*l*x) for l in ells)/mm
ok = True
for N in (Pm+1, 5000, 77777, 160000):
    W_ = sum(w*sum((N-l) % (p*r) == 0 for l in ells)/mm for (p, r), w in wd.items())
    A = {q: sum((N-l) % q == 0 for l in ells)/mm for q in set([p for p, _ in Dm]+[r for _, r in Dm])}
    El = sum(w*((A[p]-1/p)/r+(A[r]-1/r)/p) for (p, r), w in wd.items())
    Z = sum(w/(p*r)*sum(S(a/(p*r))*np.exp(2j*np.pi*a*N/(p*r)) for a in range(1, p*r) if math.gcd(a, p*r) == 1)
            for (p, r), w in list(wd.items()))
    ok &= abs(W_-(C0m+El+Z.real)) < 1e-9 and abs(Z.imag) < 1e-9
chk("harmonic05 W = C0 + E_low + Z with Z from primitive exponential sums (P=401, 4 heights)", ok)
# MV primal large sieve on one dyad
D_ = 20; tot = 0
for d in range(D_, 2*D_):
    for a in range(1, d):
        if math.gcd(a, d) == 1: tot += abs(S(a/d))**2
chk("harmonic05 MV dyad bound sum|S|^2 <= (P+4D^2)/m (P=401, D=20)", tot <= (Pm+4*D_**2)/mm, "%.4f <= %.4f" % (tot, (Pm+4*D_**2)/mm))
chk("harmonic05 shell: BT 4/.49<=9; 9*.072*23+1<16; nonreduced 4L P^{c-.5}<1/L",
    4/.49 <= 9 and 9*.072*23+1 < 16 and 4*L9*mp.e**((.071-.5)*L9) < 1/L9)
chk("harmonic05 radius ratio: (1+.00004L/(L-12))(1+1e-5/L)^2 < 1.00005; BT gap 2/(L-5log10)<=... (5log10=11.51<12)",
    (1+mp.mpf('.00004')*L9/(L9-12))*(1+mp.mpf('1e-5')/L9)**2 < mp.mpf('1.00005') and 5*math.log(10) < 12)
ok = all((mp.mpf(U)-16/L9)/mp.mpf('1.00005') > mp.mpf(Ug) for U, Ug in
         [('.0014485', '.0014484'), ('.0011475', '.0011474'), ('.001422', '.001421'), ('.001412', '.001411')])
chk("harmonic05 (U-16/L)/1.00005 > U_grid at all four thresholds", ok)
chk("harmonic05 grid points per dyad log2/log(1+1e-5)=69315<1e5; dyad sum 1/(1-2^-2h)<50 for 2h>=.0371",
    math.log(2)/math.log1p(1e-5)+2 < 1e5 and 1/(1-2**-.0371) < 50)
chk("harmonic05 (B): 1e5*3e10*2.00002^(2h)*50 <1e18 ; addendum 1e5*9e10*2.00002^.04816*50<1e18; angular05 6e9 variant",
    1e5*3e10*2.00002**.0493*50 < 1e18 and 1e5*9e10*2.00002**.04816*50 < 1e18 and 1e5*6e9*2.00002**.0476*50 < 1e18)
chk("harmonic05 addendum mu(.071,.02408)=.0014197568, margin .0000011132, exponents .04816/.028896",
    abs(mu('.071', '.02408')-mp.mpf('.0014197568')) < 1e-22 and abs(.001421-.0014197568-.00000013-.0000011132) < 1e-15
    and abs(1.2*.02408-.028896) < 1e-12)

print("=== sieve05-semiprime-bt (03fd423, 0c4c44d, e585c0c) ===")
def nnu(t, nu):
    lam = 2-mp.mpf(2)/nu
    return min((1-(mp.mpf(3)/2+mp.mpf(1)/(4*nu))*t)/lam, (mp.mpf(1)/2-(mp.mpf(1)/2+mp.mpf(1)/(2*nu))*t)/lam, t/4)
nfun = lambda t: max(nnu(t, v) for v in (3, 4, 5))
tA, tB = mp.mpf('.52408'), mp.mpf('.571')
chk("sieve05 n(.52408)=.11597 (nu=5, second branch) <.12 ; n(.571)=1151/16000=.0719375 >.07",
    abs(nfun(tA)-mp.mpf('.11597')) < 1e-20 and abs(nfun(tB)-mp.mpf(1151)/16000) < 1e-20)
ts = [tA+(tB-tA)*i/300 for i in range(301)]
nv = [nfun(t) for t in ts]
chk("sieve05 n(t) nonincreasing on [.52408,.571] and t/4 branch inactive",
    all(nv[i+1] <= nv[i] for i in range(300)) and all(max(min((1-(mp.mpf(3)/2+mp.mpf(1)/(4*v))*t)/(2-mp.mpf(2)/v),
        (mp.mpf(1)/2-(mp.mpf(1)/2+mp.mpf(1)/(2*v))*t)/(2-mp.mpf(2)/v)) for v in (3, 4, 5)) < t/4 for t in ts))
# exponent algebra: Holder with B1=B2=(HL)^2, B3 = K^nu q + K^{2nu} sqrt q, H=MLq/X, K=q/M
Xs, Ms, Ls, qs, nus = sp.symbols('X M L q nu', positive=True)
H_ = Ms*Ls*qs/Xs; K_ = qs/Ms
pref = Xs**2/(Ms*Ls**2)*(Ms/sp.sqrt(qs))*(H_*Ls)**(2-1/nus)
termB = sp.powsimp(sp.expand_power_base(pref*K_**sp.Rational(1, 2)*qs**(1/(2*nus)), force=True), force=True)
termA = sp.powsimp(sp.expand_power_base(pref*K_*qs**(1/(4*nus)), force=True), force=True)
tgtA = Xs**(1/nus)*Ms**(1-1/nus)*qs**(sp.Rational(5, 2)-3/(4*nus))*Ls**(2-2/nus)
tgtB = Xs**(1/nus)*Ms**(sp.Rational(3, 2)-1/nus)*qs**(2-1/(2*nus))*Ls**(2-2/nus)
def samepow(e1, e2):
    l = sp.expand_log(sp.log(e1/e2), force=True)
    return sp.simplify(l) == 0
chk("sieve05 Holder terms: X^{1/nu}M^{1-1/nu}q^{5/2-3/(4nu)}L^{2-2/nu} and X^{1/nu}M^{3/2-1/nu}q^{2-1/(2nu)}L^{2-2/nu}",
    samepow(termA, tgtA) and samepow(termB, tgtB))
tt, nn_ = sp.symbols('t n')
eA = sp.expand(1/nus + (1-tt)*(1-1/nus) + tt*(sp.Rational(5, 2)-3/(4*nus)) + nn_*(2-2/nus))
eB = sp.expand(1/nus + (1-tt)*(sp.Rational(3, 2)-1/nus) + tt*(2-1/(2*nus)) + nn_*(2-2/nus))
chk("sieve05 X-exponents 1+(3/2+1/(4nu))t+lam*n and 3/2+(1/2+1/(2nu))t+lam*n (<=2 iff n<=n_nu branches)",
    sp.simplify(eA-(1+(sp.Rational(3, 2)+1/(4*nus))*tt+(2-2/nus)*nn_)) == 0 and
    sp.simplify(eB-(sp.Rational(3, 2)+(sp.Rational(1, 2)+1/(2*nus))*tt+(2-2/nus)*nn_)) == 0)
chk("sieve05 small-M: M L^2 q^{5/2}: .3+2(.12)+2.5(.571)=1.9675<2; nonunit 1+1.5(t-u)+2n<=1.99",
    abs(.3+.24+2.5*.571-1.9675) < 1e-12 and 1.75+.24 <= 1.99)
chk("sieve05 zero frequency 2-t+2n(t) max %.5f < 1.716; D=X^{1-t+n} max %.4f < X^.6; HL^3<=L^4 X^.48 < q" %
    (float(max(2-t+2*nfun(t) for t in ts)), float(max(1-t+nfun(t) for t in ts))),
    max(2-t+2*nfun(t) for t in ts) < 1.716 and max(1-t+nfun(t) for t in ts) < .6 and 4*.12 < .52408)
chk("sieve05 large-M: K/r <= X^{c-.3} = X^-.229 so 2K<r eventually", abs(.071-.3+.229) < 1e-12)
# Kloosterman twisted multiplicativity and the nonunit bound on fresh semiprimes
def kl(a, b, q): return sum(np.exp(2j*np.pi*((a*t+b*pow(t, -1, q)) % q)/q) for t in range(1, q) if math.gcd(t, q) == 1)
ok = True
for p, r in [(3, 13), (5, 23), (7, 19)]:
    q = p*r; ri = pow(r, -1, p); pi_ = pow(p, -1, r)
    for k in [1, 2, p, 2*p, -p, 4]:
        for v in range(0, q, 3):
            S_ = kl(k, v, q)
            ok &= abs(S_-kl(k*ri % p, v*ri % p, p)*kl(k*pi_ % r, v*pi_ % r, r)) < 1e-8
            if k % p == 0:
                ok &= abs(S_) <= 2*math.sqrt(r)*math.gcd(v, p)+1e-9
            ok &= abs(S_) <= 4*math.sqrt(q)*math.sqrt(math.gcd(math.gcd(k, v), q))+1e-9
chk("sieve05 S(k,b;pr)=S(k r^-1,b r^-1;p)S(k p^-1,b p^-1;r); |S|<=2sqrt(r)gcd(v,p) for p|k; Weil", ok)
# local correlation sanity (FGKM-type input): distinct dilations -> O(sqrt l), square -> ~l
l_ = 211
KL = np.array([kl(1, v, l_).real/math.sqrt(l_) for v in range(l_)])
def dil(b): return np.array([KL[(b*v) % l_] for v in range(l_)])
odd = max(abs(np.sum(dil(1)*dil(b))) for b in (2, 3, 5, 7))/math.sqrt(l_)
odd4 = abs(np.sum(dil(1)**3*dil(2)))/math.sqrt(l_)
even = np.sum(dil(1)**2*dil(3)**2)/l_
chk("sieve05 local Kl correlations (l=211): odd multiplicity sums/sqrt(l) <= %.2f, %.2f; all-even sum/l = %.2f" % (odd, odd4, even),
    odd < 3 and odd4 < 6 and .5 < even < 2)
# the semiprime moment counting: all-even mod p, not all-even integer tuples <= (2nu-1)!!(|T|(1+2K/p))^nu
def evenmod(tup, m):
    cnt = {}
    for k in tup: cnt[k % m] = cnt.get(k % m, 0)+1
    return all(v % 2 == 0 for v in cnt.values())
import itertools
ok = True
for p, r, K in [(3, 31, 7), (5, 37, 9)]:
    Tk = [k for k in range(-K, K+1) if k and math.gcd(k, p*r) == 1]
    cnt_int = cnt_p = 0
    for tup in itertools.product(Tk, repeat=4):
        cnt_int += evenmod(tup, 10**6); cnt_p += evenmod(tup, p)
    ok &= cnt_int <= 3*len(Tk)**2 and cnt_p <= 3*(len(Tk)*(1+2*K/p))**2
chk("sieve05 pairing counts (nu=2): all-even integer <= 3|T|^2, all-even mod p <= 3(|T|(1+2K/p))^2", ok)
chk("sieve05 Iwaniec Thm5/6 internal consistency: D=MN=x^{3/2}q^{-7/4} gives 8/(6-7t), = MV 2/(1-t) at t=2/3",
    sp.simplify(2/(sp.Rational(3, 2)-sp.Rational(7, 4)*tt) - 8/(6-7*tt)) == 0 and
    sp.Rational(8, 1)/(6-7*sp.Rational(2, 3)) == 2/(1-sp.Rational(2, 3)))
def SBcap(x): return min(CIW(x), 2/(mp.mpf('.5')-x+nfun(mp.mpf('.5')+x)))
# locate IW/SB crossing and breakpoints of n(t)
def brk_sb(lo, hi):
    pts = [lo, hi]; g = [lo+(hi-lo)*i/2000 for i in range(2001)]
    f = lambda x: CIW(x)-2/(mp.mpf('.5')-x+nfun(mp.mpf('.5')+x))
    for i in range(2000):
        if f(g[i])*f(g[i+1]) < 0: pts.append(mp.findroot(f, (g[i], g[i+1]), solver='bisect'))
    for v in (3, 4, 5):   # branch switches of n_nu and of the max
        for w in (3, 4, 5):
            for i in range(2000):
                d0 = nnu(mp.mpf('.5')+g[i], v)-nnu(mp.mpf('.5')+g[i], w); d1 = nnu(mp.mpf('.5')+g[i+1], v)-nnu(mp.mpf('.5')+g[i+1], w)
                if v != w and d0*d1 < 0: pts.append((g[i]+g[i+1])/2)
    return sorted(set(pts))
Tsb = mp.quad(lambda x: (mp.mpf('.071')-x)*SBcap(x), brk_sb(mp.mpf('.02408'), mp.mpf('.071')))
chk("sieve05 tail int (c-x)min(IW,SB) <= .003902539167541373 (quad %s)" % mp.nstr(Tsb, 13),
    Tsb <= mp.mpf('.003902539167541373') and mp.mpf('.003902539167541373')-Tsb < 2e-6)
Wsb = V71-Tsb
chk("sieve05 W(.071,.02408) > .0014244519 > .001422; .001422/1.0005>.001421>mu=.0014197568",
    Wsb > mp.mpf('.001424451942458627') and .001422/1.0005 > .001421 > mu('.071', '.02408'))
chk("sieve05 SB beats Iwaniec at t=.52408: 2/(1-t+n)=3.379 < 8/(6-7t)=3.431",
    2/(1-tA+nfun(tA)) < 8/(6-7*tA))

print("=== poly05-composite-quasi-HL-obstruction (bdbaeb9, 9c74146) ===")
rows5 = [('.02465', '.081', '.990', '1.057', '.00144857648639', '.00144855', '.00144852'),
         ('.01855', '.122', '.985', '1.086', '.00114756821448', '.00114755', '.00114752'),
         ('.02465', '.112', '.986', '1.079', '.00144943290403', '.00144940', '.00144935'),
         ('.01855', '.182', '.978', '1.127', '.00114883188553', '.00114881', '.00114879')]
ok = True; inf = []
for h_, al_, lo_, up_, mq, Ts, Rr in rows5:
    h_, al_ = Fr(h_), Fr(al_); cc = Fr('.071')
    m_ = cc*h_-h_*h_/2
    I_ = Fr(str(Isym.subs({cS: sp.Rational(71, 1000), hS: sp.Rational(str(h_))})))
    mean_ = m_+al_*(I_-aa**3/6)
    fmin = 1-al_*cc*Kq; fmax = 1+al_*(Kq*Kq/4+m_)
    ok &= Fr(lo_) < fmin and fmax < Fr(up_) and abs(mean_-Fr(mq)) < Fr(1, 10**14) and mean_-Fr(Ts) > Fr(175, 10**10) and Fr(Ts) > Fr(Rr)
    inf.append("%.6f/%.6f" % (float(fmin), float(fmax)))
chk("poly05 four rows: Lcoef<fmin<fmax<Ucoef, mean lower reproduced, gap>1.75e-8, T*>R", ok, " ".join(inf))
chk("poly05 rows 1-2 exceed targets .0014485/.0011475; rows 3-4 exceed .00144929863269/.001148762088587",
    Fr('.00144852') > Fr('.0014485') and Fr('.00114752') > Fr('.0011475') and Fr('.00144935') > Fr('.00144929863269')
    and Fr('.00114879') > Fr('.001148762088587'))
chk("poly05 fraction 1.75e-8/.7 = 2.5e-8 > 2e-8", Fr(175, 10**10)/Fr(7, 10) > Fr(2, 10**8))
Vs, lt = sp.symbols('V l', positive=True)
chk("poly05 density cancellation (V-1/log t)/(V log t-1) = 1/log t", sp.simplify((Vs-1/lt)/(Vs*lt-1)-1/lt) == 0)
Tq = sp.Symbol('T', positive=True)
chk("poly05 prime-output filter log z/log Y = T^{3/2}/T^2 = T^{-1/2} -> 0; floor error exp(O(T^4)) << J>=exp(T^5)",
    sp.simplify(Tq**sp.Rational(3, 2)/Tq**2 - Tq**sp.Rational(-1, 2)) == 0 and sp.limit(Tq**4/Tq**5, Tq, sp.oo) == 0)
chk("poly05 McDiarmid exponent 2s^2/(kJ*k^2)=2s^2/(k^3 J)",
    sp.simplify(2*sp.Symbol('s')**2/(sp.Symbol('k')*sp.Symbol('J')*sp.Symbol('k')**2) - 2*sp.Symbol('s')**2/(sp.Symbol('k')**3*sp.Symbol('J'))) == 0)

print("=== arith05-corner-moment-transport (2ed2ddb, b115662) ===")
src5 = src_at("research/proposals/arith05-corner-moment-transport-20270101.py")
WS = [Fr(s) for s in literal_after(src5, "WS = [", "]")]
DATA = literal_after(src5, "DATA=[", "\n]")
SCL = 10**12
def stir2(k, d): return int(sp.functions.combinatorial.numbers.stirling(k, d, kind=2))
def mombounds(c, n):
    lo, hi = [], []
    for k in range(n+1):
        Td = [Fr(0)] + [max(Fr(0), d-Fr(1, 2)/c)**d/math.factorial(d) for d in range(1, n+1)]
        lo.append((MOM[k]-sum(stir2(k, d)*Td[d] for d in range(1, k+1)))/Fr(3)**k)
        hi.append((MOM[k]+sum(stir2(k, d)*Td[d]*(2/(1-d*c)-1) for d in range(1, k+1)))/Fr(3)**k)
    return lo, hi
chk("arith05 corner: simplex volume {x>=0, sum x<=s} = s^d/d! (d=3 sympy) ; T_d=0 when dc<=1/2",
    sp.integrate(sp.integrate(sp.integrate(1, (sp.Symbol('x3'), 0, 1-sp.Symbol('x1')-sp.Symbol('x2'))),
                 (sp.Symbol('x2'), 0, 1-sp.Symbol('x1'))), (sp.Symbol('x1'), 0, 1)) == sp.Rational(1, 6)
    and all(max(0, d-.5/.071) == 0 for d in range(1, 8)))
chk("arith05 degrees 10: 10c<1 for c=.068,.069,.071,.074; BT corner factor 2/(1-dc)",
    all(10*c_ < 1 for c_ in (.068, .069, .071, .074)))
nuU = 2*mp.log(hh/(hh-u)); GamT = GamInt(K1, z, 1)
chk("arith05 nu([0,u])=.31096>.31 and int_z^1 Gamma_K1=.69025>.69 (endpoint coefficients negative)",
    nuU > .31 and GamT > .69, mp.nstr(nuU, 6) + " " + mp.nstr(GamT, 6))
expect = {'.02988': ('.00477028891269', '.00317812720077', '.00159216171193', '.0015854328', '.001591', '.001590', CMV),
          '.02995': ('.00496645899223', '.00333793013488', '.00162852885735', '.00161804875', '.001626', '.001624', CMV),
          '.02435': ('.00536245581774', '.00392476314756', '.00143769267019', '.00143238875', '.001436', '.0014345', CIW),
          '.01795': ('.00595533849630', '.00478396685676', '.00117137163955', '.00116719875', '.0011705', '.001169', CPO)}
okD = True; okV = True; okT = True; infos = []
for cstr, kind, hstr, co, lam, g in DATA:
    cc = Fr(cstr); co = [Fr(v, SCL) for v in co]; lam = Fr(lam, SCL); g = [Fr(v, SCL) for v in g]
    assert all(a <= b for a, b in zip(g, g[1:]))
    # (D) via interval subdivision on every knot slice and diagonal piece
    for j, w in enumerate(WS):
        p = [-v for v in co]; p[0] += lam*(w-Fr(1, 2))-g[j]; p[1] += (w-Fr(1, 2))*3*cc
        okD &= positive_on(p, 0, w/(3*cc))
        if j+1 < len(WS):
            B = (g[j+1]-g[j])/(WS[j+1]-w); A = g[j]-B*w
            q = [-v for v in co] + [Fr(0)]*max(0, 3-len(co))
            q[0] += -Fr(1, 2)*lam-A; q[1] += 3*cc*(lam-Fr(1, 2)-B); q[2] += 9*cc*cc
            okD &= positive_on(q, w/(3*cc), WS[j+1]/(3*cc))
    # E Q lower from corner moment bounds
    lo, hi = mombounds(cc, len(co)-1)
    EQ = sum(a*(lo[j] if a >= 0 else hi[j]) for j, a in enumerate(co))
    # E G lower (R), direct quadrature of piecewise-linear G
    wsf = [mp.mpf(x.numerator)/x.denominator for x in WS]; gf = [mp.mpf(x.numerator)/x.denominator for x in g]
    def G(w):
        for i in range(len(wsf)-1):
            if w <= wsf[i+1]:
                return gf[i]+(gf[i+1]-gf[i])*(w-wsf[i])/(wsf[i+1]-wsf[i])
        return gf[-1]
    k1 = [x for x in wsf if 0 < x < u]
    k2 = sorted(set([K0-x for x in wsf if z < K0-x < 1]))
    R = (mp.quad(lambda w: G(w)*2/(hh-w), [0]+k1+[u]) + (bN-nuU)*G(u)
         + mp.quad(lambda t: G(K0-t)*Gam(K1, t), [z]+k2+[1]) + (1-bN-GamT)*G(K1-z))
    V = mp.mpf(EQ.numerator)/EQ.denominator + R
    Vq, Tq_, Wq, muq, thr, comp, C = expect[hstr]
    Tt = tail(cstr, hstr, C)
    okV &= 0 <= V-mp.mpf(Vq) < 1e-10
    okT &= Tt <= mp.mpf(Tq_) and mp.mpf(Tq_)-Tt < 2e-6 and V-Tt > mp.mpf(thr) and abs(mu(cstr, hstr)-mp.mpf(muq)) < 1e-22 \
        and mp.mpf(thr)/mp.mpf('1.0005') > mp.mpf(comp) > mu(cstr, hstr)
    infos.append("c=%s V=%s W=%s" % (cstr, mp.nstr(V, 12), mp.nstr(V-Tt, 10)))
chk("arith05 transport inequality (D) on all 4x363 pieces (interval subdivision, not Sturm)", okD)
chk("arith05 V lowers reproduced by independent moment bounds + direct quadrature of (R) (within 1e-10)", okV, "; ".join(infos))
chk("arith05 tails, W lowers, baselines, thresholds/1.0005 > comparison > mu for all four rows", okT)
chk("arith05 exponents .05976/.035856, .0487/.02922, .0359/.02154",
    all(abs(2*float(h)-a) < 1e-12 and abs(1.2*float(h)-b) < 1e-12 for h, a, b in
        [('.02988', .05976, .035856), ('.02435', .0487, .02922), ('.01795', .0359, .02154)]))
# row-wise random sanity of (D) with floats (different sampler)
ok = True
rng = random.Random(505)
cstr, kind, hstr, co, lam, g = DATA[2]
cc = float(cstr); cof = [v/SCL for v in co]; lamf = lam/SCL; gf2 = [v/SCL for v in g]; wsf2 = [float(x) for x in WS]
for _ in range(20000):
    w = rng.uniform(0, 1.6687); Sv = rng.uniform(0, w)
    Gw = float(np.interp(w, wsf2, gf2))
    ok &= (w-.5)*(Sv+lamf) - sum(a*(Sv/(3*cc))**k for k, a in enumerate(cof)) - Gw > -1e-12
chk("arith05 (D) float sanity on 20000 random rows (c=.071)", ok)

print("=== angular05-combined-cut (f5f0751, 44c574a) ===")
V5 = mp.mpf('.00536245581774')
T5 = tail('.071', '.0238', CIW, ()) - mp.quad(lambda x: (mp.mpf('.071')-x)*CIW(x), [mp.mpf('.02408'), mp.mpf('.071')]) \
    + mp.quad(lambda x: (mp.mpf('.071')-x)*SBcap(x), brk_sb(mp.mpf('.02408'), mp.mpf('.071')))
chk("angular05 tail (IW on [.0238,.02408), min(IW,SB) above) <= .00394773512032447 (quad %s)" % mp.nstr(T5, 13),
    T5 <= mp.mpf('.00394773512032447') and mp.mpf('.00394773512032447')-T5 < 2e-6)
chk("angular05 W(.071,.0238) > .0014147206974 > .001412; .001412/1.0005>.001411>mu=.00140658",
    V5-T5 > mp.mpf('.0014147206974155') and .001412/1.0005 > .001411 > mu('.071', '.0238') and abs(mu('.071', '.0238')-mp.mpf('.00140658')) < 1e-22)
chk("angular05 exponents .0476/.02856; harmonic margin .00000429>4.2e-6", abs(2*.0238-.0476) < 1e-12 and abs(1.2*.0238-.02856) < 1e-12
    and abs(.001411-.00140658-.00000013-.00000429) < 1e-15)

print("-----")
print("elapsed %.1f s" % (time.time()-T0))
if all(RES):
    print("ALL PASS (%d items)" % len(RES))
else:
    print("FAILURES: %d of %d items" % (RES.count(False), len(RES)))
    sys.exit(1)
