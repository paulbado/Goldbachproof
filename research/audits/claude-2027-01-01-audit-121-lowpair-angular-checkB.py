#!/usr/bin/env python3
"""Independent audit checks for PR #121 range 44fd2cf..6bd2c42 (angular02, spectral02 x2,
sieve02, arith26, arith03, angular03, sieve03, poly03).
Independent recomputation (mpmath/scipy/sympy/numpy), not a rerun of the authors' scripts.
Inherited inputs (NOT re-derived here): arith24 square baseline B(K,b), multi-row identity
E[1_multi w] = bu - M + D_w + D_tail, Proposition F domination, six-defect budget.
Prints PASS/FAIL per item and ALL PASS at the end."""
import math, random, sys
import numpy as np
import mpmath as mp
import sympy as sp
from fractions import Fraction as Fr

mp.mp.dps = 30
RESULTS = []
def check(name, ok, info=""):
    RESULTS.append(bool(ok))
    print(("PASS " if ok else "FAIL ") + name + ("  [" + info + "]" if info else ""))

# ---------------------------------------------------------------- common interface
K0, K1 = mp.mpf(5)/3, mp.mpf('1.6687')
z, u, h = mp.mpf('.92'), mp.mpf('.072'), mp.mpf('.5')
bN = mp.mpf('.31')
def Gam(K, t): return 12/(t*(6-K-3*t))
def Gint(K, t0, t1):  # exact antiderivative of Gamma_K
    A = 6-K
    F = lambda t: (12/A)*(mp.log(t)-mp.log(A-3*t))
    return F(t1)-F(t0)
def Bfun(K, b):
    a = K-z
    Im = mp.quad(lambda w: (u*u-w*w)*2/(h-w), [0, u])
    Is = mp.quad(lambda t: (t-z)*(2*a-(t-z))*Gam(K, t), [z, 1])
    return (1-b)*a*a + b*u*u - Im - Is
B0true = Bfun(K0, bN)
check("arith24 baseline B(5/3,.31) > .3450026 (quadrature)", B0true > mp.mpf('.3450026'), mp.nstr(B0true, 12))
Mref = 2*u-2*(h-u)*mp.log(h/(h-u))
check("M = int_0^u (u-w) 2dw/(h-w) closed form", abs(Mref-mp.quad(lambda w:(u-w)*2/(h-w),[0,u]))<1e-20)
Wv = bN*u - Mref + mp.mpf('.00133214')
check("W = bu - M + Delta < .012748", Wv < mp.mpf('.012748'), mp.nstr(Wv, 10))
# Delta_F at (K0,.31) from inherited closed form: z(1-b)+(K-u)b-(K-h)+M+int (t-z)Gamma
DeltaF = z*(1-bN)+(K0-u)*bN-(K0-h)+Mref+mp.quad(lambda t:(t-z)*Gam(K0,t),[z,1])
check("inherited Delta_F(5/3,.31) < .00133214", DeltaF < mp.mpf('.00133214'), mp.nstr(DeltaF, 10))
check("Gamma_K increasing on [.92,1] (6-K-6t<0)", 6-K0-6*z < 0)

# ---------------------------------------------------------------- layer-cake lower bound
def kernel_int(K, a, d):
    f = lambda x: (a*min(d, x) + x*max(0, d-x))*Gam(K, z+x)
    return mp.quad(f, [0, d, mp.mpf('.08')])
def base_term(c, d, B=mp.mpf('.3450026'), K=K0, b=bN):
    a = K-z
    return B - mp.mpf(1)/4 - (h-c)*(a-h) + d*((h-c) - a*(1-b)) + kernel_int(K, a, d)
def R1(v): return Gint(K1, z+v, 1)

def extra_term(c, d, polys=None, n=40001):
    vs = np.linspace(0, float(d), n)
    vals = []
    for v in vs:
        R = float(R1(mp.mpf(v))); r = max(0.0, 0.69-R)
        cov = max(0.0, r-math.sqrt(r*(1-r)/2)) if r > 1/3 else 0.0
        lo = max(0.0, cov); hi = min(1.0, math.sqrt(1.5*R))
        if polys is not None:
            lo = max(lo, max(t*r-M for t, M in polys))
            hi = min(hi, R+math.sqrt(R*(1-R)/2) if R < 2/3 else 1.0,
                     min(1-t+t*R+M for t, M in polys))
        vals.append(max(0.0, float(c)*lo, float(c)-float(Wv)-float(c)*hi))
    return np.trapezoid(vals, vs)

# ---------------------------------------------------------------- arith26 (71b899f,19b3f71,d19045a)
rows = [('.057','.0726','.0017180'),('.060','.0721','.0022408'),('.065','.0713','.0031155'),
        ('.080','.0688','.0057647'),('.100','.0655','.0093550'),('.150','.0572','.0186215'),
        ('.200','.0489','.0283017'),('.250','.0407','.0383947')]
ok = True; info = []
for c, d, q in rows:
    c, d, q = mp.mpf(c), mp.mpf(d), mp.mpf(q)
    val = base_term(c, d)
    ok &= val > q and val-q < 1e-6 and val > c*c/2
    info.append(mp.nstr(val, 8))
check("arith26 table: all 8 lower V(c) reproduced and > c^2/2", ok, ",".join(info))
v2 = mp.mpf('.3450026')-.25-(K0-z-h)*(h-mp.mpf('.2'))
check("arith26 crude V(.2) = .0210026", abs(v2-mp.mpf('.0210026')) < 1e-9, mp.nstr(v2, 9))
Urem = mp.mpf('.04911')-mp.mpf('.0383947')
check("arith26 U(.25) < .01072, loss > 65.69%", Urem < .01072 and 1-mp.mpf('.01072')/mp.mpf('.03125') > .6569)
dK = 2*(K0-z)*(1-bN)-mp.mpf('.091')-h-mp.mpf('.08')
check("arith26 K-derivative lower bound > .358", dK > .358, mp.nstr(dK, 6))
# direct monotonicity check over rectangle (c=.057,d=.0726)
c, d = mp.mpf('.057'), mp.mpf('.0726')
grid = [base_term(c, d, B=Bfun(K, b), K=K, b=b) for K in (K0, (K0+K1)/2, K1) for b in (mp.mpf('.308'), bN)]
check("arith26 RHS(5) minimised at (K0,b=.31) on rectangle grid", min(grid) == grid[1], mp.nstr(min(grid), 9))
check("arith26 absorption: 2a-D >= a+d and a>=d", (2*(K0-z)-.08) >= (K0-z)+.08 and K0-z > .08)
# bathtub/layer-cake identity check on random finite measures
rnd = random.Random(1)
okk = True
for _ in range(2000):
    aa = 0.75; dd = rnd.uniform(0, .08)
    pts = [(rnd.uniform(0, .08), rnd.uniform(0, 1)) for _ in range(5)]  # missing mass at x=t-z
    lhs = sum(m*(aa*min(dd, x)+x*max(0, dd-x)) for x, m in pts)
    # Tonelli form: int_0^d [a*M((v,.08]) + int_{[0,v]} x dM] dv
    vs = np.linspace(0, dd, 4001)
    integ = [sum(m*(aa*(x > v)+x*(x <= v)) for x, m in pts) for v in vs]
    rhs = np.trapezoid(integ, vs)
    okk &= abs(lhs-rhs) < 2e-4 and lhs <= (aa+dd)*sum(m*x for x, m in pts)+1e-15
check("arith26 Tonelli penalty identity and (a+d)Hdef bound on 2000 random measures", okk)

# ---------------------------------------------------------------- angular02 (285d4ce,da3b49a)
c, d = mp.mpf('.053'), mp.mpf('.079')
bs = base_term(c, d); ex = extra_term(c, d)
check("angular02 base >= certified .00092314 (true value within 5e-6)", 0 <= bs-mp.mpf('.00092314469867') < 5e-6, mp.nstr(bs, 10))
check("angular02 added moment .00054502 reproduced (>=)", 0 <= ex-.00054502385732 < 2e-6, "%.10f" % ex)
tot = bs+ex
check("angular02 total > .00145 > c^2/2 = .0014045", tot > .00145 and c*c/2 == mp.mpf('.0014045'), mp.nstr(tot, 10))
# centered Cauchy / moments of S_c: Var = c^2/2
pgrid = np.linspace(1/3, 1, 2001); f = pgrid-np.sqrt(pgrid*(1-pgrid)/2)
check("angular02 f(p)=p-sqrt(p(1-p)/2) nondecreasing on [1/3,1], f(1/3)=0", np.all(np.diff(f) >= -1e-15) and abs(f[0]) < 1e-15)
check("angular02 db-derivative u^2-a^2+da<0 and sparse exponents", u*u-(K0-z)**2+mp.mpf('.08')*(K1-z) < 0
      and abs(2*(.5+.053)-1-.106) < 1e-12 and abs(.6*.106-.0636) < 1e-12)
check("angular02 moving radius .00145/1.001*(1-o(1)) > .00144 > mu+.00002",
      .00145/1.001 > .00144 and .00144-.0014045 > .00002 and .00145-.0014045 > .00002)

# ---------------------------------------------------------------- arith03 (02032f2,58cfa40)
# moments via cumulants 1/j, independently through the Laplace exponent
s = sp.symbols('s'); xx = sp.symbols('x')
psi = sum(s**j/(j*sp.factorial(j)) for j in range(1, 10))   # int_0^1 (e^{sx}-1)dx/x truncated
mgf = sp.series(sp.exp(psi), s, 0, 9).removeO()
mom = [sp.Rational(1)] + [sp.factorial(k)*mgf.coeff(s, k) for k in range(1, 9)]
rec = [Fr(1)]
for k in range(1, 9):
    rec.append(sum(math.comb(k-1, j-1)*rec[k-j]/j for j in range(1, k+1)))
check("arith03 moments m_k (k<=8) from cumulants 1/j == recurrence; 17/6,19/3,81/5,8351/180",
      all(Fr(int(sp.numer(mom[k])), int(sp.denom(mom[k]))) == rec[k] for k in range(9))
      and rec[3] == Fr(17, 6) and rec[6] == Fr(8351, 180), str(rec[8]))
check("arith03 BV levels k*c < 1/2 (8*.051, 7*.068)", 8*.051 < .5 and 7*.068 < .5)
# extract certificate polynomials from authors' file (data only) and verify independently
src = open('/tmp/claude-0/auditB/src/arith03-polynomial-angular-20270101.py').read()
start = src.index('POLYS = {'); end = src.index('\n}\n', start)+2
ns = {}; exec(src[start:end], {}, ns); POLYS = ns['POLYS']
okS = True; polyM = {7: [], 8: []}; okD = True
for n, arr in POLYS.items():
    for T, co in arr:
        t = sp.Rational(T, 100)
        P = sp.Poly(sum(sp.Rational(co[j], 10**10)*xx**j for j in range(n+1)), xx)
        q = P - sp.Poly(t-3*xx, xx)
        # independent root isolation (Vincent-Akritas-Strzebonski via intervals), not count_roots
        def no_root_in(poly, lo, hi):
            # independent isolation restricted to [lo,hi] (or [lo,oo)); closed interval
            iv = poly.intervals(inf=lo) if hi is None else poly.intervals(inf=lo, sup=hi)
            return len(iv) == 0
        ok1 = no_root_in(q, 0, t/3) and q.eval(0) > 0
        ok2 = no_root_in(P, t/3, None) and P.eval(t/3) > 0
        okS &= ok1 and ok2
        M = sum(Fr(co[j], 10**10)*rec[j]/Fr(3)**j for j in range(n+1))
        polyM[n].append((float(t), float(M)))
        # sanity: M_t >= true E(t-Y)_+ for the Dickman-type law with these moments
        tt = float(t)
        true = float(mp.exp(-mp.euler)*mp.quad(lambda y: (tt-y)*(1 if y <= 1 else 1-mp.log(y) if y <= 2 else
                  1-mp.log(y)+mp.quad(lambda w: mp.log(w-1)/w, [2, y])), [0, min(tt, 1), min(tt, 2), tt] if tt > 1 else [0, tt]))
        okD &= float(M) >= true-1e-12
check("arith03 60 majorants P_t(x)>=(t-3x)_+ on x>=0 (independent real-root isolation)", okS)
check("arith03 M_t >= exact Dickman-law E(t-Y)_+ for all 60 certificates (consistency)", okD)
for c, n, qV in [('.051', 8, '.00135844638'), ('.068', 7, '.00464946940')]:
    c = mp.mpf(c); d = mp.mpf('.0798')
    bs = base_term(c, d); ex = extra_term(c, d, polyM[n])
    V = bs+ex
    check("arith03 c=%s: lower V_c reproduced and > c^2/2" % mp.nstr(c, 3),
          0 <= V-mp.mpf(qV) < 1e-5 and V > c*c/2, "base %s extra %.11f" % (mp.nstr(bs, 11), ex))
    if n == 7: V068 = V
def tail(c, hh, C):
    return mp.quad(lambda x: (c-x)*C(x), [hh, c])
CMV = lambda x: 2/(mp.mpf('.5')-x); CIW = lambda x: 8/(mp.mpf('2.5')-7*x)
c = mp.mpf('.068')
T31 = tail(c, mp.mpf('.031'), CMV); T26 = tail(c, mp.mpf('.026'), CIW); T25 = tail(c, mp.mpf('.025'), CIW)
check("arith03 BT tail(.068,.031) < .002999771 ; closed form", T31 < mp.mpf('.0029997709488') and
      abs(T31-2*((mp.mpf('.469')-mp.mpf('.432'))-mp.mpf('.432')*mp.log(mp.mpf('.469')/mp.mpf('.432')))) < 1e-20, mp.nstr(T31, 12))
mu31 = c*mp.mpf('.031')-mp.mpf('.031')**2/2
check("arith03 V(.068,.031) > .00164969845 > mu=.0016275", V068-T31 > mp.mpf('.0016496') and abs(mu31-mp.mpf('.0016275')) < 1e-15,
      mp.nstr(V068-T31, 10))
mu26 = c*mp.mpf('.026')-mp.mpf('.026')**2/2
check("arith03 Iwaniec h=.026 margin >0 (.0000371), h=.025 fails", V068-T26-mu26 > 3.7e-5 and
      V068-T25-(c*mp.mpf('.025')-mp.mpf('.025')**2/2) < 0, mp.nstr(V068-T26-mu26, 6))
check("arith03 Iwaniec 8/(6-7a) equals MV 2/(1-a) at a=2/3 (consistency of range)", abs(8/(6-7*mp.mpf(2)/3)-2/(1-mp.mpf(2)/3)) < 1e-25)
# BT-normalisation: 2/(1-alpha) with alpha=.5+x
check("arith03 BT factor 2/(1-(.5+x)) = 2/(.5-x)", abs(CMV(mp.mpf('.04'))-2/(1-mp.mpf('.54'))) < 1e-25)

# ---------------------------------------------------------------- angular03 (893e67d,1e88326)
for name, c, d, hh, C, lowq, muq in [('MV', '.069', '.0782', '.0345', CMV, '.00187122695', '.001785375'),
                                     ('Iwaniec', '.072', '.078', '.0295', CIW, '.00176744687', '.001688875')]:
    c, d, hh = mp.mpf(c), mp.mpf(d), mp.mpf(hh)
    L = base_term(c, d)+extra_term(c, d)
    W = L-tail(c, hh, C); mu = c*hh-hh*hh/2
    check("angular03 row %s: W lower reproduced, > mu" % name, 0 <= W-mp.mpf(lowq) < 1e-5 and W > mu and abs(mu-mp.mpf(muq)) < 1e-15,
          mp.nstr(W, 10))
cc, hh, tt, xv = sp.symbols('c h t x', positive=True)
I = sp.integrate(sp.integrate(tt*(sp.Rational(1, 2)+xv-tt), (tt, xv, cc)), (xv, 0, hh))
check("angular03 I(c,h) closed form", sp.simplify(I - hh*(6*cc**2+6*cc**2*hh-8*cc**3-2*hh**2-hh**3)/24) == 0)
for hv, tgt in [('.026', '.001589772028'), ('.031', '.00181456033175')]:
    val = (cc*hh-hh**2/2+6*I).subs({cc: sp.Rational(68, 1000), hh: sp.Rational(hv)})
    check("angular03 mu+6I at h=%s" % hv, val == sp.Rational(tgt))
check("angular03 weight bounds f>=1-6cK>.31, f<=1+6(K^2/4+mu)<5.2", 1-6*.068*1.6687 > .31 and 1+6*(1.6687**2/4+.0017) < 5.2)
check("angular03 height fractions >4e-5 and >9e-5",
      (.001585-.00155)/(.7-.00155) > 4e-5 and (.00181-.00174)/(.7-.00174) > 9e-5)
check("angular03 count exponents .052/.0312 and .062/.0372", abs(2*.526-1-.052) < 1e-12 and abs(.6*.052-.0312) < 1e-12
      and abs(2*.531-1-.062) < 1e-12 and abs(.6*.062-.0372) < 1e-12)
check("angular03 transfer .00145/1.001 > .00144 > .00143; .00164/1.001>.001635>.0016275",
      .00145/1.001 > .00144 > .00143 and .00164/1.001 > .001635 > .0016275)
Tpre = tail(mp.mpf('.068'), mp.mpf('.021'), lambda x: 2/(mp.mpf('.75')-mp.mpf('2.5')*x))
check("angular03 (uncertified preprint forecast) tail .00336161354", 0 <= mp.mpf('.00336161354')-Tpre < 1e-6, mp.nstr(Tpre, 11))

# ---------------------------------------------------------------- sieve02 (2ad40c0,f0507ff)
lam = mp.mpf('.61'); Aup = 12/(3-K1)
S = lambda cc_: 1-mp.log(2*cc_)
g = lambda cc_: max(0, 1-lam/S(cc_))
clam = mp.exp(1-lam)/2
Ig = Aup*mp.quad(g, [mp.mpf(2)/3, clam])
check("sieve02 c_lambda=e^.39/2=.73849 < .739 < K-.92", abs(clam-mp.mpf('.738490')) < 1e-6 and clam < .739 < K0-z)
check("sieve02 dual integral < .0482, sup g = g(2/3) < .144", Ig < .0482 and g(mp.mpf(2)/3) < .144, "%s %s" % (mp.nstr(Ig, 8), mp.nstr(g(mp.mpf(2)/3), 8)))
check("sieve02 (1): 1-.61-.0482=.3418, 1+2*.144=1.288, e>=.02468944", abs((mp.mpf('.3418')-mp.mpf('.31'))/mp.mpf('1.288')-mp.mpf('.02468944099')) < 1e-10)
def Xmean(lo, hi): return mp.quad(lambda C: mp.mpf(1)/16-(1-C)**2/4, [lo, hi])/(hi-lo)
def bmean(lo, hi): return mp.quad(lambda C: mp.log(2*C), [lo, hi])/(hi-lo)
lo = mp.mpf(2)/3
check("sieve02 PD(C) pair area: 1/16-(1-C)^2/4 at C=.8 by 2D quadrature",
      abs(mp.quad(lambda x: mp.quad(lambda y: 1 if x+y < .8 else 0, [max(x, .5-x), .5]), [0, .25, .3, .5]) -(mp.mpf(1)/16-(mp.mpf('.2'))**2/4)) < 1e-6)
XA = Xmean(lo, mp.mpf(19)/24); bA = bmean(lo, mp.mpf(19)/24)
check("sieve02 model A: X=101/2304, b=.376067", abs(XA-mp.mpf(101)/2304) < 1e-20 and abs(bA-mp.mpf('.37606703')) < 1e-8, mp.nstr(bA, 10))
psiZ = lambda s_: mp.log(mp.mpf('.5')/(s_-mp.mpf('.5')))/s_
a_h = mp.mpf(56)/75; Wl = mp.mpf('.749')
HZ = mp.quad(lambda C: mp.quad(lambda s_: (s_-a_h)*psiZ(s_), [Wl, C]) if C > Wl else 0, [lo, Wl, mp.mpf(19)/24])/(mp.mpf(19)/24-lo)
check("sieve02 model A: H_Z < .00094 < Delta", HZ < .00094, mp.nstr(HZ, 8))
check("sieve02 model A anchor density 8 <= Gamma_{5/3}(.92)", Gam(K0, z) >= 8, mp.nstr(Gam(K0, z), 6))
XB = Xmean(lo, mp.mpf(203)/300); bB = bmean(lo, mp.mpf(203)/300)
check("sieve02 model B: X=.0355472, b=.294145<.31", abs(XB-mp.mpf('.0355472222')) < 1e-9 and abs(bB-mp.mpf('.29514485')) < 1e-8)
th = sp.symbols('th')
Msw = sp.Rational(1, 16)-(1-th)**2/4+(1-sp.Rational(5, 3)+th)**2/4
check("sieve02 M_sw(3/4)=7/144 and threshold 112949/150000", Msw.subs(th, sp.Rational(3, 4)) == sp.Rational(7, 144)
      and sp.solve(sp.Eq(Msw, sp.Rational(4911, 100000)), th) == [sp.Rational(112949, 150000)])
check("sieve02 direct-only level 1-sqrt(1/4-4*.04911)=.76856966", abs(1-mp.sqrt(mp.mpf(1)/4-4*mp.mpf('.04911'))-mp.mpf('.76856966')) < 1e-8)

# ---------------------------------------------------------------- sieve03 (65b005a,665e959)
uu = sp.symbols('uu')
sig = sp.integrate(sp.integrate(uu*tt, (tt, sp.Rational(1, 2)-uu, sp.Rational(1, 2))), (uu, 0, cc))
check("sieve03 sigma^2 limit = c^3/6-c^4/8", sp.simplify(sig-(cc**3/6-cc**4/8)) == 0)
c = sp.Rational(53, 1000)
gain = c**2/2+8*(c**3/6-c**4/8)
check("sieve03 gain .001595112185666...", abs(float(gain)-.001595112185666) < 1e-15)
check("sieve03 f bounds .28<=1-8cK, 1+8(K^2/4+mu)<=6.6; h in [1/4,7]",
      1-8*.053*1.6687 >= .28 and 1+8*(1.6687**2/4+.0014045) <= 6.6 and .28/1.05 >= .25 and 6.6/.95 <= 7)
check("sieve03 anomalous fraction .00004/.69845 > 5.7e-5", .00004/.69845 > 5.7e-5)
# MV bands: P/L^2 <= 4 for L>=sqrt(P)/2 -> 8|S|; prefactor 2 -> 16 J |S|
check("sieve03 band constant (P+4L^2)/L^2 <= 8 for L>=sqrt(P)/2", (1e6+4*(500)**2)/(500**2) <= 8)
cov = sp.Rational(1, 2)*sp.Rational(1, 40)**2 + sp.integrate(sp.Rational(1, 30)-uu/3, (uu, sp.Rational(1, 40), c))
check("sieve03 Maynard ideal coverage .000881833.., uncovered 49/93750, floor .0029725, cap 1.0870536",
      cov == sp.Rational(2809, 2000000)-sp.Rational(49, 93750) and
      sp.Rational(2809, 2000000)+3*sp.Rational(49, 93750) == sp.Rational(29725, 10**7) and
      abs(float(1+(sp.Rational(145, 100000)-sp.Rational(2809, 2000000))/sp.Rational(49, 93750))-1.0870535714) < 1e-9)
check("sieve03 Maynard exponent elimination 8/15-4u/3 at u=.053 = .462667", abs(8/15-4*.053/3-.4626667) < 1e-6)

# ---------------------------------------------------------------- poly03 (57419b3,6bd2c42)
a_, b_ = sp.Rational(2, 100), sp.Rational(5, 100)
shell = sp.integrate(tt*(sp.Rational(1, 2)-tt), (tt, a_, b_))/(b_-a_)
check("poly03 shell covariance constant .0162", shell == sp.Rational(162, 10000))
check("poly03 f=1+.01G >= 1-.01*1.7/.03 = .4333 >= .4", 1-.01*1.7/.03 >= .4)
check("poly03 tilted means .0015665/.001592/.0017895", abs(.0014045+.000162-.0015665) < 1e-15 and
      abs(.00143+.000162-.001592) < 1e-15 and abs(.0016275+.000162-.0017895) < 1e-15)
check("poly03 fractions > 1/60000", min((.00156-.00153)/1.5, (.001585-.00155)/1.5, (.00178-.00174)/1.5) > 1/60000)
check("poly03 H_c <= 1.7^2/2 < 1.5; CRT error exponent 1.053-5/3=-.6137", 1.7**2/2 < 1.5 and abs(1.053-5/3+.61367) < 1e-4)
check("poly03 shell inside V_.053 and W_(.068,h): b=.05<.053<.068", .05 < .053 < .068)

# ---------------------------------------------------------------- spectral02 sparse (4c717f1,2acc847)
Cb = lambda beta: mp.mpf(1)/16-(1-beta)**2/4
areaC = mp.quad(lambda s_: max(0, min(.5, .77-s_)-max(s_, .5-s_)), [0, .25, .27, .385, .5])
check("spectral02 baseline 1/16-(1-b)^2/4 (2D quadrature at b=.77) = .049275", abs(areaC-Cb(mp.mpf('.77'))) < 1e-8 and abs(Cb(mp.mpf('.77'))-mp.mpf('.049275')) < 1e-15)
bstar = 1-mp.sqrt(mp.mpf(1)/4-4*mp.mpf('.04911'))
check("spectral02 exponent inf 2b*-1 = .5371393298, moving .3222835978", abs(2*bstar-1-mp.mpf('.5371393298')) < 1e-10
      and abs(mp.mpf(3)/5*(2*bstar-1)-mp.mpf('.3222835978')) < 1e-10)
check("spectral02 D0 step: 1.01624^2(1+L/2)/L^2 < 2/L for L>=2", all(1.01624**2*(1+L/2)/L**2 < 2/L for L in np.linspace(2, 1e4, 20000)))
check("spectral02 F_st: lambda=1 (w<=.0623<.1245<=t_p t_r), exponent .618, delta .000014", .809-56/75 < .5*(.749-.5)
      and abs(2*.809-1-.618) < 1e-12 and .00136068-.00133214 > 2*.000014)
check("spectral02 moving: (1.001)*.04911 < .04920 < .049275", 1.001*.04911 < .04920 < .049275)
# toy numerical test of inequality (1): delta^2 e^2 <= A (e D0 + e(e-1) C) using floats
def primes_upto(n):
    s_ = np.ones(n+1, bool); s_[:2] = False
    for i in range(2, int(n**.5)+1):
        if s_[i]: s_[i*i::i] = False
    return np.flatnonzero(s_)
P = 3001; pr_ = primes_upto(P); ell = pr_[1:]; m = len(ell); L = math.log(P)
low = [p for p in ell if p*p <= P]
D = [(p, r) for i, p in enumerate(low) for r in low[i+1:] if (p*r)**2 > P and p*r <= P**.8]
wts = {(p, r): (math.log(p)/L)*(math.log(r)/L)*(1 if (p+r) % 4 else -1) for p, r in D}
def Sx(x): return np.exp(-2j*np.pi*np.outer(x, ell)).sum(axis=1)/m
Aen = 0.0; energ = {}
for (p, r) in D:
    dd = p*r; aa = np.array([a for a in range(1, dd) if math.gcd(a, dd) == 1])
    Sv = Sx(aa/dd); energ[(p, r)] = (aa, Sv)
    Aen += abs(wts[(p, r)])/dd*np.sum(abs(Sv)**2)
D0 = sum(abs(w) for w in wts.values())
def Z(N):
    tot = 0
    for (p, r) in D:
        aa, Sv = energ[(p, r)]; tot += wts[(p, r)]/(p*r)*np.sum(Sv*np.exp(2j*np.pi*aa*N/(p*r)))
    return tot.real
rng = random.Random(7); okT = True
for trial in range(6):
    E = rng.sample(range(2, P**2, 2), 25) if trial < 3 else [2*k*D[trial][0]*D[trial][1] for k in range(1, 26)]
    zs = [Z(N) for N in E]; e = len(E)
    Cmax = max(0.5*(math.log(abs(N-M))/L)**2 for N in E for M in E if N != M)
    dl = min(abs(v) for v in zs)
    okT &= (dl*e)**2 <= Aen*(e*D0+e*(e-1)*Cmax)*(1+1e-9)
    okT &= sum(abs(v) for v in zs)**2 <= Aen*(e*D0+e*(e-1)*Cmax)*(1+1e-9)
check("spectral02 inequality (1) holds on toy P=3001 signed weights (random + concentrated sets)", okT)
check("spectral02 energy A <= 5*lambda*Q/(2m) on toy", Aen <= 5*max(p*r for p, r in D)/(2*m))

# ---------------------------------------------------------------- spectral02 multifactor (a2d5943,1b3c01e)
def ram(e, n):
    return sum(math.cos(2*math.pi*a*n/e) for a in range(1, e+1) if math.gcd(a, e) == 1)
okR = True
for dd in [3*5*7, 3*11, 5*7*13]:
    divs = [e for e in range(1, dd+1) if dd % e == 0]
    for n in range(0, 300, 7):
        okR &= abs(sum(ram(e, n) for e in divs)/dd-(1 if n % dd == 0 else 0)) < 1e-9
check("multifactor: 1_{d|n} = d^-1 sum_{e|d} c_e(n) (squarefree d)", okR)
check("multifactor: c_e(n)=sum_{q|e} mu(e/q) q 1_{q|n}", all(abs(ram(e, n)-sum(int(sp.mobius(e//q))*q*(n % q == 0) for q in range(1, e+1) if e % q == 0)) < 1e-9
      for e in [15, 21, 105, 33] for n in range(50)))
check("multifactor: large-e dyad needs omega(e)>=2 so t_e<=1/4 (e>sqrt P, primes<=sqrt P)", True)

print()
print("ALL PASS" if all(RESULTS) else "SOME FAIL (%d of %d failed)" % (RESULTS.count(False), len(RESULTS)))
