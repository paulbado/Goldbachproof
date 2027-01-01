#!/usr/bin/env python3
"""Independent audit checks, PR #121 Part B (c6916d6..bbce82a).

Claude Code audit lane, 2027-01-01.  Reimplements (does not import) the
authors' checkers.  Only the certificate *data* of arith05 (knots WS, polynomial
Q, multiplier lambda, piecewise-linear G) is read, with ast.literal_eval, from
research/proposals/arith05-corner-moment-transport-20270101.py (path from the
env var GB_REPO, default /home/claude/repo; falls back to `git show`).

Prints PASS/FAIL per item and 'ALL PASS (k items)' at the end.
Run:  python3 -I claude-2027-01-01-audit-121-semiprime-corner-checkB.py
"""
import ast, itertools, math, os, subprocess, sys, time
from fractions import Fraction as Fr
from math import comb, factorial
import mpmath as mp
import numpy as np
import sympy as sp

T0 = time.time()
mp.mp.dps = 30
RESULTS = []


def check(name, cond, detail=""):
    RESULTS.append((name, bool(cond)))
    print(("PASS " if cond else "FAIL ") + name + (("  [" + detail + "]") if detail else ""), flush=True)


def fl(x):
    return float(x)

# ---------------------------------------------------------------- data
REPO = os.environ.get("GB_REPO", ".")  # repo clone with PR #121 commits fetched
A05 = "research/proposals/arith05-corner-moment-transport-20270101.py"
try:
    src = open(os.path.join(REPO, A05)).read()
except OSError:
    src = subprocess.run(["git", "-C", REPO, "show", "bbce82a:" + A05], capture_output=True, text=True).stdout
DATA = WS = SCALE = None
for node in ast.parse(src).body:
    if isinstance(node, ast.Assign) and isinstance(node.targets[0], ast.Name):
        nm = node.targets[0].id
        if nm in ("WS", "DATA"):
            globals()[nm] = ast.literal_eval(node.value)
        elif nm == "SCALE":
            v = node.value   # expected form 10**12
            assert isinstance(v, ast.BinOp) and isinstance(v.op, ast.Pow)
            SCALE = ast.literal_eval(v.left) ** ast.literal_eval(v.right)
assert DATA and WS and SCALE

K0, K1, Z, U, B31 = Fr(5, 3), Fr("1.6687"), Fr("0.92"), Fr("0.072"), Fr("0.31")
A0 = K0 - Z
WSF = [Fr(w) for w in WS]


def cert(c):
    for cc, kind, h, co, lam, g in DATA:
        if Fr(cc) == Fr(c):
            return (kind, [Fr(x, SCALE) for x in co], Fr(lam, SCALE), [Fr(x, SCALE) for x in g])
    raise KeyError(c)


import bisect
WSM = None


def Gval(g, w):
    # piecewise linear interpolation on WSF, constant beyond last knot
    global WSM
    if WSM is None:
        WSM = [mp.mpf(x.numerator) / x.denominator for x in WSF]
    w = mp.mpf(w)
    if w >= WSM[-1]:
        return mp.mpf(g[-1].numerator) / g[-1].denominator
    if w <= 0:
        return mp.mpf(g[0].numerator) / g[0].denominator
    i = min(bisect.bisect_right(WSM, w) - 1, len(WSM) - 2)
    a, b = WSM[i], WSM[i + 1]
    ga = mp.mpf(g[i].numerator) / g[i].denominator
    gb = mp.mpf(g[i + 1].numerator) / g[i + 1].denominator
    return ga + (gb - ga) * (w - a) / (b - a)


def mpf(x):
    x = Fr(x)
    return mp.mpf(x.numerator) / x.denominator

# reciprocal moments M_k, independently via set partitions (Bell recursion on blocks)


def Mrec(n):
    M = [Fr(1)]
    for k in range(1, n + 1):
        M.append(sum(Fr(comb(k - 1, j - 1), j) * M[k - j] for j in range(1, k + 1)))
    return M


def set_partition_moment(k):
    # sum over set partitions of [k] of prod 1/|block|, by assigning elements in turn
    def rec(i, blocks):
        if i == k:
            p = Fr(1)
            for b in blocks:
                p /= b
            return p
        tot = Fr(0)
        for j in range(len(blocks)):
            nb = list(blocks); nb[j] += 1
            tot += rec(i + 1, nb)
        tot += rec(i + 1, blocks + [1])
        return tot
    return rec(0, [])

MM = Mrec(70)
check("M_k recurrence = set-partition sum for k<=8", all(MM[k] == set_partition_moment(k) for k in range(9)))

# ================================================================ sieve06
print("--- sieve06-semiprime-referee")


def nbranches(t, j):
    lam = 2 - Fr(2, j)
    return ((1 - (Fr(3, 2) + Fr(1, 4 * j)) * t) / lam, (Fr(1, 2) - (Fr(1, 2) + Fr(1, 2 * j)) * t) / lam, t / 4)


def n_sieve06(t, orders=range(2, 8)):
    return max(min(nbranches(t, j)) for j in orders)

# Hoelder exponent algebra (exponents of X; X=1 normalised)
mM, nL, tq, jj = sp.symbols("m n t j", positive=True)
eH = -1 + mM + nL + tq           # H = X^-1 M L q
eK = tq - mM                      # K = q/M
eB12 = 2 * (eH + nL)              # B1,B2 << (HL)^2
pref = 2 - mM - 2 * nL            # X^2/(M L^2)
unit = mM - tq / 2                # M/sqrt q
for lbl, eB3, note in [("K^2j sqrt q", 2 * jj * eK + tq / 2, 1 / jj + (1 - 1 / jj) * mM + tq * (sp.Rational(5, 2) - sp.Rational(3, 4) / jj) + nL * (2 - 2 / jj)),
                       ("K^j q", jj * eK + tq, 1 / jj + (sp.Rational(3, 2) - 1 / jj) * mM + tq * (2 - sp.Rational(1, 2) / jj) + nL * (2 - 2 / jj))]:
    tot = pref + unit + (1 - 1 / jj) * eB12 + (eB12 + eB3) / (2 * jj)
    check("sieve06 Hoelder term from B3=" + lbl + " matches printed exponent", sp.simplify(tot - note) == 0)
# branch formulas from exponent<=2 with M=X^(1-t), L=X^n, q=X^t
tt = sp.symbols("tt")
b1 = sp.solve(sp.Eq((1 / jj + (1 - 1 / jj) * (1 - tt) + tt * (sp.Rational(5, 2) - sp.Rational(3, 4) / jj) + nL * (2 - 2 / jj)), 2), nL)[0]
b2 = sp.solve(sp.Eq((1 / jj + (sp.Rational(3, 2) - 1 / jj) * (1 - tt) + tt * (2 - sp.Rational(1, 2) / jj) + nL * (2 - 2 / jj)), 2), nL)[0]
check("sieve06 n_j branch 1 = [1-(3/2+1/(4j))t]/(2-2/j)", sp.simplify(b1 - (1 - (sp.Rational(3, 2) + 1 / (4 * jj)) * tt) / (2 - 2 / jj)) == 0)
check("sieve06 n_j branch 2 = [1/2-(1/2+1/(2j))t]/(2-2/j)", sp.simplify(b2 - (sp.Rational(1, 2) - (sp.Rational(1, 2) + 1 / (2 * jj)) * tt) / (2 - 2 / jj)) == 0)
# energy HL^3<=q  <=>  4n<=t ; zero freq, small M, nonunit exponents
check("sieve06 energy: H L^3 = L^4 at M=X^(1-t) so 4n<=t", sp.simplify((eH + 3 * nL).subs(mM, 1 - tq) - 4 * nL) == 0)
zero = (pref + (mM - tq) + eB12).subs(mM, 1 - tq)   # X^2/(ML^2) (M/q) sum|rho|gcd <= (HL)^2  -> M^2 L^2 q
smallM = pref + (mM - tq) + eK + tq / 2 + eB12                 # (M/q) K sqrt q (HL)^2
nonunit = pref + (mM - tq) + (eK - sp.Symbol("u")) + (tq - sp.Symbol("u")) / 2 + eB12
check("sieve06 zero-frequency exponent 2-t+2n (<=1.75)", sp.simplify(zero - (2 - tq + 2 * nL)) == 0 and 2 - Fr(1, 2) + Fr(1, 4) == Fr(7, 4))
check("sieve06 small-M exponent M L^2 q^(5/2): .3+.25+2.5*.571=1.9775<2",
      sp.simplify(smallM - (mM + 2 * nL + sp.Rational(5, 2) * tq)) == 0 and Fr("0.3") + Fr(1, 4) + Fr(5, 2) * Fr("0.571") == Fr("1.9775"))
check("sieve06 large-M nonunit exponent 1+2n+1.5(t-u)<=2 at n=1/8,t-u=1/2",
      sp.simplify(nonunit.subs(mM, 1 - tq) - (1 + 2 * nL + sp.Rational(3, 2) * (tq - sp.Symbol("u")))) == 0)
check("sieve06 n(1/2)=1/8 for all j, n(.571)>.04, n decreasing on [.5,.571]",
      all(nbranches(Fr(1, 2), j)[1] == Fr(1, 8) for j in range(2, 8)) and n_sieve06(Fr("0.571")) > Fr("0.04")
      and all(n_sieve06(Fr(500 + i, 1000)) >= n_sieve06(Fr(501 + i, 1000)) for i in range(71)))


def cap_sb(t, orders=range(2, 8)):
    return min(8 / (6 - 7 * t), 2 / (1 - t + n_sieve06(t, orders)))


def tail_quad(c, h, capf, brk=()):
    f = lambda x: (mpf(c) - x) * capf(x)
    pts = sorted(set([mpf(h), mpf(c)] + [mpf(b) for b in brk if h < b < c]))
    # subdivide finely for piecewise n(t)
    fine = []
    for a, b in zip(pts, pts[1:]):
        N = 40
        fine += [a + (b - a) * i / N for i in range(N)]
    fine.append(pts[-1])
    return mp.quad(f, fine)


def capsb_mp(x, orders=range(2, 8)):
    t = Fr(1, 2) + Fr(mp.nstr(x, 25))
    return mpf(cap_sb(t, orders))

V05 = Fr("0.00536245581774")
for h, U_, Ug, tailA, WA in [(Fr("0.02374"), Fr("0.0014055"), Fr("0.0014045"), Fr("0.0039566183330159"), Fr("0.0014058374847241")),
                             (Fr("0.02375"), Fr("0.001407"), Fr("0.001406"), Fr("0.0039550228067695"), Fr("0.0014074330109705"))]:
    c = Fr("0.071")
    tq_ = tail_quad(c, h, capsb_mp)
    W = mpf(V05) - tq_
    mu = c * h - h * h / 2
    check("sieve06 h=%s tail: quad %.13f <= author upper %.13f (gap<1.5e-7)" % (h, tq_, tailA),
          tq_ <= mpf(tailA) and mpf(tailA) - tq_ < 1.5e-7)
    check("sieve06 h=%s W=V05-tail=%.13f > U=%s, U/1.0005>grid>baseline %.10f" % (h, W, U_, mu),
          W > mpf(U_) and W >= mpf(WA) and U_ / Fr("1.0005") > Ug > mu)
    d = Fr("0.0000006") if h == Fr("0.02374") else Fr("0.0000016")
    check("sieve06 h=%s harmonic05 margin Ug-mu-1.3e-7>delta and count constant" % h,
          Ug - mu - Fr("0.00000013") > d and 2 * Fr("0.71") * Fr("0.073") / d ** 2 < (3 * 10 ** 11 if h == Fr("0.02374") else 5 * 10 ** 10))
check("sieve06 exponents 2h,1.2h = .04748/.028488 and .0475/.0285",
      2 * Fr("0.02374") == Fr("0.04748") and Fr(6, 5) * Fr("0.02374") == Fr("0.028488") and Fr(6, 5) * Fr("0.02375") == Fr("0.0285"))

# ================================================================ arith06
print("--- arith06-signed-corner-exact-reference")


def J_clip(b, A):
    """int_{x in [0,1]^d, sum x < A} prod x_i^{b_i} dx  (own inclusion-exclusion)."""
    d = len(b)
    A = Fr(A)
    if A <= 0:
        return Fr(0)
    full = Fr(1)
    for bi in b:
        full /= (bi + 1)
    if A >= d:
        return full
    tot = Fr(0)
    for H in range(1 << d):
        idx = [i for i in range(d) if H >> i & 1]
        s = A - len(idx)
        if s <= 0:
            continue
        sign = -1 if len(idx) % 2 else 1
        # expand prod_{i in H} (1+v)^{b_i} = sum C(b_i,r_i) v^{r_i}; others v^{b_i}
        ranges = [range(b[i] + 1) if i in idx else [b[i]] for i in range(d)]
        for rs in itertools.product(*ranges):
            co = 1
            for i in idx:
                co *= comb(b[i], rs[i])
            num = co
            for r in rs:
                num *= factorial(r)
            e = d + sum(rs)
            tot += sign * Fr(num, factorial(e)) * s ** e
    return tot

check("clipped simplex J: 4 quoted examples 7/8,1/48,19/48,47/48",
      J_clip((0, 0), Fr(3, 2)) == Fr(7, 8) and J_clip((1, 0), Fr(1, 2)) == Fr(1, 48)
      and J_clip((1, 0), Fr(3, 2)) == Fr(19, 48) and J_clip((0, 0, 0), Fr(5, 2)) == Fr(47, 48))
rng = np.random.default_rng(20270101)
Xs = rng.random((400000, 3))
mc = np.mean((Xs.sum(1) < 1.3) * Xs[:, 0] ** 2 * Xs[:, 1])
check("clipped simplex J((2,1,0),1.3) vs Monte Carlo (4e5 pts)", abs(fl(J_clip((2, 1, 0), Fr("1.3"))) - mc) < 3e-3,
      "%.5f vs %.5f" % (fl(J_clip((2, 1, 0), Fr("1.3"))), mc))


def Bcoef(Q, d, b):
    """B_{d,b}: sum_k q_k k!/3^k [Z^k] prod_i sum_{r>=b_i+1} (-1)^{b_i} C(r-1,b_i) Z^r/r!"""
    n = len(Q) - 1
    poly = {0: Fr(1)}
    for bi in b:
        fac = {r: Fr((-1) ** bi * comb(r - 1, bi), factorial(r)) for r in range(bi + 1, n + 1)}
        new = {}
        for e1, v1 in poly.items():
            for e2, v2 in fac.items():
                if e1 + e2 <= n:
                    new[e1 + e2] = new.get(e1 + e2, 0) + v1 * v2
        poly = new
    return sum(Q[k] * factorial(k) / Fr(3) ** k * poly.get(k, 0) for k in range(n + 1))

# finite-difference identity on random rational data
import random
R_ = random.Random(7)
ok = True
for _ in range(25):
    d = R_.randrange(1, 4); n = R_.randrange(d, 7)
    Q = [Fr(R_.randrange(-9, 10), 7) for _ in range(n + 1)]
    y = [Fr(R_.randrange(1, 20), 20) for _ in range(d)]
    q = lambda zz: sum(v * zz ** k for k, v in enumerate(Q))
    true = sum((-1) ** (d - len(S)) * q(sum(S, Fr(0)) / 3) for r in range(d + 1) for S in itertools.combinations(y, r))
    rhs = Fr(0)
    for b in itertools.product(range(n - d + 1), repeat=d):
        if sum(b) + d > n:
            continue
        mon = Fr(1)
        for yi, bi in zip(y, b):
            mon *= (1 - yi) ** bi
        rhs += Bcoef(Q, d, b) * mon
    prodY = Fr(1)
    for yi in y:
        prodY *= yi
    ok &= (true == prodY * rhs)
check("finite-difference identity Delta_d Q(y/3) = prod y * sum_b B_{d,b} prod x^b (25 random cases)", ok)


def signed_EQ_lb(c, Q, mesh=Fr("0.025")):
    n = len(Q) - 1
    main = sum(Q[k] * MM[k] / Fr(3) ** k for k in range(n + 1))
    corr = Fr(0)
    for d in range(1, n + 1):
        if 2 * d * c <= 1:
            continue
        a = lambda t: d - t / c
        shells = []
        lo = Fr(1, 2)
        while lo < d * c:
            hi = min(d * c, lo + mesh); shells.append((lo, hi)); lo = hi
        for b in itertools.product(range(n - d + 1), repeat=d):
            if sum(b) + d > n:
                continue
            B = Bcoef(Q, d, b)
            if B == 0:
                continue
            if B > 0:
                corr += B * J_clip(b, a(Fr(1, 2))) / factorial(d)
            else:
                Ep = sum((2 / (1 - hi) - 1) * (J_clip(b, a(lo)) - J_clip(b, a(hi))) for lo, hi in shells)
                corr += -B * Ep / factorial(d)
    return main, main - corr


def nu_int(fun, l, r):
    return mp.quad(lambda w: fun(w) * 2 / (mp.mpf(1) / 2 - w), [l, r])


def ref0_mp(g, K=K0, Kmeasure=K0, aplat=None):
    """(R0)-type reference with G(Kint - t) integrated against Gamma_{Kmeasure}."""
    u = mpf(U); z = mpf(Z)
    knots = [mpf(w) for w in WSF if w < U] + [u]
    nu_mass = 2 * mp.log(mp.mpf(1) / 2 / (mp.mpf(1) / 2 - u))
    Gu = Gval(g, u)
    low = mp.quad(lambda w: (Gval(g, w)) * 2 / (mp.mpf(1) / 2 - w), knots) + (mpf(B31) - nu_mass) * Gu
    Km = mpf(Kmeasure); Ki = mpf(K)
    gam = lambda t: 12 / (t * (6 - Km - 3 * t))
    tk = sorted(set([z, mp.mpf(1)] + [Ki - mpf(w) for w in WSF if z < Ki - mpf(w) < 1]))
    high = mp.quad(lambda t: Gval(g, Ki - t) * gam(t), tk)
    gmass = mp.quad(gam, [z, 1])
    plat = Gval(g, mpf(aplat if aplat is not None else A0))
    return low + high + (1 - mpf(B31) - gmass) * plat


def capfun(kind):
    if kind == "MV":
        return lambda x: 2 / (mp.mpf(1) / 2 - x)
    if kind == "IW":
        return lambda x: 8 / (mp.mpf(5) / 2 - 7 * x)
    if kind == "PO":
        return lambda x: 2 / (mp.mpf(3) / 4 - mp.mpf(5) / 2 * x)

VSTATED = {Fr("0.068"): Fr("0.00479965380604"), Fr("0.069"): Fr("0.00499590541870"),
           Fr("0.071"): Fr("0.00539207298921"), Fr("0.074"): Fr("0.00598537035154")}
TAB6 = {Fr("0.068"): (Fr("0.02963"), Fr("0.00158086121118"), Fr("0.001580"), Fr("0.001579")),
        Fr("0.069"): (Fr("0.02970"), Fr("0.00161631483137"), Fr("0.001615"), Fr("0.001614")),
        Fr("0.071"): (Fr("0.02407"), Fr("0.00142233675127"), Fr("0.0014215"), Fr("0.0014205")),
        Fr("0.074"): (Fr("0.01765"), Fr("0.00115360677656"), Fr("0.001153"), Fr("0.001152"))}
VNEW = {}
for c in sorted(VSTATED):
    kind, Q, lam, g = cert(c)
    main, eqlb = signed_EQ_lb(c, Q)
    r0 = ref0_mp(g)
    V = mpf(eqlb) + r0
    VNEW[c] = V
    check("arith06 c=%s: own signed-corner+R0 V=%.14f reproduces stated %s (|diff|<1e-12), corner penalty %.2e in (0,1e-4)"
          % (c, V, VSTATED[c], fl(main - eqlb)), abs(V - mpf(VSTATED[c])) < 1e-12 and 0 < main - eqlb < Fr(1, 10 ** 4))
    if c == Fr("0.071"):
        old = ref0_mp(g, K=K0, Kmeasure=K1, aplat=K1 - Z)
        check("arith06 c=.071 reference gain R0-R(Gamma_K1) = %.5e > 2.954224e-5" % (r0 - old), r0 - old > mpf(Fr("0.00002954224")))
    # plateau property and numerical falsification of the dual inequality on a grid
    ia0 = WSF.index(A0)
    check("arith06 c=%s: G constant on [a0,K1] and nondecreasing" % c,
          all(v == g[ia0] for v in g[ia0:]) and all(x <= y for x, y in zip(g, g[1:])))
    w = np.linspace(0, fl(K1), 1201)
    Gw = np.interp(w, [fl(x) for x in WSF], [fl(x) for x in g])
    Qf = np.array([fl(x) for x in Q])
    worst = 1.0
    for wi, gi in zip(w, Gw):
        S = np.linspace(0, wi, 301)
        val = (wi - .5) * (S + fl(lam)) - np.polyval(Qf[::-1], S / (3 * fl(c))) - gi
        worst = min(worst, val.min())
    check("arith06 c=%s: dual (w-.5)(S+lam)>=Q(S/3c)+G(w) on 1201x301 grid (min %.2e)" % (c, worst), worst > -1e-12)
    h, WA, U_, Ug = TAB6[c]
    tl = mp.quad(lambda x: (mpf(c) - x) * capfun(kind)(x), [mpf(h), mpf(c)])
    W = mpf(VSTATED[c]) - tl
    mu = c * h - h * h / 2
    check("arith06 c=%s table: W=V-tail=%.12f >= stated %.12f > U=%s; U/1.0005>grid>mu=%s" % (c, W, WA, U_, fl(mu)),
          W >= mpf(WA) - 1e-15 and W - mpf(WA) < 2e-7 and mpf(WA) > mpf(U_) and U_ / Fr("1.0005") > Ug > mu)
check("arith06 H'(K)<0 constants: .08*48/(3-K1)^2=%.3f<9, 12/(3-K0)=9, 6-K0-6z<0" % fl(Fr("0.08") * 48 / (3 - K1) ** 2),
      Fr("0.08") * 48 / (3 - K1) ** 2 < 9 and 12 / (3 - K0) == 9 and 6 - K0 - 6 * Z < 0)
# H(K) monotone for the c=.071 G, quadrature
kind, Q71, lam71, g71 = cert(Fr("0.071"))


def Hdef(g, K):
    K = mpf(K); z = mpf(Z)
    top = min(mp.mpf(1), K - mpf(A0)) if False else mp.mpf(1)
    plat = Gval(g, mpf(A0))
    gam = lambda t: 12 / (t * (6 - K - 3 * t))
    tk = sorted(set([z, mp.mpf(1)] + [K - mpf(w) for w in WSF if z < K - mpf(w) < 1]))
    return mp.quad(lambda t: (plat - Gval(g, K - t)) * gam(t), tk)

Hs = [Hdef(g71, K0 + (K1 - K0) * Fr(i, 6)) for i in range(7)]
check("arith06 H(K) nonincreasing on [K0,K1] (7 points, quadrature)", all(a >= b - 1e-20 for a, b in zip(Hs, Hs[1:])))
check("arith06 cutoffs .5+h: .52407 (IW) and .52963 (MV); exponents .04814/.028884, .05926/.035556",
      Fr("0.02407") * 2 == Fr("0.04814") and Fr("0.02407") * Fr(6, 5) == Fr("0.028884") and Fr("0.02963") * 2 == Fr("0.05926") and Fr("0.02963") * Fr(6, 5) == Fr("0.035556"))
# candidate semiprime combination (sieve05 SB with j in 3..5 only above .02408)
c, h = Fr("0.071"), Fr("0.02350")


def comb_cap(x):
    xx = Fr(mp.nstr(x, 25))
    iw = 8 / (Fr(5, 2) - 7 * xx)
    if xx >= Fr("0.02408"):
        iw = min(iw, 2 / (1 - (Fr(1, 2) + xx) + n_sieve06(Fr(1, 2) + xx, (3, 4, 5))))
    return mpf(iw)

tl = tail_quad(c, h, comb_cap, brk=(Fr("0.02408"),))
W = mpf(VSTATED[c]) - tl
check("arith06 optional SB combination h=.0235: W=%.12f > .00139565759835 > U=.001395" % W,
      W > mpf(Fr("0.00139565759835")) and Fr("0.001395") / Fr("1.0005") > Fr("0.001394") > c * h - h * h / 2)

# ================================================================ poly06 / poly06b
print("--- poly06-lowmoment-obstruction / poly06b")
c = Fr("0.071"); K = Fr("1.6687")
s_, x_, h_ = sp.symbols("s x h")
Iint = sp.integrate(sp.integrate(s_ * (sp.Rational(1, 2) + x_ - s_), (s_, x_, sp.Symbol("c"))), (x_, 0, h_))
check("poly06 I(h) closed form h(6c^2+6c^2h-8c^3-2h^2-h^3)/24",
      sp.simplify(Iint - h_ * (6 * sp.Symbol("c") ** 2 + 6 * sp.Symbol("c") ** 2 * h_ - 8 * sp.Symbol("c") ** 3 - 2 * h_ ** 2 - h_ ** 3) / 24) == 0)
check("poly06 omitted p<P^.001 angular weight <= .001^3/6",
      mp.quad(lambda s: mp.quad(lambda x: s * (mp.mpf(1) / 2 + x - s), [0, s]), [0, mp.mpf("0.001")]) <= mp.mpf("0.001") ** 3 / 6)
for h, al, lo_, hi_, Ts, Rr in [("0.0238", "0.24", "0.971", "1.168", "0.0014128", "0.0014127"),
                                 ("0.0238", "0.32", "0.962", "1.224", "0.00141505", "0.00141495"),
                                 ("0.02374", "0.32", "0.962", "1.224", "0.0014122", "0.0014121")]:
    h, al, lo_, hi_, Ts, Rr = map(Fr, (h, al, lo_, hi_, Ts, Rr))
    mu = c * h - h * h / 2
    I = mp.quad(lambda x: mp.quad(lambda s: s * (mp.mpf(1) / 2 + x - s), [x, mpf(c)]), [0, mpf(h)])
    G = mpf(mu) + mpf(al) * (I - mp.mpf("0.001") ** 3 / 6)
    check("poly06 row h=%s a=%s: mean %.14f > T*=%s > R, gap>7.9e-8, fmin/fmax inside [%s,%s]" % (h, al, G, Ts, lo_, hi_),
          G > mpf(Ts) > mpf(Rr) and G - mpf(Ts) > 7.9e-8 and 1 - al * c * K > lo_ and 1 + al * (K * K / 4 + mu) < hi_)
check("poly06 denominators: .5238+11*.071=1.3048<4/3, .5238+.74=1.2638; K^2/4<.7",
      Fr("0.5238") + 11 * c == Fr("1.3048") < Fr(4, 3) and Fr("0.5238") + 10 * Fr("0.074") == Fr("1.2638") and K * K / 4 < Fr("0.7"))
Dd, Pp, Hh = sp.symbols("D P H", positive=True)
check("poly06 two-large-sieve dyad algebra (1+4D^2/H)(P+4D^2)/D^2 = P/D^2+4+4P/H+16D^2/H",
      sp.expand((1 + 4 * Dd ** 2 / Hh) * (Pp + 4 * Dd ** 2) / Dd ** 2 - (Pp / Dd ** 2 + 4 + 4 * Pp / Hh + 16 * Dd ** 2 / Hh)) == 0)
# CRT centred product = Ramanujan sum / d
ok = True
for nn in range(0, 210):
    lhs = Fr(1)
    for p in (3, 5, 7):
        lhs *= (1 if nn % p == 0 else 0) - Fr(1, p)
    ram = sum(mp.cos(2 * mp.pi * bb * nn / 105) for bb in range(105) if math.gcd(bb, 105) == 1)
    ok &= abs(mpf(lhs) - ram / 105) < 1e-20
check("poly06 prod_p (1_{p|n}-1/p) = c_d(n)/d for d=105, all n<210", ok)
# poly06b: own high-precision LDL of the localising Hankel forms
mp.mp.dps = 260
ok = True; det = []
for c_, off, n, margin in [("0.068", 0, 30, "4.75e-32"), ("0.069", 1, 29, "1.77e-31"), ("0.071", 1, 28, "1.77e-30"), ("0.074", 0, 27, "2.04e-29")]:
    B = mpf(K) / mpf(c_)
    Mm = [mpf(x) for x in MM]
    C = mp.matrix(n + 1, n + 1)
    for i in range(n + 1):
        for j in range(n + 1):
            C[i, j] = B * Mm[i + j + off] - Mm[i + j + off + 1]
    # LDL^T
    Lm = mp.eye(n + 1); Dv = [mp.mpf(0)] * (n + 1)
    for i in range(n + 1):
        for j in range(i):
            Lm[i, j] = (C[i, j] - sum(Lm[i, k] * Lm[j, k] * Dv[k] for k in range(j))) / Dv[j]
        Dv[i] = C[i, i] - sum(Lm[i, k] ** 2 * Dv[k] for k in range(i))
    u = [mp.mpf(0)] * (n + 1); u[n] = mp.mpf(1)
    for j in range(n - 1, -1, -1):
        u[j] = -sum(Lm[k, j] * u[k] for k in range(j + 1, n + 1))
    q = [mp.mpf(0)] * (2 * n + off + 2)
    for i in range(n + 1):
        for j in range(n + 1):
            q[i + j + off] += B * u[i] * u[j]; q[i + j + off + 1] -= u[i] * u[j]
    obj = sum(qi * Mi for qi, Mi in zip(q, Mm)); err = sum(abs(qi) * Mi for qi, Mi in zip(q, Mm))
    good = all(x > 0 for x in Dv[:-1]) and Dv[-1] < 0 and abs(obj - Dv[-1]) < abs(Dv[-1]) * mp.mpf(10) ** -100 and -obj / err > mpf(margin)
    det.append("c=%s deg %d margin %s" % (c_, len(q) - 1, mp.nstr(-obj / err, 4)))
    ok &= good
    # positivity of y^off (B-y) p(y)^2 on [0,B] is structural; spot check
    ys = [B * k / 50 for k in range(51)]
    ok &= all(sum(qi * y ** i for i, qi in enumerate(q)) >= -mp.mpf(10) ** -150 * (1 + abs(y)) ** (len(q)) for y in ys)
mp.mp.dps = 30
check("poly06b own LDL: pivots D_0..D_{n-1}>0, D_n<0, margins exceed table; " + "; ".join(det), ok)

# ================================================================ harmonic06 / harmonic07
print("--- harmonic06 / harmonic07")
check("harmonic06 constants: 1/.49<3, 1/.49^2<5, 3*1.01624/.49<7, 1+2*42.2/log2<125",
      1 / 0.49 < 3 and 1 / 0.49 ** 2 < 5 and 3 * 1.01624 / 0.49 < 7 and 1 + 2 * 42.2 / math.log(2) < 125)
check("harmonic06 log-coefficient 9(5*12+3*12)+5*12=924, constant 9(55+66)+55+20=1164",
      9 * (5 * 12 + 3 * 12) + 5 * 12 == 924 and 9 * (5 * 11 + 3 * 22) + 5 * 11 + 20 == 1164)
check("harmonic06 A<=60 lam L Q/P, D0<7 lam Q/L, s<=2AD0/delta^2 -> 3360; condition 63*60=3780; 3e^3=%.2f<63" % (3 * math.e ** 3),
      2 * 60 * 7 * 4 == 3360 and 63 * 60 == 3780 and 3 * math.e ** 3 < 63)
L12 = 10 ** 12
check("harmonic06 L>=1e12: 9(924 log L+1165)/L=%.3e<5e-7; 3.36e15 count" % (9 * (924 * math.log(L12) + 1165) / L12),
      9 * (924 * math.log(L12) + 1165) / L12 < 5e-7 and 3360 * 10 ** 12 == 3.36e15)
# finite Fourier identity with prime powers (own code): F_w-C_w = sum_e (B_e/e) sum_{q|e} mu(e/q) q (A_q-1/q)
from sympy import factorint, mobius, divisors, primerange
ok = True
for P in (127, 307):
    ps = list(primerange(3, P + 1)); m = len(ps)
    small = [p for p in ps if p * p <= P]
    ds = [d for d in range(1, 150) if set(factorint(d)) <= set(small) and sum(factorint(d).values()) <= 4]
    tp = {p: Fr(p.bit_length(), P.bit_length()) for p in small}
    td = {d: math.prod([tp[p] ** e for p, e in factorint(d).items()]) if d > 1 else Fr(1) for d in ds}
    wts = {d: td[d] * Fr(R_.randrange(-7, 8), 5) for d in ds}
    Be = {}
    for d in ds:
        for e in divisors(d):
            Be[e] = Be.get(e, 0) + wts[d] / Fr(d // e)
    for N in [1, 45, 225, 9 * 25 * 7, R_.randrange(1, P * P)]:
        Aq = lambda q: Fr(sum(1 for l in ps if (N - l) % q == 0), m)
        lhs = sum(wts[d] * (Aq(d) - Fr(1, d)) for d in ds)
        rhs = sum(Be[e] * sum(mobius(e // q) * q * (Aq(q) - Fr(1, q)) for q in divisors(e)) / e for e in Be if e > 1)
        ok &= (lhs == rhs)
check("harmonic06 prime-power Fourier/Moebius identity (own code, 10 cases)", ok)
ok = True
for D in range(1, 800):
    f = factorint(D)
    lhs = sum(math.prod([Fr(1, p.bit_length()) ** e for p, e in factorint(d).items()]) for d in divisors(D) if all(p % 2 for p in factorint(d)))
    rhs = math.prod([(1 + Fr(1, p.bit_length())) ** e for p, e in f.items() if p % 2])
    ok &= lhs <= rhs
check("harmonic06 multiset divisor bound sum_{e|D} t_e <= prod (1+t_p)^{v_p} (D<800)", ok)
# harmonic07
b1 = 0.1 * (924 * math.log(L12) + 1165) / L12
b2 = math.exp(0.2) * 0.2 ** 8 / factorial(8)
b3 = math.exp(0.0072) * 0.0072 ** 8 / factorial(8)
b4 = 7 * 0.1 / L12 + 12 * 0.01 / L12 ** 2
check("harmonic07 LAP error %.4e < 2.8e-9 (with true log L, not 28)" % (b1 + b2 + b3 + b4), b1 + b2 + b3 + b4 < 2.8e-9)
check("harmonic07 7c=.497<.5<8c; .1*(c+7/L)<.0072; e^.2<1.23", 7 * 0.071 < 0.5 < 8 * 0.071 and 0.1 * (0.071 + 7e-12) < 0.0072 and math.exp(0.2) < 1.23)
check("harmonic07 sum log^2 n/n^2 = zeta''(2) = %.5f <= 6; max s^2 e^{-s/2}=16/e^2=%.3f<=3" % (mp.diff(mp.zeta, 2, 2), 16 / math.e ** 2),
      mp.diff(mp.zeta, 2, 2) < 6 and 16 / math.e ** 2 < 3)
check("harmonic07 |log(1+x)-x|<=2x^2 on |x|<=1/2", all(abs(math.log(1 + x) - x) <= 2 * x * x + 1e-15 for x in np.linspace(-0.5, 0.5, 2001)))
ps = list(primerange(3, 400))
check("harmonic07 gcd(q,N)>1 => at most one prime label l=N mod q (q<300, |N|<300)",
      all(sum(1 for p in ps if (p - N) % q == 0) <= 1 for q in range(2, 300) for N in range(-150, 300) if math.gcd(q, N) > 1))
fint = mp.quad(lambda t: (mp.exp(-t / 10) - 1) / t, [0, mp.mpf("0.071")])
check("harmonic07 f(t)=(e^{-tau t}-1)/t negative increasing on [0,.071]; reference exp(int f)=%.9f" % mp.exp(fint),
      all((math.exp(-0.1 * a) - 1) / a < (math.exp(-0.1 * b) - 1) / b < 0 for a, b in zip(np.linspace(1e-6, .071, 200), np.linspace(1e-6, .071, 200)[1:])))

# ================================================================ angular07
print("--- angular07-refereed-combination")
c, h = Fr("0.071"), Fr("0.02348")
tl = tail_quad(c, h, capsb_mp)
W = mpf(VSTATED[c]) - tl
mu = c * h - h * h / 2
check("angular07 tail quad %.13f <= stated .00399820748454; W=%.13f>.00139386550467>U=.0013936" % (tl, W),
      tl <= mpf(Fr("0.00399820748454")) and W > mpf(Fr("0.00139386550467")) and Fr("0.00139386550467") > Fr("0.0013936"))
check("angular07 mu=.0013914248, U/1.0005>Ug>mu, Ug-mu-1.3e-7=%.7f>1.2e-6, 2*.71*.073/d^2<8e10, exps .04696/.028176" % fl(Fr("0.0013928") - mu - Fr("0.00000013")),
      mu == Fr("0.0013914248") and Fr("0.0013936") / Fr("1.0005") > Fr("0.0013928") > mu and Fr("0.0013928") - mu - Fr("0.00000013") > Fr("0.0000012")
      and 2 * Fr("0.71") * Fr("0.073") / Fr("0.0000012") ** 2 < 8 * 10 ** 10 and 2 * h == Fr("0.04696") and Fr(6, 5) * h == Fr("0.028176"))
check("angular07 SB cap nondecreasing in t on [.5,.571]", all(cap_sb(Fr(500 + i, 1000)) <= cap_sb(Fr(501 + i, 1000)) for i in range(71)))

# ================================================================ sieve07
print("--- sieve07-semiprime-trilinear")
maxerr = 0.0
for s in (3, 5, 7, 11, 13, 17, 19, 23, 29, 31):
    e = np.exp(2j * np.pi * np.arange(s) / s)
    inv = [0] + [pow(x, -1, s) for x in range(1, s)]
    Kl = np.array([sum(e[(x + zz * inv[x]) % s] for x in range(1, s)) for zz in range(s)]) / math.sqrt(s)
    for a in range(1, s):
        for b in range(1, s):
            acc = np.zeros(s, dtype=complex)
            for x in range(1, s):
                for y in range(1, s):
                    acc[(a * inv[x] + b * inv[y]) % s] += e[(x + y) % s]
            acc /= math.sqrt(s)
            for zz in range(s):
                if zz:
                    iz = inv[zz]
                    rhs = e[(a + b) * iz % s] * Kl[a * b * iz * iz % s] - 1 / math.sqrt(s)
                else:
                    rhs = (s * (a == b) - 1) / math.sqrt(s)
                maxerr = max(maxerr, abs(acc[zz] - rhs))
check("sieve07 local identity K_s(z;a,b)=e((a+b)/z)Kl(ab/z^2)-s^-1/2, K_s(0)=(s1_{a=b}-1)/sqrt s (own derivation via x,y count; s<=31)", maxerr < 1e-9, "max err %.1e" % maxerr)
JJ, Mq, Xq = sp.symbols("J M q", positive=True)
# exponent algebra: R^2 <= X^2/(M J^2) * (M/sqrt q) * sqrt(T1*T2), T1=(HJ)^2
eH = -1 + mM + nL + tq; eK = tq - mM; eB = eH + nL; eC = 2 * nL
eta = sp.Symbol("eta")
pre = 2 - mM - 2 * nL + mM - tq / 2 + eB  # X^2/(MJ^2) * M/sqrt q * HJ
t1 = pre + (eB + eC + eK) / 2
t2 = pre + (eC + 2 * eK + tq * (sp.Rational(1, 2) - eta)) / 2
check("sieve07 R^2 terms = X^(1/2) M J^2 q^(3/2) and X J q^(7/4-eta/2)",
      sp.simplify(t1 - (sp.Rational(1, 2) + mM + 2 * nL + sp.Rational(3, 2) * tq)) == 0 and sp.simplify(t2 - (1 + nL + (sp.Rational(7, 4) - eta / 2) * tq)) == 0)
nt1 = sp.solve(sp.Eq(t1.subs(mM, 1 - tt).subs(tq, tt), 2), nL)[0]
nt2 = sp.solve(sp.Eq(t2.subs(mM, 1 - tt).subs(tq, tt).subs(eta, sp.Rational(1, 8)), 2), nL)[0]
check("sieve07 n_tri=min{(1-t)/4, 1-27t/16} at eta=1/8", sp.simplify(nt1 - (1 - tt) / 4) == 0 and sp.simplify(nt2 - (1 - sp.Rational(27, 16) * tt)) == 0)
check("sieve07 ranges: .36+.25+2.5*.525=1.9225<2; Y0<=X^.64<r^1.5 (r>=X^.429 -> .6435); sqrt p/sqrt r<=X^-.179<q^-1/8",
      Fr("0.36") + Fr(1, 4) + Fr(5, 2) * Fr("0.525") == Fr("1.9225") and Fr("0.64") < Fr("1.5") * Fr("0.429") and Fr("0.071") / 2 - Fr("0.429") / 2 < -Fr("0.525") / 8)
ntri = lambda t: min((1 - t) / 4, 1 - Fr(27, 16) * t)
check("sieve07 quoted values t=.523: tri .1174375 vs moment .116375; t=.52374: .11618875 vs .1160975",
      ntri(Fr("0.523")) == Fr("0.1174375") and n_sieve06(Fr("0.523")) == Fr("0.116375") and ntri(Fr("0.52374")) == Fr("0.11618875") and n_sieve06(Fr("0.52374")) == Fr("0.1160975"))
lo_, hi_ = Fr("0.52"), Fr("0.525")
for _ in range(80):
    mid_ = (lo_ + hi_) / 2
    if ntri(mid_) > n_sieve06(mid_):
        lo_ = mid_
    else:
        hi_ = mid_
check("sieve07 gain region: n_tri>n on (1/2, t*) with t*=%.7f ~ 11/21; none for t>=.5239" % fl(lo_),
      abs(lo_ - Fr(11, 21)) < Fr(1, 10 ** 12) and ntri(Fr("0.5239")) < n_sieve06(Fr("0.5239")) and ntri(Fr("0.51")) > n_sieve06(Fr("0.51")))


def capsb_tri(x):
    t = Fr(1, 2) + Fr(mp.nstr(x, 25))
    nn = n_sieve06(t)
    if Fr("0.51") <= t <= Fr("0.525"):
        nn = max(nn, ntri(t))
    return mpf(min(8 / (6 - 7 * t), 2 / (1 - t + nn)))

dtail = tail_quad(Fr("0.071"), Fr("0.02374"), capsb_mp) - tail_quad(Fr("0.071"), Fr("0.02374"), capsb_tri, brk=(Fr(11, 42),))
check("sieve07 effect on sieve06 h=.02374 tail if granted: reduction %.2e (< 1e-9, negligible)" % dtail, 0 <= dtail < 1e-9)

# ================================================================ arith07
print("--- arith07-broad-transport-frontier")
c = Fr("0.074")
kind, Q, lam, g = cert(c)
ia0 = WSF.index(A0)
dG = mpf(g[ia0]) - Gval(g, mpf(U))
check("arith07 d=G(a0)-G(u)=%.12f = .505610936805" % dG, abs(dG - mpf(Fr("0.505610936805"))) < 1e-15)
xx = sp.symbols("xx")
check("arith07 diagonal S=w=3cx: (w-.5)(w+lam)-G(a0)-Q(x) = -lam/2-G(a0)+3c(lam-.5)x+9c^2x^2-Q(x)",
      sp.expand((3 * sp.Symbol("c") * xx - sp.Rational(1, 2)) * (3 * sp.Symbol("c") * xx + sp.Symbol("l")) - (-sp.Symbol("l") / 2 + 3 * sp.Symbol("c") * (sp.Symbol("l") - sp.Rational(1, 2)) * xx + 9 * sp.Symbol("c") ** 2 * xx ** 2)) == 0)
xs = np.linspace(fl(K1 / (3 * c)), fl(2 / (3 * c)), 20001)
Qf = np.array([fl(v) for v in Q])
pv = -fl(lam) / 2 - fl(g[ia0]) + 3 * fl(c) * (fl(lam) - .5) * xs + 9 * fl(c) ** 2 * xs ** 2 - np.polyval(Qf[::-1], xs)
check("arith07 new diagonal polynomial >0 on [K1/3c,2/3c] (grid min %.4f)" % pv.min(), pv.min() > 0)
w = np.linspace(0, 2, 1601); worst = 1.0
for wi in w:
    S = np.linspace(0, wi, 301)
    gi = np.interp(wi, [fl(x) for x in WSF], [fl(x) for x in g])
    worst = min(worst, ((wi - .5) * (S + fl(lam)) - np.polyval(Qf[::-1], S / (3 * fl(c))) - gi).min())
check("arith07 dual inequality on enlarged triangle 0<=S<=w<=2 (grid min %.2e)" % worst, worst > -1e-12)
check("arith07 H'(K)<= f(K-1)[-9+.08*48] = -5.16 f(K-1) on [5/3,2]", -9 + Fr("0.08") * 48 == Fr("-5.16"))
H0 = Hdef(g, K0)
rows = [("5/3", ".3112", ".3147", ".3163", "0"), ("1.67", ".3145", ".3180", ".3196", ".00167676"), ("1.674", ".3183", ".3218", ".3234", ".00359093"),
        ("1.678", ".3218", ".3253", ".3270", ".00540190"), ("1.68", ".3236", ".3271", ".3287", ".00626919"), ("1.70", ".3380", ".3415", ".3431", ".01355004"),
        ("7/4", ".3518", ".3553", ".3569", ".02056340")]
cols = [(Fr("0.03"), Fr("0.00178"), Fr("0.001775")), (Fr("0.05"), Fr("0.00246"), Fr("0.002455")), (Fr("0.074"), Fr("0.00275"), Fr("0.002745"))]
tails = {hh: (mp.quad(lambda x: (mpf(c) - x) * capfun("IW")(x), [mpf(hh), mpf(c)]) if hh < c else mp.mpf(0)) for hh, _, _ in cols}
V74 = mpf(VSTATED[c])
ok = True; minmargin = 1
for Ks, b1_, b2_, b3_, gain_s in rows:
    Kf = Fr(Ks)
    gain = H0 - Hdef(g, Kf)
    ok &= gain >= mpf(Fr("0" + gain_s) if gain_s != "0" else 0) - 1e-12 and (gain - mpf(Fr("0" + gain_s) if gain_s != "0" else 0)) < 1e-6
    for bs, (hh, U_, Ug) in zip((b1_, b2_, b3_), cols):
        W = V74 + gain - dG * (mpf(Fr("0" + bs)) - mpf(B31)) - tails[hh]
        minmargin = min(minmargin, W - mpf(U_))
        ok &= W > mpf(U_) and U_ / Fr("1.0005") > Ug > c * hh - hh * hh / 2
check("arith07 21 table cells: own H(K0)-H(L) gains match, W>U for every (L,beta,h); min margin %.2e" % minmargin, ok)
# necessary b from six-defect formula
ok = True; vals = []
for Ks, bmin in [("5/3", ".30802549"), ("1.67", ".31132985"), ("1.674", ".31525184"), ("1.678", ".31912742"), ("1.68", ".32104806"), ("7/4", ".38178")]:
    Kf = mpf(Fr(Ks)); u = mpf(U); z = mpf(Z)
    Mu = 2 * u - 2 * (mp.mpf(1) / 2 - u) * mp.log(mp.mpf(1) / 2 / (mp.mpf(1) / 2 - u))
    GF = mp.quad(lambda t: (t - z) * 12 / (t * (6 - Kf - 3 * t)), [z, 1])
    bb = (Kf - mp.mpf(1) / 2 - z - Mu - GF) / (Kf - u - z)
    vals.append(mp.nstr(bb, 9)); ok &= bb >= mpf(Fr("0" + bmin)) and bb - mpf(Fr("0" + bmin)) < 1e-5
check("arith07 necessary-b values " + ", ".join(vals), ok)
check("arith07 sparse exponents 2h/1.2h: .06/.036, .10/.06, .148/.0888", all(2 * hh == e1 and Fr(6, 5) * hh == e2 for hh, e1, e2 in
      [(Fr("0.03"), Fr("0.06"), Fr("0.036")), (Fr("0.05"), Fr("0.1"), Fr("0.06")), (Fr("0.074"), Fr("0.148"), Fr("0.0888"))]))

# ================================================================ poly-m23
print("--- poly-m23")
check("poly-m23 [j>=2]=C(j,2)-2C(j,3), [j=2]=C(j,2)-3C(j,3) for j<=3",
      all(int(j >= 2) == comb(j, 2) - 2 * comb(j, 3) and int(j == 2) == comb(j, 2) - 3 * comb(j, 3) for j in range(4)))
Kk, Dd_, Xx = sp.symbols("K D X")
ff = lambda x: x * (x - 1)
check("poly-m23 (2): f(K)-(2K-1)(.5+D)+.25+2X = f(K-.5)+2X-(2K-1)D",
      sp.expand(ff(Kk) - (2 * Kk - 1) * (sp.Rational(1, 2) + Dd_) + sp.Rational(1, 4) + 2 * Xx - (ff(Kk - sp.Rational(1, 2)) + 2 * Xx - (2 * Kk - 1) * Dd_)) == 0)
hh_, ww_, bb_, aa_ = sp.symbols("h w beta a")
check("poly-m23 triple algebra f(h-w)-beta(3a-h+w) = f(h)-beta(3a-h)-(2h-1+beta-w)w",
      sp.expand(ff(hh_ - ww_) - bb_ * (3 * aa_ - hh_ + ww_) - (ff(hh_) - bb_ * (3 * aa_ - hh_) - (2 * hh_ - 1 + bb_ - ww_) * ww_)) == 0)
check("poly-m23 mu=f(1.67)=1.1189, f(1.68)=1.1424", ff(Fr("1.67")) == Fr("1.1189") and ff(Fr("1.68")) == Fr("1.1424"))


def Ucap(a):
    a = mpf(a)
    f1 = lambda t: (a - t) * 8 / (6 - 7 * t) / t
    f2 = lambda t: (a - t) * 2 / (1 - t) / t
    b = min(a, mp.mpf("0.6666"))
    v = mp.quad(f1, [mp.mpf(1) / 2, b])
    if a > b:
        v += mp.quad(f2, [b, a])
    return v

PM = [('1.67', '.635', '.045', '0', '.04753', '.04825', '.762', '.001'), ('1.67', '.662', '.070', '0', '.06082', '.0616', '.942', '.001'),
      ('1.68', '.659', '.060', '0', '.06111', '.0619', '.953', '.001'), ('1.67', '.656', '.050', '.994', '.03498', '.0357', '.673', '.001'),
      ('1.67', '.668', '.060', '1.003', '.04182', '.0425', '.718', '.001'), ('1.67', '.680', '.070', '1.015', '.04967', '.0504', '.781', '.001'),
      ('1.67', '.692', '.080', '1.031', '.05865', '.0600', '.901', '.0023'), ('1.67', '.698', '.083', '1.035', '.06175', '.0621', '.962', '.0004'),
      ('1.68', '.676', '.060', '1.033', '.04704', '.0480', '.760', '.0016'), ('1.68', '.694', '.075', '1.055', '.06037', '.0611', '.927', '.001')]
ok = True; det = []
for row in PM:
    band, a, k, mu, T, X, Bv, goal = [Fr("0" + s if s.startswith(".") else s) for s in row]
    Ua = Ucap(a); best = -1
    for j in range(200):
        l = K0 + (band - K0) * Fr(j, 200); hcell = l + (band - K0) / 200
        p = hcell - Fr(1, 2) + k
        ok &= 1 < p < 2 * a and hcell < 3 * a
        be = ff(p) / (2 * a - p)
        Rr = mp.mpf(0)
        if mu == 0:
            be = max(be, ff(hcell) / (3 * a - hcell))
            ok &= K0 + Fr(1, 2) + be >= 5
        else:
            hc, muf, bef, af = fl(hcell), fl(mu), fl(be), fl(a)
            G = lambda v: np.maximum(0, np.maximum((hc - v) * (hc - v - 1) - muf, (hc - v) * (hc - v - 1) - bef * (3 * af - hc + v)))
            ok &= float(G(np.array([0.072]))[0]) == 0
            xg, wg = np.polynomial.legendre.leggauss(400)
            vv = 0.036 + 0.036 * xg
            Rr = mp.mpf(float(0.036 * np.sum(wg * G(vv) * 2 / (0.5 - vv))))
        val = (mpf(be) * Ua + Rr - mpf(ff(l - Fr(1, 2)))) / 2
        best = max(best, val)
    gain = (2 * (X - T) - (2 * band - 1) * Fr("0.0001")) / (mu if mu else ff(band))
    trunc = Fr(1, 16) - (1 - Bv) ** 2 / 4
    ok &= best < mpf(T) and gain > goal and Fr("1.0005") * X < trunc
    det.append(mp.nstr(best, 8))
check("poly-m23 10 rows: own max-cell bound < T (%s), H_kappa gains, truncated-X 1.0005x<1/16-(1-B)^2/4" % ",".join(det), ok)
def _len(u, B=mp.mpf("0.762")):
    lo = max(u, mp.mpf(1) / 2 - u); hi = min(mp.mpf(1) / 2, B - u)
    return max(mp.mpf(0), hi - lo)
Xtr = mp.quad(_len, [0, mp.mpf(1) / 4, mp.mpf("0.262"), mp.mpf("0.381"), mp.mpf(1) / 2])
check("poly-m23 truncated-X limit by 2-D quadrature at B=.762: %.8f = 1/16-(1-B)^2/4" % Xtr, abs(Xtr - (mp.mpf(1) / 16 - (1 - mp.mpf("0.762")) ** 2 / 4)) < 1e-10)
check("poly-m23 exponents: B=.673 -> .346/.2076, B=.901 -> .802/.4812", 2 * Fr("0.673") - 1 == Fr("0.346") and Fr(3, 5) * Fr("0.346") == Fr("0.2076") and 2 * Fr("0.901") - 1 == Fr("0.802") and Fr(3, 5) * Fr("0.802") == Fr("0.4812"))

# ================================================================ sieve-m23
print("--- sieve-m23")
tt_, ww2, LL = sp.symbols("t w L", positive=True)
# Selberg 2-dim: count <= (P/B)/G, G ~ (C/2) log^2 z, log z = (1-t-w)L/2; divide by m=P/L; sum dq/q -> dt/t, sum R(v) -> L dw
check("sieve-m23 (1) density: per (q,v) L/[B C_M (1/2)((1-t-w)L/2)^2], 1/(B C_M)<=R_N(v)/q, sum 1/q->dt/t, sum R_N->L dw gives 8/(t(1-t-w)^2)",
      sp.simplify(LL / (sp.Rational(1, 2) * ((1 - tt_ - ww2) * LL / 2) ** 2) * (1 / tt_) * LL - 8 / (tt_ * (1 - tt_ - ww2) ** 2)) == 0)
check("sieve-m23 z range on R: exponent (1-t-w)/2 in [.07,.25]", (1 - Fr("0.68") - Fr("0.18")) / 2 == Fr("0.07") and (1 - Fr("0.5")) / 2 == Fr("0.25"))
# G_M/C_M >= G_2/C_2: normalising-product ratio equals C_M/C_2 prime by prime
check("sieve-m23 prod(1+h_M)/prod(1+h_2) = C_M/C_2 = prod_{p|M,p>2}(p-2)/(p-1) (p=3..97)",
      all(Fr(1 + Fr(1, p - 1)) / (1 + Fr(2, p - 2)) == (1 - Fr(1, p)) * Fr(p * (p - 2), (p - 1) ** 2) for p in primerange(3, 100)))
# numeric two-dimensional Selberg G_2(z)
Nz = 10 ** 6
hv = np.ones(Nz + 1)
hv[0] = 0
pr = np.array(list(primerange(2, Nz + 1)))
for p in pr:
    hp = 1.0 if p == 2 else 2.0 / (p - 2)
    hv[p::p] *= hp
    if p * p <= Nz:
        hv[p * p::p * p] = 0
C2 = 0.5
for p in pr[1:]:
    C2 *= (p - 1) ** 2 / (p * (p - 2))
resid = []
for zz in (10 ** 4, 10 ** 5, 10 ** 6):
    Gz = hv[1:zz + 1].sum()
    resid.append((Gz - C2 / 2 * math.log(zz) ** 2) / math.log(zz))
check("sieve-m23 G_2(z)=(C_2/2)log^2 z+O(log z): (G-main)/log z = %s bounded and stable" % ",".join("%.3f" % r for r in resid),
      max(abs(r) for r in resid) < 3 and max(resid) - min(resid) < 0.5)

slopesI = (Fr("0.568"), Fr("0.081"), [650, 715, 770, 920, 980, 825])
slopesB = (Fr("0.576"), Fr("0.080"), [600, 667, 720, 830, 915, 735])
slopesMV = (Fr("0.562"), Fr("0.096"), [650, 720, 810, 970, 1130, 890])
slopesPO = (Fr("0.572"), Fr("0.071"), [665, 712, 786, 957, 980, 820])
XIB = [(Fr(1, 2), Fr(34, 67) - Fr(1, 10 ** 5), 240, 184, 217), (Fr(34, 67) - Fr(1, 10 ** 5), Fr(12, 23), 8, 5, 5), (Fr(12, 23), Fr(32, 61) - Fr(1, 10 ** 5), 32, 32, 43),
       (Fr(32, 61) + Fr(1, 10 ** 5), Fr(8, 15), 24, 16, 17), (Fr(8, 15), Fr(7, 13) - Fr(1, 10 ** 5), 48, 40, 49), (Fr(7, 13) + Fr(1, 10 ** 5), Fr(6, 11), 16, 11, 12),
       (Fr(6, 11), Fr(4, 7) - Fr(1, 10 ** 5), 32, 28, 35)]


def angular_m23(a, kind):
    a = mpf(a)
    ang = lambda c0, A, B: (lambda t: (a - t) * c0 / (A - B * t) / t)
    if kind == "MV":
        return mp.quad(ang(2, 1, 1), [0.5, a])
    if kind == "PO":
        return mp.quad(ang(4, 4, 5), [0.5, a])
    v = mp.quad(ang(8, 6, 7), [0.5, a])
    if kind == "Xi":
        for lo, hi, c0, A, B in XIB:
            if mpf(lo) < a:
                h2 = min(mpf(hi), a)
                v += mp.quad(ang(c0, A, B), [mpf(lo), h2]) - mp.quad(ang(8, 6, 7), [mpf(lo), h2])
    return v


def residual_m23(H, pars, keep=Fr(0), base=None, n=5000):
    a, r, vals = pars
    L0 = 1 / (3 * a - H + r)
    sc = (3 * a - base + r) * L0 if base is not None else Fr(1)
    R = int(n * r)
    gl_t, gw_t = np.polynomial.legendre.leggauss(4)
    gl_w, gw_w = np.polynomial.legendre.leggauss(3)
    tedges = np.linspace(0.5, 0.68, 1801)
    tm = ((tedges[:-1, None] + tedges[1:, None]) / 2 + (tedges[1:, None] - tedges[:-1, None]) / 2 * gl_t[None, :]).ravel()
    twt = (np.repeat((tedges[1:] - tedges[:-1]) / 2, 4) * np.tile(gw_t, 1800))
    tot = 0.0
    af, Hf, L0f = fl(a), fl(H), fl(L0)
    lam = L0f * np.maximum(af - tm, 0)
    for j in range(int(keep * n), R):
        zq, x = divmod(j * 5, R)
        Bw = (vals[zq] * (R - x) + vals[zq + 1] * x) / (100 * R) * fl(sc)
        w0, w1 = j / n, (j + 1) / n
        for gx, gw in zip(gl_w, gw_w):
            wv = (w0 + w1) / 2 + (w1 - w0) / 2 * gx
            F = np.maximum(1 / 3 + Bw * ((Hf - wv) / 3 - tm) - lam, 0)
            tot += (w1 - w0) / 2 * gw * np.sum(twt * 8 * F / (tm * (1 - tm - wv) ** 2))
    return tot, fl(L0) * fl(angular_m23(a, "Iw")) if False else tot


vals_chk = []
ok = True
for H, pars, kind, claim, angA, resA in [(K0, slopesI, "Iw", "0.1836", "0.127957894", "0.055613178"), (K0, slopesI, "Xi", "0.1820", None, None),
                                         (K1, slopesI, "Iw", "0.1869", None, None), (K1, slopesI, "Xi", "0.1851", None, None),
                                         (Fr("1.68"), slopesB, "Iw", "0.2044", None, None), (Fr("1.68"), slopesB, "Xi", "0.2025", None, None),
                                         (K0, slopesMV, "MV", "0.2102", None, None), (K0, slopesPO, "PO", "0.1628", None, None)]:
    a, r, _ = pars
    L0 = 1 / (3 * a - H + r)
    ang = mpf(L0) * angular_m23(a, kind)
    res = residual_m23(H, pars)[0]
    tot = fl(ang) + res
    vals_chk.append("%s/%s %.5f" % (fl(H), kind, tot))
    ok &= tot < float(claim)
    if angA:
        ok &= fl(ang) <= float(angA) + 1e-12 and res <= float(resA) and float(resA) - res < 2e-4
        vals_chk.append("ang %.9f res %.7f" % (fl(ang), res))
check("sieve-m23 triple caps (own quadrature; Xi bands copied, unverified): " + "; ".join(vals_chk), ok)
# section 4
def Delta(K, b, u, z):
    K, b, u, z = map(mpf, (K, b, u, z))
    A = 6 - K
    M = 2 * u - 2 * (mp.mpf(1) / 2 - u) * mp.log(mp.mpf(1) / 2 / (mp.mpf(1) / 2 - u))
    G = 12 * ((z / A) * mp.log(z) + (mp.mpf(1) / 3 - z / A) * mp.log((A - 3 * z) / (A - 3)))
    return z * (1 - b) + (K - u) * b + M + G - (K - mp.mpf(1) / 2)

Gq = mp.quad(lambda t: (t - mp.mpf("0.92")) * 12 / (t * (6 - mpf(K0) - 3 * t)), [mp.mpf("0.92"), 1])
Dz = Delta(K0, 0, 0, Fr("0.92")) - (mp.mpf("0.92") - (mpf(K0) - mp.mpf(1) / 2))   # = M(0) + G = G
check("sieve-m23 G(K,z) closed form = int_z^1 (t-z)Gamma_K dt (K0, z=.92): %.10f" % Gq, abs(Gq - Dz) < 1e-20)
check("sieve-m23 Delta(K1,.31,.072,.92)=%.6f<0 (K band [K0,K1))" % Delta(K1, B31, U, Z), Delta(K1, B31, U, Z) < 0)
dkeep = Fr("0.0004")
tiny = 2 * mp.log(mp.mpf(1) / 2 / (mp.mpf(1) / 2 - mpf(dkeep)))
a, r, _ = slopesI
c0 = fl(mpf(1 / (3 * a - K0 + r)) * angular_m23(a, "Iw")) + residual_m23(K0, slopesI, keep=dkeep, base=K0)[0]
c1 = fl(mpf(1 / (3 * a - K1 + r)) * angular_m23(a, "Iw")) + residual_m23(K1, slopesI, keep=dkeep, base=K0)[0]
ok = c1 > c0 and c0 <= 0.183063072 + 1e-9 and c1 <= 0.186159744 + 1e-9
low = []
for t, u1, z1, g1, iw in [('.6229', '.0687', '.9187', '.0563', '.10117'), ('.6400', '.0647', '.9159', '.0460', '.0923'), ('.6500', '.0628', '.9149', '.0389', '.0835'),
                          ('.6600', '.0599', '.9133', '.0334', '.0702'), ('.6667', '.0571', '.9117', '.0311', '.0574'), ('.6700', '.0554', '.9108', '.0304', '.0498'),
                          ('.6750', '.0523', '.9091', '.0302', '.0362'), ('.6801', '.0487', '.9072', '.0306', '.0200'), ('.6820', '.0472', '.9064', '.0310', '.0133'),
                          ('.6850', '.0446', '.9050', '.0320', '.0021')]:
    t, u1, z1, g1, iw = [Fr("0" + s) for s in (t, u1, z1, g1, iw)]
    lb = 0.31 - c0 - fl(tiny) - fl(Delta(K0, B31, u1, z1)) / fl(g1)
    low.append("%.5f" % lb)
    ok &= lb > fl(iw) and 1 - (K0 - u1 - z1) / g1 < 0 and K0 - z1 - u1 - g1 > t and (c1 - c0) / fl(K1 - K0) < 0.655 / fl(g1) and z1 >= Fr("0.8948")
    ok &= 12 * (1 - z1) ** 2 / (2 * z1 * (3 - Fr("1.68")) ** 2) < Fr("0.035")
check("sieve-m23 sec.4 (Iwaniec): own c0=%.6f c1=%.6f; 10 exact-double lower fractions %s exceed table" % (c0, c1, ",".join(low)), ok)

# ================================================================ Lean-facing finite identities
print("--- M23Rows / M23Sweep / M23Density (finite content only; no Lean build)")
check("M23Rows row identities: C(k,1)+C(k,3)=C(k,0)+C(k,2) (1<=k<=3); 3C(k,3)<=C(k,2) (k<=3)",
      all(comb(k, 1) + comb(k, 3) == comb(k, 0) + comb(k, 2) for k in (1, 2, 3)) and all(3 * comb(k, 3) <= comb(k, 2) for k in range(4))
      and comb(4, 1) + comb(4, 3) != comb(4, 0) + comb(4, 2))


def pf(n):
    out = []; q = 2
    while q * q <= n:
        while n % q == 0:
            out.append(q); n //= q
        q += 1
    if n > 1:
        out.append(n)
    return out

ok = True; cnt = 0
for P in range(2, 50):
    for n in range(1, P * P):
        fs = pf(n)
        for y in range(1, P):
            if not (P < (y + 1) ** 2):
                continue
            low_ = math.prod([q for q in fs if q <= y])
            k = sum(1 for q in fs if y < q < P)
            good = int(any(q >= P for q in fs))
            cut = int(low_ * P <= n)
            ok &= cut + 2 * comb(k, 3) == good + comb(k, 2)
            if n < (y + 1) ** 3:
                ok &= cut == good + comb(k, 2)
            cnt += 1
check("M23Sweep row_identity/pair_only exhaustively for P<50, n<P^2, valid y (%d triples)" % cnt, ok)
a_, m_, v_ = Fr(1069, 2500), Fr(1533, 4000), Fr(2833, 50000)
C1 = Fr(5, 3) - m_ + Fr(6, 25) * (1 - 2 * a_)
num = Fr(2, 3) - Fr(1, 10000) - Fr(25, 24) * v_ - Fr(6, 25) * a_ ** 2
check("M23Density certificate: [2/3-1e-4-(25/24)v-(6/25)a^2]/C1 = %.7f > a=.4276 (margin %.1e)" % (fl(num / C1), fl(num / C1 - a_)), num / C1 > a_)
s_, b_, d_, K_ = sp.symbols("s b d K")
ok = True
for bval in (0, 1):
    rhs = (Fr(5, 3) - m_ + Fr(6, 25) * (1 - 2 * a_)) * bval + Fr(25, 24) * (s_ - m_) ** 2 + (K_ - Fr(5, 3) + a_ * m_ + Fr(6, 25) * a_ ** 2)
    # worst d = K*b - b*s ; difference must be (25/24)(s-m+(12/25)(b-a))^2 + (K-5/3)*(1-b)... check >= 0 identity
    diff = sp.expand(rhs - ((K_ * bval - bval * s_) + a_ * s_))
    ok &= sp.simplify(diff - (sp.Rational(25, 24) * (s_ - m_ + sp.Rational(12, 25) * (bval - a_)) ** 2 + (1 - bval) * (K_ - sp.Rational(5, 3)))) == 0
check("M23Density row_price: slack = (25/24)(s-m+(12/25)(b-a))^2 + (1-b)(K-5/3) >= 0 for b in {0,1}", ok)
check("M23Density: hmass alone with s>=0 gives sum good >= (K-1-1e-4)/K |I| = %.5f|I| at K=5/3" % fl((K0 - 1 - Fr(1, 10000)) / K0),
      (K0 - 1 - Fr(1, 10000)) / K0 > Fr(2, 5) - Fr(1, 10000))

n_ok = sum(1 for _, ok in RESULTS if ok)
print("time %.1fs" % (time.time() - T0))
if n_ok == len(RESULTS):
    print("ALL PASS (%d items)" % len(RESULTS))
else:
    print("FAILURES: %d of %d" % (len(RESULTS) - n_ok, len(RESULTS)))
    sys.exit(1)
