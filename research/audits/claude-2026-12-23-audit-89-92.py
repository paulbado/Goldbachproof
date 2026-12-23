"""Independent checks for the audit of PRs #89-#92 and their linked supplements.
Standard library + sympy + scipy. Run: python3 -I claude-2026-12-23-audit-89-92.py"""
from fractions import Fraction as Fr
from math import log
import random
import sympy as sp

# ---------- #89 (2): simplex integrals, exact
s, h = sp.symbols('s h', positive=True)
C = sp.Symbol('C', positive=True)
tot = sp.integrate(C*8/(1+2*s)*s**2/12, (s, 0, h))
assert sp.simplify(tot - C/12*(sp.log(1+2*h)-2*h+2*h**2)) == 0
exc = sp.integrate(C*4*s**2/12, (s, 0, h))
assert sp.simplify(exc - C*h**3/9) == 0
print('#89 (2) at 7/4:', float((16/12)*(log(1.5)-0.5+0.125)), 16*(1/4)**3/9, '= 1/36')

# ---------- #89 section 2: pair-split margins over the band
for K in [Fr(5,3), Fr(17,10), Fr(7,4)]:
    eta = Fr(1,10**6); V = K-1+3*eta
    assert 2*(K-V) - 2*K/3 > V            # each pair of giants exceeds V
    assert K - Fr(3,2)*(K-V) < Fr(26,100)  # x < .26
    assert 1 - K/3 - 3*eta > Fr(40,100)    # g3 > K-V-t >= 1-K/3 > .40

# ---------- #89 section 3/4: random partitions and the active-term costs (4)
rng = random.Random(8992)
worst = -1
for trial in range(200000):
    K = 5/3 + rng.random()*(7/4-5/3); v = K-1; d = 1e-3; eta = d/1000
    U = 1-v/4-10*eta; W = K-U; V = v+3*eta
    # case (i): a<=v/2+eta, x,y<=U ; case (ii): a<=W-.5-d, min(x,y)>=1-3eta-a and Y>.65
    a = rng.random()*(v/2+eta); x = rng.random()*U; y = K-a-x
    if 0 < y <= U:
        R = max(0, v-2*a)
        sh = [j for j in (x, y) if j < v]
        b0 = sum(v-j for j in (x, y) if j < v)
        sv = b0/2
        for act in ([], [0], [1], [0, 1]):
            js = [sh[i] for i in act if i < len(sh)]
            if len(js) != len(act): continue
            cost = -2*sv + sum(R+4*sv+v/2-j for j in js)
            worst = max(worst, cost if act else -1)
print('#89 (4) case (i) worst active cost (must be <0):', round(worst, 5))
assert worst < 0
for K in [5/3, 1.70, 7/4]:
    v = K-1; d = 1e-3
    amax = 5*v/4-.5-d; xmin = min(.65, 1-amax)
    c1 = 1.5*v-2*xmin; c2 = 2.5*v-K+amax-xmin; c3 = 7*v-4*K+4*amax
    assert max(c1, c2, c3) < 0, (K, c1, c2, c3)
print('#89 (4) case (ii) ok on the band')

# ---------- #90 section 4: three-atom resonance algebra (exact)
X, Y0, v, e = sp.symbols('X Y0 v e')
lo = sp.solve(sp.Eq(4-4*X-100*e, (4*v+100*e-sp.Rational(4,3)*X)/3), X)[0]
assert sp.simplify(lo - (sp.Rational(9,8)-sp.Rational(3,8)*v-sp.Rational(75,2)*e)) == 0
vmin = sp.solve(sp.Eq(lo, sp.Rational(6,5)*v+30*e), v)[0]
print('#90 resonance: v >= 5/7 -', sp.nsimplify(sp.Rational(5,7)-sp.expand(vmin)), ' (<= 44 eta)')
# 4-atom product branch margins with a<=.45, min(x,y)>=.54
for K in [5/3, 12/7]:
    v = K-1
    assert 1.5*v-2*.54 < -.005 and 2.5*v-K+.45-.54 < -.005 and 7*v-4*K+1.8 < -.005
# penalty and coefficients
v = Fr(5,7); hh = 3*v-2
pen = 14*(2*v-1)/v**2*hh**3/(36*(1-v)); assert pen == Fr(1,300)
ref = 14*(2*v-1)/v**2*hh**4/(432*(1-v)**2); assert ref == Fr(1,7200)
a_, b_ = sp.symbols('a b', positive=True); H = sp.Symbol('H', positive=True)
assert sp.simplify(sp.integrate(sp.integrate((H-2*a_-b_)*b_, (a_, b_, (H-b_)/2)), (b_, 0, H/3)) - H**4/432) == 0
for beta_, l0_ in [(Fr(8,21), Fr(1,21)), (Fr(1,3), Fr(1,50)), (Fr(3,10), Fr(1,100))]:
    bb, ll = sp.Rational(beta_), sp.Rational(l0_)
    miss = ll/bb + sp.integrate((ll-s)/(bb-s)**2, (s, 0, ll))
    assert abs(float(miss - sp.log(bb/(bb-ll)))) < 1e-12
print('#90 penalty 1/300 and refund 1/7200 exact; missed fraction = log(beta/H)')

# ---------- #91: cost C(m,r) and margins
for m, r, b in [(Fr(2,3), .38, .0015), (.7, .455, .0053), (.75, .54, .0044), (.8, .62, .0115)]:
    m = float(m); A = (1+m)/2
    Cc = A+2*log(.5/r)+log(r/(m-r)) if r <= .5 else A+log((1-r)/(m-r))
    assert 5/3-Cc > 5/3*b, (m, r)
    print('#91', m, r, 'C=%.6f' % Cc, 'K-C-Kb=%.6f' % (5/3-Cc-5/3*b))
print('#91 43/150 =', Fr(2,3)-Fr(38,100))
# parseval-gap identity (2) and table
for q in range(2, 60):
    for Hn in range(1, 200):
        vq, bq = divmod(Hn, q)
        lhs = Fr(q*(bq*(vq+1)**2+(q-bq)*vq**2), Hn**2)-1
        assert lhs == Fr(bq*(q-bq), Hn**2) and lhs <= Fr(q, Hn)
for hh_, c in [(.455, .0003), (.456, .0018), (.492, .0529)]:
    a = (1+hh_)/2; assert 1-3*(a+2*log(a/hh_))/5 > c
print('#91 parseval-gap identity and table ok')

# ---------- #92 local-scatter rows
for m, b, a, v, u, z in [(.71, 1, .8549, .9488, .239, .521), (.66, .92, .8299, .971, .2315, .496), (.6, .82, .7999, 1, .221, .466)]:
    assert 2*a < 1+m and 2*u+v < 5/3 and 6*u < 10/3-2*v
    for ex in (1+v+b-m-u, 1+v+z-m, 5/3+b-m, 5/3+2*z-m): assert ex < 2
    Cc = a+2*(v-a)/z+6*log(1+3*(1-v)/2); assert Cc < 1.66
    print('#92 local-scatter m=%.2f C=%.6f' % (m, Cc))
# window-ratios rows (m=.766)
m = .766; a = .8829
for r, R, v, w in [(0, .569, .8829, .984), (.569, .584, .9169, .975), (.584, .599, .9225, .966), (.599, .614, .9281, .957), (.614, .629, .9338, .948), (.629, .766, .9394, .9394)]:
    u = (5-5/3-2*v)/6-.0002; lam = lambda t: 2+m-R-2*t-.0002; f = (m+r)/2
    if v > a:
        assert (m-r)/2+v-.5 < 2/3 and f > 2/3 and f > v-u
    for t in (v, w): assert 0 < lam(t) < .5 and 2*t+2*lam(t)-m < 2
    Cc = a+4*(v-a)+(log(lam(v)/lam(w)) if w > v else 0)+6*log(1+3*(1-w)/2)
    assert Cc < 1.66
print('#92 window-ratios: all six rows ok (row 1 uses no (2): band [a,v] empty)')
print('done')
