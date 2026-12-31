"""Claude audit check 1 (PR #121, 9c91b51..c436003).
Independent recomputation of the Wall-II full-high constants:
 0365d94 (bathtub bound (1), b>.306, complement thresholds),
 85f8ebc/38de910 (G_K(z), M(u), Delta, Q_E>.054, Q_D>.0169, triple cap),
 6fbbfa2/6c03d9a (rho(3), triple root C(K), forced marked double cohort >.004).
Method: closed forms + mpmath high-precision quadrature/root finding (the notes use
rational atanh/Riemann brackets).  Exact Fractions for the cubic threshold claims.
"""
import sys
from fractions import Fraction as Q
import mpmath as mp
mp.mp.dps = 40
ok = True
def check(c, msg):
    global ok
    print(('PASS ' if c else 'FAIL ') + msg); ok = ok and bool(c)

h = mp.mpf(1)/2
# ---------------- 0365d94 ----------------
K = Q(5, 3)
f = lambda a, b: a - Q(11, 200)*a*a + K*b - b*b/8 + b**3/48
b0 = Q(153, 500)
d0 = K - Q(1, 2) - f(1-b0, b0)
print('0365d94 deficit at b=.306 (exact):', d0, float(d0))
check(d0 > Q(26, 100000), 'deficit > .00026')
# bathtub identity: (K-w*)b + int_0^{w*}(w*-w)H = (K-h)b + 2h(1-exp(-b/2))
for bb in (0.1, 0.306, 0.7):
    bb = mp.mpf(bb); ws = h*(1-mp.e**(-bb/2))
    lhs = (mp.mpf(5)/3-ws)*bb + mp.quad(lambda w: (ws-w)*2/(h-w), [0, ws])
    rhs = (mp.mpf(5)/3-h)*bb + 2*h*(1-mp.e**(-bb/2))
    check(abs(lhs-rhs) < 1e-30 and mp.quad(lambda w: 2/(h-w), [0, ws]) - bb < 1e-30, 'bathtub identity b=%s' % mp.nstr(bb, 4))
    check(rhs <= mp.mpf(5)/3*bb - bb**2/8 + bb**3/48, 'cubic Taylor majorant b=%s' % mp.nstr(bb, 4))
# threshold with exact exponential and cubic version
fexp = lambda b, KK=mp.mpf(5)/3: (1-b) - mp.mpf(11)/200*(1-b)**2 + (KK-h)*b + 1 - mp.e**(-b/2)
fcub = lambda b, KK=mp.mpf(5)/3: (1-b) - mp.mpf(11)/200*(1-b)**2 + KK*b - b**2/8 + b**3/48
bc = mp.findroot(lambda b: mp.mpf(5)/3 - h - fcub(b), 0.31)
be = mp.findroot(lambda b: mp.mpf(5)/3 - h - fexp(b), 0.31)
print('b threshold cubic %s  exp %s' % (mp.nstr(bc, 10), mp.nstr(be, 10)))
check(bc > 0.306 and be > 0.306, 'saturation threshold > .306')
# singleton flat cap: int_z^1 (t-z)12/(t(5-K-2t)) <= (100/11)(1-z)^2/2 for z>=.8, K in [5/3,1.68]
for KK in (mp.mpf(5)/3, mp.mpf('1.68')):
    for z in (0.8, 0.89, 0.95):
        z = mp.mpf(z)
        G = mp.quad(lambda t: (t-z)*12/(t*(5-KK-2*t)), [z, 1])
        check(G <= mp.mpf(100)/11*(1-z)**2/2, 'flat 100/11 cap K=%s z=%s: %s' % (mp.nstr(KK, 4), mp.nstr(z, 3), mp.nstr(G, 8)))
# complement thresholds (conditional on .895674343105)
I = mp.mpf('0.895674343105'); targ = mp.mpf(5)/3 - h - I
al = mp.findroot(lambda a: a - mp.mpf(11)/200*a*a - targ, 0.27)
be_ = mp.findroot(lambda b: mp.mpf(5)/3*b - b*b/8 + b**3/48 - targ, 0.16)
print('alpha threshold %s, beta threshold %s' % (mp.nstr(al, 8), mp.nstr(be_, 8)))
check(al > 0.275 and be_ > 0.164, 'complement thresholds .275/.164')

# ---------------- 85f8ebc ----------------
u = mp.mpf('0.072'); z = mp.mpf('0.9241')
def GK(KK, z=z):
    return mp.quad(lambda t: (t-z)*12/(t*(5-KK-2*t)), [z, 1])
def GK_closed(KK, z=z):
    c = 5-KK
    I1 = (1-z) - z*mp.log(1/z)
    # int_z^1 (t-z)*2/(c-2t) dt
    I2 = mp.quad(lambda t: (t-z)*2/(c-2*t), [z, 1])
    return 12/c*(I1 + I2)
M = 2*u - 2*(h-u)*mp.log(h/(h-u))
Mq = mp.quad(lambda w: (u-w)*2/(h-w), [0, u])
G53 = GK(mp.mpf(5)/3)
print('G_{5/3}(z)=%s (note < .025638294), closed %s; M=%s quad %s (note < .010904924)' % (mp.nstr(G53, 12), mp.nstr(GK_closed(mp.mpf(5)/3), 12), mp.nstr(M, 12), mp.nstr(Mq, 12)))
check(G53 < mp.mpf('0.025638294') and M < mp.mpf('0.010904924'), 'G and M below note upper bounds')
Delta = lambda KK, b: z*(1-b) + (KK-u)*b + M + GK(KK) - (KK-h)
D0 = Delta(mp.mpf(5)/3, mp.mpf('0.31')); D1 = Delta(mp.mpf('1.67'), mp.mpf('0.31'))
print('Delta(5/3,.31)=%s (note <.001853); Delta(1.67,.31)=%s (note <0, margin .00037)' % (mp.nstr(D0, 10), mp.nstr(D1, 10)))
check(D0 < mp.mpf('0.001853') and D1 < -mp.mpf('0.00037'), 'Delta values')
# G'_K bound .022
dG = max(mp.diff(GK, KK) for KK in (mp.mpf(5)/3, mp.mpf('1.675'), mp.mpf('1.68')))
print("max G'_K on grid", mp.nstr(dG, 8), '(note < .022)')
check(dG < 0.022, "G'_K < .022")
# K-root of Delta(K,.31)=0
Kroot = mp.findroot(lambda KK: Delta(KK, mp.mpf('0.31')), 1.668)
print('Delta(K,.31)=0 at K=%s (note: K<1.67)' % mp.nstr(Kroot, 10))
nuE = 2*mp.log(2)*mp.log(mp.mpf('0.499')/mp.mpf('0.46'))
QE = nuE - D0/mp.mpf('0.032')
print('nu_E(J)=%s  Q_E lower=%s (note .0549343, claim >.054)' % (mp.nstr(nuE, 10), mp.nstr(QE, 10)))
check(QE > 0.054, 'Q_E > .054')
# triple cap
A = mp.mpf('0.59')
U = 2*(A*mp.log(2*A) + (1-A)*mp.log(2*(1-A)))
Uq = mp.quad(lambda t: (A-t)*2/(t*(1-t)), [h, A])
check(abs(U-Uq) < 1e-30, 'U closed form = quadrature (%s)' % mp.nstr(U, 12))
trip = lambda c, KK: (3*A-KK)*c + c/2 - 1 + mp.e**(-c/2) - U
c167 = mp.findroot(lambda c: trip(c, mp.mpf('1.67')), 0.25)
c53 = mp.findroot(lambda c: trip(c, mp.mpf(5)/3), 0.25)
print('triple root C(1.67)=%s (note <.251), C(5/3)=%s (note <.2454)' % (mp.nstr(c167, 10), mp.nstr(c53, 10)))
check(c167 < 0.251 and c53 < 0.2454, 'triple caps')
QD = mp.mpf('0.306') - mp.mpf('0.251') - 2*mp.log(mp.mpf('0.5')/mp.mpf('0.4996')) - mp.mpf('0.001853')/mp.mpf('0.0509')
QD_true = mp.mpf('0.306') - c167 - 2*mp.log(mp.mpf('0.5')/mp.mpf('0.4996')) - D0/mp.mpf('0.0509')
print('Q_D lower (note rounding) %s ; with true constants %s (claim >.0169)' % (mp.nstr(QD, 10), mp.nstr(QD_true, 10)))
check(QD > 0.0169, 'Q_D > .0169')
check(mp.mpf(5)/3 - mp.mpf('0.125') - mp.mpf('0.975') > mp.mpf(9)/16 and mp.mpf(5)/3-mp.mpf('0.125') > mp.mpf(597)/400, 'double-row geometry 9/16, 597/400')

# ---------------- 6fbbfa2 ----------------
rho3 = 1 - mp.log(3) + mp.quad(lambda t: mp.log(t-1)/t, [2, 3])
rho3b = 1 - mp.log(3) + mp.quad(lambda x: mp.quad(lambda y: 1/(x*y), [mp.mpf(1)/3, 1-x]), [mp.mpf(1)/3, mp.mpf(2)/3])/2
print('rho(3)=%s (two formulas %s); note upper .0487239' % (mp.nstr(rho3, 12), mp.nstr(rho3b, 12)))
check(abs(rho3 - mp.mpf('0.0486083882911315')) < 1e-12 and abs(rho3-rho3b) < 1e-20, 'rho(3) matches Dickman value 0.04860838829')
a = mp.mpf('0.0004'); W = mp.mpf('0.145'); T = mp.mpf('0.9971'); g = min(W-u, T-z)
Q6 = mp.mpf('0.31') - c53 - 2*mp.log(h/(h-a)) - D0/g - rho3*2*mp.log((h-a)/(h-W))
Q6n = mp.mpf('0.31') - mp.mpf('0.2454') - 2*mp.log(h/(h-a)) - mp.mpf('0.001853')/g - mp.mpf('0.049')*2*mp.log((h-a)/(h-W))
print('6fbbfa2 cohort lower: note-rounded %s, with true constants %s (claim >.004)' % (mp.nstr(Q6n, 10), mp.nstr(Q6, 10)))
check(Q6n > 0.004, 'marked double cohort > .004')
# slope bound C'(K) <= .251/.1 and monotonicity of corner choice
dC = mp.diff(lambda KK: mp.findroot(lambda c: trip(c, KK), 0.25), mp.mpf('1.668'))
print("C'(K) at 1.668 =", mp.nstr(dC, 8), '(note bound 2.51)')
check(dC < 2.51, "C' < 2.51")
check(1 - (mp.mpf(5)/3-u-z)/g < 0 and mp.mpf('0.668')/g - 2.51 > 0, 'corner b=.31, K=5/3 is the worst case')
print('ALL PASS' if ok else 'SOME FAIL'); sys.exit(0 if ok else 1)
