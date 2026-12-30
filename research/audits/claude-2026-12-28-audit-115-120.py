"""Independent re-implementation (Claude Code audit, 2026-12-28) of the numeric claims of
PRs #115-#120 (paulbado/Goldbachproof). High-precision quadrature (mpmath, 30 digits) and
brute-force grids; written from the notes' statements, not from their companion scripts.
Run: python3 -I claude-2026-12-28-audit-115-120.py   Prints PASS/FAIL lines."""
from mpmath import mp, mpf, quad, log, euler, exp, findroot, floor
mp.dps = 30
RES = []
def chk(name, cond, info=""):
    RES.append(bool(cond))
    print(("PASS " if cond else "FAIL ") + name + ("  [" + info + "]" if info else ""))

K = mpf('1.667'); tau = mpf(1) / 100000; c = 4 * K / 9
def lam(t, KK=K, sh=mpf(1)/2000):
    return max((14 - KK - 10*t)/14, 1 - KK/6 - t/2) - sh
def u(t): return 2*lam(t)/7
def I(f, a, b, pts=()):  # piecewise quad, split at profile crossing
    br = sorted(set([a, b] + [p for p in [c] + list(pts) if a < p < b]))
    return quad(f, br)
def b2(x): return log((1-x)/x)
def b3(x): return quad(lambda v: log((1-v-x)/x)/(v*(1-v)), [x, 1-2*x]) / 3
def eF(s):  # e^{-gamma} F(s), upper linear sieve, valid s<=5
    if s <= 3: return 2/s
    assert s <= 5
    return 2*(1 + quad(lambda x: log(1+x)/(2+x), [0, s-3]))/s
def g(s):  # e^{-gamma} f(s), lower sieve, 2<=s<=4
    assert 2 - mpf(10)**-20 <= s <= 4
    return 2*log(s-1)/s

print("== #115 rough-composite subtraction")
A = quad(lambda x: log(1+x)/(2+x), [0, mpf(1)/2])
P0 = I(lambda t: 2/lam(t), mpf(1)/2, mpf(1))
U = (1+A)*P0
tail = 2*log(mpf('.5')/(mpf('.5')-tau)) + 8*tau/((2-K)*(2-K-tau))
chk("crossing 4K/9 of the two profile branches", abs((14-K-10*c)/14 - (1-K/6-c/2)) < mpf(10)**-25, "c=%.6f" % c)
P00 = I(lambda t: 2/lam(t, sh=0), mpf(1)/2, mpf(1))
P53 = quad(lambda t: 2/lam(t, KK=mpf(5)/3, sh=0), [mpf(1)/2, 4*(mpf(5)/3)/9, 1])
chk("prime-only FA/F cost int 2/lambda0 (no 1/2000 shift) ~ 2.9523", abs(P00 - mpf('2.9523')) < 5e-4, "unshifted %.6f, shifted %.6f, K=5/3 %.6f" % (P00, P0, P53))
chk("sieve main (1+A)int 2/lambda < 3.097464", U < mpf('3.097464'), "A=%.6f U=%.6f" % (A, U))
chk("with endpoint strips < 3.098226 < 3.099", U + tail < mpf('3.098226'), "%.6f" % (U+tail))
chk("3.099-1.94 < 7/6 and 3.099-7/6 = 1.932333", mpf('3.099')-mpf('1.94') < mpf(7)/6, "%.6f" % (mpf('3.099')-mpf(7)/6))
Cmean = I(lambda t: b2(u(t)) + b3(u(t)), mpf(1)/2 + tau, 1 - tau)
chk("generic mean C/P ~1.974 and > 1.96206", Cmean > mpf('1.96206') and abs(Cmean-mpf('1.974')) < 2e-3, "%.6f" % Cmean)
# b2 / b3 against direct simplex volumes (independent of the closed forms)
x0 = mpf('0.1')
v2 = quad(lambda a: 1/(a*(1-a)), [x0, 1-x0]) / 2
v3 = quad(lambda a: quad(lambda b: 1/(a*b*(1-a-b)), [x0, 1-x0-a]), [x0, 1-2*x0]) / 6
chk("b2,b3 closed forms = simplex integrals at u=.1", abs(v2-b2(x0)) < 1e-20 and abs(v3-b3(x0)) < 1e-15, "%.6f %.6f" % (b2(x0), b3(x0)))
def R(l, s): return eF(s)*s/(2*l) - log(s/l - 1)/2
for l, flo in [(mpf('.5'), '1.1735'), (mpf('.502'), '1.1679'), (mpf('.525'), '1.106')]:
    grid = [mpf(3) + mpf(i)/2000 for i in range(0, 4001)]   # s in [3,5]
    m = min(R(l, s) for s in grid)
    # s<3: R decreasing; s>5: F>=1 lower function increasing
    tail_ok = (mpf(11)/20)*5/(2*l) - log(5/l-1)/2 > mpf(flo) and eF(mpf(3))*3/(2*l)-log(3/l-1)/2 >= m
    chk("semiprime-only barrier floor at lambda=%s > %s" % (l, flo), m > mpf(flo) and tail_ok, "min %.6f" % m)
s_opt = findroot(lambda s: mp.diff(lambda y: R(mpf('.5'), y), s), mpf('3.2'))
chk("optimum s~3.226, cost ~1.17417 at lambda=.5", abs(s_opt-mpf('3.226')) < 2e-3 and abs(R(mpf('.5'), s_opt)-mpf('1.17417')) < 1e-4, "s=%.4f R=%.6f" % (s_opt, R(mpf('.5'), s_opt)))
chk("weighted envelope .07*1.106+.93*1.1735 > 7/6", mpf('.07')*mpf('1.106')+mpf('.93')*mpf('1.1735') > mpf(7)/6)
# Buchstab cancellation (section 4): e^-g F(l/u)/u - e^-g int_u^{l/3} f(l/v-1)dv/v^2 = 2/l
for l, uu in [(mpf('.5'), mpf('.11')), (mpf('.45'), mpf('.1'))]:
    lhs = eF(l/uu)/uu - quad(lambda v: g(l/v-1)/v**2, [uu, l/3])
    chk("Buchstab identity = 2/lambda (lambda=%s,u=%s)" % (l, uu), abs(lhs - 2/l) < 1e-20, "%.12f" % lhs)

print("== #116 composite transport (parity relaxation)")
alpha = lambda t: lam(t) + mpf(1)/200
S1 = [(mpf('.56'), mpf('.70')), (mpf('.82'), mpf('.95'))]
width = sum(b-a for a, b in S1)/3
chk("alpha(.95)=.251667, alpha(.56)=.485429", abs(alpha(mpf('.95'))-mpf('.2516667')) < 1e-6 and abs(alpha(mpf('.56'))-mpf('.4854286')) < 1e-6)
chk("composite cap 2*.7*(31/20)*(3/4)=1.6275 < 5/3; 2^1.5>31/11", 2*mpf('.7')*mpf(31)/20*mpf(3)/4 < mpf(5)/3 and mpf(2)**1.5 > mpf(31)/11)
cap = 2*(mpf(1)/2-width) + 2*width/alpha(mpf('.95'))
chk("prime-label cap coefficient < 1.536 < 5/3", cap < mpf('1.536'), "%.5f" % cap)
pm = 2*(mpf(1)/2-2*tau-width) + sum(I(lambda t: 2/alpha(t), a, b) for a, b in S1)/3
chk("prime mass limit ~1.342 > 1.28 > 7/6", pm > mpf('1.28') and abs(pm-mpf('1.342')) < 2e-3, "%.5f" % pm)
B3full = I(lambda t: b3(u(t)), mpf(1)/2+tau, 1-tau)
B3S1 = sum(I(lambda t: b3(u(t)), a, b) for a, b in S1)
Ca = 2*B3full - 2*B3S1/3
chk("transported composite correction C_a < 1.47 (<1.94)", Ca < mpf('1.47'), "%.5f" % Ca)

print("== #117 atomic transport")
S2 = (mpf('.56'), mpf('.77'))
chk("alpha(.77)=.341667 > 1/3", abs(alpha(S2[1])-mpf('.3416667')) < 1e-6)
b0 = 1-4*tau
b1 = b0 + I(lambda t: 2/alpha(t)-2, *S2)/3
chk("1.20 < b1 < 1.205", mpf('1.20') < b1 < mpf('1.205'), "%.5f" % b1)
thmin = (mpf(7)/6 - b0)/(b1 - b0); thmax = (K - mpf(1)/2 - b0)/(b1 - b0)
chk("mixing theta in [0,1] and > .81 on 5/3<=K<=1.667", mpf('.81') < thmin <= thmax <= 1, "%.4f..%.4f" % (thmin, thmax))
low = 2*log(mpf(4)/3) + I(lambda t: (2/alpha(t)-2)/t, S2[0], mpf(2)/3)/3
high = 2*log(mpf(3)/2) + I(lambda t: (2/alpha(t)-2)/t, mpf(2)/3, S2[1])/3
chk("slot probabilities low < .73, high < .98", low < mpf('.73') and high < mpf('.98'), "%.4f %.4f" % (low, high))
sup = max((1-alpha(S2[0] + (S2[1]-S2[0])*i/2000))/(S2[0] + (S2[1]-S2[0])*i/2000) for i in range(2001))
chk("sup_S (1-alpha)/t < .92 (tight: .9189)", sup < mpf('.92'), "%.5f" % sup)
chk("even-Omega row total 2*.694*.92*31/20 < 2; log2<.694", 2*mpf('.694')*mpf('.92')*mpf(31)/20 < 2 and log(2) < mpf('.694'), "%.4f" % (2*mpf('.694')*mpf('.92')*mpf(31)/20))
chk("unused-label probability .42*.18*(1/4) > 1/100; slots 2log(4/3)<.58, 2log1.5<.82",
    mpf('.42')*mpf('.18')/4 > mpf(1)/100 and 2*log(mpf(4)/3) < mpf('.58') and 2*log(mpf(1.5)) < mpf('.82'))
B3S2 = I(lambda t: b3(u(t)), *S2)
E = 2*I(lambda t: b3(u(t)), mpf(1)/2, mpf(1)) - 2*mpf('.81')*B3S2/3
Eact = 2*B3full - 2*thmin*B3S2/3
chk("mixed composite correction < 1.63 (theta=.81, full [.5,1])", E < mpf('1.63'), "%.5f; with actual theta %.5f" % (E, Eact))

print("== #118 composite character sparsity")
def r(t): return mpf('.99')-t if t < mpf('.93') else mpf('.80')-mpf('.61')*t
chk("low band exponent (1+t+r)/2 = .995", abs((1 + mpf('.5') + r(mpf('.5')))/2 - mpf('.995')) < 1e-25)
worst_s = 0; worst_E = 0; k2 = True
for it in range(0, 71, 5):
    t = mpf('.93') + mpf(it)/1000
    B = 2*t - mpf('.003'); lo = u(t); hi = 1 - u(t) + mpf('0.0005')
    k2 = k2 and (B - 2*hi > 0)
    n = 120
    vs = [lo + (hi-lo)*i/n for i in range(n+1)]
    for i, v1 in enumerate(vs):
        for v2 in vs[i:]:
            if v1 + v2 > mpf('1.001'): break
            s = 1/floor(B/v1) + 1/floor(B/v2); worst_s = max(worst_s, s)
            for v3 in vs:
                if v1+v2+v3 > mpf('1.001'): break
                s3 = s + 1/floor(B/v3); worst_s = max(worst_s, s3)
    Et = mpf(1)/2 + t*mpf('.76')/2 + r(t)*(1-mpf('.76')/2)
    worst_E = max(worst_E, Et)
chk("all box factors have k_i>=2 on t>=.93", k2)
chk("grid max of s=sum 1/floor(B/v_i) < .76 (d=2,3)", worst_s < mpf('.76'), "max %.4f" % worst_s)
chk("top exponent E<=.9978<.999; r(.93)=.2327, r(1)=.19", worst_E <= mpf('.9978') + 1e-20 and abs(r(mpf('.93'))-mpf('.2327')) < 1e-20, "%.5f" % worst_E)
chk("prime-power singleton exponent (t+r+1/2)/2 <= .845", (1 + r(mpf(1)) + mpf('.5'))/2 <= mpf('.845'))
nd = mpf('.5')/log(2)
chk("deficit .02206 spread over (.5/log2)L dyads > .03 per dyad", mpf('.02206')/nd > mpf('.03'), "%.4f" % (mpf('.02206')/nd))

print("== #119 reciprocal-mark sieve")
T = (mpf('.5001'), mpf('.53')); V = (mpf('.15'), mpf('.165'))
de = lambda t, v: (6-7*t-3*v)/5 - mpf('.003')
chk("first exponent t+5d/6+t/6+v/2 = .9975 identically", all(abs(t + 5*de(t, v)/6 + t/6 + v/2 - mpf('.9975')) < 1e-25 for t in T for v in V))
gainlev = min(de(t, v) - lam(t) + v for t in T for v in V)
chk("level gain delta-(lambda-v) >= .013142", gainlev > mpf('.01314'), "%.6f" % gainlev)
s0r = [lam(t)/v - 1 for t in T for v in V]; s1r = [de(t, v)/v for t in T for v in V]
chk("s ranges inside (2,4): s0 in [2.04,2.49], s1 in [2.157,2.72]", min(s0r) > 2 and max(s1r) < 4, "s0 %.4f-%.4f s1 %.4f-%.4f" % (min(s0r), max(s0r), min(s1r), max(s1r)))
G1 = quad(lambda t: quad(lambda v: g(de(t, v)/v)/v**2, list(V)), list(T))
G0 = quad(lambda t: quad(lambda v: g(lam(t)/v-1)/v**2, list(V)), list(T))
chk("G1-G0 > .00032 and G1 > .0021", G1-G0 > mpf('.00032') and G1 > mpf('.0021'), "G1=%.6f G0=%.6f diff=%.6f" % (G1, G0, G1-G0))

print("== #120 Pouly transfer (conditional)")
d35 = eF(mpf('3.5'))
cells = [('.5001', '.524', '4.75', '.034'), ('.524', '.547', '4.5', '.032'), ('.547', '.568', '4.25', '.029'), ('.568', '.585', '4', '.024')]
gain = 0; ok = True; exact_gain = 0
for a, b, s, m in cells:
    a, b, s, m = map(mpf, (a, b, s, m))
    ok = ok and all(2 - mpf('2.5')*t - mpf('.001') > s*u(t) for t in (a, b)) and d35 - eF(s) > m
    gain += (b-a)*m/mpf('.1496')
    exact_gain += quad(lambda t: (d35 - eF(min(mpf(5), (2-mpf('2.5')*t-mpf('.001'))/u(t))))/u(t), [a, b])
chk("Part A cells: levels > s*u and F-decreases > margins", ok)
chk("Part A budget gain > .017; 3.098226-gain < 3.082; 3.082-1.916 < 7/6", gain > mpf('.017') and mpf('3.098226')-gain < mpf('3.082') and mpf('3.082')-mpf('1.916') < mpf(7)/6, "certified %.5f, exact-s %.5f" % (gain, exact_gain))
z0, w = mpf('.15'), mpf('.36')
rows = [('.5001', '.505', '.20', '.245', '.46'), ('.505', '.510', '.20', '.245', '.19'), ('.510', '.515', '.225', '.245', '.15')]
tot = 0; ok = True
for a, b, v, Vm, m in rows:
    a, b, v, Vm, m = map(mpf, (a, b, v, Vm, m))
    Bmin = None
    for t in (a, b):
        for vv in (v, Vm):
            d = 2 - 3*t - mpf('.001'); eta = 3 - (1-vv)/w
            Bm = 2/d*log(d/z0-1)
            Iint = quad(lambda x: 2*(1-x/w)/(x*(d-x)), [z0, w])
            Ic = 2/d*log(w/z0) + 2*(1/d-1/w)*log((d-z0)/(d-w))
            ok = ok and abs(Iint - Ic) < 1e-20 and 2 < d/z0 < 4 and Vm < a/2 and eta > 0
            val = Bm - Iint/eta
            Bmin = val if Bmin is None else min(Bmin, val)
    ok = ok and Bmin > m
    tot += (b-a)*m*log(Vm/v)/3
    print("     Richert worst-corner coefficient %.4f (claimed > %s)" % (Bmin, m))
chk("Part B: I closed form, corners > .46/.19/.15", ok)
chk("Part B: C_low lower > .00023", tot > mpf('.00023'), "%.6f" % tot)
# Observation: same level fed to the prime-only (s=2) cost 2/level
base = I(lambda t: 2/lam(t), mpf(1)/2, mpf(1))
pou = I(lambda t: 2/max(lam(t), 2-mpf('2.5')*t-mpf('.001')), mpf(1)/2, mpf(1), pts=[mpf('0.6267')])
print("     [obs] prime-only cost int 2/lambda: %.4f; with Pouly level max(lambda,2-2.5t): %.4f (drop %.4f)" % (base, pou, base-pou))
chk("obs: Pouly level exceeds lambda only for t < .6267", 2-mpf('2.5')*mpf('.626')-mpf('.001') > lam(mpf('.626')) and 2-mpf('2.5')*mpf('.628')-mpf('.001') < lam(mpf('.628')))
print("SUMMARY: %d PASS, %d FAIL" % (sum(RES), len(RES)-sum(RES)))
