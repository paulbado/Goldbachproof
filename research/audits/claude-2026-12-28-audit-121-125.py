"""Independent re-implementation of the numeric claims of PRs #121-#125
(Goldbach / Mur II).  Written from the notes, not from the companions.
Uses mpmath at 40 digits and fine quadrature; prints PASS/FAIL lines.
Run: python3 -I claude-2026-12-28-audit-121-125.py
"""
import mpmath as mp
mp.mp.dps = 40
log, mpf = mp.log, mp.mpf
res = []
def check(name, ok, info=""):
    res.append(ok)
    print(("PASS " if ok else "FAIL ") + name + ("  [" + info + "]" if info else ""))

def lam(t, K=mpf('1.667')):
    return max((14 - K - 10*t)/14, 1 - K/6 - t/2) - mpf('.0005')
def u(t, K=mpf('1.667')):
    return 2*lam(t, K)/7

# ---------------- #121 (C): rough 2/3-prime strip ----------------
z, w = mpf('.15'), mpf('.375')
def I(d, z, w):
    return 2/d*log(w/z) + 2*(1/d - 1/w)*log((d - z)/(d - w))
def B121(d, v):
    return 2/d*log(d/z - 1) - I(d, z, w)/(3 - (1 - v)/w)
# closed form of I vs quadrature
d0 = mpf('.45')
Iq = mp.quad(lambda b: 2*(1 - b/w)/(b*(d0 - b)), [z, w])
check("#121 I(delta) closed form = integral", abs(Iq - I(d0, z, w)) < mpf(10)**-25)
tot = mpf(0); cells = 0
for i in range(60):
    t1 = mpf('.5001') + mpf('.0005')*(i + 1)
    d = 2 - 3*t1 - mpf('.001')
    for j in range(39):
        v = mpf('.1501') + mpf('.0025')*j; V = v + mpf('.0025')
        Bv = B121(d, v)
        if Bv > 0:
            tot += mpf('.0005')*Bv*log(V/v)/3; cells += 1
check("#121 C_strip > .00075", tot > mpf('.00075'), "value %.9f, %d cells" % (tot, cells))
# cutoff below .15 on the strip for every K in [5/3,1.667]
check("#121 u(t) < .15 on strip, K=5/3 (worst)", u(mpf('.5001'), mpf(5)/3) < z,
      "u=%.6f" % u(mpf('.5001'), mpf(5)/3))
# counterfactual: trivial absolute level 1-t-V (no (MR)) -> how much survives?
triv = mpf(0)
for i in range(60):
    t1 = mpf('.5001') + mpf('.0005')*(i + 1)
    for j in range(39):
        v = mpf('.1501') + mpf('.0025')*j; V = v + mpf('.0025')
        d = 1 - t1 - V - mpf('.001')
        if 2*z < d < 4*z and d > w:
            Bv = B121(d, v)
            if Bv > 0: triv += mpf('.0005')*Bv*log(V/v)/3
check("#121 (C) needs (MR): trivial level gives 0", triv == 0, "trivial-level value %.6f" % triv)

# ---------------- #121 supplement (U) ----------------
gain = mpf(0); loss = mpf(0); ks = set()
for i in range(150):
    ta = mpf('.5001') + mpf('.001')*i; tb = ta + mpf('.001')
    aa = 1 - ta - mpf('.001'); ab = 1 - tb - mpf('.001')
    loss += mpf('.001')*(2/ab - 2/(1 - tb))
    for j in range(1, 100):
        v = mpf('.0025')*j; V = v + mpf('.0025')
        if v < aa/3: continue
        best = None
        for k in range(2, 21):
            if V >= ta/k: continue
            D = (k - (k + 1)*tb)/(k - 1) - mpf('.001')
            if D > 2*V and (best is None or D > best[0]): best = (D, k)
        if best is None: continue
        D, k = best; ks.add(k)
        gain += mpf('.001')*2/D*log(D/V - 1)*log(V/v)
check("#121 (U) composite gain > .03613", gain > mpf('.03613'), "%.6f, k in %s" % (gain, sorted(ks)))
check("#121 (U) slack loss < .001724", loss < mpf('.001724'), "%.7f" % loss)
check("#121 (U) net > .034", gain - loss > mpf('.034'), "net %.6f" % (gain - loss))
# exact slack integral (the loss is a rectangle upper sum of it)
ex = mp.quad(lambda t: 2/(1 - t - mpf('.001')) - 2/(1 - t), [mpf('.5001'), mpf('.6501')])
check("#121 (U) rectangle loss >= exact slack", loss >= ex, "exact %.7f" % ex)
# counterfactual: absolute level 1-t-V-.001 -> any cell with s=D/V>2 ?
anyc = False
for i in range(150):
    ta = mpf('.5001') + mpf('.001')*i; tb = ta + mpf('.001')
    for j in range(1, 100):
        v = mpf('.0025')*j; V = v + mpf('.0025')
        if v < (1 - ta - mpf('.001'))/3: continue
        if (1 - tb - V - mpf('.001')) > 2*V: anyc = True
check("#121 (U) needs (MR): trivial level admits no cell", not anyc)
# BT reference integral over the band for scale
bt = mp.quad(lambda t: 2/(1 - t), [mpf('.5001'), mpf('.6501')])
print("     info: BT band integral int 2/(1-t) on [.5001,.6501] = %.6f; .034 is %.2f%% of it" % (bt, 100*mpf('.034')/bt))

# ---------------- #122 (A) double-mark ----------------
Ws = [mpf(x) for x in ['.29', '.31', '.33', '.35', '.37', '.39', '.41', '.43', '.45']]
totA = mpf(0); cA = 0
for i in range(110):
    a = mpf('.5001') + mpf('.0005')*i; b = a + mpf('.0005')
    mu = 2 - 3*b - mpf('.001'); nu = a/2 - mpf('.001')
    for l in range(79):
        v = mpf('.1501') + mpf('.00125')*l; V = v + mpf('.00125'); zz = V + mpf('.0001')
        D0 = mu + nu - V
        if not (V < nu and 2*zz < D0 < 4*zz): continue
        best = mpf(0)
        for ww in Ws:
            e0 = 3 - (1 - v)/ww
            if not (zz < ww < min(mu, D0) and e0 > 0): continue
            Bv = 2/D0*log(D0/zz - 1) - I(D0, zz, ww)/e0
            best = max(best, Bv)
        if best > 0:
            totA += mpf('.0005')*best*log(V/v); cA += 1
check("#122 (A) C_low^least > .007", totA > mpf('.007'), "%.9f, %d cells" % (totA, cA))
check("#122 marks above cutoff: .1501 > u(.5001)", mpf('.1501') > u(mpf('.5001'), mpf(5)/3))
# ---------------- #122 supplement (B) ----------------
def eF(s):  # e^{-gamma} F(s), 3<=s<=5
    if s <= 3: return 2/s
    return 2/s*(1 + mp.quad(lambda x: log(1 + x)/(2 + x), [0, s - 3]))
f35 = eF(mpf('3.5')); gB = mpf(0); kk = set()
for i in range(300):
    a = mpf('.5001') + mpf('.0005')*i; b = a + mpf('.0005')
    best = None
    for k in range(2, 10):
        mk = (k - (k + 1)*b)/(k - 1) - mpf('.0005'); nk = a/k - mpf('.0005')
        if mk > 0 and nk > 0:
            if best is None or mk + nk > best[0]: best = (mk + nk, k)
    Dx, k = best
    s0 = min(mpf(5), mp.floor(100*Dx/u(a))/100)
    if s0 <= mpf('3.5'): continue
    g = (f35 - eF(s0))/u(a)
    if g > 0: gB += mpf('.0005')*g; kk.add(k)
check("#122 (B) conditional upper gain > .026", gB > mpf('.026'), "%.7f, k in %s" % (gB, sorted(kk)))
newb = mpf('3.098226') - gB
check("#122 (B) 3.098226-gain <= 3.073 and 3.073-1.907 < 7/6",
      newb <= mpf('3.073') and mpf('3.073') - mpf('1.907') < mpf(7)/6, "new budget %.6f" % newb)
print("     info: unrounded sufficient C target = %.6f (note uses 1.907 after rounding to 3.073)" % (newb - mpf(7)/6))

# ---------------- #123 cutoff rigidity ----------------
# H(s)=s(F-f)/(2e^g) vs rho(s-1) at s=3,4
J23 = mp.quad(lambda t: log(t - 1)/t, [2, 3])
H3 = 1 - log(2); H4 = 1 + J23 - log(3)
rho2 = 1 - log(2)
# rho(3) = rho(2) - int_2^3 rho(v-1)/v dv, rho(y)=1-log y on [1,2]
rho3 = rho2 - mp.quad(lambda v: (1 - log(v - 1))/v, [2, 3])
check("#123 H(3)=rho(2), H(4)=rho(3)", abs(H3 - rho2) < 1e-30 and abs(H4 - rho3) < 1e-25,
      "H(4)=%.8f rho(3)=%.8f" % (H4, rho3))
width = 2/mp.factorial(8)*log(mpf('.49985')/mpf('.00005'))
check("#123 width 2 rho(8) int dt/lambda < .00046 (with rho(8)<=1/8!)", width < mpf('.00046'), "%.9f" % width)
def Hm(m, Aa):
    r = (m + 1)*Aa/m**2
    return m*Aa**(m - 1)/mp.factorial(m - 1)/(1 - r) if r < 1 else mp.inf
tail = mp.quad(lambda t: Hm(32, log(9/(1 - t - mpf('.00005')))), [mpf('.5001'), mpf('.9999')])
check("#123 int H_32 < .00072", tail < mpf('.00072'), "%.9f" % tail)
# b_j bound (2) sanity: exact b_2(u) = (1/2) int_u^{1-u} dv/(v(1-v)) vs 2 log(1/u)
uu = mpf('.01'); b2 = mp.quad(lambda v: 1/(v*(1 - v)), [uu, 1 - uu])/2
check("#123 b_2(u) <= 2 log(1/u)", b2 <= 2*log(1/uu), "b2=%.5f bound=%.5f" % (b2, 2*log(1/uu)))
bottom = 2*log(mpf('.5')/mpf('.4999')); top = 8*mpf('.0001')/(mpf('.333')*mpf('.3329'))
budget = mpf('.4998') + width + tail + bottom + top
check("#123 (C) budget < .50866 and 7/6-budget > .658", budget < mpf('.50866') and mpf(7)/6 - budget > mpf('.658'),
      "budget %.7f" % budget)
act = mpf('1.667')*Hm(46, log(mpf(180000)))
check("#123 actual tail Omega>=46 < 5e-6", act < mpf('5e-6'), "%.3e" % act)
check("#123 (D)/(E2): 7/6-(.4998+bottom+top+width+tail46) > .6587",
      mpf(7)/6 - (mpf('.4998') + bottom + top + width + act) > mpf('.6587'))
lowF = mpf('.4998') + bottom + top + width - mpf('.5') + 1
print("     info: (F) lower offset K-1-%.5f, upper offset K-1+%.5f" % (lowF - 1, -(mpf('.5') + mpf('.4998') - width - 1)))
# true width with real rho(8) (Dickman) to show slack
rho8 = mp.mpf('3.2324e-8')
print("     info: with true rho(8)~3.23e-8 the width is %.2e (note uses 1/8! ~ 2.48e-5)" % (2*rho8*log(mpf(9997))))

# ---------------- #124 full-moment cutoff ----------------
K = mpf(5)/3; Mh = K/2
c = mpf('.76364'); bb = K - c
FF = lambda t: 12/(mpf(13)/3 - 3*t)
Z = 18*(bb - c) - 9*log(bb/c)
check("#124 Z > 1.0000595", Z > mpf('1.0000595'), "%.10f" % Z)
C0 = lambda t: 18*bb - 9 - 9*log((K - t)/c)
mg = min(FF(c + (bb - c)*k/4000) - C0(c + (bb - c)*k/4000) for k in range(4001))
check("#124 F - C0 > .0753 on band (fine grid)", mg > mpf('.0753'), "min %.5f" % mg)
# marginal identity: Z C(t) = h0(t) + int_c^{K-t} g0
tt = mpf('.8')
lhs = 18*tt - 9 + mp.quad(lambda s: 18 - 9/s, [c, K - tt])
check("#124 C0 identity", abs(lhs - C0(tt)) < 1e-25)
check("#124 pair density 12/Z < 12 and h0 range", 18*K - 18 == 12 and 18*bb - 9 < 12 and 18*c - 9 > 0)
check("#124 occupancy log(2c) > .423", log(2*c) > mpf('.423'), "%.6f" % log(2*c))
def capacity(d):
    Bd = K - d
    U = lambda t: FF(t) - 1 + 12*(t - d)/(K - t)
    loss = mp.quad(lambda t: max(0, 6 - U(t))*(1/t - 1/(K - t)), [d, Mh])
    return 6*log(Bd/d) - loss
cap_d = capacity(mpf('.76377')); cap_c = capacity(c)
check("#124 capacity(.76377) < 1 (exclusion)", cap_d < 1, "%.10f" % cap_d)
check("#124 capacity(.76364) >= 1 (consistent with the explicit law)", cap_c >= 1, "%.10f" % cap_c)
root = mp.findroot(lambda d: capacity(d) - 1, (mpf('.76364'), mpf('.76377')), solver='bisect')
print("     info: necessary condition (*) is tight at d* = %.7f; reflection-only K/(1+e^(1/6)) = %.7f" %
      (root, K/(1 + mp.e**(mpf(1)/6))))

# ---------------- #125 logarithmic height ----------------
gam = mpf(1)/100; allok = True
for A_, C_, gap in [(1, 14, '4.98'), (2, 22, '5.49'), (5, 45, '6.69'), (10, 80, '5.64'), (20, 155, '8.97')]:
    kap = mpf(27*C_)/(27*C_ - 70)
    val = C_ + A_ - 8*A_*kap/(1 - gam)**2
    allok &= val > mpf(gap)
    print("     info: A=%d C=%d coefficient %.4f" % (A_, C_, val))
check("#125 table rows", allok)
check("#125 Markov constant (21/20)/(.45*.9) = 70/27", abs(mpf(21)/20/(mpf('.45')*mpf('.9')) - mpf(70)/27) < 1e-30)
# error-term exponents in (4),(5): need Y^-.1 log L -> 0 with Y >= L^{.9C}, and log L * x^{-3/40} -> 0
Cmin_sieve = mpf(1)/mpf('.09'); Cmin_tail = mpf(40)/3
print("     info: (4) error o(Y V_N) needs C > %.4f; large-d tail in (5) needs C > %.4f; stated C > 70/27 = %.4f"
      % (Cmin_sieve, Cmin_tail, mpf(70)/27))
check("#125 all table rows have C > 40/3 (so the written errors are o(1) there)",
      all(C_ > Cmin_tail for C_ in [14, 22, 45, 80, 155]))
check("#125 general range C>70/27 covered by the written error terms", mpf(70)/27 > Cmin_tail,
      "EXPECTED FAIL: gap in stated generality")
# singular series local factors
okl = True
for p in [3, 5, 7, 11, 13]:
    p = mpf(p)
    okl &= abs((1 - 1/(p - 1)**2)*(1 + 1/(p*(p - 2))) - 1) < 1e-30
    okl &= abs((1 - 1/(p - 1)**2)*(p - 1)/(p - 2)*(1 - 1/p) - 1) < 1e-30
    okl &= abs((1 - 1/p)/(1 - 1/p)**2 / (1 - 1/(p - 1)**2) - (p - 1)/(p - 2)) < 1e-30
check("#125 local singular-series factors and exact cancellation", okl)

nf = res.count(False)
print("SUMMARY: %d checks, %d FAIL (1 expected: #125 stated range)" % (len(res), nf))
