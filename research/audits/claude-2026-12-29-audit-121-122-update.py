# Independent float/mpmath re-implementation for the Claude Code audit of
# #121 (075dcd3, 683f932) and #122 (10d5a5e, 8eb9fb7). Written from the notes only.
from math import log, exp
import mpmath as mp
import numpy as np
if not hasattr(np,'trapz'): np.trapz=np.trapezoid
mp.mp.dps = 30
Kmax = 1.667
res = {}
def chk(name, ok, val=None):
    res[name] = ok; print(("PASS " if ok else "FAIL ") + name, "" if val is None else val)

# ---------- 683f932: high strip continuum gain G ----------
c = mp.mpf(5)/6; K = mp.mpf('1.667'); a0 = mp.mpf('.667')
A = lambda t: (5-K-2*t)/6
g = lambda y: mp.log(y-1)/y if y > 2 else mp.mpf(0)
t0 = (12+K)/15; t1 = (25+K)/28
I = mp.quad(g, [4, mp.mpf(25)/6])
r = lambda t: A(t)/(1-t)
J = lambda t: mp.quad(g, [max(r(t)-1, 2), r(t)-c]) if r(t)-c > 2 else mp.mpf(0)
G1 = 6*I*mp.log((5-K-2*a0)/(5-K-2*t0))
G2 = mp.quad(lambda t: 2/A(t)*(I-J(t)), [t0, t1])
G = G1+G2
print("I =", I, " t0,t1 =", t0, t1, " G full/tail/total =", G1, G2, G)
chk("G > .083124956681", G > mp.mpf('.083124956681'), G)
# second route: directly integrate upper(s=5) - improved lower over marks, without telescoping
def gain_direct(t):
    At = A(t)
    U5 = 2/At*(1+mp.quad(lambda w: g(w-1), [3,5]))
    # improved lower for marks v with t+v<1, unchanged otherwise; integrate in v
    def lowv(v):
        D = At-5*v/6 if t+v < 1 else At-v
        s = D/v
        return 2*mp.log(s-1)/D/v if s > 2 else mp.mpf(0)
    vb = sorted({At/5, At/(17/mp.mpf(6)), min(max(1-t, At/5), At/2), At/3, At/2})
    lo = mp.quad(lowv, vb)
    return 2/At - (U5 - lo)
Gd = mp.quad(gain_direct, [a0, t0, t1])
print("direct (untelescoped) G =", Gd)
chk("direct route agrees with (11)", abs(Gd-G) < 1e-8, Gd-G)
# g increasing on [2,25/6]
chk("g increasing on (2,25/6]: y/(y-1)>log(y-1) at 25/6", mp.mpf(25)/19 > mp.log(mp.mpf(19)/6))
# exponent algebra of (3)/(4) and zero-mode margin
for t in [0.667, 0.8, 0.95]:
    for V in [0.04, 0.1, 0.13]:
        At = float(A(t)); d = At-5*V/6
        e2 = 5*V/4+1.5*d+t/2+(1.667-1)/4
        zm = 5/3-V-2*d-t
        assert abs(e2-1) < 1e-12 and zm > 0.2, (t, V, e2, zm)
chk("(4) is exactly the off-diagonal threshold; zero-mode margin > .2 on grid", True)
C0 = 2*mp.log(mp.mpf(.5)/(1-(1+K)/4)) + 6*mp.log((5-K-2*(1+K)/4)/(3-K))
print("baseline C0_total(Kmax) =", C0)
chk("baseline < 3.244220928", C0 < mp.mpf('3.244220928'), C0)

# ---------- 075dcd3 Part A: elementary reciprocal energy ----------
def Us(s, A_):
    return 2/A_*(1+(float(mp.quad(lambda x: mp.log(1+x)/(2+x), [0, s-3])) if s > 3 else 0))
Usc = {s: Us(s, 1.0) for s in (3, 3.5, 4, 4.5, 5)}
def DE(b, V, k):
    return (2*k*(1-b)-max(b+k*V, 2*k*V))/(2*k-1)-1e-4
def L0(D, z):
    return 2*log(D/z-1)/D if D > 2*z else 0.0
totA = 0.0; totA_s = {s: 0.0 for s in Usc}
for i in range(165):
    a = .5001+.001*i; b = a+.001; Aa = 1-b-.0002
    mv = 2*log((1-a)/(1-b)); best = 0.0
    for s, u1 in Usc.items():
        up = (b-a)*u1/Aa; low = 0.0
        for j in range(120):
            v = .06+.002*j; V = v+.002
            if v <= Aa/s: continue
            Ds = [DE(b, V, k) for k in range(1, 21)]
            Ds = [D for D in Ds if 0 < D < a and V+D < 1]
            if not Ds: continue
            low += (b-a)*L0(max(Ds), V+.00005)*log(V/v)
        gsv = mv-up+low
        totA_s[s] += max(gsv, 0)
        best = max(best, gsv)
    totA += best
print("Part A per s:", totA_s, " best:", totA)
chk("Part A gain ~ .040155", abs(totA-.040155380104) < 2e-6, totA)

# ---------- 075dcd3 Part B: Buchstab switch, conditional on (MR) ----------
def partB(switch=True):
    tot = 0.0
    for i in range(165):
        a = .5001+.001*i; b = a+.001; Aa = 1-b-.0002
        mv = 2*log((1-a)/(1-b)); up = (b-a)*Usc[5]/Aa; low = 0.0
        mu = {k: (k-(k+1)*b)/(k-1)-1e-4 for k in range(2, 21)}
        nu = {k: a/k-1e-4 for k in range(2, 21)}
        for j in range(120):
            v = .06+.002*j; V = v+.002
            if v <= Aa/5: continue
            Ds = [mu[k] for k in mu if V <= nu[k] and mu[k] > 0]
            if not Ds: continue
            D = max(Ds); z = V+.00005
            Ld = L0(D, z); Ls = -1
            if switch and z > D/4:
                def E(x):
                    cands = [D-x]+[mu[k]-V for k in mu if x <= nu[k] and mu[k] > V]
                    return max(cands)
                # piecewise-smooth: integrate numerically with breakpoints
                bps = sorted({D/4, z}|{nu[k] for k in mu if D/4 < nu[k] < z})
                ok = all(E(x) > 0 for x in [D/4, z])
                if ok:
                    integ = 0.0
                    for n in range(len(bps)-1):
                        xs = np.linspace(bps[n], bps[n+1], 4001)[1:-1]
                        xs = np.concatenate(([bps[n]+1e-13], xs, [bps[n+1]-1e-13]))
                        Ev = np.array([E(x) for x in xs])
                        integ += np.trapz(2/(xs*np.minimum(Ev, 3*xs)), xs)
                    Ls = 2*log(3)/D-integ
            low += (b-a)*max(0, Ld, Ls)*log(V/v)
        tot += mv-up+low
    return tot
B_sw = partB(True); B_dir = partB(False)
print("Part B direct s=5:", B_dir, " switched:", B_sw, " increment:", B_sw-B_dir)
chk("Part B direct ~ .100327", abs(B_dir-.100327488522) < 2e-6, B_dir)
chk("Part B switched ~ .101409", abs(B_sw-.101408584348) < 5e-6, B_sw)
# concrete zero-direct cell
a, b, v, V = .6411, .6421, .130, .132
mu = {k: (k-(k+1)*b)/(k-1)-1e-4 for k in range(2, 21)}; nu = {k: a/k-1e-4 for k in range(2, 21)}
D = max(mu[k] for k in mu if V <= nu[k]); z = V+.00005
def E(x): return max([D-x]+[mu[k]-V for k in mu if x <= nu[k] and mu[k] > V])
xs = np.linspace(D/4, z, 400001); Ev = np.array([E(x) for x in xs])
Ls = 2*log(3)/D-np.trapz(2/(xs*np.minimum(Ev, 3*xs)), xs)
print("zero-direct cell: D =", D, "(1973/7500 =", 1973/7500, ") 2z =", 2*z, " L_sw =", Ls)
chk("zero-direct cell: L_dir=0, L_sw>.16403", D < 2*z and Ls > .16403 and abs(D-1973/7500) < 1e-12, Ls)
gA = float(C0)-totA; gB = float(C0)-B_sw
print("global: A-only", gA, " B-only", gB, " A+high", float(C0)-totA-float(G), " B+high", float(C0)-B_sw-float(G))
chk("A+high < 3.121 and B+high < 3.060", float(C0)-totA-float(G) < 3.121 and float(C0)-B_sw-float(G) < 3.060)

# ---------- 10d5a5e: reference M_4 and M_{<=3} ----------
def u_of(t): return 2/mp.mpf(7)*(max((14-K-10*t)/14, 1-K/6-t/2)-mp.mpf('.0005'))
def b4(u):
    return mp.quad(lambda s: mp.log(s/u-1)*mp.log((1-s)/u-1)/(s*(1-s)), [2*u, mp.mpf(.5), 1-2*u])/6
def b2(u): return mp.log((1-u)/u)
def b3(u): return mp.quad(lambda s: 2*mp.log(s/u-1)/s/(1-s), [2*u, 1-u])/6
# cross-check b4 convolution vs direct 3-variable Monte Carlo-free nested quad at one u
u0 = mp.mpf('.15')
direct = mp.quad(lambda x1: mp.quad(lambda x2: mp.quad(lambda x3: 1/(x1*x2*x3*(1-x1-x2-x3)), [u0, 1-x1-x2-u0]) if 1-x1-x2-u0 > u0 else 0, [u0, 1-x1-2*u0]) if 1-x1-2*u0 > u0 else 0, [u0, 1-3*u0]) / 24
print("b4(.15): convolution", b4(u0), " nested direct", direct)
chk("b4 convolution formula (5) matches nested integral", abs(b4(u0)-direct) < 1e-6)
M4 = mp.quad(lambda t: b4(u_of(t)), [mp.mpf('.5001'), mp.mpf('.7'), mp.mpf('.9999')])
M23 = mp.quad(lambda t: b2(u_of(t))+b3(u_of(t)), [mp.mpf('.5001'), mp.mpf('.7'), mp.mpf('.9999')])
print("M4/P =", M4, " M2+M3 (same t-range) =", M23)
chk("M4 > .338989782660", M4 > mp.mpf('.33898978266'), M4)
chk("(C) arithmetic: 1.962+.3389-(3.073-7/6) >= .39456", 1.962+.3389-(3.073-7/6) >= .39456, 1.962+.3389-(3.073-7/6))
