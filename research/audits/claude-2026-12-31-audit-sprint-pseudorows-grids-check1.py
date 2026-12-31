"""Claude audit check 1: published-density repair (d22e7b3 / ca6b0dd).
Independent recomputation of every exponent margin, a robustness variant
without the Heath-Brown branch, a dense exponent scan, and W_I by direct
2-D quadrature. Standalone; exits 0 on success."""
from fractions import Fraction as F
import mpmath as mp
mp.mp.dps = 30
eps_t, eps_d = F(1, 10**5), F(1, 10**6)
K0, K1 = F(5, 3), F(168, 100)
th = K1 - 1 + eps_t                     # theta max .68001
lam = F(599, 10**4)
Dmax = th + 2*lam                       # .79981
D0 = th + F(2, 1000)                    # high-t small corner .68201
s0 = F(12909, 10**4)
h0, h1, h2 = F(9, 100), F(3, 14), F(1, 4)
out = {}
# near one (Montgomery (5)): E3 = -a-x+h[(5/3)D/(1-h)-s]
out['near-one a-coef'] = -1 + F(10, 3)*h0/(1-h0)
out['near-one h-bracket bal'] = F(5, 3)*th/(1-h0) - s0
assert out['near-one a-coef'] < F(-67, 100) and out['near-one h-bracket bal'] < F(-45, 1000)
# middle (HB 2h+eps)
out['HB a-coef'] = -1 + F(10, 3)*h1
out['HB const bal'] = h0*(F(5, 3)*th - s0) + F(5, 6)*Dmax*eps_d
out['HB const high'] = h0*(F(5, 3)*D0 - s0) + F(5, 6)*D0*eps_d
assert out['HB const bal'] < F(-14, 1000) and out['HB const high'] < F(-138, 10**4)
# robustness: replace HB by Huxley max(2,3/(2-3h)) on (.09,3/14]
dH = 3/(2-3*h1)                         # 42/19
out['Huxley-only a-coef'] = -1 + F(5, 3)*dH*h1
out['Huxley-only const bal'] = h0*(F(5, 6)*dH*th - s0) + F(5, 6)*Dmax*eps_d
out['Huxley-only const high'] = h0*(F(5, 6)*dH*D0 - s0) + F(5, 6)*D0*eps_d
assert out['Huxley-only a-coef'] < 0 and out['Huxley-only const bal'] < 0 and out['Huxley-only const high'] < 0
# high-t small corner h>=3/14
out['high k3 s>=1.365'] = h1*(2*D0 - F(1365, 1000)) + F(5, 6)*eps_d*D0
out['high k2 D0<=2z'] = h1*(F(9, 5)*D0 - s0) + F(3, 4)*eps_d*D0
out['high k2 D0>2z at s=1.365'] = h1*(F(9, 5)*D0 - F(1365, 1000)) + (D0 - 2*(K0 - F(1365, 1000) - F(1, 1000)))/4 + F(3, 4)*eps_d*D0
assert out['high k3 s>=1.365'] < F(-209, 10**6) and out['high k2 D0<=2z'] < F(-135, 10**4) and out['high k2 D0>2z at s=1.365'] < F(-9, 1000)
# balanced, D<=2z
out['bal k2 h<=.3'] = h1*(F(9, 5)*th - s0) + F(8, 100)*lam + F(3, 4)*eps_d*Dmax
out['bal k2 h>=.3'] = F(3, 10)*(F(9, 4)*th/F(13, 10) - s0) + lam/2 + F(3, 4)*eps_d*Dmax
assert out['bal k2 h<=.3'] < F(-95, 10**4) and out['bal k2 h>=.3'] < F(-42, 10**4)
# balanced, D>2z: convex combination E*
A = lambda h: (7 - 4*h)/(4 - 6*h)
out['E* at 3/14'] = h1*(A(h1)*th - K1) + eps_d*Dmax
out['E* at 1/4'] = F(35, 100)*K1 - F(6, 10) + F(6, 10)*eps_t + F(2, 10)*lam + eps_d*Dmax
out['dE*/dh at 1/4'] = 3*Dmax/(1 + h2)**2 - K0 + lam
assert out['E* at 1/4'] == F(-1320019, 10**11) and out['E* at 3/14'] < F(-3, 100) and out['dE*/dh at 1/4'] < F(-71, 1000)
out['lambda ceiling (eps=0) at h=1/4'] = (F(6, 10) - F(35, 100)*K1 - F(6, 10)*eps_t)/F(2, 10)
# guards
out['3z-D'] = 2*K0 - 3*F(13604, 10**4) + 1 - eps_t - 3*lam
out['1.5u-D'] = F(3, 2)*F(6107, 10**4) - Dmax
out['QZ-D'] = K0 - F(6802, 10**4) - lam - Dmax
out['u-D/2-.21'] = F(6107, 10**4) - Dmax/2 - F(21, 100)
for k in ['3z-D', '1.5u-D', 'QZ-D', 'u-D/2-.21']:
    assert out[k] > 0
# direct check that the convex combination identity holds symbolically at random rationals
import random
random.seed(1)
for _ in range(2000):
    h = F(random.randint(1, 499), 1000); K = K0 + (K1-K0)*F(random.randint(0, 100), 100)
    a = lam*F(random.randint(0, 100), 100); x = (lam - a)*F(random.randint(0, 100), 100)
    th_ = K - 1 + eps_t; D = th_ + 2*a; d = F(random.randint(200, 300), 100)
    s = K - x - D/2 + F(random.randint(1, 99), 100)*(D/2 - D/3)   # D/3 < z < D/2
    z = K - s - x
    assert D/3 < z < D/2
    E2 = -a - x - s*h + F(3, 4)*d*h*D + (D - 2*z)/4
    E3 = -a - x - s*h + F(5, 6)*d*h*D
    lhs = 2*h*E2 + (1 - 2*h)*E3
    rhs = -a - x + h*((d*(5 - h)/6 + F(1, 2))*D - K + x)
    assert lhs == rhs
# dense float scan of min(E2,E3) over the balanced and high-t domains with the published piecewise density
def nexp(h, D):
    if h <= .09: return D*2*h/(1-h)
    if h <= 3/14: return D*(2*h + 1e-6)
    if h < .25: return D*(max(2, 3/(2-3*h))*h + 1e-6)
    return D*3*h/(1+h)
def Ek(k, h, K, a, x, s):
    D = K - 1 + 1e-5 + 2*a; z = K - s - x
    return -a - x - s*h + (1 - 1/(2*k))*nexp(h, D) + max(0.0, D - k*z)/(2*k)
worst = {}
for name, L, smax in [('balanced', .0599, 1.3604), ('high-t small', .001, 1.4141)]:
    w = -1.0
    for iK in range(5):
        K = 5/3 + (1.68 - 5/3)*iK/4
        for i_s in range(41):
            s = 1.2909 + (smax - 1.2909)*i_s/40
            for ia in range(7):
                a = L*ia/6
                for ix in range(7):
                    x = (L - a)*ix/6
                    for ih in range(1, 501):
                        h = ih/1000
                        v = min(Ek(2, h, K, a, x, s), Ek(3, h, K, a, x, s))
                        if v > w: w = v
    worst[name] = w
    assert w < 0
# W_I closed form and independent 2-D quadrature
Aa, Bb, T = mp.mpf('1.291'), mp.mpf('1.414'), mp.mpf('.6801')
M, C = mp.mpf(20000)/1599, mp.mpf(20000)/599
I0 = ((2*Bb-1)*(mp.log(2*Bb-1)-1) - (2*Aa-1)*(mp.log(2*Aa-1)-1))/2
I1 = 2*T - Aa - (Aa - T)*mp.log(T/(Aa - T))
W = M*I0 + (C - M)*I1
def inner(s):
    cut = min(max(s - T, mp.mpf(1)/2), s/2)
    f = lambda u: s/(u*(s - u))
    return M*mp.quad(f, [mp.mpf(1)/2, cut]) + C*mp.quad(f, [cut, s/2])
W2 = mp.quad(inner, [Aa, 2*T, Bb])
Wold = mp.mpf(20000)/1599*I0 + (mp.mpf(4000)/119 - mp.mpf(20000)/1599)*I1
assert abs(W - W2) < mp.mpf('1e-20') and mp.mpf('.895674343104') < W < mp.mpf('.895674343105')
for k, v in out.items():
    print(f'{k:36s} {float(v): .9g}')
print('scan worst min(E2,E3):', worst)
print('W_I closed form', mp.nstr(W, 15), ' quadrature', mp.nstr(W2, 15), ' old cap', mp.nstr(Wold, 15))
print('gain', mp.nstr(Wold - W, 12), ' margin to 7/6', mp.nstr(mp.mpf(7)/6 - W, 12), ' I1', mp.nstr(I1, 12))
print('caps 2/lambda:', F(2)/lam, F(2)/F(1599, 10**4), float(F(2)/lam))
print('check1 OK')
