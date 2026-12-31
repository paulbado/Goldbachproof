"""Claude audit check 2: local unsigned transfer (eff9949), high-t addendum
(aec504b/c68400b) and high-group small-cofactor cap (df6134f).
Independent recomputation of rational margins, the 9600-mesh area cap,
the low-strip harmonic mass (closed form), the k-table, and constant (R)."""
from fractions import Fraction as F
import mpmath as mp
mp.mp.dps = 30
Kmax, Kmin, s0, delta = F(42, 25), F(5, 3), F(597, 400), F(1, 3000)
out = {}
# eff9949
rho0 = Kmax - F(13, 15)*s0/2
assert rho0 == F(4133, 4000)
Dm, e = 24000, F(1, 200)
t0 = s0/2 - F(1, Dm); u0 = F(9, 16) - F(1, Dm)
out['rho=1.04 margin'] = F(104, 100) - Kmax + (F(13, 15) - e)*t0
assert out['rho=1.04 margin'] == F(42953, 14400000)
assert Kmax - t0 < 2*u0
out['Markov good fraction (Q)'] = 1 - F(59395527740771, 10**15)/F(149, 1000)
# 9600-mesh area cap, recomputed with integer ceilings (exact)
D = 9600; S = 10**15; cnt = 0; tot = 0
ilo = max((9*D)//16, 0)
for i in range(ilo, D):
    if not 16*(i+1) > 9*D: continue
    for j in range(i, D):
        if 3000*(i+j) > 5039*D: break
        if 400*(i+j+2) <= 597*D: continue
        cnt += 1; tot += -(-S//(i*j))
assert cnt == 3346498 and tot == 59395527740771, (cnt, tot)
# true limiting sup of M (continuous integral at K=Kmax) for comparison
f = lambda t: mp.quad(lambda u: 1/(u*t), [max(mp.mpf(9)/16, mp.mpf(597)/400 - t), min(t, mp.mpf(5039)/3000 - t)]) if max(mp.mpf(9)/16, mp.mpf(597)/400 - t) < min(t, mp.mpf(5039)/3000 - t) else 0
Mtrue = mp.quad(f, [mp.mpf(597)/800, mp.mpf(5039)/6000, 1])
# high-t addendum
out['tau=.79 margin'] = 1 - Kmax + (F(13, 15) - F(1, 1000))*(F(79, 100) - F(1, Dm))
assert out['tau=.79 margin'] > F(38, 10**4)
tau = F(157, 200)
out['tau=.785 margin (eps 1e-4)'] = 1 - Kmax + (F(13, 15) - F(1, 10**4))*(tau - F(1, Dm))
assert out['tau=.785 margin (eps 1e-4)'] == F(157483, 720000000)
assert (Kmax - 1)/F(13, 15) == F(51, 65)
out['strip bound .79'] = (F(79, 100) - s0/2)**2/(F(79, 100)*(s0 - F(79, 100)))
out['strip bound .785'] = (tau - s0/2)**2/(tau*(s0 - tau))
assert out['strip bound .79'] == F(1225, 355184) < F(69, 20000) and out['strip bound .785'] == F(961, 355448)
# df6134f: low strip harmonic mass, closed form int_{a0}^{tau} log(t/(s0-t))/t dt
a0 = mp.mpf(597)/800; tt = mp.mpf(157)/200; ss = mp.mpf(597)/400
Mlo = mp.quad(lambda t: mp.log(t/(ss - t))/t, [a0, tt])
assert mp.mpf(7873)/3125000 <= Mlo <= mp.mpf(5400013)/2000000000
cap = F(20000, 1599)
out['J_lo cap'] = cap*F(5400013, 2000000000)
assert out['J_lo cap'] == F(5400013, 159900000)
out['whole-domain cap'] = cap*F(59395527740771, 10**15)
assert out['whole-domain cap'] < F(744, 1000)
thr = F(149, 1000) - out['J_lo cap']
out['J_hi threshold'] = thr
R = 1 - (F(59395527740771, 10**15) - F(7873, 3125000))/thr
assert R == F(93305877782507171, 184250870000000000)
out['(R) good fraction'] = R
out['tau=.785 margin (eps 1e-5)'] = 1 - Kmax + (F(13, 15) - F(1, 10**5))*(tau - F(1, Dm))
assert out['tau=.785 margin (eps 1e-5)'] == F(2083483, 7200000000)
# k-table
alpha = F(1, 10**5); epsd = F(1, 10**6)
D0 = Kmax - 1 + epsd + 2*alpha
assert D0 == F(680021, 10**6)
rows = [(F('1.4924'), F('1.495'), 4), (F('1.495'), F('1.529'), 5), (F('1.529'), F('1.551'), 6), (F('1.551'), F('1.568'), 7),
        (F('1.568'), F('1.580'), 8), (F('1.580'), F('1.597'), 10), (F('1.597'), F('1.608'), 12), (F('1.608'), F('1.622'), 16),
        (F('1.622'), F('1.635'), 24), (F('1.635'), None, 3000)]
m1 = m2 = None
for sL, sH, k in rows:
    z = (Kmin - sH - alpha) if sH is not None else (F(1, 4000) - alpha)
    a1 = k*z - D0; a2 = sL - (1 - F(1, 2*k))*F(12, 5)*D0
    m1 = a1 if m1 is None else min(m1, a1); m2 = a2 if m2 is None else min(m2, a2)
assert m1 == F(19817, 3000000) and m2 == F(8054021, 2500000000)
out['k-table min kz-D0'] = m1; out['k-table min s_L-(..)D0'] = m2
out['middle-band margin'] = F(1, 6)*m2 - D0*epsd
assert out['middle-band margin'] > F(48, 10**5)
# density slope facts used
assert 2/(1 - F(1, 6)) == F(12, 5) and 3/(1 + F(1, 4)) == F(12, 5) and 3/(2 - 3*F(1, 4)) == F(12, 5)
# E_mix guards (xi arbitrary in (0,1/32]): branches 2 and 4
th = Kmax - 1 + epsd
out['E_mix (theta-t)/2'] = (th - F(74615, 10**5))/2
out['E_mix theta-K/2+lambda'] = th - Kmax/2 + F(1599, 10**4)
assert out['E_mix (theta-t)/2'] < F(-3, 100) and out['E_mix theta-K/2+lambda'] <= F(-99, 10**6)
# small corner low-frequency and residual guards
out['low-freq saving'] = F(1, 4000) - alpha - alpha - F(1, 20000)
out['prime-power margin'] = F(3, 2)*F(5624, 10**4) - D0 - 3*alpha - epsd
out['residual margin'] = F(5624, 10**4) - D0/2 - (3*alpha + epsd)/2
assert out['low-freq saving'] >= F(18, 10**5) and out['prime-power margin'] > F(16, 100) and out['residual margin'] > F(22, 100)
for k, v in out.items():
    print(f'{k:34s} {float(v): .12g}')
print('area cells', cnt, 'sum', tot, '; true sup M (continuous)', mp.nstr(Mtrue, 12))
print('M_lo exact', mp.nstr(Mlo, 12))
print('check2 OK')
