#!/usr/bin/env python3
"""Audit check 3: exponent bookkeeping for the Wall II notes.

The notes are e060538 (polylog-short), 77ad19f (polynomial-short), 1103ee6 (polylog conductor)
and 88fa39e (averaged sweep).
 (a) 1103ee6 Type I: for sigma on a fine rational grid in [7/10, 7/8], I check the powered length.
     Z = V^z with z in [10/(6+10s), 15/(6+10s)].
     The bound min(GM Thm 1.1 three-term bound, mean-value bound) must be <= 15(1-s)/(3+5s).
     I also check 15/(3+5s) <= 30/13 for s >= 7/10, the endpoints 3/(2-s) and 2/s, and the claimed alpha.
 (b) Type II: (30/13 - 2)/8 = 1/26 > 1/100.  Splice ranges.
 (c) AP transfer: 2 - (30/13)(13/15 - e/3) = 10e/13 and 2 - (12/5)(5/6 - e/3) = 4e/5.
     Hence the almost-all short-AP exponents zeta = 2/15 (proposal 1103ee6) and 1/6 (classical).
 (d) Every table row of the four notes, exact rationals.
     I check the short-length margin, q-uniqueness, theta<rho where required, and the condition (L).
Asymptotic analytic inputs (GM Thm 1.1 hypotheses, Topacogullari moment, MRSTT I) are NOT tested.
"""
from fractions import Fraction as F

# ---------- (a) GM Type I algebra ----------
worst = None
n = 0
for i in range(0, 351):
    s = F(7, 10) + F(i, 2000)            # 0.7 .. 0.875
    E = 15 * (1 - s) / (3 + 5 * s)
    assert E <= F(30, 13) * (1 - s)
    zl, zu = F(10) / (6 + 10 * s), F(15) / (6 + 10 * s)
    alpha = 15 * (1 - s) / ((3 + 5 * s) * (F(18, 5) - 4 * s))
    for j in range(0, 201):
        z = zl + (zu - zl) * F(j, 200)
        gm = max(z * (2 - 2 * s), z * (F(18, 5) - 4 * s), 1 + z * (F(12, 5) - 4 * s))
        mv = max(z * (2 - 2 * s), 1 + z * (1 - 2 * s))
        used = gm if z <= alpha else mv
        assert used <= E, (s, z, used, E)
        assert min(gm, mv) <= E
        slack = E - used
        if worst is None or slack < worst[0]:
            worst = (slack, s, z)
        n += 1
    assert 15 / (6 + 10 * s) >= F(60, 59) if s <= F(7, 8) else True
    # the three GM terms are linear in z, so the grid maximum is attained at the endpoints: exact
print('Type I: %d (sigma,z) rational points OK; min slack %s at sigma=%s z=%s'
      % (n, float(worst[0]), float(worst[1]), float(worst[2])))
# endpoints of the splice
assert F(3) / (2 - F(7, 10)) == F(30, 13)          # Montgomery (4) at sigma = .7
assert F(2) / F(7, 8) == F(16, 7) < F(30, 13)       # Montgomery (5) for sigma >= 7/8
assert F(2) / F(13, 15) == F(30, 13)                # (5) alone would need sigma >= 13/15
print('splice: (4) equality at .7; (5) gives 16/7 < 30/13 from 7/8; GM needed on [.7,.875]')

# ---------- (b) Type II ----------
assert (F(30, 13) - 2) / 8 == F(1, 26) > F(1, 100)
# Type II exponent 2-2s+1/100 vs (30/13)(1-s): OK iff 1-s >= 13/400
assert F(13, 400) < F(1, 8)
print('Type II: 1/26 > 1/100; holds while 1-sigma >= 13/400 (needed only for 1-sigma >= 1/8)')

# ---------- (c) AP transfer ----------
e = F(1, 1000)
assert 2 - F(30, 13) * (F(13, 15) - e / 3) == F(10, 13) * e
assert 2 - F(12, 5) * (F(5, 6) - e / 3) == F(4, 5) * e
print('AP: margin 10e/13 (zeta=2/15), 4e/5 (zeta=1/6)')

# ---------- (d) tables ----------
u0 = F(9, 16); s0 = F(597, 400); dl = F(1, 3000); mesh = F(1, 10**6); eps = F(1, 10**6)
assert s0 + u0 == F(2055, 1000) > F(168, 100)       # a in {0,1}

def margin(rho, K, tau, zeta):
    return rho - K + (1 - zeta - eps) * (tau - mesh)

rows_poly = [  # 77ad19f: zeta=1/6, theta<rho
    (F(5, 3) + F(1, 10**4), F('.993'), F('.80872'), F('.9929')),
    (F(5, 3) + F(1, 10**3), F('.9935'), F('.8092'), F('.9934')),
    (F('1.67'), F('.995'), F('.8102'), F('.9949')),
    (F('1.675'), F('.9982'), F('.81236'), F('.9981')),
    (F('1.6775'), F('.9997'), F('.81356'), F('.9996'))]
for K, rho, tau, th in rows_poly:
    m = margin(rho, K, tau, F(1, 6))
    assert m > 0 and th < rho and tau > u0 and 2 * (u0 - mesh) > K - tau and F(5, 8) < rho < 1
    print('77ad K=%.5f margin %.3g' % (K, m))

rows_conf = [  # 1103ee6: zeta=2/15
    (F(5, 3) + F(1, 10**4), F('.9787'), F('.794'), F('.9786')),
    (F(5, 3) + F(1, 10**3), F('.9793'), F('.79435'), F('.9792')),
    (F('1.67'), F('.9807'), F('.79543'), F('.9806')),
    (F('1.675'), F('.9837'), F('.79773'), F('.9836')),
    (F('1.6775'), F('.9852'), F('.79889'), F('.9851')),
    (F('1.68'), F('.9867'), F('.80004'), F('.9866'))]
for K, rho, tau, th in rows_conf:
    m = margin(rho, K, tau, F(2, 15))
    assert m > 0 and th < rho and 2 * (u0 - mesh) > K - tau
    # the same row with the classical 1/6 would fail:
    m6 = margin(rho, K, tau, F(1, 6))
    print('1103 K=%.5f margin(2/15) %.3g ; margin with zeta=1/6 would be %.4f' % (K, m, m6))
    assert m6 < 0

tau_s = F('.8135')
rows_sweep = [
    (F(5, 3) + F(1, 10**4), F('.9623'), F('.9890')),
    (F(5, 3) + F(1, 10**3), F('.9632'), F('.9899')),
    (F('1.67'), F('.9655'), F('.9923')),
    (F('1.675'), F('.9705'), F('.9973')),
    (F('1.6775'), F('.9730'), F('.9999')),
    (F('1.68'), F('.9755'), None)]
for K, r215, r16 in rows_sweep:
    m = margin(r215, K, tau_s, F(2, 15))
    assert m > 0 and 2 * (u0 - mesh) > K - tau_s and r215 < K
    out = 'sweep K=%.5f (L) margin zeta=2/15: %.3g' % (K, m)
    if r16 is not None:
        m2 = margin(r16, K, tau_s, F(1, 6)); assert m2 > 0 and r16 < 1
        out += ' ; zeta=1/6: %.3g' % m2
    else:
        # minimal rho for classical at K=1.68 would exceed 1:
        need = K - (1 - F(1, 6)) * tau_s
        out += ' ; zeta=1/6 would need rho > %.5f (>1, so not supplied: correct)' % need
        assert need > 1
    print(out)

# polylog-short e060538 rows: 1-K+(5/6-eps)t>0 at full-row scale
for K, t in [(F(16775, 10000), F(8132, 10000)), (F(5, 3) + F(1, 1000), F(8014, 10000))]:
    m = 1 - K + (F(5, 6) - F(1, 10**5)) * t
    assert m > 0 and F(9, 8) > K - t
    print('e060 K=%.5f tau=%.4f margin %.6g' % (K, t, m))
print('check3: all assertions passed')
