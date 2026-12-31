"""Claude audit check 3 (PR #121): the counterexample of 1612df5/dad289d
(arith15-genuine-cohort-average) and the lifted-cycle geometry of 6fbbfa2.
 * re-enumerates the 1060 grid boxes by a different loop order, exact rational sums,
   true limiting constant log(33/17) * sum log((i+1)/i) log((j+1)/j);
 * checks every box constraint (q>sqrt P, r<=P^.995, v-range exponents 1/600..17/120 <.145);
 * elementary sanity test of the Mertens count: #{odd v in [V,2V): some prime p in (V^.51,V^.99] divides v}
   vs (V/2) log(.99/.51), for V up to 2e7 (exact integer sieve);
 * height-average transfer and Markov step (.0281-.004)/.996 > .024;
 * cycle balance exponent and Moore-bound exponents, exact rationals.
"""
import sys, math
from fractions import Fraction as Q
import numpy as np
import mpmath as mp
ok = True
def check(c, msg):
    global ok
    print(('PASS ' if c else 'FAIL ') + msg, flush=True); ok = ok and bool(c)

boxes = []
for s in range(305, 332):          # s = i+j: s/200 >= 61/40 (=305/200) and (s+2)/200 <= 333/200, i.e. s<=331
    for i in range(100, 200):
        j = s - i
        if j > i and j + 1 <= 199:
            boxes.append((i, j))
check(len(boxes) == 1060, 'box count %d' % len(boxes))
for i, j in boxes:
    assert Q(i, 200) >= Q(1, 2) and Q(j + 1, 200) <= Q(995, 1000)
    lo_v = Q(5, 3) - Q(i + j + 2, 200); hi_v = Q(5, 3) - Q(i + j, 200)
    assert lo_v >= Q(1, 600) and hi_v <= Q(17, 120) and Q(17, 120) < Q(145, 1000) and Q(1, 600) > Q(4, 10000)
geomlow = sum((Q(1, (i + 1) * (j + 1)) for i, j in boxes), Q(0))
mp.mp.dps = 30
geom = mp.fsum(mp.log(mp.mpf(i + 1) / i) * mp.log(mp.mpf(j + 1) / j) for i, j in boxes)
c33 = mp.log(mp.mpf(33) / 17)
print('geometric lower %.10f  true G %.10f ; log(33/17)=%.10f' % (float(geomlow), float(geom), float(c33)))
check(geomlow > Q('0.0426199') and Q(66, 100) * geomlow > Q(281, 10000), 'note certificate .66*sum > .0281')
print('true limiting cohort-average constant log(33/17)*G = %.6f' % float(c33 * geom))
frac = (Q(281, 10000) - Q(4, 1000)) / (1 - Q(4, 1000))
check(frac > Q(24, 1000), 'Markov step (.0281-.004)/.996 = %.5f > .024' % float(frac))
# Mertens count sanity (finite, not a proof)
def count(V):
    n = 2 * V
    lp = np.zeros(n + 1, dtype=np.int64)         # largest prime factor
    sieve = np.ones(n + 1, dtype=bool); sieve[:2] = False
    for p in range(2, int(n ** .5) + 1):
        if sieve[p]: sieve[p * p::p] = False
    ps = np.nonzero(sieve)[0]
    lo, hi = V ** .51, V ** .99
    sel = ps[(ps > lo) & (ps <= hi)]
    hit = np.zeros(n + 1, dtype=bool)
    for p in sel: hit[p::p] = True
    vs = np.arange(V, 2 * V); vs = vs[vs % 2 == 1]
    return int(hit[vs].sum())
for V in (10 ** 5, 10 ** 6, 10 ** 7):
    c = count(V); pred = V / 2 * math.log(.99 / .51)
    print('V=%d: count %d, (V/2)log(.99/.51)=%.0f, ratio %.4f' % (V, c, pred, c / pred))
check(abs(count(10 ** 7) / (10 ** 7 / 2 * math.log(.99 / .51)) - 1) < 0.05, 'Mertens count within 5% at V=1e7')
# cycle balance: A-B <= j P/N * P^{29j/300}, j<=6, K>=5/3
check(1 - Q(5, 3) + 6 * Q(29, 300) == Q(-13, 150) and 6 < mp.mpf(6 ** 12) ** (mp.mpf(13) / 150), 'cycle integrality exponent -13/150 and P>=6^12 suffices')
check(Q(2, 3) * Q(145, 1000) == Q(29, 300), 'd < v^(2/3) <= P^(29/300)')
# Moore count: (z/8L)^3 (z/8M)^3 <= L  =>  z <= 8 L^(2/3) M^(1/2) = 8 sqrt(LM) L^(1/6) <= 8 sqrt(2N) L^(1/6)
check((Q(167, 100) + Q(145, 1000)) / 2 == Q(363, 400) and Q(363, 400) <= Q(91, 100), 'L exponent (K+.145)/2 = .9075 <= .91 at K=1.67')
check(Q(167, 100) / 2 + Q(91, 100) / 6 < Q(9971, 10000), 'Moore exponent K/2+.91/6 = %.6f < .9971' % float(Q(167, 100) / 2 + Q(91, 100) / 6))
# note: the naive bound 8 L^(2/3) M^(1/2) with L=4P^.91, M=2P^.9971 would be P^1.105; LM<=2N is essential
check(Q(2, 3) * Q(91, 100) + Q(9971, 20000) > 1, 'without LM<=2N the bound would exceed m (so the LM<=2N step is load-bearing)')
print('ALL PASS' if ok else 'SOME FAIL'); sys.exit(0 if ok else 1)
