#!/usr/bin/env python3
"""Audit check 4: independent high-precision quadrature of every Wall II full-J envelope in the range.

Reciprocal pair mass density, for pairs q<r with u>u0, s0<u+t<=x (x=Kmax-delta), t<=1:
    f(t) = log( min(t, x-t) / max(u0, s0-t) ) / t   (positive part), t in [s0/2, 1].
Envelopes:
  77ad19f, 1103ee6 : C_D*(int_a^tau f + int_theta^1 f) + int_tau^theta f
  88fa39e          : C_D*int_a^tau f + int_tau^1 f        (tau = .8135)
  e060538          : C_D*int_a^tau f + int_tau^1 f        (tau = .8132 / .8014)
I use mpmath quad, splitting at every breakpoint of the piecewise formula, at 30 digits.
This is independent of the companions' rational panel sums.
It checks the stated upper values and the strict margin below .149.
"""
import mpmath as mp
mp.mp.dps = 30
u0 = mp.mpf(9) / 16; s0 = mp.mpf(597) / 400; dl = mp.mpf(1) / 3000
CD = mp.mpf(20000) / 1599
a = s0 / 2

def f_factory(K):
    x = K - dl
    def f(t):
        U = min(t, x - t); Lo = max(u0, s0 - t)
        return mp.log(U / Lo) / t if U > Lo else mp.mpf(0)
    bps = sorted(set([a, x / 2, s0 - u0, mp.mpf(1)]))
    return f, bps

def integ(f, bps, lo, hi):
    pts = [lo] + [b for b in bps if lo < b < hi] + [hi]
    return mp.quad(f, pts)

def env_two_caps(K, tau, th):
    f, b = f_factory(K)
    return CD * (integ(f, b, a, tau) + integ(f, b, th, 1)) + integ(f, b, tau, th)

def env_low_cap(K, tau):
    f, b = f_factory(K)
    return CD * integ(f, b, a, tau) + integ(f, b, tau, 1)

M = mp.mpf
K1 = M(5) / 3
print('77ad19f (claimed upper per row)')
for K, rho, tau, th, cl in [(K1 + M('.0001'), '.993', '.80872', '.9929', '.1471'),
                            (K1 + M('.001'), '.9935', '.8092', '.9934', '.1476'),
                            (M('1.67'), '.995', '.8102', '.9949', '.1477'),
                            (M('1.675'), '.9982', '.81236', '.9981', '.1478'),
                            (M('1.6775'), '.9997', '.81356', '.9996', '.1483')]:
    v = env_two_caps(K, M(tau), M(th))
    assert v < M(cl) < M('.149'), (K, v)
    print('  K=%s env=%s < %s' % (mp.nstr(K, 7), mp.nstr(v, 10), cl))
print('1103ee6 (claimed upper .1482)')
for K, tau, th in [(K1 + M('.0001'), '.794', '.9786'), (K1 + M('.001'), '.79435', '.9792'),
                   (M('1.67'), '.79543', '.9806'), (M('1.675'), '.79773', '.9836'),
                   (M('1.6775'), '.79889', '.9851'), (M('1.68'), '.80004', '.9866')]:
    v = env_two_caps(K, M(tau), M(th))
    assert v < M('.1482'), (K, v)
    print('  K=%s env=%s' % (mp.nstr(K, 7), mp.nstr(v, 10)))
print('88fa39e (claimed < .1485; K=1.68 < .147688)')
for K in [K1 + M('.0001'), K1 + M('.001'), M('1.67'), M('1.675'), M('1.6775'), M('1.68')]:
    v = env_low_cap(K, M('.8135'))
    assert v < M('.1485')
    print('  K=%s env=%s' % (mp.nstr(K, 7), mp.nstr(v, 10)))
assert env_low_cap(M('1.68'), M('.8135')) < M('.147688')
print('e060538 (claimed < .1464 and < .1165)')
v1 = env_low_cap(M('1.6775'), M('.8132')); v2 = env_low_cap(K1 + M('.001'), M('.8014'))
assert v1 < M('.1464') and v2 < M('.1165')
print('  %s  %s' % (mp.nstr(v1, 10), mp.nstr(v2, 10)))
# sensitivity: how much room the low cap leaves; required C_D for the envelope to reach .149
f, b = f_factory(M('1.68'))
lo = integ(f, b, a, M('.8135')); hi = integ(f, b, M('.8135'), 1)
print('K=1.68 sweep: low mass %s, top mass %s, C_D giving .149 = %s (inherited 12.508)'
      % (mp.nstr(lo, 8), mp.nstr(hi, 8), mp.nstr((M('.149') - hi) / lo, 8)))
print('check4: all assertions passed')
