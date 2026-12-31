#!/usr/bin/env python3
"""Audit check 5: the averaged label-sweep incidence bound (88fa39e, ccd2031), tested adversarially.

This is a pure combinatorial test with no primes, written independently of the companion script.
Setup at one cell index j and one r-band:
    U_i = X - x0 - (i+1) H - 1   (label blocks spaced exactly H),
    denominators D' in the outer range [U_i/((1+eta)R), (U_i+Y)/R],
    neighbourhood N(i,D') = integers x in [U_i/D' - 2 eta h*, U_i/D'],  h* = Y R / X.
A pair (i,D') is bad iff N(i,D') is contained in A_bad.
Claimed (NEW): #bad pairs <= mult * |A_bad| / (min |N|), where mult = max_x #{(i,D'): x in N(i,D')}.
The claim is mult = O(1 + P/R).
I test this with three bad sets.
  1. ADVERSARIAL: A_bad is the union of all neighbourhoods of block i = 0.
     So block 0 is 100% bad, the old per-block obstruction with R/Y >> 1.
  2. The same, but for a middle block.
  3. Random clustered bad intervals of the same total size.
The test shows two things.
  (i)  The averaged bound holds and mult <= 2(1 + P/R) + 2.
  (ii) Individual label blocks CAN be entirely bad.  So the lemma is genuinely an average over blocks.
       Its use is legitimate only because discarded blocks are removed at a POINTWISE cost O(L^{1-A}).
"""
import random

X = 10**12; P = 10**9; H = 10**7; Y = 10**6; R = 10**8
eta_num, eta_den = 1, 10
hstar = Y * R // X                      # = 100
w = 2 * eta_num * hstar // eta_den      # 2 eta h* = 20
x0 = 10**6
B0 = (P - x0) // H                      # number of label blocks
assert R > Y                            # old per-block factor R/Y = 100

def U(i):
    return X - x0 - (i + 1) * H - 1

def Drange(i):
    u = U(i)
    lo = -((-u * eta_den) // ((eta_den + eta_num) * R))
    hi = (u + Y) // R
    return range(lo, hi + 1)

def nbhd(i, D):
    u = U(i)
    hi = u // D
    lo = -((-(u - w * D)) // D)
    return lo, hi

pairs = [(i, D) for i in range(B0) for D in Drange(i)]
minN = min(nbhd(i, D)[1] - nbhd(i, D)[0] + 1 for i, D in pairs)
# multiplicity of each x (exact, via a dictionary)
mult = {}
for i, D in pairs:
    lo, hi = nbhd(i, D)
    for x in range(lo, hi + 1):
        mult[x] = mult.get(x, 0) + 1
maxmult = max(mult.values())
print('blocks %d, pairs %d, |N| >= %d, max multiplicity %d, 1+P/R = %d'
      % (B0, len(pairs), minN, maxmult, 1 + P // R))
assert maxmult <= 2 * (1 + P // R) + 2

def evaluate(bad, label):
    nbad = 0; per_block = {}
    for i, D in pairs:
        lo, hi = nbhd(i, D)
        if all(x in bad for x in range(lo, hi + 1)):
            nbad += 1; per_block[i] = per_block.get(i, 0) + 1
    bound = maxmult * len(bad) / minN
    worst_i = max(per_block.items(), key=lambda kv: kv[1]) if per_block else (None, 0)
    nD = len(Drange(worst_i[0])) if worst_i[0] is not None else 1
    print('%-28s |A_bad|=%6d bad pairs=%5d (%.4f of all)  bound=%8.0f  worst block %s: %d/%d bad'
          % (label, len(bad), nbad, nbad / len(pairs), bound, worst_i[0], worst_i[1], nD))
    assert nbad <= bound
    return nbad, worst_i

# 1. adversarial: kill block 0 completely
bad0 = set()
for D in Drange(0):
    lo, hi = nbhd(0, D); bad0.update(range(lo, hi + 1))
nb, wi = evaluate(bad0, 'adversarial (block 0)')
assert wi[0] == 0 and wi[1] == len(Drange(0))      # block 0 entirely bad
assert nb / len(pairs) < 0.2                        # but small on average
# 2. adversarial on a middle block
badm = set(); im = B0 // 2
for D in Drange(im):
    lo, hi = nbhd(im, D); badm.update(range(lo, hi + 1))
evaluate(badm, 'adversarial (middle block)')
# 3. random clusters of the same size
rng = random.Random(2026)
xs = sorted(mult)
badr = set()
while len(badr) < len(bad0):
    s = rng.choice(xs); badr.update(range(s, s + rng.randrange(5, 60)))
evaluate(badr, 'random clusters')
print('check5: all assertions passed (pointwise-per-block failure possible; average bound holds)')
