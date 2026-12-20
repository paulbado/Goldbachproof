"""Finite checks of the maximal triple argument. Standard Python, no -O."""
from bisect import bisect_right
from fractions import Fraction as F
from math import isqrt

if not __debug__:
    raise RuntimeError("Assertions must be enabled")

profile = [125,117,112,108,105,105,100,95,91,86,82,79,75,72,69]


def prefix(n):
    # Canonical dyadic intervals in [0,n), largest first.
    pos = 0
    while pos < n:
        width = 1 << ((n-pos).bit_length()-1)
        assert pos % width == 0
        yield pos, pos+width
        pos += width


def select(items, bottom, top):
    # Difference of two prefixes, including tied endpoint keys.
    out = set()
    for count in (top,bottom):
        blocks = list(prefix(count))
        assert len(set(r-l for l,r in blocks)) == len(blocks)
        for l,r in blocks:
            out.symmetric_difference_update(items[l:r])
    assert out == set(items[bottom:top])
    return out


def test(y):
    least, omega, primes = [0]*(2*y+1), [0]*(2*y+1), []
    for i in range(2,2*y+1):
        if not least[i]:
            primes.append(i)
            for j in range(i,2*y+1,i):
                if not least[j]:
                    least[j] = i
        omega[i] = omega[i//least[i]] + 1
    rough = [n for n in range(2,2*y+1)
             if omega[n] == 3 and least[n]**1000 > y**69]
    primes = [q for q in primes if q*q>y]
    heights = [2*y*y+2, 2*y*y+18]
    p_values = [F(y), F(7*y,5), F(2*y)]
    # Include an exact strict prime boundary q=sqrt(P) if available.
    p_values += [F(q*q) for q in primes if q*q<=2*y][:1]
    strengths = (F(1), F(4867,5000))
    for beta in strengths:
        for p in p_values:
            pairs = 0
            possible = [q for q in primes
                        if q*q>p and q<=p and (beta==1 or
                           q**beta.denominator*p.denominator**beta.numerator<=p.numerator**beta.numerator)]
            q30 = {q:q**30 for q in possible}
            seen = set()
            for j,b in enumerate(profile,15):
                # Exact algebraic comparisons for the two row orders.
                by_activation = rough
                keys = {n:max(n**b,least[n]**1000) for n in rough}
                by_deactivation = sorted(rough,key=keys.get)
                top = bisect_right(by_activation,p)
                bottom = bisect_right([keys[n] for n in by_deactivation],p**b)
                active = select(by_activation,0,top) - select(by_deactivation,0,bottom)
                assert active == {n for n in rough if n<=p and least[n]**1000>p**b}
                # Split q into dyadic shells before the interval query.
                blocks = {}
                for q in primes:
                    blocks.setdefault((q-1).bit_length(),[]).append(q)
                mods = set()
                for qs in blocks.values():
                    values = [q**30 for q in qs]
                    left = bisect_right(values,p**j)
                    right = bisect_right(values,p**(j+1))
                    mods.update(q for q in select(qs,left,right) if q in possible)
                assert mods == {q for q in possible if p**j<q30[q]<=p**(j+1)}
                assert not seen.intersection(mods)
                seen.update(mods)
                pairs += len(active)*len(mods)
                for q in sorted(mods)[:2]:
                    residues = [0]*q
                    for n in active:
                        residues[n%q] += 1
                    for N in heights:
                        # Sum of nonzero additive characters, via orthogonality.
                        assert sum(1-q*int((N-n)%q==0) for n in active) == len(active)-q*residues[N%q]
            assert seen == set(possible)
            print("Y",y,"P",p,"beta",beta,"eligible pairs",pairs)
    # If T=aq+r is distributed across q residue classes, the floor on
    # q times the sum of squares minus T^2 is r(q-r).
    for q in primes[:12]:
        counts = [0]*q
        for n in rough:
            counts[n%q] += 1
        r = len(rough)%q
        assert q*sum(c*c for c in counts) - len(rough)**2 >= r*(q-r)


for y in [128,1024,16384]:
    test(y)

beta=F(".9734")
assert 1-beta < F(1,30)
assert (1-beta)*F("2.638667") == F(".0701885422") < F(".0702")
assert F(3,5)*(2*beta-1) == F(".56808")
assert F(".56808")+F(".43")-1 == F("-.00192")
assert F(".07023")-F(".0702") == F(".00003")
assert F(1,3)+2*F(1,40)-F(2,5) == -F(1,60)
assert F(19,10)+F(17,20)-2 == F(3,4)
assert 2-100*(F(19,10)-1-F(17,20)) == -3
print("All finite checks passed.")
