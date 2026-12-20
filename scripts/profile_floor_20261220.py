"""Rational checks for the lower incidence bounds in profile-floor."""
from contextlib import redirect_stdout
from io import StringIO

if not __debug__:
    raise RuntimeError("Run without -O")

with redirect_stdout(StringIO()):
    from full_range_transfer_20261220 import (
        Q, K0, fmt, L, PL, high, profiles, prefix, cuts, gains, level
    )


def pieces(k):
    # The extension in semiprime-floor, section 2.
    bounds = [Q(3, 10)] + cuts[1:]
    yield Q(1, 2), k*bounds[0], Q(1), Q(1)
    for left, right, line in zip(bounds, bounds[1:], gains):
        l, r = k*left, min(Q(1), k*right)
        if l < r:
            yield l, r, level(k, Q(0), line), Q(1, 2)-Q(line[1], line[2])


def lower(k, j, floor):
    width = acc = Q(0)
    for left, right, alpha, slope in pieces(k):
        assert 0 < slope <= 1
        for i in range(int(30*left), min(30, int(30*right)+1)):
            l, r = max(left, Q(i, 30)), min(right, Q(i+1, 30))
            if r <= l:
                continue
            b = max(profiles[j][i-15], floor)
            y = Q(1000, b)
            hi, lo = y*(alpha-slope*l), y*(alpha-slope*r)
            assert 2 < lo < hi <= 10
            # At k=2 these checks also suffice for all smaller k.
            if lo <= 3:
                assert l >= Q(13, 15)
                assert alpha-slope*l+l-1 > 1/y
            acc += (prefix(L, PL, hi)-prefix(L, PL, lo))/slope
            width += r-l
    assert width == Q(1, 2)
    return acc


def cost(k, j, floor):
    cutoff = max(floor, min(b for i, b in enumerate(profiles[j], 15)
                            if Q(i, 30) < k/2))
    def tail(b):
        return sum(high[b][j+1:])
    return tail(floor)+(k-Q(3, 2))*tail(cutoff)


heights = (K0, Q("1.68"), Q("1.80"), Q(2))
tests = {
    4: (79, [53706, 52319, 41429, 20861], [114014, 117429, 144250, 194907]),
    5: (69, [67815, 66980, 59286, 43651], [85382, 87596, 108006, 149484]),
    6: (64, [71602, 70886, 63905, 49877], [76413, 78341, 97125, 134874]),
}
for j, (floor, ratios, deficits) in tests.items():
    assert min(profiles[j]) <= floor
    rhi = sum(sum(high[b][2:j+1]) for b in profiles[j])/30
    for k, ratio, deficit in zip(heights, ratios, deficits):
        val = lower(k, j, floor)-k+Q(1, 2)-cost(k, j, floor)
        assert val/rhi > Q(ratio, 100000)
        assert rhi-val < Q(deficit, 100000)
        print("j", j, "K through", k, "X >", fmt(val, False),
              "X/R >", fmt(val/rhi, False), "D <", fmt(rhi-val))

# Critical height. Compare the original six-factor test and a fixed cutoff.
with redirect_stdout(StringIO()):
    from full_range_transfer_20261220 import U, PU, C, up, low


def upper(k, row):
    acc = Q(0)
    for left, right, alpha, slope in pieces(k):
        for i, b in enumerate(row, 15):
            l, r = max(left, Q(i, 30)), min(right, Q(i+1, 30))
            if r <= l:
                continue
            y = Q(1000, b)
            hi, lo = y*(alpha-slope*l), y*(alpha-slope*r)
            assert 2 < lo < hi <= 10
            acc += (prefix(U, PU, hi)-prefix(U, PU, lo))/slope
    return acc-k+Q(1, 2)


def fixed_ref(b):
    g = 36000
    n = 19*g
    assert 19*b>1000
    layers = []
    for above in (False, True):
        old = [0]*g+[C]*(n+1-g)
        sums = []
        for j in range(2, 19):
            new = [0]*(n+1)
            for i in range(j*g+1, n+1):
                r = i-g
                inc = up(old[r], r-1) if above else old[r-1]//r
                new[i] = new[i-1]+inc
            old = new
            sums.append(Q(old[up(g*1000,b) if above else g*1000//b], C))
        layers.append(sums)
    return sum(layers[0][:5])/2, sum(layers[1][:5])/2, sum(layers[1][5:])


for row in (profiles[4], profiles[6]):
    j = 4 if row==profiles[4] else 6
    reflo = sum(sum(low[b][2:j+1]) for b in row)/30
    cap = upper(K0, row)
    print("original",j,"critical loss",fmt(cap),"ratio upper at failure",fmt(cap/reflo),
          "required deficit",fmt(reflo-cap,False))
    assert cap/reflo < Q(".81619" if j==4 else ".78359")

    if j==4:
        assert reflo-cap>Q(".45267")
    else:
        assert reflo-cap>Q(".58230")

b = 55
assert 3*Q(b,1000) < Q(1,6)
reflo, refhi, tail = fixed_ref(b)
print("fixed .055 R", fmt(reflo,False),fmt(refhi),"tail",fmt(tail))
for k in heights:
    cap = upper(k, [b]*15)
    floor = Q(0)
    for left, right, alpha, slope in pieces(k):
        if left==right:
            continue
        y = Q(1000,b)
        hi, lo = y*(alpha-slope*left), y*(alpha-slope*right)
        assert 3 < lo < hi <= 10
        floor += (prefix(L,PL,hi)-prefix(L,PL,lo))/slope
    floor -= (k-Q(1,2))*(1+tail)
    print("fixed .055",k,"lower",fmt(floor/refhi,False),"upper at failure",fmt(cap/reflo),
          "D >",fmt(reflo-cap,False),"at failure, D <",fmt(refhi-floor),"gap",fmt(cap/reflo-floor/refhi))

    if k==K0:
        assert floor/refhi>Q(".84835") and cap/reflo<Q(".85961")
        assert reflo-cap>Q(".64387") and refhi-floor<Q(".69548")
        assert cap/reflo-floor/refhi<Q(".01125")
        assert Q("4.58601")<reflo<=refhi<Q("4.58615")
