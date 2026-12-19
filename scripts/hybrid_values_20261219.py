"""Exact corner checks for the character large-value calculation."""
from fractions import Fraction as F
if not __debug__:
    raise RuntimeError("Enable assertions")

K0, K1, Km = F(5,3), F(35,19), F("1.68")
def level(k):
    return 1-19*k/35

b = F(17,25)
assert b>F(2,3)
assert level(K0)==F(2,21) and level(Km)==F(".088")
assert level(K1)==0
# The inequalities are affine in K and s, checked over the closed
# triangular region 5/3 <= K <= 35/19, 0 <= s <= level(K).
for k in (K0,K1):
    for s in (F(0),level(k)):
        T=k-1
        D=T+s
        V=T+2*s
        z0=2*k/5
        theta=z0-D/2
        assert s<=T/5 and D<=16*k/35
        assert T<F(".85") and 2*s+F(".02")<2-k
        assert 2-k-s-F(".005")>F(".15")
        assert 6*F(".15")>F(".85")
        assert s/3<=2*b*D/5
        assert b*D < z0 <= T
        assert theta>=6*k/35 and theta>2*z0/5
        assert b*D/8 < theta/4
        assert 3*V/2-b*D>T/2
        assert T-D/2<=T/2
        assert k/2+3*b*D/4-D/2 == k/2+D/100 < 3*theta
        assert s+k/2-1+theta/4==7*(s-level(k))/8
        # Both affine choices of theta_(2K-4u) decrease after adding
        # theta_u for u >= z0, so their largest value is at z0.
        for slope,constant in ((1,-D/2),(F(2,5),F(0))):
            assert 1-4*slope<0
            assert theta+slope*(2*k-4*z0)+constant<=2*theta
print("Limiting level at 5/3 and 1.68:",level(K0),level(Km))
cap=F("6.508")
assert max(F(".57264")/level(Km),1/F(".16"))<cap
for h,t,excess in [(".122",".34",".05567"),(".065",".42",".00022")]:
    h,t,excess=map(F,(h,t,excess))
    gap=t*h+excess-cap*h*h
    assert gap>0
    print("threshold, reciprocal floor, gap",float(t),float(h),float(gap))
