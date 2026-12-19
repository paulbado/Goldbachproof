"""Exact rational checks for the original 2671/2000 kernel, all 5/3 <= K <= 2.

Run with Python 3 in the scripts directory or from the repository root.
The quadrature and logarithm inequalities are in the accompanying note.
No sampled K grid is used. Decimal prints are for orientation only.
"""
from fractions import Fraction as Q
from pair_budget_20261219 import integral, log_approx

A = Q(2671,2000)
K = Q(5,3)
D = 2/(3*A)
B = K - 1/A
HALF = Q(3,2)
ONE = Q(1)
TWO = Q(2)

def g(s):
    return log_approx(2*s-1 if s <= HALF else 1/(s-1))/s

def slope_upper(t):
    assert 1 < t-D < HALF < t <= 2
    low = integral([(t-D, HALF, g), (HALF, t, g)],10)[0]
    return g(t) + Q(1,10**10) - A*low

def p(s):
    return (1-A*(K-s))*g(s)

def ratio(u):
    return A*(u-B)/u

def correction(u):
    return ratio(u)*log_approx(2*(K-u))

def main():
    if not __debug__:
        raise RuntimeError("Run without -O to keep the assertions")
    assert ONE < K-D < HALF < K
    assert slope_upper(K) < Q(".001")
    assert slope_upper(Q("1.7")) < -Q(".03")
    assert A*Q(".47") < Q(".63")
    assert Q(".63") < 1/(Q("1.8")*Q(".8"))
    assert -Q(".03") + Q(".2")*(Q(".63")-Q(".5")) < 0
    assert Q("2.31") * Q(".001") < 7*(1+1/A-Q("1.7"))
    assert 6*A - Q(".11")*9 > 7
    assert log_approx(HALF) + Q(1,10**10) < Q(".41")
    assert 2*log_approx(TWO)/3 + Q(1,10**10) < Q(".47")
    assert Q(".9") < B < 1 and 1+1/A < Q("1.75")
    assert 1-A*(K-1) < Q(".11")

    vlo,vhi = integral([(ONE,K-D,lambda s:g(s)/3),
                        (K-D,HALF,p), (HALF,K,p)],20)
    wlo,whi = integral([(B,ONE,correction)],20)
    jlo,jhi = vlo-whi, vhi-wlo
    assert Q(".1281033") < jlo < jhi < Q(".1281034")
    print("0.1281033 < J_c(5/3) < 0.1281034")
    for name, num, den, slope, multiplier, cap, sc in [
        ("H++", 36,10,6,"2.28099",".998592",".70779636"),
        ("F",   36,13,9,"2.28685",".997842",".70704657"),
        ("L",  108,34,21,"2.30589",".995402",".70460687"),
    ]:
        def singles(u):
            return ratio(u)*num/(den-slope*u)
        assert Q(num,den-slope) <= 9
        assert Q(num*slope,(den-slope)**2) <= 21
        assert Q(2*num*slope**2,(den-slope)**3) <= 92
        sup = A/2 + integral([(B,ONE,singles)],200)[1]
        assert sup < Q(sc)
        assert sup + Q("2.27")*jhi < Q(cap)
        assert sup + Q(multiplier)*jhi < Q(".9999999")
        print(f"{name}: S < {sc}; B(2.27) < {cap}; B({multiplier}) < .9999999")

if __name__ == "__main__":
    main()
