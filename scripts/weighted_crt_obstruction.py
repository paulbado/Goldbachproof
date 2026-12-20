"""Exact constants and a finite Fourier check. Python 3.9+, standard library."""
from fractions import Fraction as F

if not __debug__:
    raise RuntimeError("Enable assertions")

def constants():
    half, top = F(1,2), F(5,3)
    h = F(11,1200)
    lower, upper = F(127,100), F(129,100)
    a, z = F(83,100), F(91,100)
    bmax = (F(7,6)-a)/(lower-a)
    assert bmax < F(766,1000)
    assert 1-bmax-F(1,34) > F(205,1000)
    # Ratio to Brun--Titchmarsh, using log(1+h/u) >= h/(u+h).
    aminus = 1-(F(7,6)-z)/(upper-z)
    ratios = [F(102,100)*aminus*z*(1-a)/(2*(z-a))]
    assert top-a-F(34,100) < half and top-lower < half
    assert a+F(34,100)>F(7,6) and z+F(35,100)<upper
    for j in range(12):
        u,v = half+j*h, F(67,100)+(11-j)*h
        assert half <= u < u+h <= F(61,100)
        assert F(67,100) <= v < v+h <= F(78,100)
        assert lower < u+v < u+v+2*h < upper
        for t in (u, v):
            ratios.append(F(102,100)*bmax*(t+h)*(1-t)/(24*h))
    assert max(ratios)<F(94,100)
    # Primitive denominators k satisfy P^.34 < k <= P^1.29.
    l2loss = max(1-2*F(34,100), 2*upper-top)
    assert l2loss == F(137,150)
    margin = min((1-l2loss)/2, (1-z)/2)
    assert margin == F(13,300) > F(42,1000) > F(41,1000) > F(4,100)
    assert F(67,100) - (1-F(67,100)) == F(34,100)
    print("B weight upper",bmax, "max BT ratio upper", max(ratios))
    print("mean-square loss",l2loss,"relative exponent margin",margin)

def finite():
    # k/(qr) reduced-denominator factors, written with Ramanujan sums.
    rows=[3,5,7,11,13,17,19,23,29,31,37,41,43]
    left=[5,7,11]
    right=[13,17]
    c=lambda p,x: p-1 if x%p==0 else -1
    for N in range(1024,1100,2):
        for n in range(len(rows)+1):
            for i in rows[:n]:
                for q in left:
                    for r in right:
                        x=N-i
                        assert q*r*(x%(q*r)==0) == 1+c(q,x)+c(r,x)+c(q,x)*c(r,x)
                        if x%q==0:
                            assert r*(x%(q*r)==0)==1+c(r,x//q)
    print("finite identities passed")

if __name__ == "__main__":
    constants()
    finite()
