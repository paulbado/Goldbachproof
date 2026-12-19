"""Directed enclosures for the signed two-modulus transfer, with NumPy."""
from fractions import Fraction as F
import numpy as np
if not __debug__:
    raise RuntimeError("Enable assertions")

# R_j evaluated by the trapezoid rule on cells of width 1/H.
# f = R_(j-1)(v)/v has |f''| <= 6 between integer breakpoints.
# Scale S. Signed 64-bit integers suffice by the checks in the loop.
S, H, B = 10**13, 7200, 90
n = B*H
error = -(-S//(2*H**3))
grids = np.arange(H, n-H, dtype=np.int64)
params = [(F(5,3), F("1.70"), 7, F('.007'), F(".06")),
          (F(5,3), F("1.75"), 8, F('.018'), F(".20")),
          (F(5,3), F("1.80"), 9, F('.023'), F(".26")),
          (F(5,3), F("1.87"), 10, F('.070'), F(".03"))]
def table(upper):
    r = np.zeros(n+1, dtype=np.int64)
    r[H:] = S
    C, E = 2*r, np.zeros_like(r)
    tails = {k:0 for _,_,k,_,_ in params}
    for j in range(2,B+1):
        t = (j-2)*H
        a = grids[t:]
        b = r[(j-1)*H:n-H]
        c = r[(j-1)*H+1:n-H+1]
        assert 0 <= r.min() and r.max() <= 100*S
        if upper:
            terms = -((-b)//(2*a)) - ((-c)//(2*(a+1))) + error
        else:
            terms = np.maximum(0,b//(2*a)+c//(2*(a+1))-error)
        # Crude cumulative bound, before cumsum. C and E add <=90*200*S.
        assert not terms.size or (terms.min()>=0 and int(terms.max())*n<2**63)
        r = np.zeros_like(r)
        r[j*H+1:] = np.cumsum(terms)
        assert r.max() <= 100*S
        if j%2:
            C += 2*r
        else:
            E += 2*r
        for _,_,k,_,_ in params:
            if j>k:
                tails[k] = tails[k]+r[::H]
    return C, E, tails
cu,eu,tail = table(True)
cl,el,_ = table(False)
def logarithm():
    v = F(1,3)
    return 2*sum(v**j/j for j in range(1,18,2)) + 2*v**19/(19*(1-v*v))
log2 = logarithm()
def fraction(K0,K1,k,x,beta):
    # Worst endpoints on [K0,K1]. C(s)/s decreasing, E(s)/s increasing.
    d1, d2 = (3-K1)/6, 1-K1/2
    assert 2 < d2*x <= d1*x < B
    i, j = int(H*d1*x), int(H*d2*x)
    assert i == H*d1*x and j == H*d2*x
    plus = F(int(cu[i]),S)/d1
    minus = F(int(el[j]),S)/d2
    Rlo = F(int(cl[x*H])+int(el[x*H]),2*S)
    Rhi = F(int(cu[x*H])+int(eu[x*H]),2*S)
    V = F(int(tail[k][x]),S)
    a0, a1 = K0-F(3,2), K1-F(3,2)
    assert plus >= Rlo and Rhi >= minus
    cost = log2*((K1-1)*(plus-Rlo)+(Rhi-minus)/2+a1*V)+V/(4*K0-2)
    return (a0*(1-(1+beta)*log2)-cost)/(K1-1)
for lo,hi,k,bound,beta in params:
    A = 600
    cuts = range(int(lo*A),int(hi*A))
    assert lo*A==cuts.start and hi*A==cuts.stop
    vals = []
    for j in cuts:
        K0, K1 = F(j,A), F(j+1,A)
        x = min(B, -(-F(k+8,3)//(1-K1/2)))
        vals.append(fraction(K0,K1,k,x,beta))
    print(k, float(beta), 'minimum', float(min(vals)), 'at', float(F(cuts[vals.index(min(vals))],A)), 'left band',float(min(vals[:8])))
    assert min(vals)>bound

# 5/3 <= K <= 1.68, k=10. The variable h is the sum of 1/q over good q.
top = F('1.68')
low_level = 1-11*top/20
high_level = 1-top/2
assert low_level == F('.076') and high_level == F('.16')
assert (top-1)/3 <= 2*top-3
upper = max((2*top-3)/low_level, (top-1)/high_level)
h = F('.118')
lower = F('.070')*F(2,3)+F('1.03')*h/6
assert upper*h*h < lower
a = F(2671,2000)
assert a*(top-1)<1 and a*F(5,3)>2
assert a*lower>F('.089')
assert F('.070') + F('1.03')*h/4 > F('.100')
# log(1+2*.062) <= x - x^2/2 + x^3/3
x = F('.124')
assert x-x**2/2+x**3/3<h
print('harmonic test',float(upper*h*h),float(lower),'pair mass',float(a*lower))
