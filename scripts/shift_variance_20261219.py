#!/usr/bin/env python3
"""Rational certificate for the raised variance level and the bound on A/C_N."""
from fractions import Fraction as F

K, b, c, s = map(F, ("1.68", ".499", ".30", ".35"))
t0, t1 = F(".20"), F(".05")
h, j = K / 5, F(5, 17)

def gain(x):
    return max(0, j * (x - h))

def g(x):
    return 1 / (1 - x + gain(x))**2

def level_checks():
    # All inequalities are affine on [h,b].
    for x in (h, b):
        e = gain(x)
        assert 17*e == 5*x - K
        assert 9*e < 3*x - 1
        assert 16*e < 3*x - (K-1)
        assert 5*e < x
        assert F(2, 3) - 3*e - x > 0
    assert 2*(K-s)<1+K and 3*(K-s)<4
    assert g(c)/(1-t0) <= g(s)/(1-t1)*(K-c)/(K-s)

def mean_upper(n=8000):
    # Coordinates are x,u. The entire sloping boundary cell is included.
    assert n % 1000 == 0
    k = int(K*n)
    scale = 10**16
    out = g(s)*(K-F(1,2))/(K-s)
    for i in range(int(s*n), int(b*n)):
        x1 = F(i+1,n)
        weight = g(x1) - g(s)*(K-x1)/(K-s)
        inner = 0
        for l in range(n//2, (k-i+1)//2):
            # 20*n times a lower bound for lambda
            l1 = 10*(2*n-k)
            l2 = 20*(2*n - k + i - (l+1))
            lam = l1 if i+l+2 <= n else min(l1,l2)
            # lower bounds for u, v are l/n, (k-i-l-2)/n
            den = l * (k-i-l-2) * lam
            assert den > 0
            inner += (40*n*scale + den-1)//den
        out += weight * inner / scale
    return out

def main():
    level_checks()
    c2, c4 = F(15,7), F(1490595879,1394168776)
    V0 = 16*c4*(1/(1-c)-1)
    V1 = 16*c4*(1/(1-h)-1/(1-c) + (1/(1-b+gain(b))-1/(1-h))/(1-j))
    G = mean_upper()
    upper = (128*c2*G/(1-t1)+V0/(4*t0*(1-t0))+V1/(4*t1*(1-t1)))/2
    print('G, V0, V1, A/C_N (certified upper bounds displayed in decimal)')
    print(*(float(v) for v in (G,V0,V1,upper)))
    assert G < F("2.422") and V0 < F("7.34") and V1 < F("9.0")
    assert upper < F("378.91")

if __name__ == "__main__":
    main()
