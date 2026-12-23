"""Exact budget checks and finite adversarial tests. Run with Python 3.9+."""
from fractions import Fraction as F
from math import gcd, log
from random import Random

c = F(1, 10**7)
tau, eta, xi = F(1, 10**9), F(1, 10**11), F(1, 10**13)
eps = F(1, 10**12)
scale = 10**20

def ceil_mul(n, q):
    return (n*q.numerator + q.denominator-1)//q.denominator

def exp_lower(x):
    assert x > 0
    t = F(1)
    for i in range(80, 0, -1):
        t = 1 + t*x/i
    return t

def check(C, a, b):
    end = 500 if C == 2 else 400
    prod = ceil_mul(scale, F(1000, end))
    f = b-1+c
    margin = 1
    for j in range(1, end+1):
        u = F(j,2000)
        w = 1-C*u-c
        # Floating point selects a witness only. All inequalities are rational.
        W, B = float(w), float(f)
        k = max(range(4,56), key=lambda k:
                min(W/(k*(k-1)+1), (k*W-B)/(k*k)))
        r = F(4999,10000)*min(w/(k*(k-1)+1), (k*w-f)/(k*k))
        z = w-2*r
        gain = min(z,k*z-f)/(k*(k-1))
        assert 0 < r < F(1,100) and z > F(38,100)
        assert u+r < 1-u and a-1-2*(u+r) > 8
        assert gain-2*r > F(1,10**9)
        assert gain-2*r-eps > 2*xi and eta > xi and tau > eta
        margin = min(margin,gain-2*r)
        prod = ceil_mul(prod,(u+r)/(u-F(1,2000)+r))
    # Upper tail 2*tau/.0002, reserve .005 in each band
    x = a-F(1,2)-2*tau/F(2,10000)-F(5,1000)
    U = .50001+2*log(prod/scale)  # reporting only
    assert exp_lower(x) > F(prod,scale)**2, (C,float(a),float(b),U)
    return float(a)-U, float(a), float(b), U, float(margin)

def arithmetic():
    rng = Random(20261223)
    for _ in range(50000):
        a,b,s = (rng.randrange(1,61) for _ in range(3))
        g = gcd(a,b)
        v,w = a//g,b//g
        m = s*g*v*w
        q = rng.randrange(2,1000)
        while gcd(q,m) != 1:
            q += 1
        h,i = rng.randrange(-60,61),rng.randrange(-60,61)
        n = rng.randrange(1,10**25)
        l = h*w-i*v
        phase = n*(h*pow(s*a,-1,q)-i*pow(s*b,-1,q))
        assert (phase*m+n*l*q*pow(q,-1,m)-n*l) % (q*m) == 0
        assert pow(q,-1,m) == pow(q+m,-1,m)
    for A in range(1,41):
        for H in range(1,41):
            freq = {}
            for a in range(A,2*A):
                for h in range(1,H+1):
                    g = gcd(a,h)
                    key = a//g,h//g
                    freq[key] = 1+freq.get(key,0)
            count = 2*sum(v*v for v in freq.values())
            assert count <= 8*A*H*(2*A).bit_length()
    print('50000 phase tests, 1600 signed diagonal counts passed')

if __name__ == '__main__':
    assert __debug__
    assert 1+F(133041,10000)/F(4994,10000)<28
    assert F(4994,10000)/(2*31*30)-eps>F(2,10000)
    assert F(65,100)/(31*30)-eps>F(2,10000)
    arithmetic()
    for C,start in [(2,980),(3,1020)]:
        cuts = list(range(start,1020))+[1020,1025,1030,1040,1050,1060,1080,
                                       1100,1125,1150,1200,1300,1400,1530]
        runs = [check(C,F(a,100),F(b,100)) for a,b in zip(cuts,cuts[1:])]
        print(C,len(runs),'bands. Tightest (gap,a,b,U,gain slack)',min(runs))
        print('min gain slack', min(row[-1] for row in runs))
