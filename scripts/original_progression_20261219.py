"""Exact enclosures for the mixed large and small prime certificate.

The numerical integration, finite interval covering and all comparisons use
rational arithmetic. Decimal output is for orientation only. Run with Python 3.
"""
from fractions import Fraction as F
from functools import lru_cache

A = F(2671, 2000)
N = 6000
U = 10**13
HALF, SIXTH, THIRD, ONE = F(1,2), F(1,6), F(1,3), F(1)
K0, K1 = F(5,3), F('1.68')
H = F(1,N)


@lru_cache(None)
def log_floor(x):
    assert 1 <= x <= 2
    z = (x-1)/(x+1)
    y = z*z
    t = F(0)
    for j in range(25, 0, -2):
        t = F(1,j)+y*t
    return int(2*z*t*U)


def log_up(x):
    return F(log_floor(x)+2,U)


def density_table():
    # Unit cells on each smooth branch. Store prefixes of g(s) and s*g(s).
    mass = [0]
    first = [0]
    for j in range(N):
        s = ONE+F(2*j+1,2*N)
        v = int(log_floor(2*s-1 if 2*s < 3 else 1/(s-1))/s)
        mass.append(mass[-1]+v)
        first.append(first[-1]+v*(2*N+2*j+1))
    return mass, first


def pair_lower(K, mass, first):
    end = int(N*(K-1))
    assert ONE+F(end,N) == K
    cut = int((K-2/(3*A)-1)*N+HALF)
    assert 0 <= cut <= end
    # Select the larger affine branch at each midpoint, valid below the
    # maximum throughout the cell even if the branches cross inside it.
    v = (mass[cut]*THIRD+(1-A*K)*(mass[end]-mass[cut])
         +A*F(first[end]-first[cut],2*N))/(N*U)
    v -= 20*H**2/24+F(4,U)
    B = K-1/A
    if B < 1:
        y = 1-B
        v -= A/B*(y*y*log_up(2/A)/2-A*y**3/3)
    return v


def top(K):
    return HALF+A*(1-K/2)-max(0,1-A*(K-1))


def cost(K, critical):
    x, y, z = K/2-1/(3*A), K/2-1/(6*A), min(ONE,K-1/A)
    assert HALF < x < y < z <= 1
    g0 = (1-A*K)/2
    def part(l, r, a0, a1, a2=F(0)):
        # Integral of a0+a1/t+a2/t^2, upwards.
        v = F(log_floor(r/l)+(2 if a1 >= 0 else 0),U)
        return a0*(r-l)+a1*v+a2*(1/l-1/r)
    ans = (K-1)*(2-1/x)/6
    if critical:
        d = 1/(6*x)
        ans += part(x,z,A-d,g0+d*(K-1))
        ans += part(z,ONE,-d,top(K)+d*(K-1))
    else:
        v = THIRD-g0
        ans += part(x,y,2*A,g0-v-A*(K-1),v*(K-1))
        ans += part(y,z,A,g0)
        ans += part(z,ONE,0,top(K))
    return ans



def critical_cost(k, theta):
    # Mixed score over the actual interval [1/2, theta].
    x, z = k/2-1/(3*A), k-1/A
    assert HALF < x < z < theta
    d = 1/(6*x)
    def lnmult(c, y):
        return c*F(log_floor(y)+(2 if c>=0 else 0),U)
    return ((k-theta)*(2-1/x)/6+(A-d)*(z-x)-d*(theta-z)
            +lnmult((1-A*k)/2+d*(k-theta),z/x)
            +lnmult(top(k)+d*(k-theta),theta/z))


def critical_tail(k, theta, n=32):
    # Left sums only on the numerator. Integrate the reciprocal exactly.
    total = F(0)
    x = k/2-1/(3*A)
    step = (1-theta)/n
    for j in range(n):
        t = theta+j*step
        assert HALF < x < k-t < z_floor < theta
        base = A*(x-HALF)-t*(2-1/x)/6
        value = (base+(k-t-x)/(6*x)
                 +((A*k-1)/2-t/(6*x))*log_up((k-t)/x))
        assert (A*k-1)/2-t/(6*x) > 0 and theta-k+t>0
        total += 2*value*log_up(1+step/(theta-k+t))
    return total


z_floor = K0-1/A


def check_extension(mass, first):
    for delta, target in [(F('.052'),F('2.27')), (F('.024'),F('1.99'))]:
        theta = 1-delta
        worst = ONE
        for j in range(int(N*K0), int(N*K1)):
            k = F(j,N)
            J = pair_lower(k,mass,first)-F('.33')*H
            low = critical_cost(k,theta)+F('1.16')*H
            tail = critical_tail(k+H,theta)
            margin = target*J-low-tail
            if margin < worst:
                worst, arg = margin, k
        print('critical weighted tail, delta',delta,'target',target,
              'slack >',int(worst*10**7)/10**7,'near',float(arg))
        assert worst > F('.0004')
    for alpha, target in [(F('.020'),F('2.27')), (F('.015'),F('2.23'))]:
        worst = ONE
        for j in range(int(N*K0), int(N*2)):
            k = F(j,N)
            J = pair_lower(k,mass,first)-F('.33')*H
            low = cost(k, False)+F('1.16')*H
            tail = 2*(top(k)+A*H/2)*log_up((1-alpha)/(1-2*alpha))*log_up(F(2))
            margin = target*J-low-tail
            if margin < worst:
                worst, arg = margin, k
        print('full restricted cofactor, alpha',alpha,'target',target,
              'slack >',int(worst*10**7)/10**7,'near',float(arg))
        assert HALF-A*alpha/3>F('.49')
        assert worst > F('.0004')


def check():
    if not __debug__:
        raise SystemExit("Run with assertions enabled")
    assert 2*F(1,3)**27/(27*(1-F(1,9))) < F(1,U)
    assert K0-1/A > F('.9') and F('1.68')-1/A < F('.948')
    assert K1-F('.948') < K0-1/A
    assert A*HALF-THIRD > 0
    assert N%6 == 0 and (N*K1).denominator == 1
    assert log_up(F(2)) < F('.694')
    assert F('.694')*(A+THIRD) < F('1.16')
    assert A*F('.694')**2/2 < F('.33')
    assert HALF-A*F('.014')/3 > F('.49')
    assert top(K0)-THIRD*(2-K0)-A*F('.016') > F('.47')
    assert top(K0)-(2-K0)/(6*(K0/2-1/(3*A)))-A*F('.016') > F('.49')
    mass, first = density_table()
    for critical, alpha, target in [
            (False,F('.014'), F('2.27')),
            (False,F('.01'), F('2.23')),
            (True,F('.05'), F('2.27')),
            (True,F(1,64), F('1.99'))]:
        delta = F('.32')*alpha if critical else F(0)
        worst = F(1)
        arg = None
        for j in range(int(N*K0), int(N*(K1 if critical else 2))):
            K = F(j,N)
            J = pair_lower(K,mass,first)-F('.33')*H
            base = cost(K,critical)+F('1.16')*H
            if critical:
                r = K+H
                cap = top(r)-(2-r-2*delta)/(6*(r/2-1/(3*A)))
            else:
                cap = top(K)+A*H/2
            upper = (base-F('.258')*delta
                     +2*cap*log_up((1-alpha)/(1-2*alpha)))
            margin = target*J-upper
            if margin < worst:
                worst, arg = margin, K
        print('critical' if critical else 'full', 'alpha',alpha,'target',target,
              'slack >',int(worst*10**7)/10**7,'near',float(arg))
        assert worst > F('.0001')
    check_extension(mass,first)
    print("All interval bounds passed")


if __name__ == '__main__':
    check()
