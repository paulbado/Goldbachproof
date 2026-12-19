"""Exact constants for the local variance bound. Use Python 3.9+ with assertions."""
from fractions import Fraction as F
from functools import lru_cache
from itertools import combinations, product
from math import comb, factorial, prod

cache = lru_cache(maxsize=None)


def inverse(A):
    """Return determinant and inverse by rational row reduction."""
    n = len(A)
    rows = [list(map(F, A[i])) + [F(i == j) for j in range(n)] for i in range(n)]
    det = F(1)
    for i in range(n):
        pivot = next((j for j in range(i, n) if rows[j][i]), None)
        if pivot is None:
            return 0, None
        if pivot != i:
            rows[pivot], rows[i] = rows[i], rows[pivot]
            det *= -1
        c = rows[i][i]
        det *= c
        rows[i] = [v/c for v in rows[i]]
        for j in range(n):
            if j != i and rows[j][i]:
                rows[j] = [x-rows[j][i]*y for x, y in zip(rows[j], rows[i])]
    return det, [row[n:] for row in rows]


# Singletons, cyclic pairs, then the two opposite pairs.
sets = [(i,) for i in range(4)] + [(i, (i+1) % 4) for i in range(4)] + [(0, 2), (1, 3)]
columns = [tuple(F(i in s) for i in range(4)) for s in sets]


@cache
def reduction(indices):
    for basis in combinations(indices, 4):
        det, mat = inverse(list(zip(*(columns[i] for i in basis))))
        if det:
            break
    else:
        raise ValueError("missing basis")
    if len(indices) == 4:
        return abs(det), mat
    pivot = next(i for i in reversed(indices) if i not in basis)
    coeffs = [sum(x*y for x, y in zip(row, columns[pivot])) for row in mat]
    return pivot, [(i,c) for i,c in zip(basis, coeffs) if c]


@cache
def density(p):
    """Density at (1,1,1,1) approached along (t,t^2,t^3,t^4), t down to 0."""
    indices = tuple(i for i,a in enumerate(p) if a)
    if len(indices) == 4:
        det, mat = reduction(indices)
        x = [sum(row) for row in mat]
        for row,v in zip(mat,x):
            if v<0 or (v==0 and next(w for w in row if w)<0):
                return F(0)
        return prod(v**(p[i]-1)/factorial(p[i]-1) for v,i in zip(x,indices))/det
    pivot, coeffs = reduction(indices)
    result = F(0)
    for i,c in coeffs:
        q = list(p)
        q[pivot] += 1
        q[i] -= 1
        result += c*density(tuple(q))
    return result


@cache
def fourth(a):
    ans = F(0)
    for j in product(range(3),repeat=4):
        p = [a[i]-1-j[(i-1)%4] for i in range(4)] + [j[(i-2)%4] for i in range(4)] + [2,2]
        v = density(tuple(p))
        assert v >= 0
        ans += prod(comb(2,u) for u in j)*v
    return ans*prod(factorial(i) for i in a)/((sum(a)-2)*(sum(a)-3))


def second(q):
    a,b = q
    return F(a*(a-1)*b*(b-1),(a+b-2)*(a+b-3))


coeff = {3:5,4:-10,5:9,6:-3}
def moment(k,func):
    return sum(prod(coeff[i] for i in a)*func(tuple(sorted(a)))
               for a in product(coeff, repeat=k))


def hybrid_cost(n=4000):
    assert n % 1000 == 0
    K, X, C = 168*n//100, 375*n//1000, 66*n//100
    scale = 10**15
    r = 0
    for x in range(X,499*n//1000):
        a = (n-X)**2-(n-x-1)**2
        for u in range(n//2,(K-x+1)//2):
            num = 2*a*n**3
            den = (n-x-1)**2*(n-X)**2*(C-u-1)*u*(K-x-u-2)
            assert den>0
            r += (scale*num+den-1)//den
    return F(n,n-X)**2 + F(r,scale)


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError("Enable assertions")
    c2,c4 = moment(2,second), moment(4,fourth)
    print("moments",c2,c4)
    assert c2==F(15,7) and c4==F(1490595879,1394168776)
    hybrid = hybrid_cost()
    print("hybrid upper integral", float(hybrid))
    assert hybrid < F('3.076')
    V = 16*c4*(1/F('.501')-1)
    for g,limit in [(F('3.076'),555),(1/F('.501')**2,708)]:
        main = 128*c2*g*F('1.152')
        assert 2*limit > main and (2*limit-main)**2 > 2*limit*V
        print("upper bound",limit,"main",float(main),"variance",float(V))

    # Small-cofactor checks.
    a = F('.00001')
    for right, limit in [('.00043','.299'),('.000617','.43193'),('.000632','.44263'),('.00145','1.029')]:
        b=F(right)
        V=16*F(1490595879,1394168776)*(b-a)/(1-b)**2
        D=F('1.152')*2*(b-a)/((1-b)**2*(F('.5')-b))
        mean=128*F(15,7)*D
        x=2*F(limit)
        assert x>mean and (x-mean)**2>x*V
        print('interval',a,b,'upper bound',limit)
