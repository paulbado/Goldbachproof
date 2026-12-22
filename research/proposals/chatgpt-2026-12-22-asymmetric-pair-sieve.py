"""Independent finite stress tests. Run with Python 3.10+ and assertions enabled."""
from math import gcd, isqrt, log, prod
from collections import Counter
from fractions import Fraction as F
from itertools import combinations

def primes(n):
    live = bytearray([1]) * (n+1)
    for p in range(2, n+1):
        if live[p]:
            yield p
            for j in range(p*p, n+1, p):
                live[j] = 0

def local():
    tests = 0
    for d in (1,2,3,5,6,7,10,14,15,21,30,35,42):
        factors = [p for p in primes(d) if d%p == 0]
        for n in range(d):
            for q in range(d):
                if gcd(q,d) != 1:
                    continue
                total = 0
                for b in range(d):
                    count = sum(r*(n-q*r*b)%d == 0 for r in range(d))
                    expected = prod((1 if b%p else p) if n%p == 0
                                    else (2 if b%p else 1) for p in factors)
                    assert expected == count, (d,n,q,b)
                    total += count
                    tests += 1
                assert total == prod(2*p-1 for p in factors)
    print('CRT slices', tests)

def rows():
    checked = pairs = triples = 0
    biggest = (0,)
    for P in (32,64,128,256,512,1024,2048,4096):
        ps = list(primes(P))
        large = [p for p in ps if p*p>P]
        low = 2
        while low**3 < P**5:
            low += 2
        for N in range(low, min(P**2,low+512), 2):
            cells = Counter()
            found = set()
            for ell in ps[1:]:
                ts = [p for p in large if (N-ell)%p == 0]
                assert len(ts) <= 3
                checked += 1
                triples += len(ts)==3
                assert prod(ts) <= P*prod(ts[:-1])
                for q,r in combinations(ts,2):
                    assert (q,r) not in found
                    found.add((q,r))
                    pairs += 1
                    cells[q.bit_length(),r.bit_length()] += log(q)/P
            for c,m in cells.items():
                ratio = m*(log(P)/log(2))**2*(2-log(N)/log(P))**2/32
                biggest = max(biggest,(ratio,P,N,c))
    print('rows, pairs, triple rows', checked,pairs,triples)
    print('max mass / leading cell bound (diagnostic only)',biggest)

def powers():
    for k in range(500,600):
        K = F(k,300)
        delta = 1-K/2
        for i in range(300,k+1):
            t = F(i,600)
            assert delta + K/2 == 1
            assert (delta+1+t)/2 <= 1
        assert 2/(delta/2)**2 == 32/(2-K)**2
    assert 32/(2-F(5,3))**2 == 288
    assert 6*288 == 1728
    assert 6*24**3/(2*288) == 144

def clipped_bound():
    s, K = F(99,100), F(5,3)
    a = K/2
    M = 288*(2-s/a)
    G = K-F(1,2)-s-4*(1-s)**2/(1+s-K)**2
    assert M == F(29232,125) and G == F(487877,2822700)
    assert 288*(K-s) < 228 and F(288,228) < F(9,8)**2
    assert 288/a >= 345 and 288*(s-a)/a**2 >= 64
    assert (12*M-288/a)*F(228,288) >= 1900
    assert 228*(s-a-F(1,48))/a**2 >= 44
    excess = (M-228)**3/6*(F(1,64*(345+64))+F(1,44*(1900+44)))
    margin = G-excess-228*F(3,4000)
    assert margin > F(17,100000)
    print('clipped margin',margin,float(margin))
    # Check both choices of the partner of the smallest base in triples.
    def charge(t,u):
        return t*min(1,max(K-s,(t+u-s)/t))
    grid = [F(j,60) for j in range(31,61)]
    for count in range(4):
        for coords in combinations(grid,count):
            y = sum(coords)
            if y > K:
                continue
            req = y-s-sum(max(0,u-s) for u in coords)
            for pairs in (zip(coords,coords[1:]), ((t,coords[-1]) for t in coords[:-1])):
                assert req <= sum(charge(t,u) for t,u in pairs)
    for t,u in combinations(grid,2):
        if t+u > K:
            continue
        cap = (288 if u<=a else 8/(1+u-K)**2)*charge(t,u)/t
        A,B = (345,64) if u<=a else (1900,44)
        assert max(0,cap-228) <= max(0,M-228-A*abs(u-a)-B*(a-t))


if __name__ == '__main__':
    clipped_bound()
    local()
    powers()
    rows()
