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

if __name__ == '__main__':
    local()
    powers()
    rows()
