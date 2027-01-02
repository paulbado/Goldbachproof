"""Integer checks for Goldbach.M23Sweep, including failure of tempting variants."""
from math import comb, prod, isqrt
from pathlib import Path
import runpy
lib = runpy.run_path(str(Path(__file__).with_name("m23rows-check-20270101.py")))
factors, root3 = lib["factors"], lib["root3"]

def row(P, n, y):
    assert 1 < P and y < P < (y+1)**2 and 0 < n < P**2
    qs = factors(n)
    A = prod(q for q in qs if q <= y)
    mid = [q for q in qs if y < q < P]
    good = int(any(q >= P for q in qs))
    cut = int(A*P <= n)
    k = len(mid)
    assert k <= 3
    assert cut + 2*comb(k,3) == good + comb(k,2)
    if n < (y+1)**3:
        assert cut == good + comb(k,2)
    return cut,comb(k,2),comb(k,3),good

def family(P,N):
    labels = [i for i in range(3,P+1,2) if factors(i)==(i,)]
    out = []
    for y in (isqrt(P),max(isqrt(P),root3(N))):
        vals = [row(P,N-i,y) for i in labels]
        t = tuple(map(sum, zip(*vals)))
        assert t[0]+2*t[2]-t[1] == t[3]
        out.append(t)
    assert out[0][3]==out[1][3] and out[1][2]==0
    print(P,N,len(labels),out)

if __name__ == "__main__":
    cnt = fails = 0
    for P in range(2,45):
        for n in range(1,P*P):
            Q = factors(n)
            g = int(any(q>=P for q in Q))
            for y in range(isqrt(P),P):
                c,b,t,d = row(P,n,y)
                assert c + 2*t - b == g == d
                k = len({q for q in Q if y < q < P})
                fails += c + 2*comb(k,3) != g + comb(k,2)
                cnt += 1
    print("all (P,n,y)",cnt,"distinct substitutions failing",fails)
    assert row(7,9,2) == (1,1,0,0)
    assert row(13,125,3) == (1,3,1,0)
    assert row(7,7,2) == (1,0,0,1)
    for P in (101,1009,10007,100003):
        family(P,2*(root3(P**5)//2+1))
