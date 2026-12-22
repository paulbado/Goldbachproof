"""Verify lattice countermodels by exact integer arithmetic (stdlib only)."""
from collections import Counter
from fractions import Fraction
from math import comb, factorial, prod
import json, sys, gzip, base64, pathlib

def partitions(n, bound=None):
    if n == 0:
        yield ()
        return
    for j in range(min(n, n if bound is None else bound), 0, -1):
        for rest in partitions(n-j, j):
            yield (j,) + rest

def verify(path):
    data = json.loads(gzip.decompress(base64.b64decode(pathlib.Path(path).read_text()))) if path.endswith(".b64") else json.load(open(path))
    n, m, D = data["n"], data["m"], int(data["denominator"])
    parts = [(Counter(p), int(w)) for p, w in data["partitions"]]
    assert all(w > 0 and sum(j*c for j, c in p.items()) == n
               and 0 < min(p) <= max(p) <= 3*n//5 for p, w in parts)
    assert sum(w for p, w in parts) == D
    count = 0
    for s in range(m+1):
        for lam in partitions(s):
            ct = Counter(lam)
            z = prod(j**a * factorial(a) for j, a in ct.items())
            lhs = sum(w * prod(comb(p[j], a) for j, a in ct.items())
                      for p, w in parts)
            assert lhs*z == D, (s, lam)
            count += 1
    # Conservative upper density, 383/50=7.66<min F(t)/t=1296/169.
    step = Fraction(5,3*n)
    ratios = []
    for j in range(1, 3*n//5+1):
        if j*step < Fraction(2,3):
            continue
        a = max(Fraction(2,3), (j-Fraction(1,2))*step)
        b = min(1, (j+Fraction(1,2))*step)
        bound = (b-a)*Fraction(383,50)
        marginal = Fraction(sum(p[j]*w for p,w in parts), D)
        assert marginal <= bound, (j, marginal, bound)
        ratios.append(marginal/bound)
    print(f"n={n}, m={m}, cutoff={m*step}, support={len(parts)}, "
          f"{count} exact factorial identities, max cap ratio={float(max(ratios)):.9f}")

if __name__=="__main__":
    for name in sys.argv[1:]:
        verify(name)
