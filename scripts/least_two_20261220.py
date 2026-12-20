"""Check the least-two-factor deduction, using the earlier integer budgets."""
from fractions import Fraction as F
from pathlib import Path
from runpy import run_path
import sys

if not __debug__:
    raise RuntimeError("Enable assertions")

base = (Path(sys.argv[1]) if len(sys.argv) == 2 else
        Path(__file__).with_name("combined_levels_20261219.py"))
g = run_path(str(base))
A, B, H, T, U = (g[name] for name in ("A", "B", "H", "T", "U"))
up, level, L, cost = (g[name] for name in ("up", "level", "L", "cost"))
assert A == 3000 and B == 8000 and T % A == T % B == 0
assert len(g["rows"]) == 1000
assert min(r[0] for r in g["rows"][40:]) > F(3528, 10000)*U

z = F(41, 400)
size = U + L[int(H*(1-z)/z)]
bounds = []
for k in range(5001, 5041):
    total = sum(cost(level(k*(T//A),j*(T//B)), z.numerator, z.denominator)
                for j in range(B//2+1,B+1))
    bounds.append(((2*k-2-A)*size - 2*A*up(total, B))//(2*k))
base_ratio = F(3402555, 10000000)
assert min(bounds) > base_ratio*U

w = F(1,2)-4*z
eh = F(1,2)-2*z-F(11,30)*w
eu, ev = z+w/20, z+F(7,60)*w
gain = w**4 / (72*eh**2*eu*ev)
assert gain == F(455625,414987302)

def log_upper(x):
    t = (x-1)/(x+1)
    s = sum(2*t**j/j for j in range(1,201,2))
    return s + (2*t**201/(201*(1-t*t)) if t > 0 else 0)

kmax = F(42,25)
for prime_term, a, target in [(1,F(26,1000),F(3436,10000)),
                              (0,F(37,1000),F(3448,10000))]:
    m = prime_term + log_upper((1-z)/z)
    c = a + (F(1,2)-a)*log_upper(1-2*a)
    assert m > 0 and c > 0 and target > base_ratio
    lower = (base_ratio*kmax+gain-2*m*c)/(kmax-a)
    assert lower > target
    print("Prime term",prime_term,"lower bound rounded down", int(lower*10**8)/10**8)

# Extra branch with the Dirichlet GRH input.
a = F(27,1000)
cap = 4/(2-kmax)
assert z > (1-F(5,3)/2)/2 and F(5,3)*(1-a)>1
lower = (base_ratio+gain/kmax-cap*(a+(1-a)*log_upper(1-a)))/(1-a)
assert lower > F(34564358,10**8)
print("GRH input, mixed count lower bound rounded down",int(lower*10**8)/10**8)
