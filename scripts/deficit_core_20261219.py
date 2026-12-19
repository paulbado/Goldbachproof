"""Original pair weights on a set of moduli selected by composite deficits."""
from fractions import Fraction as F
from pathlib import Path
from runpy import run_path
from itertools import combinations
if not __debug__:
    raise RuntimeError("Enable assertions")

env = run_path(str(Path(__file__).with_name("signed_pair_deficits_20261219.py")))
a = F(2671,2000)
mu = 1-a/2
K = F("1.68")
x = 41
d1, d2 = (3-K)/6, 1-K/2
H, S, log2 = env["H"], env["S"], env["log2"]
i, j = int(H*d1*x), int(H*d2*x)
assert i==H*d1*x and j==H*d2*x
U = F(int(env["cu"][i]),S)/d1
D = F(int(env["el"][j]),S)/d2
lo = F(int(env["cl"][x*H])+int(env["el"][x*H]),2*S)
hi = F(int(env["cu"][x*H])+int(env["eu"][x*H]),2*S)
tail = F(int(env["tail"][10][x]),S)
assert U >= lo and hi >= D
price = log2*(U-lo+(a/2)*(hi-D)+mu*tail)+a*tail/(4*F(5,3)-2)
assert price < F(".000849495")
assert mu==F(".33225") and 1-a*(K-1)>0 and mu<F(1,3)
# H++ upper bound from original_kernel_20261219.py. The profile decreases
# on the support after multiplication by w_K.
assert a*(5-3)>1
budget = 1-F(".70779636")-price
assert budget > F(".29135")
cap = max((1-a*(2-K))/F(".076"),1/F(".16"))
assert cap < F("7.535")
print("sieve loss",float(price),"remaining budget",float(budget),"cap",float(cap))
for t,excess,h,count in [(".34",".05567",".111",".093"),
                         (".42",".00022",".056",".0237")]:
    t, excess, h, count = map(F,(t,excess,h,count))
    assert budget-t*log2>excess
    assert cap*h*h < excess+t*h
    assert excess+t*h > count
    print("threshold",float(t),"budget minus bad reference",float(budget-t*log2))
# Reserve for the simultaneous extensions, before deleting small degrees.
assert budget-F(".4201")*log2 > F(".00016")
assert F(".4201")-F(".00001")>F(".42")
assert F(".00016") - 3*F(".00001") > F(".00012")
assert F(".42")-mu==F(".08775")
# Finite deletion test on all graphs with five vertices. Nonuniform vertex
# masses, two weights and exact rational comparisons.
vertices = set(range(5))
edges = list(combinations(vertices,2))
cost = [F(2+i,7) for i in vertices]
for mask in range(1<<len(edges)):
    w = {e:F(1+int(j%2==0),3) for j,e in enumerate(edges) if mask>>j&1}
    live = vertices.copy()
    def excess():
        return sum(v for (i,j),v in w.items() if {i,j}<=live)-sum(cost[i] for i in live)
    initial = excess()
    while live:
        r = next((i for i in live if sum(v for e,v in w.items()
                  if i in e and set(e)<=live)<=cost[i]), None)
        if r is None:
            break
        live.remove(r)
        assert excess()>=initial
    assert live or initial<=0
print("All 1024 finite weighted deletion checks passed.")
