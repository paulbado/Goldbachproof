"""Independent numerical checks for the Claude audit of PR #121 43f9d1c..c026721.
Run: python3 -I research/audits/claude-2027-01-01-audit-121-moving-badfamily-check.py <path to wallii-explicit-wedge-witness.py>
Requires scipy and sympy. Not a proof; checks constants and the finite witness only."""
import ast, re, sys, math
from fractions import Fraction as Fr
from scipy import integrate
from sympy import factorint, isprime, primerange

K = 5/3
c2, _ = integrate.dblquad(lambda t2, t1: 1/(t1*t2), 0.5, 1, lambda t1: 0.5, lambda t1: min(1, K-t1))
c2 /= 2
c3, _ = integrate.tplquad(lambda t3, t2, t1: 1/(t1*t2*t3), 0.5, 1,
                          lambda t1: 0.5, lambda t1: max(0.5, min(1, K-t1-0.5)),
                          lambda t1, t2: 0.5, lambda t1, t2: max(0.5, min(1, K-t1-t2)))
c3 /= 6
print("C2 =", c2, " C3 =", c3, " (bound 1/972 =", 1/972, ")")
print("C2-2C3 =", c2-2*c3, " C2-3C3 =", c2-3*c3)
S = sum(10**12//(i*j) for i in range(301, 601) for j in range(301, 601) if i+j <= 1000)
assert S == 407848111127
lb = Fr(S, 2*10**12) - Fr(3, 972)
assert lb == Fr(32535697001287, 162000000000000) and lb > Fr(1, 5) and lb/7 > Fr(1, 40)
S30 = sum(10**8//(i*j) for i in range(16, 31) for j in range(16, 31) if i+j <= 50)
assert S30 == 38157088 and Fr(S30, 2*10**8) - Fr(3, 972) > Fr(7, 40)
print("grid certificates OK:", float(lb), float(Fr(S30, 2*10**8) - Fr(3, 972)))
print("BV capped first moment at theta=.49999:", 0.2*(1+math.log(0.49999/0.2)))
for L in [2, 3, 10, 100, 1000]:
    s = sum(math.log(n)/(n*(n-1)) for n in range(L+1, 2*10**6))
    assert s <= (math.log(L+1)+1)/L
print("tail bound sum_{n>L} log n/(n(n-1)) <= (log(L+1)+1)/L OK")
eps = Fr(1, 3); eta = eps**2/14
cap = 8*eta/(eps-eta)**2
assert cap == Fr(1008, 1681) == Fr(4, 7)*Fr(42, 41)**2
margin = Fr(2, 3) - cap - (2*Fr(1, 100)/(1-Fr(1, 100)) - Fr(1, 100))
assert margin == Fr(945619, 16641900) and margin > Fr(1, 20)
print("terminal cap", float(cap), "margin", float(margin))
for k in [Fr(5, 3), Fr(17, 10), Fr(9, 5), Fr(19, 10)]:
    e = (1-(2-k)**2/7)/k
    assert e <= Fr(62, 105) and 105*k*(Fr(62, 105)-e) == (3*k-5)*(5*k+9)
print("62/105 stratification identity OK; 5/9 =", 5/9, "< 62/105 =", 62/105)
# finite witness, independent of the author's verifier
if len(sys.argv) > 1:
    W = ast.literal_eval(re.search(r"wedges=(\[.*?\])\n", open(sys.argv[1]).read(), re.S).group(1))
    P, N, U = 20011, 15670822, 2020
    labels = list(primerange(3, P+1)); m = len(labels)
    fac = {i: factorint(N-i) for i in labels}
    own = {}
    for i in labels:
        for q in fac[i]:
            own.setdefault(q, []).append(i)
    def deficient(i):
        return all(any((N-j) % (q**e) == 0 for j in own[q] if j != i) for q, e in fac[i].items())
    band = lambda p: p*p > P/2 and p <= P/math.log(P)
    used = set(); ok = True
    for (i, j, k, q, r) in W:
        rows = (i, j, k)
        ok &= len(set(rows)) == 3 and not (set(rows) & used); used |= set(rows)
        ok &= q != r and band(q) and band(r) and isprime(q) and isprime(r)
        ok &= (N-i) % q == 0 and (N-i) % r == 0 and (N-j) % q == 0 and (N-k) % r == 0
        for x in rows:
            ok &= x in fac and deficient(x) and max(p**e for p, e in fac[x].items()) <= U
            ok &= sum(1 for p in fac[x] if band(p)) == 2
    print("witness:", len(W), "wedges, m =", m, "m/40 =", m/40, "all checks:", ok,
          "| N-3 prime (not BadFamily):", isprime(N-3))
