"""Rational enclosure for the moving-cutoff test on Omega = 2 or 3.

No floating point enters the bounds. The t and K cells are right-closed
except at the initial endpoints, with the cutoff constant on each cell.
"""
if not __debug__:
    raise RuntimeError("Enable assertions")

A, B = 300, 2000  # mesh denominators for K and t
n = 10000         # mesh denominator in the two integrals
U = 10**12        # integer fixed point unit


def ceildiv(a, b):
    return -(-a // b)


# Bounds for U*log(j/n) by integration of 1/t from 1 to j/n.
low = [0] * (20*n+1)
high = [0] * (20*n+1)
for j in range(n+1, 20*n+1):
    low[j] = low[j-1] + U // j
    high[j] = high[j-1] + ceildiv(U, j-1)

# Lower bound for U*(R2(x)+R3(x)) at x=j/n.
# R2(x)=log(x-1), R3(x)=int_2^{x-1} log(v-1) dv/v.
ordinary = [0] * (20*n+1)
v = 0
for j in range(3*n, 20*n+1):
    if j > 3*n:
        v += low[j-2*n-1] // (j-n)
    ordinary[j] = low[j-n] + v

# Upper bound for U*s*F(s)*exp(-gamma), 3 <= s=j/n <= 4.
# Formula 2+2*int_3^s log(v-2) dv/(v-1).
sieve = [0] * (4*n+1)
sieve[3*n] = 2*U
for j in range(3*n+1, 4*n+1):
    sieve[j] = sieve[j-1] + ceildiv(2*high[j-2*n], j-n-1)

assert A % 3 == B % 2 == 0
d = 6*A*B
margins = []
for k in range(5*A//3+1, 2*A+1):
    total = 0
    for j in range(B//2+1, B+1):
        # D=r/d is the limiting level at (K,t)=(k/A,j/B).
        r = max(6*A*(B-j), d-k*B-3*j*A)
        # z=.066+.242*(D-.22)=.01276+.242*D
        a, b = 319*d+6050*r, 25000*d
        assert 5*b < 100*a < 14*b
        s = ceildiv(25000*r*n, a)
        x = n*b // a
        assert 3*n < s < 4*n and 3*n < x < 20*n
        # Scale U, rounded upwards.
        total += ceildiv(sieve[s]*d, r) - ordinary[x]
    # Scale A*B*U, K at the lower endpoint.
    margin = (2*k-2-A)*(B//2)*U - A*total
    margins.append((margin,k))

def report(rows):
    margin,k = min(rows)
    scale = A*B*U
    print("lowest margin, K cell ends at", margin/scale, k/A)
    assert 1000*margin > 29*scale

report(margins[:168*A//100-5*A//3])
report(margins)
