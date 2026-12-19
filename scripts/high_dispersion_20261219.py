"""Outward bounds on the two endpoints of the convex height budget."""
from fractions import Fraction as F
def log_two(x):
    assert 1 <= x <= 2
    z = (x - 1) / (x + 1)
    return (2*sum(z**i / i for i in range(1, 42, 2)) + 2*z**43/(43*(1-z*z)))
def up(x):
    value = F(0)
    while x > 2:
        x /= 2
        value += log_two(F(2))
    return value + log_two(x)
p = F(1,650)
a = p + F(31,1430)
m = a/(1+a)
for K, top in [(F(249,25),F(99565,10000)),(F(31,2),F(14636,1000))]:
    b = (a-p*(K-1))/(2*(1+a))
    cost = F(1,2) + F(8,7)*up(F(15,8)) + 2*up(1/(3*b)) + 2*a*up(1/m)
    assert cost < top < K-F(3,1000)
    print(K, b, b/m, float(cost))
