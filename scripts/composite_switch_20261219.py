"""Rational checks for a divisor switch in the composite discrepancy."""
from fractions import Fraction as F
from math import prod

if not __debug__:
    raise RuntimeError("Enable assertions")

# A common denominator for both mesh levels.
A, J = 300, 2000
D = 6*A*J
worst = D*25000*100
for k in range(501,601):
    for j in range(1001,2001):
        a = max(6*A*(J-j), 5*A*J-k*J-2*j*A)
        f = max(6*A*(J-j), 6*A*J-k*J-3*j*A)
        # z = Z / (25000 D), b=1.99*z
        Z = 319*D+6050*f
        assert 50*25*D < Z < 134*25*D
        assert 199*Z < 267*2500*D
        worst = min(worst, 2500000*a-299*Z)
assert 10000*worst > 5*2500000*D
print("lower level slack", worst/(2500000*D))


def lower_log(x):
    t=(x-1)/(x+1)
    assert 0<t<1
    return 2*sum(t**(2*j+1)/(2*j+1) for j in range(5))


r2 = lower_log(F('1.99'))
r3 = r2 * lower_log(F(466,267))
assert r2 > F('.68') and r3 > F('.37') and r2+r3 > F('1.05')
print("lower sector sizes",float(r2),float(r3))

# The switch uses the full small part after dropping rare high powers.
# Replacing logarithms by any positive additive weights gives the same
# divisor identity. Use the weights one on each prime for this test.
def factor(n):
    factors = []
    j=2
    while j*j<=n:
        while n%j==0:
            n//=j
            factors.append(j)
        j+=1
    if n>1:
        factors.append(n)
    return factors


def mu_sum(n,limit):
    pieces=[(1,1)]
    for p in set(factor(n)):
        pieces += [(p*d,-s) for d,s in pieces if p*d<=limit]
    return sum(s for d,s in pieces)


for Z,Y in [(3,7),(5,22),(7,43)]:
    for i in range(Y**3+1,min(160000,Y**3+30000)):
        fac=factor(i)
        small=[r for r in fac if r<=Z]
        large=[r for r in fac if r>Z]
        if len(large)!=len(set(large)):
            continue
        marks=[r for r in large if r<=Y]
        u=prod(small)
        T=sum(F(len(large)-1,len(fac)-1)*mu_sum(u,Y//p) for p in marks)
        bilinear=0
        for n in large:
            m=i//n
            for p in marks:
                if p!=n:
                    bilinear+=F(mu_sum(m,Y//p),len(fac)-1)
        assert T==bilinear
        score=(not small and len(fac) in (2,3))-T
        if not small:
            assert T==len(marks)
            if len(fac) in (2,3) and len(marks)==1:
                assert not score
        if small and T:
            assert len(large)>=2 and max(marks)*u>Y
print("finite switch identities checked")

# Smoothed filters and the sign option in section 4.
worst = D*25000*1000
for k in range(501,601):
    for j in range(1001,2001):
        a = max(6*A*(J-j), 5*A*J-k*J-2*j*A)
        f = max(6*A*(J-j), 6*A*J-k*J-3*j*A)
        Z = 319*D+6050*f
        worst = min(worst, 25000000*a-2994*Z)
assert 10000*worst > 3*25000000*D
assert F('1.49')*F('.134') < F('.20')
assert lower_log(F('1.49'))*(1+lower_log(F(3))) > F('.82')
print("smoothed level slack",worst/(25000000*D))
