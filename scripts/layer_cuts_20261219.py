"""Threshold comparisons, clipping and simultaneous deletion checks."""
from fractions import Fraction as F
from itertools import product

if not __debug__:
    raise RuntimeError("Enable assertions")

sigma = F(1,10**10)
ell = F(".00008")
gamma = F(1,10**5)
C = 10**4
delta = F(1,10**10)
rho = F(1,10**40)
xi = F(1,10**28)
T = 100*C**2//xi**2
e = gamma*xi**2/(1000*C**2)
beta = sigma/(100*T)
assert T*xi**2/20 > C**2
assert T*e <= gamma/10
assert 2*C*e < xi**2/1000 and e<xi/3
assert (T+1)*beta < sigma/10
assert 3*sigma/100+2*beta < 9*sigma/10
assert 82*6*sigma+16*sigma+F(10**6,10**15)<gamma/10
assert F('.00006')-gamma/10-T*e-2*gamma>3*gamma
assert (ell+gamma)/2 > C*delta
assert 2*gamma*delta**2 > xi+2*C*rho
assert C*(rho+delta)<3*gamma/8
assert gamma*delta > xi+2*C*rho
assert rho<delta/2
assert 2*(ell+2*gamma)/(F("15.1")-2*gamma)-rho>F(".000013")
print("All rational margins passed, energy step cap",T)

# A finite projection test, with and without clipping. Four vertices, two
# pairs of old blocks. The refined partition is the singleton partition.
mass = [F(1,10),F(2,10),F(3,10),F(4,10)]
pairs = list(product(range(4), repeat=2))
weights = [mass[i]*mass[j] for i,j in pairs]
old = [(i//2)*2+(j//2) for i,j in pairs]
def energy(g):
    return sum(w*x*x for x,w in zip(g,weights))
def project(g):
    den = [sum(w for w,b in zip(weights,old) if b==j) for j in range(4)]
    num = [sum(w*x for x,w,b in zip(g,weights,old) if b==j) for j in range(4)]
    return [num[b]/den[b] for b in old]
for seed in range(16):
    g = [F((i*i+seed+j*seed)%13,4) for i,j in pairs]
    for cap in [F(2),F(10)]:
        f = [min(x,cap) for x in g]
        h = project(f)
        y = [min(x,cap) for x in project(g)]
        loss = sum(w*(x-z) for w,x,z in zip(weights,g,f))
        assert 0<= energy(y)-energy(h)<=2*cap*loss
        assert energy(f)-energy(h)==energy([a-b for a,b in zip(f,h)])
        for U in ({0,1,3},{1,2}):
            for V in ({2,3},{2},{1,3}):
                gap = sum(w*(a-b) for (i,j),w,a,b in zip(pairs,weights,f,h)
                          if i in U and j in V)
                assert gap*gap <= energy(f)-energy(h)
print("Finite clipped projection comparisons passed.")
