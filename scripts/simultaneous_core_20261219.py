"""Directed margins for the simultaneous core and finite cascade identities."""
from fractions import Fraction as F
from itertools import product

if not __debug__:
    raise RuntimeError("Enable assertions")

sigma = F(1,10**10)
eps = F(1,10**6)
rho = F(1,10**11)
C = 10000
eta_level = F('.05')
top = F('1.68')
dmax = sigma/5
assert (top-dmax)/(1-dmax) < F('1.69')
assert 1-11*F('1.69')/20 > eta_level
assert 1-F('1.69')/2 > eta_level
assert dmax+sigma/10 < sigma
# Sieve, window integral, d/phi(d), log ratio, mark comparison,
# two orientations. Slack covers all endpoint factors.
assert (2/eta_level)*2*2*2*3*2*2<C
assert (6*82+16)*sigma+F(4,10**8)<eps
# Directed bounds from original_kernel and deficit_core.
log2 = F(693147181,10**9)
v = F(1,3)
assert 2*sum(v**j/j for j in range(1,20,2))+2*v**21/(21*(1-v*v)) < log2
budget = 1-F('.70779636')-F('.000849495')
slack = F('.00001')
assert slack-2*eps==8*eps
assert 4*C*rho < (slack-2*eps)/2
assert C*rho<eps
for t,b,h,count in [('.34','.05567','.111','.093'),('.42','.00022','.056','.0237')]:
    t,b,h,count=map(F,(t,b,h,count))
    # Trimming, projection, optional edge losses, deleted roots
    margin = budget-(t+slack)*log2-3*eps-C*rho
    assert margin>b
    assert F('7.535')*h*h<t*h+b
    assert t*h+b>count
    print('threshold',float(t),'simultaneous surplus lower bound',float(margin))
# On two graphs with four vertices check every possible pair of layers.
# Allow arbitrary choices of weak vertex and failing layer at each step.
# Initial layer-degree floor is 2 and the deletion threshold is 1.
V = frozenset(range(4))
pairs = [(i,j) for i in V for j in V if i<j]
graphs=[]
for bits in product(range(2),repeat=len(pairs)):
    g = {i:set() for i in V}
    for (i,j),v in zip(pairs,bits):
        if v:
            g[i].add(j)
            g[j].add(i)
    graphs.append(g)
def visit(layers,seed,X,colors):
    # Charge every post-seed deletion to its own failing layer.
    total = 0
    for j,block in enumerate(colors):
        for q in block:
            total += len(layers[j][q] & X)
    assert total >= len(X-seed)
    out=1
    for q in V-X:
        for j,g in enumerate(layers):
            if len(g[q]-X)<=1:
                updated = list(colors)
                updated[j]=updated[j]|{q}
                out += visit(layers,seed,X|{q},updated)
    return out
cases=0
for layers in product(graphs,repeat=2):
    seed = {i for i in V if any(len(g[i])<2 for g in layers)}
    cases+=visit(layers,seed,seed,[set(),set()])
print('All',cases,'colored-prefix checks passed.')
# Stronger ordered rectangle estimate, neighborhood and deletion thresholds.
top2=F('1.6800001')
assert (top-dmax)/(1-dmax)<top2
assert 1-11*top2/20>F('.0759')
assert 1-top2/2>F('.1599')
assert (6*82+16)*sigma+F(10**6,10**15)<eps
assert 1/(1-dmax)<F('1.0001')
weight = 1-F(2671,2000)*(2-top)
assert weight==F('.57264') and weight>F(1,3)
ratio = F('1.0001')**3
lo=ratio*2*weight/F('.0759')
hi=ratio*2/(F('.1599')*F('.998'))
C2=F('15.1')
assert max(lo,hi)<C2<C
assert F('.42')/C2>F('.0278') and F('.34')/C2>F('.0225')
assert F('.42')-F('.344')>C2*F('.00501')
assert F('.056')>F('.00501')
print('Ordered multipliers',float(lo),float(hi))
