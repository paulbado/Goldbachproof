"""Exact finite diagnostics for the mark-split / crossed C6 note."""
from itertools import product
from fractions import Fraction as F
from collections import Counter
import random

n=0; mono=cross=0
for c in product(range(4),repeat=6):
    if any(c[a]==c[a+1] for a in (0,2,4)): continue
    if Counter(c[::2])!=Counter(c[1::2]): continue
    m=c[0]==c[5] and c[2]==c[1] and c[4]==c[3]
    x=c[0]==c[3] and c[2]==c[5] and c[4]==c[1]
    assert m != x
    if x: assert len(set(c[::2]))==3
    n+=1; mono+=m;cross+=x
print('balanced proper six-cycles', n, 'lifted', mono, 'crossed', cross)
assert n>0 and mono>0 and cross>0

# Exponent inequalities exact on the enlarged rectangle.
assert F(149,100)/2==F(745,1000)
assert F(42,25)-F(149,100)==F(19,100)
assert F(42,25)-F(745,1000)==F(935,1000)
assert F(16,5)*F(19,100)<F(2,3)
assert F(42,50)+F(935,16000)<F(9991,10000)
assert F(93,100)+F(4,5)*(F(5,3)-F(39,25))>1
assert 16**3 < 2**100
for K in (F(5,3), F(42,25)):
    for s in (F(149,100), F(39,25)):
        W=K-s
        assert (4-2*s)-(4-2*K+F(2,5)*W)==F(8,5)*W

# Completion congruence: any Y in [-H,H] has only one residue of p2 mod p1.
# Test arbitrary integers p2, q3, not just primes; prime restrictions only shrink counts.
rng=random.Random(195)
for _ in range(300):
    p1=rng.choice([11,13,17,19,23,29,31])
    H=rng.randrange(1,p1//2+1)
    q2=rng.choice([37,41,43,47,53])
    d3=rng.randrange(1,10)
    d4=rng.randrange(1,10)
    V=rng.randrange(50,350)
    count=0
    for p2 in range(1,V//d3+1):
        z=q2*d3*p2
        q3=(z+p1*d4//2)//(p1*d4)
        if abs(z-q3*p1*d4)<=H: count+=1
    assert count <= (2*H+1)*(1+F(V,d3*p1))
print('300 exact completion count tests passed')
