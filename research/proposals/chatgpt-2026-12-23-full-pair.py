"""Exact rational checks, including boundary and resonance tests."""
from fractions import Fraction as F
from random import Random
from itertools import combinations_with_replacement
from math import ceil

def margins(d):
    rho=d/100
    eta=rho/10
    k=ceil(5/d)
    c=d/(100*k**3)
    w=c/100
    for K in (F(5,3)-d/1000,F(5,3)+d/1000):
        v=K-1+w/10
        assert F(1,6)-rho+v-K/2+eta < -rho/2
        assert 5*v-2*K+2*w+4*c < F(1,100)
        assert F(5,2)*v-2*(K-F(5,6)+d)+2*w+2*c < -d
        assert F(5,2)*v-2*(F(5,6)+d)+2*w+2*c < -d
        assert F(5,2)*v-2*(K-v-F(1,40))+2*w+2*c < -F(1,5)
        assert 2*(v-F(1,2)+eta) < 1-F(1,2)-eta
        assert 2*(1-(F(2,3)-d)-eta)>F(2,3)-d
        assert F(1,3)+v-K/2-F(1,4)<-F(7,100)
        assert min((k*d*F(4,5)-v)/(k*(k-1)),d*F(4,5)/(k*(k-1)),
                   d/2/(k*k*(k-1))) > 4*c
        assert w/10 < w < c
    return c

def subsets():
    rng=Random(7523)
    # Scale 10^6. v and eta enlarged conservatively for delta=.001.
    low=666670
    high=999998
    hit=0
    for _ in range(50000):
        u=rng.randint(500000,665666)
        t=rng.randint(500000,u)
        cuts=sorted([0,u]+[rng.randrange(u+1) for _ in range(rng.randrange(14))])
        parts=[b-a for a,b in zip(cuts,cuts[1:])]
        if any(low<=t+p<=high for p in parts):
            continue
        tiny=sum(p for p in parts if t+p<low)
        if t+tiny>=low:
            x=t
            for p in parts:
                if t+p<low: x+=p
                if x>=low: break
            assert x<=high
        else:
            big=[p for p in parts if t+p>high]
            assert len(big)==1 and t+u-big[0]<low
            hit+=1
    assert hit>0
    print('50000 subset tests, giant residuals',hit)

def rows():
    peak=F(0)
    n=0
    for a,b,z in combinations_with_replacement(range(90,181),3):
        if a+b+z>300: continue
        n+=1
        peak=max(peak,F(180*(a+b+z-180),z*(a+b)))
    assert peak==F(27,25) and F(1,6)/peak/12==F(25,1944)
    print(n,'triple tests, sharp ratio',peak)

if __name__=='__main__':
    assert __debug__
    for j in range(3,15): margins(F(1,10**j))
    subsets()
    rows()
