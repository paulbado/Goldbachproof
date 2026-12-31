"""Finite diagnostics for two-parameter cutoffs; not proof of asymptotics."""
from math import log, sqrt, ceil
from fractions import Fraction
from sympy import primerange, factorint
from random import Random
beta=Fraction(3,20)
assert 1+2*beta-Fraction(8,5)==-2*beta==Fraction(-3,10)
assert 1-Fraction(8,5)==Fraction(-3,5)
assert Fraction(3,5)*Fraction(1,3)==Fraction(1,5)
rng=Random(20261231)
checks=0; max_defect=0
for X in (10000,100000,1000000):
    pmin=X**.53; pmax=(2*X)**.60; delta=.07
    Pgrid=[pmin]
    while Pgrid[-1]<pmax: Pgrid.append(Pgrid[-1]*(1+delta))
    Tgrid=[.5+i/40 for i in range(21)]
    allp=list(primerange(3,ceil(Pgrid[-1])+2))
    for N in [2*ceil(X/2),2*int(1.8*X/2)]+[2*rng.randrange(X//2,X) for _ in range(3)]:
        rows=[(ell,[(int(q),log(int(q))) for q in factorint(N-ell) if q<=Pgrid[-1]]) for ell in allp]
        def R(P,t):
            lo=sqrt(P); hi=P**t
            return sum(w for ell,fs in rows if ell<=P for q,w in fs if lo<q<=hi)
        def band(a,b):
            return sum(log(q)*(b/q+1) for q in primerange(2,ceil(sqrt(b))+1) if sqrt(a)<q<=sqrt(b))
        for a,b in zip(Pgrid,Pgrid[1:]):
            P=(a+b)/2; D=band(a,b)
            for u,v in zip(Tgrid,Tgrid[1:]):
                t=(u+v)/2
                direct=R(P,t)/P
                assert R(a,u)-D-1e-8<=R(P,t)<=R(b,v)+D+1e-8
                ea=abs(R(a,u)/a-(u-.5)); eb=abs(R(b,v)/b-(v-.5))
                upper=(b/P)*eb +(v-u)+.5*(b/P-1)+D/P
                lower=(a/P)*ea +(v-u)+.5*(1-a/P)+D/P
                assert abs(direct-(t-.5))<=max(upper,lower)+1e-8
                checks+=1; max_defect=max(max_defect,abs(direct-(t-.5)))
    print("scale",X,"grid P",len(Pgrid),"checks",checks)
print("All checks passed; max finite deviation",max_defect)
