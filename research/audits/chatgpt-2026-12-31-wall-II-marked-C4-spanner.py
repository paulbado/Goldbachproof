"""Exact bounds and conditional donor audits; no paid calls."""
from fractions import Fraction as F
from collections import deque
import json, runpy, random
from pathlib import Path
from math import floor

here=Path(__file__).resolve().parent
lo=F('1.291'); hi=F('1.346')
powers=[]
for j in range(11):
    a=lo+j*F('.005')
    b0=max(F('.006'),F('1.342')-a); b1=b0+F('.004')
    assert b1<=F('.055') and a+b0>=F('1.342')
    assert 1+F('1.68')-2*(a+b0)<=-F('.004')
    powers.append(a+F('.005')-F('.725')/2+b1)
assert max(powers[:10])==F('.9885')
assert max(powers)==F(1987,2000)
assert 1+F('1.68')-2*hi==-F('.012')
assert F(5,3)-hi-F('.055')>F('.18')
assert F(5,3)-F('1.414')>F('.18')
# atanh series lower and upper (bound higher terms by geometric)
x=F(1,8)
assert F(1,4)==2*x<2*x+2*x**3/3<F('.26')
assert 2*x+2*x**3/(3*(1-x*x))<F('.26')
assert 1-F('.25')+F('.26')**2/2<F('.79')
area=(hi-lo)*(hi+lo-2*F('1.225'))/2
assert area==F(2057,400000)
mass=area*3/F('.621')*F('.004')/F('.055')
assert mass==F(187,103500) and mass*F(11,20)==F(2057,2070000)
a2=(F('1.414')-hi)*(F('2.98')-hi-F('1.414'))/2
assert a2==F('.00748') and a2*3/F('.644')>F('.0348')
print("exact strip, strip power and PD inequalities PASS")

# Exact reconstruction on small synthetic rank-one graphs.
rng=random.Random(20261231); omissions=0
for _ in range(200):
    L,R=rng.randrange(3,20),rng.randrange(3,20)
    a=[rng.randrange(1,100) for _ in range(L)]
    b=[rng.randrange(1,100) for _ in range(R)]
    edges=[(i,L+j) for i in range(L) for j in range(R) if rng.random()<.6]
    G=[set() for _ in range(L+R)]
    z=0
    for i,j in edges:
        queue=deque([(i,[])])
        seen={i}; path=None
        while queue:
            v,p=queue.popleft()
            if v==j:
                path=p; break
            if len(p)==3: continue
            for w in G[v]:
                if w not in seen:
                    seen.add(w); queue.append((w,p+[(v,w)]))
        if path is None:
            G[i].add(j); G[j].add(i); z+=1
        else:
            assert len(path)==3
            vs=[a[min(x,y)]*b[max(x,y)-L] for x,y in path]
            assert a[i]*b[j-L]*vs[1]==vs[0]*vs[2]
            omissions+=1
    assert all(len(G[i]&G[j])<=1 for i in range(L) for j in range(i))
    assert (max(0,z-R))**2<=L*L*R
# A six-cycle admits no C4 constraint yet need not be fully balanced.
assert 2*1*1 != 1*1*1
print("200 synthetic cores; reconstructions",omissions)

# Prior insertion field, exact rational cell audit.
d=runpy.run_path(str(here/'chatgpt-2026-12-30-wall-II-polygon-redistribution.py'))
exc={(i,j):k for i,j,k in json.loads((here/'chatgpt-2026-12-30-wall-II-polygon-redistribution-exceptions.json').read_text())}
L=U=LW=UW=F(0); area=F('.000998')**2
for i in range(501,707):
    for j in range(1291,1414):
        if 2*(i+1)>j:continue
        cap=d['MIX'] if d['meets'](i,j) else F(26)
        b,s=F(i+1,1000),F(j+1,1000)
        top=floor((cap-1)*10/(b*(s-b)))
        h10=exc.get((i,j),top)
        den=1+F(5,3)-2*F(j,1000)
        if den>0:h10=min(h10,floor((2/den-1)*10/(b*(s-b))))
        h=F(max(0,h10-1),10)
        if 1291<=j and j+1<=1346 and j-(i+1)>=725:
            L+=h*area;LW+=h*area*F(2*j+1,2000)
        if 1346<=j and j+1<=1414 and 1990-(j+1)-(i+1)>=0:
            U+=h*area;UW+=h*area*F(2*j+1,2000)
assert L==F(498106331419,2500000000000)
assert U==F(865510792933,2500000000000)
assert LW==F(1318914027859213,5000000000000000)
assert UW==F(2382868319110853,5000000000000000)
print("Dlo, s-weight:",L,LW,"Dhi, s-weight:",U,UW)
# Actual upper-region C4 (q and r in distinct prime axes; r dyads differ).
# Found by a small random search of q*a≈q'*a' and r*b≈r'*b'.
from math import isqrt
P,N=1000003,10232359924
qs,aa=(3011,2657),(15,17)
rs,bb=(45307,75511),(5,3)
ell=[]; values=[]
assert N**3>=P**5 and N**25<=P**42
for q,a in zip(qs,aa):
    for r,b in zip(rs,bb):
        x=N-q*r*a*b
        assert 3<=x<=P and q<r<P and q*q>P
        assert P**673<=(q*r)**500<=P**707
        assert P**199>=(q*q*r)**100
        ell.append(x); values.append(a*b)
assert ell==[906649,996979,509,90847]
assert len(set(ell))==4
def prime(x):
    return x>=2 and all(x%d for d in range(2,isqrt(x)+1))
assert all(prime(x) for x in [P,*qs,*rs,*ell])
assert values==[75,45,85,51]
assert values[0]*values[3]==values[1]*values[2]==3825
print("actual upper-region C4 verified:",ell,values)
