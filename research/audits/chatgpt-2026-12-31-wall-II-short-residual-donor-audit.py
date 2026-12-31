"""Rational check: prior fixed relaxed donor violates the NEW aggregate caps.
No cofactor realization asserted. Run beside source polygon-redistribution
.py/.json and common-mark-BV.py in research/audits.
"""
import importlib.util, json, contextlib, io
from fractions import Fraction as F
from pathlib import Path
from math import floor
root=Path(__file__).parent
def load(name,fn):
    spec=importlib.util.spec_from_file_location(name,root/fn)
    mod=importlib.util.module_from_spec(spec)
    with contextlib.redirect_stdout(io.StringIO()):spec.loader.exec_module(mod)
    return mod
p=load("poly","chatgpt-2026-12-30-wall-II-polygon-redistribution.py")
m=load("mark","sieve-short-tail-20261231.py")
exc={(i,j):k for i,j,k in json.loads((root/"chatgpt-2026-12-30-wall-II-polygon-redistribution-exceptions.json").read_text())}
minv=(100,0);minh=(100,0)
loss=F(0);count=0;biggest=(F(0),0)
for j in range(1291,1414):
    a,c=F(j,1000),F(j+1,1000);ins=F(0);hi=F(0)
    for i in range(501,707):
        if 2*(i+1)>j:continue
        cap=p.MIX if p.meets(i,j) else F(26)
        b,d=F(i+1,1000),F(j+1,1000)
        h10=exc.get((i,j),floor((cap-1)*10/(b*(d-b))))
        den=1+F(5,3)-2*a
        if den>0:h10=min(h10,floor((2/den-1)*10/(b*(d-b))))
        h=F(max(0,h10-1),10)
        ins+=h*F(1,1000) # untrimmed upper
        if c-F(i,1000)>=F('.8'):hi+=h*F(1,1000) # every potentially meeting cell
    G=next((F(row[-1]) for row in m.double+m.single if F(row[0])<=a and c<=F(row[1])),F(0))
    Gh=next((F(row[-1]) for row in m.high if F(row[0])<=a and c<=F(row[1])),F(0))
    E=2/(c+F('.5')-F(5,3))
    v=E-G-ins-F(3,5);hv=E-Gh-hi-F(3,5) # original all-u <=.6
    minv=min(minv,(v,j));minh=min(minh,(hv,j))
    # On the entire trimmed s interval, insertion density is exactly ins*.998.
    # Upper bound E uses lower edge a, at K0=5/3, not upper-edge lower E.
    Emax=2/(a+F('.5')-F(5,3))
    excess=max(F(0),ins*F(998,1000)-(Emax-G))
    if excess:
        count+=1
        loss+=excess*a*F(998,10**6)
        biggest=max(biggest,(excess,j))
    if j==1384:
        print('witness j=1384:', 'insertion density',ins*F(998,1000),
              'cap upper',Emax-G,'excess',excess)


print("all-u minimum conservative slack",minv,float(minv[0]))
print("high-t minimum conservative slack",minh,float(minh[0]))

print('violating whole trimmed columns',count,'max excess',biggest,float(biggest[0]))
print('necessary weighted removal (no relocation)',loss,float(loss))
assert loss>F('.0228') and biggest[0]>F('.7') and count==46
assert F('1.17507437142523')-loss<F(7,6)
