"""Rational check: prior relaxed donor survives the NEW aggregate caps.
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
m=load("mark","chatgpt-2026-12-31-wall-II-common-mark-BV.py")
exc={(i,j):k for i,j,k in json.loads((root/"chatgpt-2026-12-30-wall-II-polygon-redistribution-exceptions.json").read_text())}
minv=(100,0);minh=(100,0)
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
assert minv==(F(9613,163750),1384)
assert minh==(F(5249007,1855000),1413)
print("all-u minimum conservative slack",minv,float(minv[0]))
print("high-t minimum conservative slack",minh,float(minh[0]))
