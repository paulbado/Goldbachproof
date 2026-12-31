"""One mixed mark Z² oversupply obstruction, exact rational verification."""
from fractions import Fraction as F
from pathlib import Path
from math import ceil
import runpy,json,sys
root=Path(__file__).resolve().parent
m=runpy.run_path(str(root/'chatgpt-2026-12-30-wall-II-mixed-slack-flow.py'))
f=m['f'];b0=m['b0'];j=m['j'];D=m['D'];L=m['L'];U=m['U'];d=m['d'];h=m['h'];slack=m['slack']
a=F(3,64);assert L[0]+a==F(31,320);assert U[0]+2*d<h
lo,hi=[v/2 for v in j['logb'](U[0]/(L[0]+a))]
A=json.load(open(sys.argv[1] if len(sys.argv)>1 else 'chatgpt-2026-12-30-wall-II-shared-flow-intermediate-witness.json'))
pts=[b0['point'](p[:5]) for p in A['points']];W=[F(p[-1]) for p in A['points']];err=[F(A['correction_bound'])*v if i in A['basis'] else F(0) for i,v in enumerate(W)]
out=[]
for p in pts:
    n=p[1];B=sum(n[i]*D[i] for i in range(1,len(n)))
    low=max(0,ceil((slack(p)-B-n[0]*a)/(D[0]-a)))
    out.append(p[-1]**2*low)
obs=sum((w-e)*x for w,e,x in zip(W,err,out));ratio=obs/hi-1
print('target lower/upper',float(lo),float(hi),'observed lower',float(obs),'overbudget ratio minus one',float(ratio),'gap',float(obs-hi))
assert ratio>F('3.72609')
assert obs-hi>F('.0591492693854')
assert obs>F('.07502361854275')
