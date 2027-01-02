"""Exact all-row conditional bin slack flow inequalities (new first-moment cuts)."""
from fractions import Fraction as F
from pathlib import Path
from itertools import combinations
import runpy,json,sys
root=Path(__file__).resolve().parent
j=runpy.run_path(str(root/'chatgpt-2026-12-30-wall-II-continuum-joint.py'));b0=j['b0'];d=b0['d'];h=b0['h'];L=b0['L'];U=b0['U'];eq=b0['eq']
known_q={'chatgpt-2026-12-30-wall-II-continuum-joint-witness.json':F(7,10**9),'chatgpt-2026-12-30-wall-II-harmonic-transport-witness.json':F('0.00002208')}
logs=[j['logb'](u/l) for l,u in zip(L,U)]

def audit(path):
 path=Path(path);q=known_q[path.name];D=json.load(open(path));pts=[b0['old'][p[0]] if len(p)==2 else b0['point'](p[:5]) for p in D['points']];W=[F(p[-1]) for p in D['points']];basis=set(D['basis']);err=[q*w if k in basis else F(0) for k,w in enumerate(W)];stats=[];cnt=0
 # empty tuple exact μ=1; nonempty from equality boxes
 for typ,lo,hi in [(('T',()),F(1),F(1))]+[row for row in eq if row[0][0]=='T']:
  ids=typ[1];cc=dict(ids);t1=sum(U[k]*v for k,v in ids);eligible=[k for k in range(len(L)) if t1+U[k]<h]
  if not eligible:continue
  pre=[]
  for (g,n,w,r,z),ww,ee in zip(pts,W,err):
   T=b0['tupleT'](n,ids)
   if T:
    slack=w-r-sum(nn*l for nn,l in zip(n,L));assert slack>=0
    pre.append((n,slack,T*(ww+ee)))
  want={}
  for k in eligible:
   # lower bound μ(1+c/log)(Δ−L log): both factors nonnegative, use upper log.
   lam=logs[k][1];val=(U[k]-L[k])-L[k]*lam;assert val>0
   want[k]=lo*(1+cc.get(k,0)/lam)*val
  for l in range(1,len(eligible)+1):
   for sub in combinations(eligible,l):
    dem=sum(want[k] for k in sub);cap=sum(ww*min(slack,sum(n[k]*(U[k]-L[k]) for k in sub)) for n,slack,ww in pre)
    cnt+=1
    if dem>cap:stats.append((dem-cap,ids,sub,dem,cap))
 print(path.name,'cuts',cnt,'violations',len(stats),flush=True)
 for row in sorted(stats,reverse=True)[:5]:print(*[float(x) if isinstance(x,F) else x for x in row],flush=True)
 if 'harmonic-transport-witness' in path.name:
  assert cnt==409 and len(stats)==42 and max(stats)[0]>F('.00482982116')
 elif 'continuum-joint-witness' in path.name:
  assert cnt==409 and len(stats)==57 and max(stats)[0]>F('.00548581244')
 assert max(stats)[1:3]==((),(4,5,6,7)) and max(stats)[3]>F('.01432520517219')
if __name__=='__main__':
 for path in sys.argv[1:]:audit(path)
