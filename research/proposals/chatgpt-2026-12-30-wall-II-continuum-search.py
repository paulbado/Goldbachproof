from pathlib import Path
from fractions import Fraction as F
import runpy,numpy as np, json,sys,os
from scipy.sparse import vstack
root=Path.cwd()
e=runpy.run_path(str(root/'chatgpt-2026-12-30-wall-II-continuum-monotonic.py'))
s=e['s'];b0=e['b0'];d=e['d']
mode=sys.argv[1] if len(sys.argv)>1 else 'euler'
prev=json.load(open(root/'gold-expanded-cones-split-mid.json'))['points']
initial=[b0['point'](p[:5]) for p in prev];p0=b0['makepts'](250)
rng=np.random.default_rng(202612301811);nmax=12000
if len(p0)>nmax:p0=[p0[i] for i in sorted(rng.choice(len(p0),nmax,replace=False))]
pts=list(dict.fromkeys(initial+b0['old']+p0))
pts=[p for p in pts if b0['valid'](p) and p[3]>=d/80]
cuts=b0['readcuts']()
E,A,aux=b0['matrices'](pts,cuts)
ix={p:i for i,p in enumerate(pts)}
w=np.zeros(len(pts))
for row in prev:
 p=b0['point'](row[:5])
 if p in ix:w[ix[p]]=float(F(row[-1]))
# dynamic jump-set; always include old atoms for the final positivity repair.
old=b0['old'];seen=set(cuts);allth=set()
tar=.00003
for it in range(25):
 pos=[pts[i] for i in np.where(w>1e-10)[0]]
 th=set(p[3]/d for p in pos+old if 0<p[3]/d<=1)|{F(1)}
 if not th<=allth:
  allth |= th
  # Only r coordinate used to extract thresholds; no support statement here.
  spec=e['lo_groups']([(0,(),F(0),dc*d,F(0)) for dc in allth],mode)
  gs=s['mdat'](spec,aux)
  print('active groups',len(gs),'candidate points',len(pts),flush=True)
 worst,cnt,new=s['directions'](w,gs,tar)
 print('iter',it,'worst',worst,'violations',cnt,'cuts',len(cuts),'new',len(new),flush=True)
 if worst>tar*.9:
  json.dump({'mode':mode,'points':[b0['dumppt'](pts[j])+[str(F(round(float(w[j])*10**15),10**15))] for j in np.where(w>1e-12)[0]],'worst':worst},open(root/f'gold-continuum-{mode}-mid.json','w'))
  print('strict lower-cap witness proposed',flush=True);break
 new=sorted(new,key=lambda x:x[0])[:200];new=[(v,c,k) for v,c,k in new if k not in seen]
 if not new:break
 seen.update(k for v,c,k in new);cuts.extend(k for v,c,k in new);A=vstack([A]+[c for v,c,k in new],format='csr')
 sol=b0['LP'](E,A,cuts);print('LP',sol.success,sol.x[-1] if sol.success else sol.message,flush=True)
 if not sol.success or sol.x[-1]<0:break
 w=sol.x[:-1]
