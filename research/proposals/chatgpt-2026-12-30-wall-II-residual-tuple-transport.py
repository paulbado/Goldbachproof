"""Exact residual-log marked transport cuts: use all unselected big marks in the score."""
from fractions import Fraction as F
from pathlib import Path
import runpy,json,sys
from collections import Counter
from math import prod
root=Path(__file__).resolve().parent
j=runpy.run_path(str(root/'chatgpt-2026-12-30-wall-II-continuum-joint.py'))
b0=j['b0'];d=b0['d'];h=b0['h'];L=b0['L'];U=b0['U'];step=d/8;wb=b0['wb'];eq=b0['eq'];old=b0['old']
# q bounds proved by prior exact verifiers, not computed by this script.
known_q={'chatgpt-2026-12-30-wall-II-continuum-joint-witness.json':F(7,10**9),'chatgpt-2026-12-30-wall-II-harmonic-transport-witness.json':F('0.00002208'),'chatgpt-2026-12-30-wall-II-expanded-euler-witness.json':F('.0093')}
from functools import lru_cache
@lru_cache(None)
def residual_cuts():
 out=[]
 for lab,lo,hi in eq:
  if lab[0]!='T':continue
  ids=lab[1];t0=sum(L[k]*v for k,v in ids);on=j['refined'](ids)
  for gl in range(5):
   wl=wb(gl)[0]
   for gh in range(gl,5):
    y=wb(gh)[1]
    if y<=t0:continue
    for f in (F(0),F(1,4),F(1,2),F(3,4),F(7,8)):
     slope=f*(y-t0)/d;cap=F(0)
     for tt,wt in on:
      ll=max(wl,tt,tt+d*slope)
      if ll>=y:continue
      coeff=h-tt-d*slope
      assert coeff>0
      cap+=wt*(2/d)*(coeff*j['logb']((h-ll)/(h-y))[1]-(y-ll))
     out.append((ids,gl,gh,slope,j['up'](cap)))
 return out

def audit_residual(path):
 path=Path(path);q=known_q[path.name];D=json.load(open(path));pts=[old[x[0]] if len(x)==2 else b0['point'](x[:5]) for x in D['points']];W=[F(x[-1]) for x in D['points']];basis=set(D['basis']);err=[q*w if k in basis else F(0) for k,w in enumerate(W)]
 allgap=[];oldbad=0;newbad=0;newstrict=[]
 cache={}
 for ids,gl,gh,slope,cap in residual_cuts():
  if ids not in cache:
   cc=dict(ids);per=[]
   for (g,n,w,r,z),v,e in zip(pts,W,err):
    if g>=5:continue
    t=b0['tupleT'](n,ids)
    if t:
     other=sum((n[k]-cc.get(k,0))*L[k] for k in range(len(L)))
     assert other>=0
     y=(r+other)/d
     assert y>=r/d
     per.append((g,t*v,t*e,r/d,y))
   cache[ids]=per
  pre=cache[ids];mass=F(0);rawx=F(0);rawy=F(0);ex=F(0);ey=F(0)
  for g,v,e,x,y in pre:
   if gl<=g<=gh:
    mass+=v;rawx+=v*x;rawy+=v*y;ex+=e*abs(x-slope);ey+=e*abs(y-slope)
  gapx=rawx-slope*mass-cap-ex;gapy=rawy-slope*mass-cap-ey
  if gapx>0:oldbad+=1
  if gapy>0:newbad+=1
  if gapy>0 and gapx<=0:newstrict.append((gapy,ids,gl,gh,slope,rawx,rawy,mass,cap,ey,gapx))
  allgap.append((gapy,ids,gl,gh,slope,rawx,rawy,mass,cap,ey,gapx))
 print(path.name,'cuts',len(allgap),'old violations',oldbad,'new violations',newbad,'new only',len(newstrict),flush=True)
 def emit(row):
  g,ids,l,u,sl,x,y,m,c,e,oldg=row
  print('gap',float(g),'ids',ids,'interval',l,u,'slope',str(sl),'tiny',float(x),'residual',float(y),'mass',float(m),'cap',float(c),'err',float(e),'old gap',float(oldg),flush=True)
 print('worst total');emit(max(allgap));print('worst new-only');emit(max(newstrict)) if newstrict else None
 if 'harmonic-transport-witness' in path.name:
  assert len(allgap)==2180 and (oldbad,newbad,len(newstrict))==(0,29,29)
  assert max(allgap)[0]>F('.002360641675')
 elif 'continuum-joint-witness' in path.name:
  assert len(allgap)==2180 and (oldbad,newbad,len(newstrict))==(154,162,8)
  assert max(newstrict)[0]>F('.004758446495')
 return newbad

@lru_cache(None)
def tuple_cuts():
 out=[]
 for lab,lo,hi in eq:
  if lab[0]!='T':continue
  ids=lab[1];t0=sum(L[k]*v for k,v in ids);t1=sum(U[k]*v for k,v in ids);order=sum(v for _,v in ids);on=j['refined'](ids)
  if not order:continue
  for gl in range(5):
   wl=wb(gl)[0]
   for gh in range(gl,5):
    y=wb(gh)[1]
    if y<=t0:continue
    for f in (F(0),F(1,4),F(1,2),F(3,4),F(7,8)):
     b=t0+f*(min(t1,y)-t0);cap=F(0); cap2=F(0)
     for tt,wt in on:
      ll=max(wl,tt,b)
      if ll>=y:continue
      tp=min(y,tt+order*step)
      if tp<=b:continue
      # Positive-part t cut and tail indicator t>b (both are valid).
      H=2*j['logb']((h-ll)/(h-y))[1]
      cap+=wt*(tp-b)/d*H
      cap2+=wt*H
     out.append((ids,gl,gh,b,j['up'](cap),j['up'](cap2)))
 return out

def audit_tuple(path):
 path=Path(path);q=known_q[path.name];D=json.load(open(path));pts=[old[x[0]] if len(x)==2 else b0['point'](x[:5]) for x in D['points']];W=[F(x[-1]) for x in D['points']];basis=set(D['basis']);err=[q*w if k in basis else F(0) for k,w in enumerate(W)]
 stats=[];stats2=[];cache={}
 for ids,gl,gh,b,cap,cap2 in tuple_cuts():
  if ids not in cache:
   cc=dict(ids);t0=sum(L[k]*v for k,v in ids);per=[]
   for (g,n,w,r,z),v,e in zip(pts,W,err):
    if g>=5:continue
    t=b0['tupleT'](n,ids)
    if t:
     other=sum((n[k]-cc.get(k,0))*U[k] for k in range(len(U)))
     assert other>=0
     tl=max(t0,w-r-other)
     per.append((g,t*v,t*e,tl))
   cache[ids]=per
  pre=cache[ids];score=F(0);score2=F(0);er=F(0);er2=F(0)
  for g,v,e,tl in pre:
   if gl<=g<=gh:
    x=max(F(0),(tl-b)/d);xi=int(tl>b)
    score+=v*x;er+=e*x;score2+=v*xi;er2+=e*xi
  stats.append((score-cap-er,ids,gl,gh,b,score,cap,er))
  stats2.append((score2-cap2-er2,ids,gl,gh,b,score2,cap2,er2))
 print(path.name,'cuts',len(stats),'positive-part violations',sum(p[0]>0 for p in stats),'tail-indicator violations',sum(p[0]>0 for p in stats2),flush=True)
 for label,ss in [('positive part',stats),('indicator',stats2)]:
  print(label,'worst',*[float(x) if isinstance(x,F) else x for x in max(ss)])
 if 'harmonic-transport-witness' in path.name:
  assert len(stats)==2180 and sum(p[0]>0 for p in stats)==447 and sum(p[0]>0 for p in stats2)==308
  assert max(stats)[0]>F('.06506642952') and max(stats2)[0]>F('.20027087525')
 elif 'continuum-joint-witness' in path.name:
  assert len(stats)==2180 and sum(p[0]>0 for p in stats)==344 and sum(p[0]>0 for p in stats2)==253
  assert max(stats)[0]>F('.07484529743') and max(stats2)[0]>F('.19104219242')

@lru_cache(None)
def refined_lo(ids):
 den=prod(prod(range(1,n+1)) for _,n in ids);out={0:F(1)}
 for k,n in ids:
  for _ in range(n):
   tmp=Counter()
   for t,w in out.items():
    for i in range(8):
     # upper sum endpoint.
     x=L[k]+i*step;y=x+step
     tmp[t+(k+1)*8+i+1]+=w*j['logb'](y/x)[0]
   out=tmp
 return [(t*step,w/den) for t,w in out.items()]
def capH(subcells,wl,wh,R,side):
 ans=F(0)
 for tt,wt in subcells:
  ll=max(wl,tt+R)
  if ll<wh:ans+=wt*2*j['logb']((h-ll)/(h-wh))[side]
 return ans

def audit_htail(path):
 path=Path(path);q=known_q[path.name];D=json.load(open(path));pts=[old[x[0]] if len(x)==2 else b0['point'](x[:5]) for x in D['points']];W=[F(x[-1]) for x in D['points']];basis=set(D['basis']);err=[q*w if k in basis else F(0) for k,w in enumerate(W)]
 cache={};done={};rows=[]
 for ids,gl,gh,slope,cap in residual_cuts():
  if ids not in cache:
   cc=dict(ids);per=[]
   for (g,n,w,rr,z),v,e in zip(pts,W,err):
    if g>=5:continue
    t=b0['tupleT'](n,ids)
    if t:per.append((g,t*v,t*e,rr,rr+sum((n[k]-cc.get(k,0))*L[k] for k in range(len(L)))))
   cache[ids]=per
  pre=[(v,e,x,y) for g,v,e,x,y in cache[ids] if gl<=g<=gh]
  gapx=sum(v*(x/d-slope)+e*abs(x/d-slope) for v,e,x,y in pre)-cap
  gapy=sum(v*(y/d-slope)-e*abs(y/d-slope) for v,e,x,y in pre)-cap
  if gapy<=0 or gapx>0:continue # new row robust fail; old row robust pass outward upper cap
  key=(ids,gl,gh);wl=wb(gl)[0];wh=wb(gh)[1]
  if key not in done:
   jumps=sorted({x for v,e,x,y in pre}|{F(0)})
   hmax=max(sum(v+e for v,e,x,y in pre if x>=R)-capH(refined_lo(ids),wl,wh,R,0) for R in jumps)
   hlower=max(sum(v-e for v,e,x,y in pre if x>=R)-capH(j['refined'](ids),wl,wh,R,1) for R in jumps)
   hmax_out=max(sum(v+e for v,e,x,y in pre if x>=R)-capH(j['refined'](ids),wl,wh,R,1) for R in jumps)
   done[key]=(hmax,hlower,hmax_out,len(jumps))
  hmax,hlower,hmax_out,n=done[key];rows.append((gapy,ids,gl,gh,slope,hmax,hlower,hmax_out,n))
 print(path.name,'strict new rows',len(rows),'new intervals',len(done))
 for row in sorted(rows,reverse=True):print('new gap %.9g ids %s gl %d gh %d slope %s Htail max over lower %.9g robust violation over upper %.9g upper mass vs upper cap %.9g jumps %d'%(float(row[0]),*row[1:5],float(row[5]),float(row[6]),float(row[7]),row[8]))

 if 'harmonic-transport-witness' in path.name:
  assert any(row[0]>F('.00017481633') and row[1:5]==(((0,2),(1,1)),4,4,F(721,240)) and row[5]<-F('.00146024418') and row[-1]==4 for row in rows)
 elif 'continuum-joint-witness' in path.name:
  assert any(row[0]>F('.00246140080') and row[1:5]==(((0,2),(1,1)),4,4,F(103,40)) and row[5]<-F('.00082657276') and row[-1]==4 for row in rows)
if __name__=='__main__':
 for path in sys.argv[1:]:
  audit_residual(path)
  audit_tuple(path)
  audit_htail(path)
