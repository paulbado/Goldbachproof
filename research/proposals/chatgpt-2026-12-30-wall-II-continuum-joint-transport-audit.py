"""Rational transport cuts for marked harmonic capacity.
No probability independence, no new distribution input. The exponential
Taylor enclosure is elementary. Optional audit of an inherited witness."""
from fractions import Fraction as F
from pathlib import Path
import sys,json,runpy
def exp_bounds(x,n=18):
 assert 0<=x<=1
 t=F(1);s=t
 for i in range(1,n+1):
  t=t*x/i;s+=t
 return s,s+(t*x/(n+1))/(1-x/(n+2))
def tangent(m0,h,t0,y,eta):
 # X1 <= (w-t0)/eta. Phi(m) concave, so Phi(m) <= slope*m+intercept.
 # Both constants rounded UP (m>=0).
 assert 0<=m0<=2 and eta>0 and t0<y<h
 el,eu=exp_bounds(m0/2)
 slope=(h-t0-(h-y)*el)/eta
 intercept=(h-y)*(2+(m0-2)*el)/eta
 assert intercept>=0
 return slope,intercept
def transport_cap(m,h,t0,y,eta):
 el,eu=exp_bounds(m/2)
 return ((h-t0)*m-2*(h-y)*(eu-1))/eta,((h-t0)*m-2*(h-y)*(el-1))/eta
def test():
 m=F('.12');h=F('.5');t0=F('.3');y=F('.32');eta=F('.05')
 lo,hi=transport_cap(m,h,t0,y,eta)
 slope,intercept=tangent(m,h,t0,y,eta)
 assert slope*m+intercept==hi
 # exact rational enclosure of the harmonic total: log(10/9)
 z=F(1,19);loglo=2*sum(z**(2*k+1)/F(2*k+1) for k in range(10))
 loghi=loglo+2*z**21/(21*(1-z*z))
 mass_lo=2*loglo
 whole_moment_lo=((h-t0)*mass_lo-2*(y-t0))/eta
 # mass m at w=y with x=.35 meets elementary coarse checks; fails new cut.
 v=m*F('.35')
 assert m<mass_lo and v<=whole_moment_lo and v>hi and F('.35')<=(y-t0)/eta
 assert hi<F('.034777') and v-hi>F('.007223')
 print('mass',float(m),'harmonic total lower',float(mass_lo),'full weighted cap lower',float(whole_moment_lo),
       'mass-aware cap',float(lo),float(hi),'witness moment',float(v),'gap',float(v-hi))
 # For arbitrary m0 and m compare to exact transport upper. The tangent
 # is itself bounded upward, compare against rigorous lower Phi(m).
 for i in range(21):
  for j in range(21):
   mm=F(i,100);m0=F(j,100)
   slope,it=tangent(m0,h,t0,y,eta)
   assert slope*mm+it>=transport_cap(mm,h,t0,y,eta)[0]
 print('441 rational tangent sanity checks')
def audit(path):
 root=Path(__file__).resolve().parent
 j=runpy.run_path(str(root/'chatgpt-2026-12-30-wall-II-continuum-joint.py'))
 b0=j['b0'];d=b0['d'];h=b0['h'];L=b0['L'];wb=b0['wb'];eq=b0['eq'];old=b0['old']
 D=json.load(open(path));pts=[old[x[0]] if len(x)==2 else b0['point'](x[:5]) for x in D['points']]
 W=[F(x[-1]) for x in D['points']];basis=set(D['basis'])
 # Certified correction q<7e-9 from continuum-joint-verify.py.
 assert Path(path).name=="chatgpt-2026-12-30-wall-II-continuum-joint-witness.json"
 q=F(7,10**9)
 errs=[q*w if k in basis else F(0) for k,w in enumerate(W)]
 viol=[];allsl=[];cnt=0
 for lab,lo,hi in eq:
  if lab[0]!='T':continue
  ids=lab[1];t0=sum(L[j]*v for j,v in ids)
  # Preaggregate rational mass and X1 moments by group.
  M=[F(0)]*5;X=[F(0)]*5;E=[F(0)]*5
  for pt,w,er in zip(pts,W,errs):
   g,n,ww,r,z=pt
   if g>=5:continue
   T=b0['tupleT'](n,ids)
   if T:
    M[g]+=T*w;X[g]+=T*w*r/d
  for gl in range(5):
   for gh in range(gl,5):
    y=wb(gh)[1]
    if t0>=y:continue
    m=sum(M[gl:gh+1]);x=sum(X[gl:gh+1])
    m0=min(F(1),m/hi);m0=F((m0*1000)//1,1000)
    slope,intercept=tangent(m0,h,t0,y,d)
    # exact uniform bound on correction of the linear functional
    er=F(0)
    for pt,ew in zip(pts,errs):
     if not ew:continue
     g,n,ww,r,z=pt
     if gl<=g<=gh:er+=ew*b0['tupleT'](n,ids)*abs(r/d-slope)
    val=x-slope*m-intercept*hi
    # Sharpen constant using actual tuple exponent subboxes rather than
    # charging every configuration at the minimum exponent t0.
    ref=F(0);wl=wb(gl)[0]
    for tt,wt in j['refined'](ids):
     ll=max(wl,tt,tt+d*slope)
     if ll>=y:continue
     coef=h-tt-d*slope
     assert coef>0
     ref+=wt*(2/d)*(coef*j['logb']((h-ll)/(h-y))[1]-(y-ll))
    ref=j['up'](ref)
    if ref<intercept*hi:
     vv=x-slope*m-ref
     if vv-er>max(val-er,F(0)):
      print('refined stronger violation',ids,gl,gh,'lambda',float(slope),'gap',float(vv-er))
    allsl.append((val-er,ids,gl,gh,m0));cnt+=1
    if val-er>0:
     viol.append(allsl[-1])
     print('positive certified gap',ids,gl,gh,'m0',m0,'mass',float(m),'moment',float(x),'slope',float(slope),'cap',float(intercept*hi),'correction',float(er),'gap',float(val-er))
 print('audit tangent rows',cnt,'robust violations',len(viol),'max',[(float(v),ids,gl,gh,str(m0)) for v,ids,gl,gh,m0 in sorted(allsl,reverse=True)[:5]])
if __name__=='__main__':
 test()
 if len(sys.argv)>1:audit(sys.argv[1])
