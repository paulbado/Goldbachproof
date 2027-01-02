"""Continuum-optimal mixed Gram and weighted first-moment outer pattern relaxation at K=5/3.
All eligible factorial count and tiny-prime log moments are matched EXACTLY
in coarse bins by rational interval correction of a sparse LP witness.
Other rows are outer completion/support bounds. Not continuum feasibility.
"""
import numpy as np
from scipy.optimize import linprog
from scipy.linalg import qr
from scipy.sparse import csr_matrix,vstack,hstack
from fractions import Fraction as F
from itertools import combinations_with_replacement
from math import comb,prod
from collections import Counter
from functools import lru_cache
import sys, os, json, runpy
from pathlib import Path
K=F(5,3); h=F(1,2); a=K-F('1.414'); b=K-F('1.295')
density=F(1000000,138159); A=F(1000,1161); C=1-A
@lru_cache(None)
def logb(r,n=24):
 assert r>=1
 z=(r-1)/(r+1)
 if r>2:
  l,u=logb(r/2,n);ll,uu=logb(F(2),n);return l+ll,u+uu
 v=2*sum((z**(2*i+1)/F(2*i+1) for i in range(n)),F(0))
 return v,v+2*z**(2*n+1)/((2*n+1)*(1-z*z))

# Certified degree-three library: 70d0cf1/0c46b48, rounded upward again.
LIB = [('21/20', 953479577), ('11/10', 848323529), ('23/20', 768686175), ('6/5', 726423527), ('5/4', 696270290), ('13/10', 671122174), ('27/20', 649351534), ('7/5', 630074314), ('29/20', 612647313), ('3/2', 596673682), ('31/20', 581834165), ('8/5', 567931072), ('33/20', 554801384), ('17/10', 542356805), ('7/4', 530518214), ('9/5', 519244140), ('37/20', 508489376), ('19/10', 498234275), ('39/20', 488453225), ('2', 479139237), ('21/10', 461695888), ('11/5', 446144097), ('23/10', 432046830), ('12/5', 419090481), ('5/2', 407065685), ('13/5', 395853389), ('27/10', 385337142), ('14/5', 375451187), ('29/10', 366135623), ('3', 357334870), ('13/4', 338699949), ('7/2', 320795760), ('15/4', 305296544), ('4', 291048014), ('5', 248010456), ('6', 221423210), ('8', 186604733), ('10', 164275127)]
LIB = [(F(r),F(v,10**9)) for r,v in LIB]
@lru_cache(None)
def uppercap(t,y):
 # For a tuple at exact t, selected rows with w<=y have residual budget y-t.
 if t>=y:return F(0)
 R=(h-t)/(2*(y-t))
 if R<=1:return F(1)
 gl,gu=[1+x for x in logb(R)]
 ml,mu=logb(min(F(2),R))
 f=1/gl-ml**2/(gu**2*(mu**2+4*mu+2))
 return min([f]+[v for rr,v in LIB if rr<R])
def upgrid(x,scale=10**15):
 z=x*scale
 return F(-(-z.numerator//z.denominator),scale)
@lru_cache(None)
def local_cap(t,wl,wh):
 if t>=wh:return F(0)
 x=max(t,wl)
 return upgrid(min(uppercap(t,wh),2*logb((h-x)/(h-wh))[1]))
@lru_cache(None)
def gap_mom(t0,t1,y,eta,order):
 # The strict margin keeps all moduli genuinely below BV.
 # order additional distinct tiny primes in the expansion.
 if t0>=y:return (F(0),F(0),F(0),F(0))
 A=y-t0; B=(h-t1-order*eta)/2-eta/1000
 if B<=A:return (F(1),F(1),F(0),F(0))
 gl,gu=[1+x for x in logb(B/A)]
 cl,ch=1/gu,1/gl
 A1=min(eta,A);B1=min(eta,B)
 j1=(B1-A1)/eta;j2=(B1*B1-A1*A1)/(2*eta*eta)
 assert 0<=j1<=1 and 0<=j2<=F(1,2)
 return cl,ch,j1,j2
@lru_cache(None)
def weighted_cap(t0,t1,wl,y,eta):
 if t0>=y:return F(0)
 # Product budget and local harmonic/polynomial count cap.
 ans=(y-t0)/eta*local_cap(t0,wl,y)
 if t1+eta<h:
  cl,ch,j1,j2=gap_mom(t0,t1,y,eta,1)
  # Minimize E[X(1-lambda Z)^2]. Lambda = E(XZ)/E(XZ^2).
  # Recover log gap interval from cl,ch.
  lo,hi=1/ch-1,1/cl-1
  den=hi*hi+hi+j1*(2*hi+1)
  f=F(1) if den==0 else 1-(lo+j1)**2/den
  ans=min(ans,f)
 return upgrid(ans)
def mom_rhs(t0,t1,y,eta,a0):
 cl,ch,j1,j2=gap_mom(t0,t1,y,eta,2)
 coeff=2*j1*j1-j2+2*a0*j1
 return upgrid((F(1,2)+a0*a0)*ch+coeff*(ch*ch if coeff>=0 else cl*cl))
def mom_rhs_opt(t0,t1,y,eta,a0):
 # Optimize the linear gap-square coefficient specifically for the
 # nonnegative weight U=(X-1-a0)^2, not only for count.
 cl,ch,j1,j2=gap_mom(t0,t1,y,eta,2)
 if not cl:return F(0)
 lo,hi=1/ch-1,1/cl-1
 u=F(1,2)+a0*a0
 J=j2-2*a0*j1
 alo=max(F(0),u*lo+J)
 bup=u*(hi*hi+hi)+(2*(hi if J>=0 else lo)+1)*J+2*j1*j1
 f=u if bup<=0 else u-alo*alo/bup
 return min(mom_rhs(t0,t1,y,eta,a0),upgrid(f))
def mom_mid(t0,t1,y,eta):
 cl,ch,j1,j2=gap_mom(t0,t1,y,eta,2)
 c=(cl+ch)/2
 return float(c),float(-j1*c*c),float(c/2+(2*j1*j1-j2)*c*c)
def down(x,scale=10**15):return F(x.numerator*scale//x.denominator,scale)
def up(x,scale=10**15):return -down(-x,scale)
def invmat(A):
 n=len(A);T=[list(row)+[F(i==j) for j in range(n)] for i,row in enumerate(A)]
 for j in range(n):
  # Positive definite C has positive pivots, by Sylvester's criterion.
  p=T[j][j];assert p>0, ('nonpositive pivot',j,p)
  T[j]=[x/p for x in T[j]]
  for i in range(n):
   if i!=j:
    p=T[i][j]
    if p:T[i]=[u-p*v for u,v in zip(T[i],T[j])]
 return [r[n:] for r in T]
def schur(M):
 C=[row[2:] for row in M[2:]];B=[row[2:] for row in M[:2]]
 I=invmat(C);D=[[sum(x*y for x,y in zip(row,col)) for col in zip(*I)] for row in B]
 return [[M[i][j]-sum(x*y for x,y in zip(D[i],B[j])) for j in range(2)] for i in range(2)]
def matgram(lam,j1,j2):
 n=2+2*len(lam);M=[[F(0) for i in range(n)] for j in range(n)]
 M[0][0]=F(1);M[1][1]=F(1,2)
 for i,(l,p,q) in enumerate(zip(lam,j1,j2)):
  B=[[l,p],[p,l/2+q]]
  for u in range(2):
   for v in range(2):M[u][2+2*i+v]=M[2+2*i+v][u]=B[u][v]
  for j,(r,s,t) in enumerate(zip(lam,j1,j2)):
   D=[[l*r,p*r+l*s],[p*r+l*s,l*r/2+q*r+l*t+2*p*s]]
   for u in range(2):
    for v in range(2):M[2+2*i+u][2+2*j+v]=D[u][v]+(B[u][v] if i==j else 0)
 return M
@lru_cache(None)
def matrix_bound(t0,t1,y,eta,multi=True):
 # Lower and upper Loewner enclosures, no midpoint assertion.
 if t0>=y:return (F(0),F(0),F(0)),(F(0),F(0),F(0))
 A=y-t0;B=(h-t1-2*eta)/2-eta/1000
 if B<=A:return (F(1),F(0),F(1,2)),(F(1),F(0),F(1,2))
 ends=[A,B]
 if multi and A<eta:
  ov=min(B,eta)
  ends=sorted(set(ends+[ov,(A+ov)/2]))
 lo=[];hi=[];j1=[];j2=[]
 for a0,b0 in zip(ends,ends[1:]):
  l,u=logb(b0/a0);lo.append(down(l,10**19));hi.append(up(u,10**19))
  aa,bb=min(eta,a0),min(eta,b0)
  j1.append((bb-aa)/eta);j2.append((bb*bb-aa*aa)/(2*eta*eta))
 Mlo=matgram(lo,j1,j2);Mhi=matgram(hi,j1,j2)
 n=len(Mlo);M=[[down((l+u)/2,10**18) for l,u in zip(x,y)] for x,y in zip(Mlo,Mhi)]
 er=max(max(abs(z-l),abs(z-u)) for row,lrow,urow in zip(M,Mlo,Mhi) for z,l,u in zip(row,lrow,urow))
 # Every actual Gram entry lies in [Mlo,Mhi]; n*er I controls operator norm.
 try:
  vv=[]
  for s in [-1,1]:
   MM=[[z+(s*n*er if i==j else 0) for j,z in enumerate(row)] for i,row in enumerate(M)]
   R=schur(MM)
   assert R[0][1]==R[1][0]
   # Outward PSD rounding: entry errors <1e-15, +/-2e-15 I.
   vv.append((down(R[0][0])+s*F(2,10**15),down(R[0][1]),down(R[1][1])+s*F(2,10**15)))
  # upper uses same floor with +2e-15 shift (enough).
  return tuple(vv)
 except AssertionError:
  # Fail rather than silently dropping the stronger partition.
  raise
# Closed-form continuum optimum of comment 8219609702 / Addendum 16.
# R00=c(1+H(s-k))/(1+H M22), R01=-cj/(1+H M22),
# R11=M22/(1+H M22), H=(lambda-j^2/(s+k))/s.
# All positive factors bounded outward; no subtraction of nearly equal
# Schur entries. Only log has analytic uncertainty.
@lru_cache(None)
def continuum_bound(t0,t1,y,eta,multi=True):
 if t0>=y:return (F(0),F(0),F(0)),(F(0),F(0),F(0))
 A=y-t0; B=(h-t1-2*eta)/2-eta/1000
 if B<=A:return (F(1),F(0),F(1,2)),(F(1),F(0),F(1,2))
 l,u=logb(B/A)
 l,u=down(l,10**22),up(u,10**22)
 al,be=min(A,eta),min(B,eta)
 j=(be-al)/eta;k=(be*be-al*al)/(2*eta*eta);s=F(1,2)
 hl,hu=(l-j*j/(s+k))/s,(u-j*j/(s+k))/s
 assert hl>=0 and 0<=k<=s
 cl,cu=1/(1+u),1/(1+l)
 ml,mu=cl*j*j+s-k,cu*j*j+s-k
 dl,du=1+hl*ml,1+hu*mu
 lo=(cl*(1+hl*(s-k))/du,-cu*j/dl,ml/du)
 hi=(cu*(1+hu*(s-k))/dl,-cl*j/du,mu/dl)
 mid=tuple(down((x+y)/2,10**18) for x,y in zip(lo,hi))
 e=max(max(abs(x-z),abs(y-z)) for x,y,z in zip(lo,hi,mid))
 # symmetric 2-by-2 entrywise error <= e gives norm <=2e
 out=[]
 for sg in (-1,1):
  r=(mid[0]+sg*2*e,mid[1],mid[2]+sg*2*e)
  out.append((down(r[0])+sg*F(2,10**15),down(r[1]),down(r[2])+sg*F(2,10**15)))
 return tuple(out)

@lru_cache(None)
def weighted_continuum(t0,t1,wl,y,eta,lower=True):
 # Minimize E[X(1-sum f)^2], X=1+I(rho), f supported on gap.
 # H1=lambda+j+j^2/(1-u), u=int_G rho^2/(1+rho).
 # Use a *lower* bound for cap to certify FEASIBILITY only. The old
 # product/count upper cap is retained and minimum taken. The upper
 # endpoint is separately available for strict local comparisons.
 if t0>=y:return F(0)
 A=y-t0;B=(h-t1-eta)/2-eta/1000
 old=(y-t0)/eta*local_cap(t0,wl,y)
 if t1+eta>=h or B<=A:return min(old,F(1)) if t1+eta<h else old
 ll,lu=logb(B/A);al,be=min(A,eta),min(B,eta)
 j=(be-al)/eta
 ql,qu=logb((eta+be)/(eta+al))
 ul,uu=j-qu,j-ql
 assert 0<=uu<1
 ul=max(ul,F(0))
 hl=ll+j+j*j/(1-ul);hu=lu+j+j*j/(1-uu)
 r=1/(1+(hu if lower else hl))
 return min(old,down(r) if lower else upgrid(r))

def optimal_examples():
 from random import Random
 rng=Random(2026123012)
 def psd(r):return r[0]>=0 and r[2]>=0 and r[0]*r[2]>=r[1]*r[1]
 strict=0;coverage=0;maxgain=F(0);best=None
 for i in range(200):
  eta=F(rng.randrange(20,51),1000);t0=F(rng.randrange(200,341),1000)
  t1=t0+F(1,1000);y=t0+F(rng.randrange(1,71),1000)
  if t1+2*eta>=h or not a<=y<=b:continue
  lo,hi=continuum_bound(t0,t1,y,eta)
  oldlo,oldhi=matrix_bound(t0,t1,y,eta,True)
  # A strict positive lower proof is possible if intervals do not touch.
  d=tuple(x-y for x,y in zip(oldlo,hi))
  if psd(d):strict+=1
  coverage+=1
  r=weighted_continuum(t0,t1,a,y,eta,False)
  old=weighted_cap(t0,t1,a,y,eta)
  # A difference between two upper bounds alone does not prove strict
  # optimal improvement; a separate exact constant-weight formula below.
  if old-r>maxgain:maxgain=old-r;best=(eta,t0,t1,y,old,r)
 print('random boxes',coverage,'strict PSD certified',strict,'max difference old/new upper caps',float(maxgain),best,flush=True)
 eta=F('.04');t0=F('.300');t1=F('.301');y=F('.320')
 lo,hi=continuum_bound(t0,t1,y,eta)
 assert hi[0]<F('.41250') and lo[0]>F('.41249')
 # For first-moment local separation, compute both mathematical caps,
 # rather than comparing two outward upper bounds.
 A0=y-t0;B0=(h-t1-eta)/2-eta/1000
 ll,lu=logb(B0/A0);al,be=min(A0,eta),min(B0,eta);j=(be-al)/eta
 ql,qu=logb((eta+be)/(eta+al));u0=j-qu;u1=j-ql
 Hlo=ll+j+j*j/(1-max(u0,F(0)))
 Hhi=lu+j+j*j/(1-u1)
 newlo,newhi=1/(1+Hhi),1/(1+Hlo)
 # constant mark optimum: squared norm with f=beta.
 oldlo=1-(lu+j)**2/(ll*ll+ll+j*(2*ll+1))
 oldhi=1-(ll+j)**2/(lu*lu+lu+j*(2*lu+1))
 assert oldlo>newhi
 print('continuum local R enclosure',list(map(float,lo)),list(map(float,hi)),flush=True)
 print('one-tiny weighted constant optimum',float(oldlo),float(oldhi),'continuum optimum',float(newlo),float(newhi),'cert gain',float(oldlo-newhi),flush=True)

def exact_weighted_toy():
 # Three independent Poisson categories; two in gap, one tiny outside.
 # EX=1 exactly, so the model identity can be verified by rational moments.
 import sympy as sp
 from sympy.functions.combinatorial.numbers import stirling
 p=sp.symbols('p0:3');lam=list(map(F,['1/2','2/3','1']))
 rho=list(map(F,['1/2','3/4','1/4']))
 def ev(expr):
  out=F(0)
  for ex,co in sp.Poly(sp.expand(expr),*p).terms():
   z=F(co)
   for n,l in zip(ex,lam):
    z*=sum(F(stirling(n,k,kind=2))*l**k for k in range(n+1))
   out+=z
  return out
 X=sum(w*z for w,z in zip(rho,p));assert ev(X)==1
 L=sum(lam[:2]);j=sum(l*r for l,r in zip(lam[:2],rho[:2]))
 U=sum(l*r*r/(1+r) for l,r in zip(lam[:2],rho[:2]))
 H=L+j+j*j/(1-U);cap=1/(1+H)
 f=[cap*(1+j*r/((1-U)*(1+r))) for r in rho[:2]]
 Q=1-sum(z*v for z,v in zip(p,f))
 assert ev(X*Q*Q)==cap and all(ev(X*Q*z)==0 for z in p[:2])
 print('exact weighted optimal toy cap',cap,flush=True)

def second_example():
 eta=F('.04');t=F('.300');t1=F('.301');y=F('.320')
 lo,hi=continuum_bound(t,t1,y,eta)
 m=F('.209');D=F('-.188518');Ylo=F(-1);Yhi=(y-t1)/eta-1
 # The endpoint mixture is a legitimate abstract selected moment matrix;
 # its log budget works even at the upper endpoint of the tuple box.
 xhi=(D-Ylo*m)/(Yhi-Ylo);xlo=m-xhi
 assert xhi>=0 and xlo>=0
 e=xlo*Ylo**2+xhi*Yhi**2
 assert m<=local_cap(t,a,y) and 0<=D+m<=weighted_continuum(t,t1,a,y,eta)
 old=lo[2]-D*D/m-(lo[1]-D)**2/(lo[0]-m)
 new=hi[2]-e-(hi[1]-D)**2/(hi[0]-m)
 assert old>F('.00415') and new<F('-.0035')
 print('full second local separation M,D,E,old slack,new slack',*(float(x) for x in [m,D,e,old,new]),flush=True)

def multi_example():
 # Strict separation of local single-gap mixed cone and multigap mixed cone,
 # also retaining the prior pointwise count, product and tiny-log bounds.
 eta=F('.04');t0=F('.300');t1=F('.301');y=F('.320')
 lo,_=matrix_bound(t0,t1,y,eta,False);_,hi=matrix_bound(t0,t1,y,eta,True)
 M=F('.194');D=F('-.18885147')
 def slack(r):
  c,d,v=r;assert 0<M<c
  return v-D*D/M-(d-D)**2/(c-M)
 assert slack(lo)>F('.01177') and slack(hi)<F('-.00871')
 assert M<local_cap(t0,a,y)
 assert 0<=D+M<=min((y-t0)/eta*M,weighted_cap(t0,t1,a,y,eta))
 assert F(1,2)-D*D/M-D*D/(1-M)>0
 print('single-gap lower / split upper',list(map(float,lo)),list(map(float,hi)),flush=True)
 print('strict local cone separation: M,D',float(M),float(D),
       'single lower slack',float(slack(lo)),'split upper slack',float(slack(hi)),flush=True)
 # Verify all mixed Gram blocks exactly via raw formal Poisson moments on
 # five elementary categories. Tiny-only category belongs to no Z_i.
 import sympy as sp
 from sympy.functions.combinatorial.numbers import stirling
 vv=sp.symbols('a:e')
 means=list(map(F,['2/3','3/5','1/2','4/7','5/9']))
 weights=list(map(F,['1/3','0','2/3','0','3/4']))
 def ev(p):
  p=sp.Poly(sp.expand(p),*vv);res=F(0)
  for ex,co in p.terms():
   val=F(co)
   for j,m in zip(ex,means):
    val*=sum(F(stirling(j,k,kind=2))*m**k for k in range(j+1))
   res+=val
  return res
 X=sum(w*z for w,z in zip(weights,vv))
 Y=X-sum(w*m for w,m in zip(weights,means))
 V=sum(w*w*m for w,m in zip(weights,means))
 Z=[vv[0]+vv[1],vv[2]+vv[3]]
 lam=[sum(means[2*i:2*i+2]) for i in range(2)]
 j1=[sum(weights[k]*means[k] for k in range(2*i,2*i+2)) for i in range(2)]
 j2=[sum(weights[k]**2*means[k] for k in range(2*i,2*i+2)) for i in range(2)]
 G=matgram(lam,j1,j2)
 # matgram uses variance 1/2. In the toy V differs; replace precisely the
 # occurrences of 1/2, leaving all marked shifts unchanged.
 diff=V-F(1,2);f=[1,Y]+[v for q in Z for v in [q,Y*q]]
 for i in range(3):
  for j in range(3):
   fac=1 if i==j==0 else (lam[max(i,j)-1] if min(i,j)==0 else lam[i-1]*lam[j-1]+(lam[i-1] if i==j else 0))
   G[2*i+1][2*j+1]+=diff*fac
 assert all(ev(f[i]*f[j])==G[i][j] for i in range(6) for j in range(6))
 print('all 36 formal Poisson Gram entries verified exactly',flush=True)

def example_check():
 d=F(1,24);step=d/8
 def example(j,gl,gh):
  l=(j+1)*d;u=l+d;wl=a+(b-a)*gl/5;wh=a+(b-a)*(gh+1)/5
  wt=[upgrid(logb((l+(i+1)*step)/(l+i*step))[1]) for i in range(8)]
  val=upgrid(sum(v*local_cap(l+i*step,wl,wh) for i,v in enumerate(wt)))
  old=upgrid(2*logb((h-max(l,wl))/(h-wh))[1]*logb(u/l)[1])
  harm=upgrid(sum((v*2*logb((h-max(l+i*step,wl))/(h-wh))[1]
    for i,v in enumerate(wt) if l+i*step<wh),F(0)))
  return old,harm,val
 old,harm,new=example(6,1,1)
 assert new<F('.002078') and old>F('.011258')
 print('conditional bin example old/refined harmonic/new',*(float(t) for t in (old,harm,new)),flush=True)
 old,harm,new=example(5,0,3)
 assert new<F('.095748') and harm>F('.129641')
 print('nontrivial square example old/refined harmonic/new',*(float(t) for t in (old,harm,new)),flush=True)
 # Test the exact integrated CDF identity on rational finite measures
 # (independently of all prime distribution claims).
 import random
 rng=random.Random(2026123009)
 for _ in range(100):
  loc=[a+(b-a)*F(rng.randrange(101),100) for i in range(50)]
  v=[F(rng.randrange(1,30),1000) for _ in loc]
  ends=sorted(set([a,b]+loc))
  direct=sum(x*(b-z) for x,z in zip(v,loc))
  integrated=sum((hi-lo)*sum(x for x,z in zip(v,loc) if z<=lo)
       for lo,hi in zip(ends,ends[1:]))
  assert direct==integrated
 print('exact finite stop-loss identities checked',100,flush=True)
def tiny_check():
 # Exact toy formal Poisson counts Z_overlap, Z_gap_outside, Z_tiny_outside
 # with constant tiny weights 1/3 and 2/3. Check Palm formulas directly via
 # expanding raw polynomial moments; not an arithmetic model.
 import sympy as sp
 x,y,z=sp.symbols('x y z')
 means=[F(2,3),F(3,5),F(1,2)]
 from sympy.functions.combinatorial.numbers import stirling
 def ev(p):
  p=sp.Poly(sp.expand(p),x,y,z);res=F(0)
  for ex,coef in p.terms():
   val=F(coef)
   for j,m in zip(ex,means):
    val*=sum(F(stirling(j,k,kind=2))*m**k for k in range(j+1))
   res+=val
  return res
 X=F(1,3)*x+F(2,3)*z
 lam=means[0]+means[1];G=1+lam;c=1/G;Z=x+y;Q=1-Z/G
 mu=means[0]/3+2*means[2]/3
 J1=means[0]/3;J2=means[0]/9;V=means[0]/9+4*means[2]/9
 assert ev(Q**2)==c
 assert ev(X*Q**2)==mu*c-J1*c*c
 assert ev(X**2*Q**2)==(mu*mu+V)*c-(J2+2*J1*(mu-J1))*c*c
 for aa in map(F,['-1','-.5','0','1','2']):
  U=(X-mu-aa)**2;u0=V+aa*aa;J=J2-2*aa*J1
  assert ev(U*Z)==lam*u0+J
  assert ev(U*Z**2)==(lam*lam+lam)*u0+(2*lam+1)*J+2*J1*J1

 # example at eps=1/24, t0=.29, t1=.295, y=.31
 eta=F(1,24);t0=F('.29');t1=F('.295');yy=F('.31')
 cl,ch,j1,j2=gap_mom(t0,t1,yy,eta,2)
 assert j1>0
 print('overlap tiny example norm',float(ch),'J1',float(j1),'first moment',float(ch-j1*cl*cl),
       'weighted optimized',float(weighted_cap(t0,t1,F('.25'),yy,eta)),flush=True)
 # Strict separation from old pointwise count and plain-Q=1 variance
 # bounds for an abstract normalized local pair (not a full LP witness).
 t0=F(1,4);t1=t0+F(1,240);yy=F('.29')
 M=F(8,25);Z=F(0);D=Z-M
 assert M<local_cap(t0,a,yy) and Z<=weighted_cap(t0,t1,a,yy,eta)
 assert D*D/(M*(1-M))<F(1,2)
 assert Z<=(yy-t0)*M/eta
 rhs=mom_rhs(t0,t1,yy,eta,F(1))
 lhs=-4*D
 assert lhs-rhs>F('.38')
 print('strict overlap affine separation lhs',float(lhs),'rhs upper',float(rhs),'gap lower',float(lhs-rhs),flush=True)
 t0=F('.23');t1=t0+F(1,240);yy=F('.31')
 raw=min(F(1),(yy-t0)/eta*local_cap(t0,a,yy))
 w=weighted_cap(t0,t1,a,yy,eta)
 assert raw==1 and w<F('.748031')
 print('weighted first moment example prior cap',float(raw),'new cap',float(w),flush=True)
 t0=F('.30');t1=t0+F(1,240);yy=F('.305');a0=F(-1,2)
 old=mom_rhs(t0,t1,yy,eta,a0);new=mom_rhs_opt(t0,t1,yy,eta,a0)
 assert old>F('.23437') and new<F('.105745')
 print('optimized variance RHS example count-opt upper',float(old),'weight-opt upper',float(new),flush=True)

 print('exact formal Poisson overlap identity verified',flush=True)
def patterns(k,cap):
 n=[0]*k
 def rec(j,left):
  if j<0:
   yield tuple(n);return
  u=j+1
  for x in range(left//u+1):
   n[j]=x;yield from rec(j-1,left-x*u)
 yield from rec(k-1,cap)
# New: conditional tiny-log CDF via disjoint count categories.
CUTS=tuple(map(F,('1/20','1/10','1/5','2/5','4/5')))
def poslog(x):
 return up(logb(x)[1],10**18) if x>1 else F(0)
def zcap(lam,k):
 # Best Poisson insertion square at count zero: reciprocal truncated exp.
 terms=F(1);tot=terms
 for j in range(1,k+1):
  terms=terms*lam/j;tot+=terms
 return 1/tot
def selbergcdf(t0,t1,d,delta,y=None):
 # Entire known forbidden union, strict level limit L=(h-t1)/2.
 # G_L <= G_all for every L'<L and every subset, so 1/G_all
 # is a lower bound on ALL these Selberg caps. Used only for compatibility.
 L=(h-t1)/2
 if L<=0:return F(1)
 lo=delta*d
 ints=[]
 if min(d,L)>lo:ints.append((lo,min(d,L)))
 if y is not None and y>t0 and L>y-t0:ints.append((y-t0,L))
 merged=[]
 for a0,b0 in sorted(ints):
  if merged and a0<=merged[-1][1]:
   merged[-1]=(merged[-1][0],max(b0,merged[-1][1]))
  else:merged.append((a0,b0))
 return prod(a0/b0 for a0,b0 in merged)
@lru_cache(None)
def tinycdf(t0,t1,d,delta,y=None):
 # Lower enclosure for the witness check ONLY; no infeasibility claim.
 # Intervals are disjoint from the tuple; tiny primes have exponent <=d.
 if y is not None and t0>=y:return F(0)
 cap=selbergcdf(t0,t1,d,delta,y)
 for k in range(1,int(h/(2*d))+1):
  if t1+2*k*d>=h:break
  lam=poslog(1/delta)
  cap=min(cap,zcap(lam,k))
  if y is None:continue
  a0=y-t0
  for l in range(1,4):
   b0=(h-t1-2*k*d)/(2*l)-d/1000
   if b0<=a0:continue
   # Tiny union: (delta*d,d] plus gap segment below delta*d.
   lt=lam+poslog(min(delta*d,b0)/a0)
   lg=poslog(b0/max(a0,d))
   cap=min(cap,zcap(lt,k)*zcap(lg,l))
 return down(cap)
def selberg_toy():
 # Exact finite insertion norm and coefficient bound over a downward-closed
 # subset family, independent rational Bernoulli toy only.
 from itertools import product
 exps=list(map(F,['.03','.07','.08','.12']))
 g=list(map(F,['1/5','1/7','1/9','1/11']));L=F('.15')
 D=[tuple(i for i,b in enumerate(bits) if b) for bits in product((0,1),repeat=4)]
 fam=[d for d in D if sum(exps[i] for i in d)<=L]
 G=sum(prod(g[i]/(1-g[i]) for i in d) for d in fam)
 def Q(bits):return sum(prod((g[i]-bits[i])/(1-g[i]) for i in d) for d in fam)/G
 assert Q((0,0,0,0))==1
 norm=sum(Q(bits)**2*prod(g[i] if b else 1-g[i] for i,b in enumerate(bits))
           for bits in product((0,1),repeat=4))
 assert norm==1/G
 for e in fam:
  coeff=prod(1/(1-g[i]) for i in e)*sum(prod(g[i]/(1-g[i]) for i in d if i not in e)
             for d in fam if set(e)<=set(d))/G
  assert 0<=coeff<=1
 print('exact Selberg toy',len(fam),'basis terms; norm',str(norm),flush=True)
def tinycdf_example():
 d=F('.04');t0=F('.300');t1=F('.301');y=F('.350');delta=F('.10');mass=F('.20')
 x=delta;Y=[x-1,x*x-F(1,2)]
 # A genuine rank-one local witness in the two-observable Hilbert cone.
 C=[[F(1,i+j) for j in (1,2)] for i in (1,2)]
 Ci=invmat(C)
 lhs=mass*(1+sum(Y[i]*Ci[i][j]*Y[j] for i in range(2) for j in range(2)))
 b0=(h-t1-2*d)/2-d/1000
 # lower c for checking old cone
 c=1/(1+logb(b0/(y-t0))[1])
 assert lhs<c
 oldcount=local_cap(t0,F('.325'),y)
 oldfirst=weighted_continuum(t0,t1,F('.325'),y,d)
 assert mass<oldcount and mass*x<oldfirst
 # upper enclosure of new pure degree-2 bound, which this local measure violates.
 lam=logb(1/delta)[0];newupper=zcap(lam,2)
 assert t1+4*d<h and newupper<mass
 print('CDF local old J2 cap',float(c/(lhs/mass)),'old count',float(oldcount),'old first',float(oldfirst),
       'new pure k2 upper',float(newupper),'separation',float(mass-newupper),flush=True)
 for dc in (F('.1'),F('.01'),F('.001')):
  print('CDF',str(dc),'Charlier k2',float(zcap(logb(1/dc)[0],2)),
        'FULL Euler reciprocal pure LOWER cap',float(selbergcdf(t0,t1,d,dc)),
        'FULL Euler reciprocal selected LOWER cap',float(selbergcdf(t0,t1,d,dc,y)),flush=True)

# Joint tiny-log Hilbert coordinates: x=sum rho, z=sum rho^2.
# Every listed z is attained by a finite partition of x in (0,1].
def tiny_z(x):
  n=-(-x.numerator//x.denominator)
  m=x.numerator//x.denominator
  return sorted(set([x*x/(n*j) for j in (1,2,4,8)]+[F(m)+(x-m)**2]))
# Prefix adapted raw Gram, use lower mass and lower scalar to certify
# compatibility. No entrywise approximation of the PSD matrix.
HG_MODE=os.environ.get('GOLD_HG_MODE','count')
if HG_MODE=='grid':
 GRID=runpy.run_path(str(Path(__file__).resolve().parent/'chatgpt-2026-12-30-wall-II-denominator-grid.py'))
@lru_cache(None)
def gapscalar(A0,B0):
 if B0<=A0:return F(1)
 if HG_MODE=='count':return 1/(1+up(logb(B0/A0)[1],10**18))
 if HG_MODE=='euler':return A0/B0
 if HG_MODE=='grid':
  # Upper enclosure of limiting denominator yields conservative lower cap.
  return 1/GRID['denom'](F(1),[(A0/B0,F(1))],64)[1]
 raise ValueError(HG_MODE)
@lru_cache(None)
def hgram(t0,t1,yy,d):
  if t0>=yy:return (F(0),)*6
  A0=yy-t0;a0=min(d,A0);b0=a0/d
  if t1+2*a0>=h:return None
  B0=(h-t1-2*a0)/2-(d/1000 if HG_MODE=='count' else 0)
  c=gapscalar(A0,B0)
  return tuple(c*z for z in (F(1),b0,b0*b0/2,3*b0*b0/2,5*b0**3/6,b0**4/2))
def m6(v):
  a,b,c,d,e,f=v
  return [[a,b,c],[b,d,e],[c,e,f]]
def q6(v,u):
  a,b,c,d,e,f=v;x,y,z=u
  return a*x*x+2*b*x*y+2*c*x*z+d*y*y+2*e*y*z+f*z*z
def minors(v):
  a,b,c,d,e,f=v
  return [a,d,f,a*d-b*b,a*f-c*c,d*f-e*e,a*d*f+2*b*c*e-a*e*e-d*c*c-f*b*b]
def run(eps,nbw=5,refine=8,stop_steps=8,complement_sample=0,rounds=6,optimize_rhs=True,margin_mode=True,tight=F(1,1000),full_second=False):
 d=F(eps); q=h/d;assert q.denominator==1
 k=int(q)-1; L=[d*(j+1) for j in range(k)]; U=[l+d for l in L]
 logs=[logb(u/l) for l,u in zip(L,U)]
 def wb(g):return (K,K) if g==nbw else (a+(b-a)*g/nbw,a+(b-a)*(g+1)/nbw)
 # convex hull of polygon {(w,r): wl<=w<=wh, r>=0, minsum<=w-r<=maxsum}.
 pts=[] # group, multiplicities, total log w, tiny log R
 for g in range(nbw+1):
  wl,wh=wb(g)
  for n in patterns(k,int(wh/d)):
   mn=sum(x*l for x,l in zip(n,L));mx=sum(x*u for x,u in zip(n,U))
   for w in sorted(set([max(wl,mn),wh]+([mx] if max(wl,mn)<mx<wh else []))):
    rlo=max(F(0),w-mx);rhi=w-mn
    if rlo>rhi:continue
    pts.append((g,n,w,rlo))
    if rhi>rlo:pts.append((g,n,w,rhi))
    if full_second:
     for v in (d/40,)+tuple(d*c for c in CUTS)+(d/2,d,3*d/2,2*d,3*d,4*d):
      if rlo<v<rhi:pts.append((g,n,w,v))
 pts=[pt for pt in pts if pt[3]>0]
 print('eps',eps,'S bands',nbw,'full variables',len(pts),flush=True)
 fullset=set(pts) if os.environ.get('GOLD_SEED_JSON') else None
 if complement_sample:
  # A restricted column set is legitimate for proving feasibility only.
  Spts=[pt for pt in pts if pt[0]!=nbw]; Cpts=[pt for pt in pts if pt[0]==nbw]
  rng=np.random.default_rng(2026123009)
  if len(Cpts)>complement_sample:
   keep=sorted(rng.choice(len(Cpts),complement_sample,replace=False))
   pts=Spts+[Cpts[i] for i in keep]
  print('sampled variables',len(pts),flush=True)
 seedname=os.environ.get('GOLD_SEED_JSON')
 if seedname:
  seed=[(int(g),tuple(n),F(w),F(r)) for g,n,w,r in json.load(open(seedname))]
  assert all(pt in fullset for pt in seed), 'seed outside candidate support'
  pts=list(dict.fromkeys(([] if os.environ.get('GOLD_SEED_ONLY') else pts)+seed))
  print('seeded base columns',len(pts),flush=True)
 pts=[(g,n,w,r,z) for g,n,w,r in pts for z in tiny_z(r/d)]
 print('expanded J2 columns',len(pts),'gap scalar',HG_MODE,flush=True)
 N=np.array([n for _,n,_,_,_ in pts],dtype=np.int16); G=np.array([g for g,_,_,_,_ in pts],dtype=int)
 W=np.array([float(w) for _,_,w,_,_ in pts]); R=np.array([float(r) for _,_,_,r,_ in pts]); isC=(G==nbw); Z2=np.array([float(z) for *_,z in pts])
 # eligible tuple count moments: t_i>eps, upper sum<=1/2
 tuples=[]
 for order in range(1,int(h/U[0])+1):
  for ids in combinations_with_replacement(range(k),order):
   slo=sum(L[j] for j in ids);shi=sum(U[j] for j in ids)
   if shi>h:continue
   c=Counter(ids);lo=hi=F(1)
   for j,v in c.items():
    for _ in range(v):lo*=logs[j][0];hi*=logs[j][1]
    den=prod(range(1,v+1));lo/=den;hi/=den
   tuples.append((tuple(sorted(c.items())),slo,shi,lo,hi))
 print('eligible tuple boxes',len(tuples),flush=True)
 # For each tuple multiplicity, convolve ordered refined sub-box reciprocal
 # masses, divide by the original multiplicity factorials. Sums t use
 # integer units d/refine. All quantities rounded outward.
 step=d/refine
 submass=[[upgrid(logb((l+(i+1)*step)/(l+i*step))[1])
            for i in range(refine)] for l in L]
 submasslow=[[down(logb((l+(i+1)*step)/(l+i*step))[0]) for i in range(refine)] for l in L]
 def refined(ids,lower=False):
  out={0:F(1)}; den=1
  for j,n in ids:
   den*=prod(range(1,n+1))
   for _ in range(n):
    temp=Counter()
    for a,w in out.items():
     for i,v in enumerate((submasslow if lower else submass)[j]):
      temp[a+(j+1)*refine+i]+=w*v
    out={a:(down(w) if lower else upgrid(w)) for a,w in temp.items()}
  return [(i*step,((down(w/den) if lower else upgrid(w/den)))) for i,w in out.items()]
 def bound(on,wl,wh):
  return upgrid(sum((w*local_cap(t,wl,wh) for t,w in on),F(0)))

 erows=[];eq=[]; ur=[];ub=[]; legacy=[]; variance=[]; second={}; hilbert=[]; wcaps=0
 # use rational target enclosure of width ~2e-18 in exact proof;
 # choose strict interior for inequalities wherever cap is positive.
 scale=10**18
 def enc(x,y):return F(x.numerator*scale//x.denominator,scale), F(-(-y.numerator*scale//y.denominator),scale)
 def E(v,l,u,lab):
  l,u=enc(l,u);erows.append(csr_matrix(v.reshape(1,-1)));eq.append((lab,l,u))
 def B(v,cap,lab):
  # cap chosen rationally outward for necessary rows
  ur.append(csr_matrix(v.reshape(1,-1)));ub.append((lab,cap))
 print('distinct candidate positive tiny threshold count',len(set(r/d for g,n,w,r,z in pts if r<d)),flush=True)
 allcuts=sorted(set(r/d for g,n,w,r,z in pts if r<d)|set(CUTS))
 tiny_masks={c:np.array([r<=c*d for g,n,w,r,z in pts]) for c in allcuts}
 for c in allcuts:B(tiny_masks[c].astype(float),tinycdf(F(0),F(0),d,c),('TinyCDFGlobal',c))
 for g in range(nbw+1):
  target=C if g==nbw else A/nbw;v=(G==g).astype(float)
  E(v,target,target,('mass',g))
  if g!=nbw:
   wl,wh=wb(g);E(v*W,target*(wl+wh)/2,target*(wl+wh)/2,('W',g))
 E(R,d,d,('R',))
 if full_second:E(R*R,3*d*d/2,3*d*d/2,('R2',))
 E(Z2,F(1,2),F(1,2),('Z2',));E(R*Z2,5*d/6,5*d/6,('RZ2',));E(Z2*Z2,F(1,2),F(1,2),('Z22',))
 allfx=[np.array([comb(n,j) if n>=j else 0 for n in range(int(K/d)+1)],dtype=np.float64) for j in range(1,int(h/U[0])+1)]
 for ids,sl,sh,mu0,mu1 in tuples:
  T=np.ones(len(pts))
  for j,v in ids:T*=allfx[v-1][N[:,j]]
  E(T,mu0,mu1,('T',ids))
  if sh+d<=h:E(T*R,d*mu0,d*mu1,('RT',ids))
  if full_second and sh+2*d<h:E(T*R*R,3*d*d*mu0/2,3*d*d*mu1/2,('RT2',ids))
  if sh+d<h:E(T*Z2,mu0/2,mu1/2,('TZ2',ids))
  if sh+2*d<h:
   E(T*R*Z2,5*d*mu0/6,5*d*mu1/6,('TRZ2',ids))
   E(T*Z2*Z2,mu0/2,mu1/2,('TZ22',ids))
  l=np.zeros(len(pts));u=np.zeros(len(pts));cc=dict(ids)
  for j in range(k):
   n=N[:,j].astype(float)-cc.get(j,0)
   if L[j]>h-sl:l+=float(L[j])*n
   if U[j]>h-sh:u+=float(U[j])*n
  if d>h-sh:u+=R
  vl=T*np.where(isC,l,float(K)-W);vu=T*np.where(isC,u,float(K)-W)
  # H completion uses actual target between mu0 and mu1. Enforce
  # conservatively against both sides of the target uncertainty.
  B(vl,(K-h)*mu0,('Hlo',ids));B(-vu,-(K-h)*mu1,('Hhi',ids))
  # All 38 library norms, with actual endpoint y of each selected
  # interval rather than the global residual budget b.
  on=refined(ids)
  onlow_all=refined(ids,True)
  od=sum(v for j,v in ids)
  for dc in allcuts:
   cap=sum(w*tinycdf(t,t+od*step,d,dc) for t,w in onlow_all)
   B(T*tiny_masks[dc],cap,('TinyCDFAll',ids,dc))
   for end in range(nbw):
    yy=wb(end)[1]
    if sl>=yy:continue
    cap=sum(w*tinycdf(t,t+od*step,d,dc,yy) for t,w in onlow_all)
    B(T*(G<=end)*tiny_masks[dc],cap,('TinyCDFS',ids,dc,end))
  if sl<b:
   fcap=upgrid(sum((w*uppercap(t,b) for t,w in on),F(0)))
   B(T*(~isC),min(mu1,fcap),('Sgap',ids))
   # Separately verify the exact seven older bounds, not just our
   # deliberately widened 38-library norms.
   rr=(h-sl)/(2*(b-sl))
   prev=F(1)
   if rr>1:
    gl,gu=[1+x for x in logb(rr)]
    ml,mu=logb(min(F(2),rr))
    prev=min(1/gl,1/gl-ml**2/(gu**2*(mu**2+4*mu+2)))
    prior=[('1.1','.848323527213'),('1.2','.726423525469'),
       ('1.5','.596673680315'),('2','.479139235898'),('3','.357334868398'),
       ('4','.291048012904'),('10','.164275125196')]
    prev=min([prev]+[F(v) for r,v in prior if F(r)<rr])
   legacy.append((('Sgap',ids),mu1*prev))
  # All contiguous selected bands, including prefixes. Integrate the
  # minimum of conditional square and harmonic cap over refined tuple boxes.
  for gl in range(nbw):
   wl=wb(gl)[0]
   for gh in range(gl,nbw):
    wh=wb(gh)[1]
    if sl>=wh:continue
    mask=(G>=gl)&(G<=gh)
    cap=bound(on,wl,wh)
    # Retain original envelope where smaller.
    ov=2*logb((h-max(wl,sl))/(h-wh))[1]*mu1
    B(T*mask,min(cap,ov),('Sloc',ids,gl,gh))
    # Tiny log weighted square (including the overlap with gap primes).
    od=sum(v for j,v in ids)
    wcap=sum(w*weighted_continuum(t,t+od*step,wl,wh,d) for t,w in onlow_all)
    B(T*mask*R/float(d),wcap,('Sxloc',ids,gl,gh));wcaps+=1
    # Stop-loss constraint: integral T (wh-w) on this interval equals
    # integral_(wl)^wh count(T,w in [wl,z]) dz. Right Riemann upper.
    if stop_steps and gl==gh:
     dz=(wh-wl)/stop_steps
     val=upgrid(sum((bound(on,wl,wl+i*dz)*dz for i in range(1,stop_steps+1)),F(0)))
     B(T*mask*(float(wh)-W),val,('Ssl',ids,gl,gh))
  # Prefix-dependent J=2 actual moment cones, including boxes made
  # eligible by truncation. All six row moments come from SAME columns.
  for end in range(nbw):
   yy=wb(end)[1]
   if sl>=yy:continue
   R6=[F(0)]*6;ok=True
   for t,z in onlow_all:
    H6=hgram(t,t+od*step,yy,d)
    if H6 is None:ok=False;break
    for j in range(6):R6[j]+=z*H6[j]
   if not ok:continue
   ref=min(d,yy-sl)/d
   sf=(F(1),1/ref,1/(ref*ref))
   m=T*(G<=end);x=R/float(d)
   rows=[csr_matrix(v.reshape(1,-1)) for v in (m,m*x,m*Z2,m*x*x,m*x*Z2,m*Z2*Z2)]
   hilbert.append((ids,end,tuple(R6),mu0,sf,rows))
  if sh+2*d<h:
   od=sum(v for j,v in ids)
   # All original Q=1 bands plus every nonempty prefix with moving gap.
   M=[csr_matrix((T*(G==g)).reshape(1,-1)) for g in range(nbw)]
   D=[csr_matrix((T*(G==g)*(R/float(d)-1)).reshape(1,-1)) for g in range(nbw)]
   if full_second:
    for end in range(nbw):
     second[(ids,end)]=csr_matrix((T*(G<=end)*(R/float(d)-1)**2).reshape(1,-1))
   onlow=refined(ids,True)
   for end in range(nbw):
    yy=wb(end)[1]
    if sl>=yy:continue
    rr=[F(0),F(0),F(0)]
    for t,z in onlow:
     lower,upper=continuum_bound(t,t+od*step,yy,d,optimize_rhs)
     for i in range(3):rr[i]+=z*lower[i]
    variance.append((ids,end,tuple(rr),mu0,M[:end+1],D[:end+1]))
   variance.append((ids,nbw-1,(mu0,F(0),mu0/2),mu0,M,D))
 print('weighted tiny cap rows',wcaps,'variance groups',len(variance),'Hilbert J2 groups',len(hilbert),flush=True)
 Me=vstack(erows,format='csr');Mu=vstack(ur,format='csr')
 print('eq',Me.shape,'ineq',Mu.shape,'nnz',Me.nnz+Mu.nnz,flush=True)
 # Find witness with strict slack on upper rows.
 # The equality targets are analytic (log products); their tiny uncertainty
 # is eliminated by exact interval linear solve below.
 mid=np.array([float((lo+hi)/2) for _,lo,hi in eq]); caps=np.array([float(v) for _,v in ub])
 guard=np.where(caps>0,np.minimum(1e-8,np.maximum(0,caps/100)),np.where(caps<0,1e-8,0))
 def solve():
  Me=vstack(erows,format='csr');Mu=vstack(ur,format='csr')
  caps=np.array([float(v) for _,v in ub])
  guard=np.where(caps>0,np.minimum(1e-8,np.maximum(0,caps/100)),np.where(caps<0,1e-8,0))
  opts={'primal_feasibility_tolerance':1e-9,'dual_feasibility_tolerance':1e-9}
  vm={ids:float(mu) for ids,_,_,mu,_,_ in variance}
  if margin_mode and any(lab[0] in ('Var','Var2') for lab,_ in ub):
   col=[vm[lab[1]] if lab[0] in ('Var','Var2') else 0. for lab,_ in ub]
   ans=linprog(np.r_[np.zeros(len(pts)),-1.],
       A_eq=hstack([Me,csr_matrix((len(eq),1))]),b_eq=mid,
       A_ub=hstack([Mu,csr_matrix(np.array(col).reshape(-1,1))]),b_ub=caps-guard,
       bounds=[(0,None)]*len(pts)+[(0,None)],method=os.environ.get('GOLD_LP_METHOD','highs'),options=opts)
   if ans.success:
    print('normalized min cut margin',ans.x[-1],flush=True)
    ans.x=ans.x[:-1]
  else:
   ans=linprog(np.zeros(len(pts)),A_eq=Me,b_eq=mid,A_ub=Mu,b_ub=caps-guard,bounds=(0,None),method=os.environ.get('GOLD_LP_METHOD','highs'),options=opts)
  return ans,Me,Mu
 if os.environ.get('GOLD_EQ_ONLY'):
  ans=linprog(np.zeros(len(pts)),A_eq=Me,b_eq=mid,bounds=(0,None),method='highs')
  print('EQUALITY ONLY diagnostic',ans.success,ans.message,flush=True);return False
 if os.environ.get('GOLD_EQ_CERT') or os.environ.get('GOLD_VERIFY_DUAL_JSON'):
  # Phase I: find exact separating functional of this restricted column
  # family, uniformly for each analytic target in its interval box.
  from scipy.sparse import eye
  nr=len(eq);I=eye(nr,format='csr')
  def ec(lab,pt):
   g,n,w,r,z=pt;typ=lab[0]
   if typ=='mass':return F(g==lab[1])
   if typ=='W':return w*F(g==lab[1])
   if typ=='R':return r
   if typ=='R2':return r*r
   if typ=='Z2':return z
   if typ=='RZ2':return r*z
   if typ=='Z22':return z*z
   T=prod(comb(n[k],v) if n[k]>=v else 0 for k,v in lab[1])
   return T*{'T':F(1),'RT':r,'RT2':r*r,'TZ2':z,'TRZ2':r*z,'TZ22':z*z}[typ]
  verify=os.environ.get('GOLD_VERIFY_DUAL_JSON')
  if verify:
   data=json.load(open(verify))
   saved={lab:(F(y),F(lo),F(hi)) for lab,y,lo,hi in data}
   assert len(saved)==len(data)
   targets={str(lab):(lo,hi) for lab,lo,hi in eq}
   assert all(lab in targets and targets[lab]==(lo,hi) for lab,(y,lo,hi) in saved.items())
   yy=[saved.get(str(lab),(F(0),lo,hi))[0] for lab,lo,hi in eq]
  else:
   ans=linprog(np.r_[np.zeros(len(pts)),np.ones(2*nr)],A_eq=hstack([Me,I,-I]),b_eq=mid,bounds=(0,None),method='highs')
   print('phase I',ans.success,ans.fun,flush=True)
   if not ans.success:return False
   yy=[F(round(-float(v)*10**8),10**8) for v in ans.eqlin.marginals]
  def col(pt):return sum(y*ec(lab,pt) for y,(lab,lo,hi) in zip(yy,eq))
  fix=max(F(0),-min(col(pt) for pt in pts))
  if verify:assert fix==0
  yy=[y+(fix if lab[0]=='mass' else 0) for y,(lab,lo,hi) in zip(yy,eq)]
  margin=min(col(pt) for pt in pts)
  upper=sum(y*(hi if y>=0 else lo) for y,(lab,lo,hi) in zip(yy,eq))
  print('exact phase I col min',str(margin),'target upper',float(upper),'correction',float(fix),flush=True)
  assert margin>=0
  if verify:assert upper<0
  if upper<0:
   print('CERT exact separation on restricted equality-only support',str(upper),flush=True)
   if os.environ.get('GOLD_DUAL_JSON'):
    json.dump([[str(lab),str(y),str(lo),str(hi)] for y,(lab,lo,hi) in zip(yy,eq) if y],open(os.environ['GOLD_DUAL_JSON'],'w'))
  return False
 ans,Me,Mu=solve()
 print('weighted-only LP',ans.success,ans.message,flush=True)
 if not ans.success:return
 # Solve a tightened cone by cutting plane; certify full un-tightened cone below.
 for it in range(rounds+1):
  proposed=[];worst=0.;actual=0.;badactual=0
  for ids,end,rr,mu,MS,DS in variance:
   c,dd,vv=map(float,rr)
   ms=[float((A@ans.x)[0]) for A in MS];ds=[float((A@ans.x)[0]) for A in DS]
   M=sum(ms);D=sum(ds);M0=c-M;D0=dd-D
   if full_second:
    E2=second[(ids,end)];S2=float((E2@ans.x)[0])
    ac=(S2+D0*D0/max(M0,1e-16)-vv)/float(mu) if M0>=0 else float("inf")
    if ac>1e-8:badactual+=1
    actual=max(actual,ac)
    cr,dr,vr=rr;cr-=mu*tight;vr-=mu*tight
    aa=F(round(max(-64,min(64,D0/max(float(cr)-M,1e-14)))*1000),1000)
    rhs=vr-2*aa*dr+aa*aa*cr
    v=E2-2*float(aa)*sum(DS)+float(aa*aa)*sum(MS)
    viol=float((v@ans.x)[0])-float(rhs)
    worst=max(worst,viol/float(mu))
    if viol>1e-10 or (margin_mode and it==0):proposed.append((viol,v,rhs,("Var2",ids,end,aa)))
    if M>float(cr)+1e-10:proposed.append((M-float(cr),sum(MS),cr,("VarMass",ids,end)))
    continue
   def ratio(c0,v0):
    if c0-M<0:return float('inf')
    return sum(z*z/max(m,1e-16) for m,z in zip(ms,ds))+D0*D0/max(c0-M,1e-16)-v0
   ac=ratio(c,vv)/float(mu);actual=max(actual,ac)
   if ac>1e-8:badactual+=1
   # tightened matrix, no claim of necessity for these cuts
   cr,dr,vr=rr; cr-=mu*tight;vr-=mu*tight
   clip=lambda q:F(round(max(-64,min(64,q))*1000),1000)
   aa=tuple(clip(z/max(m,1e-14)) for z,m in zip(ds,ms))
   a0=clip(D0/max(float(cr)-M,1e-14))
   lhs=sum(2*float(aj-a0)*z+float(a0*a0-aj*aj)*m for aj,z,m in zip(aa,ds,ms))
   rhs=vr-2*a0*dr+a0*a0*cr
   viol=lhs-float(rhs);worst=max(worst,viol/float(mu))
   if viol>1e-10 or (margin_mode and it==0):
    v=csr_matrix((1,len(pts)))
    for j,aj in enumerate(aa):v=v+2*float(aj-a0)*DS[j]+float(a0*a0-aj*aj)*MS[j]
    proposed.append((viol,v,rhs,('Var',ids,end,a0,aa)))
  hbad=0;hworst=0.
  for ids,end,rr,mu,sf,rows in hilbert:
   mom=[float((r@ans.x)[0]) for r in rows]
   mat=np.array(m6([float(z)-q for z,q in zip(rr,mom)]))
   sf0=np.array(list(map(float,sf)))
   scaled=mat*sf0[:,None]*sf0[None,:]/float(mu)
   lam,eig=np.linalg.eigh(scaled)
   hworst=min(hworst,lam[0])
   if lam[0]>=1e-9:continue
   hbad+=1
   aa=tuple(q*F(round(float(v)*10000),10000) for q,v in zip(sf,eig[:,0]))
   cv=q6(rr,aa)*(1-F(1,100000))
   x,y,z=aa
   factors=(x*x,2*x*y,2*x*z,y*y,2*y*z,z*z)
   v=sum((float(f)*r for f,r in zip(factors,rows)),csr_matrix((1,len(pts))))
   proposed.append((float((v@ans.x)[0])-float(cv),v,cv,('Hilbert',ids,end,aa)))
  print('Hilbert residual worst scaled eigen',hworst,'bad/tiny',hbad,flush=True)
  print('round',it,'tight cuts',len(proposed),'worst normalized',worst,'full lower residual',actual,'bad groups',badactual,flush=True)
  if (not badactual and not hbad) or not proposed or it==rounds:break
  for _,v,rhs,lab in proposed:ur.append(v.tocsr());ub.append((lab,rhs))
  ans,Me,Mu=solve()
  print('LP with accumulated cuts',ans.success,len(ub),flush=True)
  if not ans.success:return
 # exact coefficients rebuilt using rational endpoints and integer combinations
 def coef(lab,pt):
  g,n,w,r,z=pt; typ=lab[0]
  if typ=='mass':return F(g==lab[1])
  if typ=='W':return w*F(g==lab[1])
  if typ=='R':return r
  if typ=='R2':return r*r
  if typ=='Z2':return z
  if typ=='RZ2':return r*z
  if typ=='Z22':return z*z
  if typ=='TinyCDFGlobal':return F(r<=lab[1]*d)
  ids=lab[1];T=prod(comb(n[j],v) if n[j]>=v else 0 for j,v in ids)
  if not T:return F(0)
  if typ=='T':return F(T)
  if typ=='TinyCDFAll':return F(T*(r<=lab[2]*d))
  if typ=='TinyCDFS':return F(T*(r<=lab[2]*d)*(g<=lab[3]))
  if typ=='RT':return T*r
  if typ=='RT2':return T*r*r
  if typ=='TZ2':return T*z
  if typ=='TRZ2':return T*r*z
  if typ=='TZ22':return T*z*z
  if typ=='Hilbert':
   aa=lab[3];return T*F(g<=lab[2])*(aa[0]+aa[1]*r/d+aa[2]*z)**2
  if typ=='VarMass':return T*F(g<=lab[2])
  if typ=='Var2':return T*(r/d-1-lab[3])**2*F(g<=lab[2])
  if typ=='Sgap':return F(T*(g!=nbw))
  if typ=='Sloc':return F(T*(lab[2]<=g<=lab[3]))
  if typ=='Ssl':return T*(wb(lab[3])[1]-w)*F(lab[2]<=g<=lab[3])
  if typ=='Sxloc':return T*r/d*F(lab[2]<=g<=lab[3])
  if typ=='Var':
   end,a0,aa=lab[2:]
   if g>end:return F(0)
   return T*(2*(aa[g]-a0)*(r/d-1)+a0*a0-aa[g]*aa[g])
  sl=sum(L[j]*v for j,v in ids);sh=sum(U[j]*v for j,v in ids);cc=dict(ids)
  if g==nbw:
   ll=sum((n[j]-cc.get(j,0))*L[j] for j in range(k) if L[j]>h-sl)
   uu=sum((n[j]-cc.get(j,0))*U[j] for j in range(k) if U[j]>h-sh)+(r if d>h-sh else 0)
  else:ll=uu=K-w
  return T*(ll if typ=='Hlo' else -uu)
 # Find full row rank square basis inside the positive support.
 nz=np.flatnonzero(ans.x>1e-11); nrow=len(eq)
 print('support',len(nz),'eq rows',nrow,flush=True)
 # Candidate bases from weighted/row-scaled QR. Floating scores only
 # rank candidates; the selected basis and all assertions remain exact.
 mat=Me[:,nz].toarray()
 S=10**13
 w0={int(j):F(round(float(ans.x[j])*S),S) for j in nz}
 delta=[];radius=[]
 for lab,lo,hi in eq:
  q=sum(w0[int(j)]*coef(lab,pts[j]) for j in nz)
  delta.append((lo+hi)/2-q);radius.append((hi-lo)/2)
 wvec=np.array([float(w0[int(j)]) for j in nz])
 df=np.array(list(map(float,delta)));rf=np.array(list(map(float,radius)))
 candidates={}
 for power in (0,.25,.5,1):
  z=mat*np.maximum(wvec,1e-20)**power
  for scale_rows in (False,True):
   zz=z/np.maximum(np.linalg.norm(z,axis=1),1e-30)[:,None] if scale_rows else z
   _,rr,piv=qr(zz,pivoting=True,mode='economic')
   if len(nz)<nrow or abs(rr[nrow-1,nrow-1])<1e-13:continue
   ix=piv[:nrow];key=tuple(sorted(ix))
   if key in candidates:continue
   try:
    ni=np.linalg.inv(mat[:,ix])
    rel=max((abs(ni@df)+abs(ni)@rf)/np.maximum(wvec[ix],1e-30))
   except np.linalg.LinAlgError:continue
   candidates[key]=(rel,ix)
 import sympy as sp
 margin=None
 for rel,ix in sorted(candidates.values(),key=lambda x:x[0]):
  basis=nz[ix]
  Bmat=sp.Matrix([[sp.Rational(coef(lab,pts[j])) for j in basis] for lab,_,_ in eq])
  try:Bi=Bmat.inv()
  except sp.matrices.exceptions.NonInvertibleMatrixError:continue
  inv=[[F(x) for x in row] for row in Bi.tolist()]
  wts=w0.copy();rad={int(j):F(0) for j in nz}
  for ii,j in enumerate(basis):
   wts[int(j)]+=sum(x*y for x,y in zip(inv[ii],delta))
   rad[int(j)]=sum(abs(x)*y for x,y in zip(inv[ii],radius))
  margin=min(wts[j]-rad[j] for j in wts)
  print('basis candidate estimated rel correction',rel,'exact positivity margin',float(margin),flush=True)
  if margin>=0:break
 if margin is None or margin<0:
  print('basis correction failed; no exact witness claim',flush=True);return False
 print('min exact positivity margin',float(margin),flush=True)
 # Verify correction really matches the midpoint, radius proof for all analytic targets.
 assert all(sum(wts[int(j)]*coef(lab,pts[j]) for j in nz)==(lo+hi)/2 for lab,lo,hi in eq)
 umax=F(0); slack=None; audited=0
 for lab,cv in ub:
  val=sum(wts[int(j)]*coef(lab,pts[j])+rad[int(j)]*abs(coef(lab,pts[j])) for j in nz)
  if slack is None or cv-val<slack:slack=cv-val
  assert val<=cv,(lab,float(val-cv))
  audited+=1
 print('CERT exact analytic equality targets in intervals, all weights nonnegative, inequalities',audited,'min slack',float(slack),flush=True)
 legacy_slack=min(cv-sum(wts[int(j)]*coef(lab,pts[j])+rad[int(j)]*abs(coef(lab,pts[j])) for j in nz)
              for lab,cv in legacy)
 assert legacy_slack>=0
 print('exact previous seven-norm/global gap rows',len(legacy),'min slack',float(legacy_slack),flush=True)
 # Audit the entire threshold continuum for the FULL Euler reciprocal
 # lower cap, not just five sampled Charlier/CDF cuts. At every row,
 # a finite actual support CDF can jump only at its positive x_j<1,
 # while the Euler cap is nondecreasing. Check each jump exactly.
 cbad=0;cmin=None;checks=0;badlist=[]
 def continuum_cdf(ids,end,boxes):
  nonlocal cbad,cmin,checks
  masses=Counter()
  for j in nz:
   g,n,w,r,z2=pts[j];x=r/d
   if x>=1 or (end is not None and g>end):continue
   T=prod(comb(n[k],v) if n[k]>=v else 0 for k,v in ids)
   if T:masses[x]+=(wts[int(j)]+rad[int(j)])*T
  cum=F(0)
  for x,z in sorted(masses.items()):
   cum+=z;yy=wb(end)[1] if end is not None else None
   cap=sum(mu*(F(0) if yy is not None and t>=yy else selbergcdf(t,t1,d,x,yy)) for t,t1,mu in boxes)
   slack=cap-cum;checks+=1
   if cmin is None or slack<cmin:cmin=slack
   if slack<0:cbad+=1;badlist.append((float(slack),ids,end,x))
 continuum_cdf((),None,[(F(0),F(0),F(1))])
 for ids,sl,sh,m0,m1 in tuples:
  od=sum(v for j,v in ids);boxes=[(t,t+od*step,mu) for t,mu in refined(ids,True)]
  # Check even unselected tuples whose upper exponent equals h;
  # their Euler cap is 1 when no modulus budget remains.
  continuum_cdf(ids,None,boxes)
  for end in range(nbw):
   if sl<wb(end)[1]:continuum_cdf(ids,end,boxes)
 print('FULL CONTINUUM Euler cap checks',checks,'bad',cbad,'min slack',float(cmin) if cmin is not None else None,flush=True)
 print('worst continuum violations',sorted(badlist,key=lambda a:a[0])[:8],flush=True)
 # Exact lower Hilbert Loewner certificate: upper PSD selected Gram
 # from weights+error radii, all 7 nonempty principal minors.
 hb=0;hm=None;he=0
 for ids,end,rr,mu,sf,rows in hilbert:
  residual=list(rr)
  for j in nz:
   g,n,w,r,z=pts[j]
   if g>end:continue
   T=prod(comb(n[k],v) if n[k]>=v else 0 for k,v in ids)
   if not T:continue
   x=r/d;m=T*(wts[int(j)]+rad[int(j)])
   for k,v in enumerate((F(1),x,z,x*x,x*z,z*z)):residual[k]-=m*v
  # Scale and normalize before reporting exact minor slack.
  sc=(sf[0]**2,sf[0]*sf[1],sf[0]*sf[2],sf[1]**2,sf[1]*sf[2],sf[2]**2)
  mi=min(minors([a*b/mu for a,b in zip(residual,sc)]))
  if mi<0:hb+=1
  he+=1;hm=mi if hm is None else min(hm,mi)
 print('EXACT prefix J2 cones',he,'bad',hb,'min normalized principal minor',float(hm) if hm is not None else None,flush=True)
 # Check all lower cones exactly from interval-corrected weights, not
 # just the inserted cuts. A zero-mass band has exact zero moment.
 bad=0;cs=None
 for ids,end,rr,mu,MS,DS in variance:
  mm=[];dd=[]
  for g in range(end+1):
   vm=[];vd=[]
   for j in nz:
    pt=pts[j];n=pt[1]
    T=prod(comb(n[k],v) if n[k]>=v else 0 for k,v in ids) if pt[0]==g else 0
    vm.append(F(T));vd.append(T*(pt[3]/d-1))
   def bounds(vals):
    v=sum(wts[int(j)]*z for j,z in zip(nz,vals));r=sum(rad[int(j)]*abs(z) for j,z in zip(nz,vals))
    return v-r,v+r
   mm.append(bounds(vm));dd.append(bounds(vd))
  c,dr,v=rr
  ml=c-sum(z[1] for z in mm);muup=c-sum(z[0] for z in mm)
  dl=dr-sum(z[1] for z in dd);du=dr-sum(z[0] for z in dd)
  mm.append((ml,muup));dd.append((dl,du))
  cap=F(0);ok=True
  if full_second:
   val=F(0)
   for j in nz:
    g,n,w,r,z2=pts[j];T=prod(comb(n[k],v) if n[k]>=v else 0 for k,v in ids) if g<=end else 0
    val+=(wts[int(j)]+rad[int(j)])*T*(r/d-1)**2
   ml,mh=mm[-1];dl,dh=dd[-1]
   if ml>0:cap=val+max(dl*dl,dh*dh)/ml
   elif ml==mh==dl==dh==0:cap=val
   else:ok=False
  for (ml,mh),(dl,dh) in ([] if full_second else zip(mm,dd)):
   if ml>0:cap+=max(dl*dl,dh*dh)/ml
   elif ml==mh==dl==dh==0:continue
   else: ok=False;break
  if ok:
   gap=(v-cap)/mu
   cs=gap if cs is None else min(cs,gap)
   if gap<0:bad+=1
  else:bad+=1
 print('EXACT full lower cones bad',bad,'min normalized slack',float(cs) if cs is not None else None,'groups',len(variance),flush=True)
 return bad==0 and hb==0 and cbad==0
if __name__=='__main__':
 selberg_toy()
 tinycdf_example()
 # Certified joint Charlier product, disjoint tiny and gap intervals.
 dc=F('.4');d=F('.04');t0=F('.2');t1=F('.201');y=F('.26');B=(h-t1-2*d)/2-d/1000
 jointupper=zcap(logb(1/dc)[0],1)*zcap(logb(B/(y-t0))[0],1)
 assert jointupper<F('.326')
 print('joint CDF upper',float(jointupper),flush=True)
 run(F(sys.argv[1]) if len(sys.argv)>1 else F(1,24),int(sys.argv[2]) if len(sys.argv)>2 else 10,int(sys.argv[3]) if len(sys.argv)>3 else 8,int(sys.argv[4]) if len(sys.argv)>4 else 8,int(sys.argv[5]) if len(sys.argv)>5 else 25000,int(sys.argv[6]) if len(sys.argv)>6 else 3,bool(int(sys.argv[7])) if len(sys.argv)>7 else True,bool(int(sys.argv[8])) if len(sys.argv)>8 else True,F(sys.argv[9]) if len(sys.argv)>9 else F(1,1000),bool(int(sys.argv[10])) if len(sys.argv)>10 else False)
