# Claude Code #158 Addendum 12: 5d296b0 companion with the full count-optimal overlap variance cone (2) for every group imposed as an SOCP (cvxpy/Clarabel). FLOAT-LEVEL feasibility only.
"""Tiny-log weighted forbidden-gap and overlap moment outer pattern relaxation at K=5/3.
All eligible factorial count and tiny-prime log moments are matched EXACTLY
in coarse bins by rational interval correction of a sparse LP witness.
Other rows are outer completion/support bounds. Not continuum feasibility.
"""
import numpy as np
from scipy.optimize import linprog
from scipy.linalg import qr
from scipy.sparse import csr_matrix,vstack
from fractions import Fraction as F
from itertools import combinations_with_replacement
from math import comb,prod
from collections import Counter
from functools import lru_cache
import sys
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
def run(eps,nbw=5,refine=8,stop_steps=8,complement_sample=0,rounds=6,optimize_rhs=True):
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
 print('eps',eps,'S bands',nbw,'full variables',len(pts),flush=True)
 if complement_sample:
  # A restricted column set is legitimate for proving feasibility only.
  Spts=[pt for pt in pts if pt[0]!=nbw]; Cpts=[pt for pt in pts if pt[0]==nbw]
  rng=np.random.default_rng(2026123009)
  if len(Cpts)>complement_sample:
   keep=sorted(rng.choice(len(Cpts),complement_sample,replace=False))
   pts=Spts+[Cpts[i] for i in keep]
  print('sampled variables',len(pts),flush=True)
 N=np.array([n for _,n,_,_ in pts],dtype=np.int16); G=np.array([g for g,_,_,_ in pts],dtype=int)
 W=np.array([float(w) for _,_,w,_ in pts]); R=np.array([float(r) for _,_,_,r in pts]); isC=(G==nbw)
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
 def refined(ids):
  out={0:F(1)}; den=1
  for j,n in ids:
   den*=prod(range(1,n+1))
   for _ in range(n):
    temp=Counter()
    for a,w in out.items():
     for i,v in enumerate(submass[j]):
      temp[a+(j+1)*refine+i]+=w*v
    out={a:upgrid(w) for a,w in temp.items()}
  return [(i*step,upgrid(w/den)) for i,w in out.items()]
 def bound(on,wl,wh):
  return upgrid(sum((w*local_cap(t,wl,wh) for t,w in on),F(0)))

 erows=[];eq=[]; ur=[];ub=[]; legacy=[]; variance=[]; wcaps=0
 # use rational target enclosure of width ~2e-18 in exact proof;
 # choose strict interior for inequalities wherever cap is positive.
 scale=10**18
 def enc(x,y):return F(x.numerator*scale//x.denominator,scale), F(-(-y.numerator*scale//y.denominator),scale)
 def E(v,l,u,lab):
  l,u=enc(l,u);erows.append(csr_matrix(v.reshape(1,-1)));eq.append((lab,l,u))
 def B(v,cap,lab):
  # cap chosen rationally outward for necessary rows
  ur.append(csr_matrix(v.reshape(1,-1)));ub.append((lab,cap))
 for g in range(nbw+1):
  target=C if g==nbw else A/nbw;v=(G==g).astype(float)
  E(v,target,target,('mass',g))
  if g!=nbw:
   wl,wh=wb(g);E(v*W,target*(wl+wh)/2,target*(wl+wh)/2,('W',g))
 E(R,d,d,('R',))
 allfx=[np.array([comb(n,j) if n>=j else 0 for n in range(int(K/d)+1)],dtype=np.float64) for j in range(1,int(h/U[0])+1)]
 for ids,sl,sh,mu0,mu1 in tuples:
  T=np.ones(len(pts))
  for j,v in ids:T*=allfx[v-1][N[:,j]]
  E(T,mu0,mu1,('T',ids))
  if sh+d<=h:E(T*R,d*mu0,d*mu1,('RT',ids))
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
    wcap=upgrid(sum(w*weighted_cap(t,t+od*step,wl,wh,d) for t,w in on))
    B(T*mask*R/float(d),wcap,('Sxloc',ids,gl,gh));wcaps+=1
    # Stop-loss constraint: integral T (wh-w) on this interval equals
    # integral_(wl)^wh count(T,w in [wl,z]) dz. Right Riemann upper.
    if stop_steps and gl==gh:
     dz=(wh-wl)/stop_steps
     val=upgrid(sum((bound(on,wl,wl+i*dz)*dz for i in range(1,stop_steps+1)),F(0)))
     B(T*mask*(float(wh)-W),val,('Ssl',ids,gl,gh))
  if sh+2*d<h:
   od=sum(v for j,v in ids)
   # All original Q=1 bands plus every nonempty prefix with moving gap.
   M=[csr_matrix((T*(G==g)).reshape(1,-1)) for g in range(nbw)]
   D=[csr_matrix((T*(G==g)*(R/float(d)-1)).reshape(1,-1)) for g in range(nbw)]
   for end in range(nbw):
    yy=wb(end)[1]
    if sl>=yy:continue
    c=dd=vv=0.
    for t,z in on:
     c0,d0,v0=mom_mid(t,t+od*step,yy,d)
     c+=float(z)*c0;dd+=float(z)*d0;vv+=float(z)*v0
    variance.append((ids,end,c,dd,vv,on,od,M[:end+1],D[:end+1],False))
   variance.append((ids,nbw-1,float(mu1),0.,float(mu1)/2,on,od,M,D,True))
 print('weighted tiny cap rows',wcaps,'variance groups',len(variance),flush=True)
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
  ans=linprog(np.zeros(len(pts)),A_eq=Me,b_eq=mid,A_ub=Mu,b_ub=caps-guard,bounds=(0,None),method='highs',options={'primal_feasibility_tolerance':1e-9,'dual_feasibility_tolerance':1e-9})
  return ans,Me,Mu
 ans,Me,Mu=solve()
 print('weighted-only LP',ans.success,ans.message,flush=True)
 if not ans.success:return
 import cvxpy as cp
 caps=np.array([float(v) for _,v in ub]); gd=np.where(caps>0,np.minimum(1e-8,np.maximum(0,caps/100)),np.where(caps<0,1e-8,0))
 x=cp.Variable(len(pts),nonneg=True)
 cons=[Me@x==mid, Mu@x<=caps-gd]
 for ids,end,c,dd,vv,on,od,MS,DS,isplain in variance:
  Ms=[A@x for A in MS]; Ds=[A@x for A in DS]
  Mt=cp.sum(cp.hstack(Ms)); Dt=cp.sum(cp.hstack(Ds))
  terms=[cp.quad_over_lin(Dj,Mj) for Dj,Mj in zip(Ds,Ms)]
  cons.append(cp.sum(cp.hstack(terms))+cp.quad_over_lin(dd-Dt,c-Mt)<=vv)
 prob=cp.Problem(cp.Minimize(0),cons)
 prob.solve(solver='CLARABEL',max_iter=800)
 print('FULL-CONE SOCP status',prob.status,flush=True)
 if x.value is not None:
  xv=np.maximum(x.value,0); wr=0
  for ids,end,c,dd,vv,on,od,MS,DS,isplain in variance:
   ms=np.array([float((A@xv)[0]) for A in MS]); ds=np.array([float((A@xv)[0]) for A in DS])
   st=sum(z*z/m for z,m in zip(ds,ms) if m>1e-18)+(dd-ds.sum())**2/max(c-ms.sum(),1e-18)
   wr=max(wr,st/vv)
  print('  max group ratio',wr,' eq resid',float(np.abs(Me@xv-mid).max()),' ineq viol',float(np.maximum(Mu@xv-caps,0).max()),flush=True)
 return
 # Generate deterministic rational affine cuts at violated conditional
 # variance groups. The count/weighted cap certificate is exact even if
 # the complete variance family is not settled.
 for it in range(rounds+1):
  proposed=[];worst=0.
  for ids,end,c,dd,vv,on,od,MS,DS,isplain in variance:
   ms=[float((A@ans.x)[0]) for A in MS];ds=[float((A@ans.x)[0]) for A in DS]
   M=sum(ms);D=sum(ds);M0=c-M;D0=dd-D
   # Any bounded rational parameter gives a valid cut; near boundary
   # choose large finite ratios, not an infinite tangent.
   clip=lambda q:F(round(max(-32,min(32,q))*1000),1000)
   aa=tuple(clip(z/max(m,1e-14)) for z,m in zip(ds,ms))
   a0=clip(D0/max(M0,1e-14))
   lhs=sum(2*float(aj-a0)*z+float(a0*a0-aj*aj)*m for aj,z,m in zip(aa,ds,ms))
   if isplain:
    rhs=upgrid(F(str(c))*(F(1,2)+a0*a0)+F(1,10**15))
   else:
    yy=wb(end)[1]
    rhs=upgrid(sum(z*(mom_rhs_opt if optimize_rhs else mom_rhs)(t,t+od*step,yy,d,a0) for t,z in on))
   viol=lhs-float(rhs)
   worst=max(worst,viol)
   if viol>1e-8:
    v=csr_matrix((1,len(pts)))
    for j,aj in enumerate(aa):
     v=v+2*float(aj-a0)*DS[j]+float(a0*a0-aj*aj)*MS[j]
    # For Q=1, use exact mu upper (not float c at RHS).
    if isplain:
     mu1=next(t[4] for t in tuples if t[0]==ids)
     rhs=mu1*(F(1,2)+a0*a0)
    proposed.append((viol,v,rhs,('Var',ids,end,a0,aa)))
  print('variance round',it,'cuts violated',len(proposed),'max affine excess',worst,flush=True)
  if not proposed or it==rounds:break
  for _,v,rhs,lab in proposed:ur.append(v.tocsr());ub.append((lab,rhs))
  ans,Me,Mu=solve()
  print('LP with accumulated tangent cuts',ans.success,len(ub),flush=True)
  if not ans.success:return
 # exact coefficients rebuilt using rational endpoints and integer combinations
 def coef(lab,pt):
  g,n,w,r=pt; typ=lab[0]
  if typ=='mass':return F(g==lab[1])
  if typ=='W':return w*F(g==lab[1])
  if typ=='R':return r
  ids=lab[1];T=prod(comb(n[j],v) if n[j]>=v else 0 for j,v in ids)
  if not T:return F(0)
  if typ=='T':return F(T)
  if typ=='RT':return T*r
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
 _,rr,piv=qr(Me[:,nz].toarray(),pivoting=True,mode='economic')
 if len(nz)<nrow or abs(rr[nrow-1,nrow-1])<1e-10:
  print('rank failure; no exact witness claim',flush=True);return
 basis=nz[piv[:nrow]]
 # rational inverse (not using float optimum or float equalities)
 import sympy as sp
 Bmat=sp.Matrix([[sp.Rational(coef(lab,pts[j])) for j in basis] for lab,_,_ in eq])
 Bi=Bmat.inv()
 inv=[[F(x) for x in row] for row in Bi.tolist()]
 S=10**13; wts={int(j):F(round(float(ans.x[j])*S),S) for j in nz}
 delta=[]; radius=[]
 for lab,lo,hi in eq:
  p=sum(wts[int(j)]*coef(lab,pts[j]) for j in nz)
  delta.append((lo+hi)/2-p);radius.append((hi-lo)/2)
 rad={int(j):F(0) for j in nz}
 for ii,j in enumerate(basis):
  wts[int(j)]+=sum(x*y for x,y in zip(inv[ii],delta))
  rad[int(j)]=sum(abs(x)*y for x,y in zip(inv[ii],radius))
 margin=min(wts[j]-rad[j] for j in wts)
 print('min exact positivity margin',float(margin),flush=True)
 assert margin>=0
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
 return True
if __name__=='__main__':
 example_check()
 tiny_check()
 run(F(sys.argv[1]) if len(sys.argv)>1 else F(1,24),int(sys.argv[2]) if len(sys.argv)>2 else 10,int(sys.argv[3]) if len(sys.argv)>3 else 8,int(sys.argv[4]) if len(sys.argv)>4 else 8,int(sys.argv[5]) if len(sys.argv)>5 else 25000,int(sys.argv[6]) if len(sys.argv)>6 else 3,bool(int(sys.argv[7])) if len(sys.argv)>7 else True)
