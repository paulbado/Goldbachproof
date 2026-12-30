"""Claude Code #158 Addendum 2: independent float check of 6453df3 smooth bound and k=3 dominant-class cut estimate. The capacity<=envelope sanity check of 03e06fa was run by patching its run() after bounds are built: max ratio .957868 at mesh .0015."""
import numpy as np
from scipy import integrate
c=5/24; c0=.13
def rho(z):
    if z<=1: return 1.0
    if z<=2: return 1-np.log(z)
    return 1-np.log(z)+integrate.quad(lambda u:np.log(u-1)/u,2,z)[0]
def smooth_bound(K,theta=.5):
    a,b=K-1.414,K-1.295
    vs=integrate.quad(lambda w:2*(K-w)*rho(w/c0)/(theta-w),a,b,limit=200)[0]
    # middle: per t, bathtub fill low w first with density 2rho((w-t)/t)/(theta-w), count<=F, then min with K-.5
    ws=np.linspace(a,b,4001); wm=(ws[:-1]+ws[1:])/2; h=ws[1]-ws[0]
    def per_t(t):
        al=min(t,b-t); be=(.5-t)/2
        Fv=1 if al>=be else 1/(1+np.log(be/al))
        dens=np.array([2*rho((w-t)/t)/(theta-w) for w in wm])*h
        cum=np.cumsum(dens); keep=np.clip(Fv-(cum-dens),0,dens)
        return min(K-.5,(keep*(K-wm)).sum())
    ts=np.linspace(c0,c,301); tm=(ts[:-1]+ts[1:])/2
    mid=sum(per_t(t)*(ts[1]-ts[0])/t for t in tm)
    return vs,mid
for K in (5/3,1.68):
    vs,mid=smooth_bound(K); print(f"K={K:.4f} very smooth {vs:.5f} middle {mid:.5f} smooth total {vs+mid:.5f}")
# k=3 dominant class (a655750, k=3): count cut  int (A-min(A,F)) and harmonic mass, K=5/3
K=5/3;a,b=K-1.414,K-1.295
n=60; cut=0; mass=0
g=np.linspace(.02,c,n+1); hh=g[1]-g[0]; gm=(g[:-1]+g[1:])/2
for t1 in gm:
  for t2 in gm[gm<t1]:
    if t1+t2>c: continue
    for t3 in gm[gm<t2]:
      t=t1+t2+t3
      if t<=c or t>=b: continue
      x=max(a,t); B=min(b,t+t3)
      if x>=B: continue
      A=2*np.log((.5-x)/(.5-B)); al=min(b-t,t3); be=(.5-t)/2
      Fv=1 if al>=be else 1/(1+np.log(be/al))
      wgt=hh**3/(t1*t2*t3); mass+=A*wgt; cut+=max(0,A-Fv)*wgt
print(f"k=3 dominant class at K=5/3: switched count mass {mass:.5f}, count removed by per-tuple F caps {cut:.6f}")
