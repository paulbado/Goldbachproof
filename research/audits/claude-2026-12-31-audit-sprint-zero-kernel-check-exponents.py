import numpy as np
eps=1e-5
def dbest(h):
    ds=[12/5,3/(1+h)]
    if h<=1/3: ds.append(max(2.01,3/(2-3*h)))
    if h<=.2+1e-12: ds.append(15/7)  # claimed for sigma>=.8 (eta=1/10 in 28.12)
    return min(ds)
def Ek(k,h,d,D,s,z): return h*((1-1/(2*k))*d*D-s)+max(D-k*z,0)/(2*k)
# JZ small corner (pre-outer); want max over params of min_k E_k <= 0, strictly negative for h>0
worst=-9
for K in np.linspace(5/3,1.68,4):
  for s in np.linspace(1.2909,1.4141,60):
    for ax in [0,.0005,.001]:
      for a in [0,ax]:
        D=K-1+eps+2*a; z=K-s-ax
        for h in np.linspace(.005,.5,100):
          d=dbest(h)
          e=min(Ek(2,h,d,D,s,z),Ek(3,h,d,D,s,z))
          worst=max(worst,e/h)
print("JZ worst min_k E_k/h",worst)
# Balanced (with outer -a-x), lambda=.0595, s in [1.2909,1.3604]
lam=.0595;worst=-9;arg=None
for K in np.linspace(5/3,1.68,5):
  for s in np.linspace(1.2909,1.3604,50):
    for a in np.linspace(0,lam,7):
      for x in np.linspace(0,lam-a,4):
        D=K-1+eps+2*a; z=K-s-x
        for h in np.linspace(.002,.5,120):
          d=dbest(h)
          e=min(Ek(k,h,d,D,s,z) for k in (2,3,4))-a-x
          if e>worst: worst=e;arg=(K,s,a,x,h)
print("balanced worst min_k E_k (after -a-x)",worst,arg)
# stress: lambda=.067
lam=.067;worst=-9
for K in [1.68]:
  for s in np.linspace(1.2909,1.3604,200):
    a=lam;x=0;D=K-1+eps+2*a;z=K-s-x
    for h in np.linspace(.15,.35,200):
        d=dbest(h); e=min(Ek(k,h,d,D,s,z) for k in (2,3,4))-a-x; worst=max(worst,e)
print("lambda .067 worst",worst)
# W_I closed form vs direct 2D quadrature
from scipy import integrate
from math import log
M=20000/1599; C=4000/119; T=.6801; A=1.291; B=1.414
I0=integrate.quad(lambda s: log(2*s-1),A,B)[0]
I1=integrate.quad(lambda s: log(T/(s-T)),A,2*T)[0]
print("W_I closed form",M*I0+(C-M)*I1)
# outer-band k table
D0=.68201;K0=5/3
rows=[(1.3645,1.4383,3),(1.4383,1.4951,4),(1.4951,1.5292,5),(1.5292,1.5519,6),(1.5519,1.5682,7),(1.5682,1.5804,8),(1.5804,1.5974,10),(1.5974,1.6088,12),(1.6088,1.6230,16),(1.6230,1.635,24),(1.635,K0-.005,180)]
for sl,su,k in rows: print("k",k,"additive margin",k*(K0-su-.001)-D0 if k<180 else k*.004-D0,"coef margin",sl-(1-1/(2*k))*2.4*D0)
