import numpy as np
from scipy import integrate
from math import log
eps=1e-5
def dbest(h):
    ds=[12/5,3/(1+h)]
    if h<=1/3: ds.append(max(2.01,3/(2-3*h)))
    return min(ds)
def Ek(k,h,d,D,s,z): return h*((1-1/(2*k))*d*D-s)+max(D-k*z,0)/(2*k)
for lam,Kmax in [(.075,1.67),(.075,1.68),(.08,1.67)]:
  worst=-9;arg=None
  for K in np.linspace(5/3,Kmax,5):
    for s in np.linspace(1.2909,1.3604,60):
      for a in np.linspace(0,lam,9):
        for x in np.linspace(0,lam-a,5):
          D=K-1+eps+2*a; z=K-s-x
          for h in np.linspace(.17,.5,200):
            d=dbest(h); e=min(Ek(k,h,d,D,s,z) for k in (2,3,4))-a-x
            if e>worst: worst=e;arg=(round(K,4),round(s,4),round(a,4),round(x,4),round(h,4))
  print("lam",lam,"Kmax",Kmax,"worst h>=.17",worst,arg)
# E* at h=.25 exact
K=1.67;a=.075;x=0
print("E*(.25)",.35*K-.6+.6*eps+.2*a-.75*x)
print("3z-D min",2*(5/3)-3*1.3604+1-eps-3*.075)
M=20000/1599;C=80/3;T=.6801;A=1.291;B=1.414
I0=integrate.quad(lambda s: log(2*s-1),A,B)[0]
I1=integrate.quad(lambda s: log(T/(s-T)),A,2*T)[0]
print("W_I",M*I0+(C-M)*I1)
