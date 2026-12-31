import numpy as np
from scipy import integrate
from math import log
K=5/3;a=379/1500;b=223/600;g=1e6/138159;th=33/125;c=161/1161
def Lf(t,th=th):
    T=max(th,t); return T*log(T/th)-T+th
def r(s,dl,th=th):
    l=min(max(a,s),b)
    if s>=b: return 1.0
    return 1-g*((b-l)+dl*(Lf(b-s,th)-Lf(l-s,th)-Lf(b,th)+Lf(l,th)))
def moments(dl):
    I=(.06,.18);J=(.20,.2499)
    R=lambda B: integrate.quad(lambda x:r(x,dl)/x,*B,limit=200,points=[a,th] )[0]
    T=lambda B,D: integrate.dblquad(lambda y,x: r(x+y,dl)/(x*y),B[0],B[1],D[0],D[1],epsabs=1e-11)[0]
    RI,RJ=R(I),R(J);TII,TIJ,TJJ=T(I,I),T(I,J),T(J,J)
    e4=-(27/5)*RI+49*RJ+9*TII-30*TIJ+25*TJJ+(144/25)*c
    e5=-6*RI+50*RJ+9*TII-30*TIJ+25*TJJ+6*c
    return RI,RJ,TII,TIJ,TJJ,e4,e5
for dl in [0,.1,.13,.17]:
    print(dl,moments(dl))
# sanity: brute check r(s) by direct integration of tilt factor at dl=.1
def rdirect(s,dl):
    f=lambda w: g*(1+dl*(max(0,log((w-s)/th)) - max(0,log(w/th)))) if w>s else 0
    lo=max(a,s)
    if lo>=b: return 1
    return 1-integrate.quad(f,lo,b,points=[th,th+s])[0]
for s in [.05,.1,.2,.26,.3,.36]:
    print(s,r(s,.1),rdirect(s,.1))
# one-mark family: 24-bin test, spot theta,delta
vals=np.array([-7,-12,-18,-24,-30,-36,-41,-46,-49,-52,-53,-53,-49,-43,-35,-24,-11,3,18,34,51,68,85,100])/100
edges=np.linspace(.02,.2499,25)
def Q(dl,th):
    tot=c*.53**2
    for i in range(24):
        fi=vals[i]
        tot+=integrate.quad(lambda x:(fi**2+1.06*fi)*r(x,dl,th)/x,edges[i],edges[i+1])[0]
    # double integral via grid
    n=600; xs=np.linspace(.02,.2499,n+1); xm=(xs[:-1]+xs[1:])/2; hx=xs[1]-xs[0]
    fv=vals[np.minimum(((xm-.02)/(edges[1]-edges[0])).astype(int),23)]
    wv=fv*hx/xm
    S=0.0
    rr=np.vectorize(lambda s: r(s,dl,th))
    Xs=xm[:,None]+xm[None,:]
    S=np.sum(np.outer(wv,wv)*rr(Xs))
    return tot+S
def dmax(th):
    if th>=a: return 2/(g*(.5-th))-1
    return (2/(g*(.5-a))-1)/(2-a/th)
for th in [.25,.2527,.26,.274,.3,.33,.37]:
    print("theta",th,"dmax",dmax(th),"Q(0)",Q(0,th),"Q(dmax)",Q(dmax(th),th),"Q(-1)",Q(-1,th))
