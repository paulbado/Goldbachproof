from fractions import Fraction as Q
import numpy as np
D=48_000_000; B=10**9
K=Q(5,3); a=Q(379,1500); b=Q(223,600); h=Q(1,2)
g=Q(1000000,138159); c=Q(161,1161); d0=Q(53,100)
f=[Q(t,100) for t in [-7,-12,-18,-24,-30,-36,-41,-46,-49,-52,-53,-53,-49,-43,-35,-24,-11,3,18,34,51,68,85,100]]
n=2400; lo=Q('.02'); hi=Q('.2499'); step=(hi-lo)/n
def coord(x):
    v=x*D; assert v.denominator==1
    return int(v)
A=coord(a); H=coord(b)
X=np.array([coord(lo+(Q(i)+Q(1,2))*step) for i in range(n)],dtype=np.int64)
S=np.array([2*X[0]+i*(X[1]-X[0]) for i in range(2*n-1)],dtype=np.int64)
assert S[-1]<D//2 and max(X)<A
def lb_log(x):
    z=(x-1)/(x+1); assert 0<=z<Q(1,100)
    pl=2*sum(z**(2*j+1)/Q(2*j+1) for j in range(5))
    tail=2*z**11/(11*(1-z*z))
    assert tail<Q(1,B**2)
    return pl
w1=[]; wv=[]
for i in range(n):
    l=lo+i*step; lw=lb_log((l+step)/l); F=f[i//100]
    w1.append(int((B*(F*F+2*d0*F)*lw).__floor__()))
    wv.append(int((B*F*lw).__floor__()))
w1=np.array(w1,dtype=np.int64);wv=np.array(wv,dtype=np.int64)
abs1=int(np.abs(w1).sum()); absv=int(np.abs(wv).sum())
assert absv**2<2**62
cv=np.convolve(wv,wv)//B
abs2=int(np.abs(cv).sum())
assert (abs1+abs2)*2*B<2**63
eps1=Q(2*n,B)
eps2=eps1*(2*Q(absv,B)+eps1)+Q(2*n-1,B)
W1=Q(abs1,B)+eps1; WV=Q(absv,B)+eps1
assert W1<3 and WV<2
def Gtimes(v):
    assert np.max(np.abs(v))<4*B
    return v*g.numerator//g.denominator
def r0(s):
    l=np.clip(s,A,H)
    return B-Gtimes((H-l)*B//D)
def L(x,T):
    x=np.maximum(x,T)
    z=(x-T)*B//(x+T)
    assert np.max(z)<B//5
    z2=z*z//B; p=z.copy(); l=p.copy()
    for j in range(1,8):
        p=p*z2//B
        l=l+p//(2*j+1)
    l=2*l
    return x*l//D-(x-T)*B//D
def r1(s,T):
    l=np.clip(s,A,H)
    return Gtimes(L(np.int64(H),T)-L(l,T)-L(H-s,T)+L(l-s,T))
def inner(u,v):
    assert np.max(np.abs(v))<=2*B
    assert int(np.abs(u).sum())*2*B<2**63
    return int(u@v)
theta_min=Q(1,4)
def dmax(t,l=None):
    if l is None: l=t
    if l<a:
        # split at a below; upper bound from w down to a
        assert t<=a
        return (2/(g*(h-a))-1)/(2-a/l)
    return 2/(g*(h-t))-1
dbar=dmax(b); assert dbar<Q(6,5)
Ls0=g;Ls1=g*((b-a)+(b-theta_min))/theta_min; Lt=g*(b-a)/theta_min
err0=Ls0*step*(W1/2+WV**2)+10*Q(abs1+abs2,B**2)+(eps1+eps2)
err1=Ls1*step*(W1/2+WV**2)+3000*Q(abs1+abs2,B**2)+(eps1+eps2)
q0=Q(inner(w1,r0(X))+inner(cv,r0(S)),B**2)+c*d0*d0
stride=D//10000
worst=Q(-100); worstT=0
for l,r in [(t,min(t+stride,u)) for v,u in [(coord(theta_min),A),(A,H)] for t in range(v,u,stride)]:
    mid=(l+r)//2; dz=dmax(Q(r,D),Q(l,D))
    q1=Q(inner(w1,r1(X,mid))+inner(cv,r1(S,mid)),B**2)
    errt=Lt*Q(max(mid-l,r-mid),D)*(W1+WV**2)
    upper=q0+err0+max(dz*max(Q(0),q1+err1+errt),Q(51,50)*max(Q(0),-q1+err1+errt))
    if upper>worst:worst,worstT=upper,mid
print('q0',float(q0),'error0',float(err0),'error1',float(err1),'worst',float(worst),'theta',worstT/D)
assert worst<Q(-7,1000),worst
