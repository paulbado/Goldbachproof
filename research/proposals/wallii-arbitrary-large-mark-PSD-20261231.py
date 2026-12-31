from fractions import Fraction as Q
import numpy as np
D=96_000_000; B=10**9
K=Q(5,3); a=Q(379,1500); b=Q(223,600); h=Q(1,2)
g=Q(1000000,138159); c=Q(161,1161); d0=Q(53,100)
f=[Q(t,100) for t in [-7,-12,-18,-24,-30,-36,-41,-46,-49,-52,-53,-53,-49,-43,-35,-24,-11,3,18,34,51,68,85,100]]
assert g*(b-a)==1-c
n=4800; lo=Q('.02'); hi=Q('.2499'); step=(hi-lo)/n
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
    l=lo+i*step; lw=lb_log((l+step)/l); F=f[i//200]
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
def inner(u,v):
    assert np.max(np.abs(v))<=2*B
    assert int(np.abs(u).sum())*2*B<2**63
    return int(u@v)
# Independent full continuum certificate for the enlarged conditional family.
T0=Q(29,100); T=coord(T0); m=1960
wstep=(b-T0)/m; assert wstep==Q(1,24000)
Wst=coord(wstep)
assert Wst%2==0
# All residual marks when a part >theta exists have f<=0 and |f(x)|<=6x.
assert all(F<=0 and abs(F)<=6*(lo+i*(hi-lo)/24)
           for i,F in enumerate(f) if lo+i*(hi-lo)/24<=b-T0)
assert 6*(b-T0)<2*d0
# Certify q(w)>t^2 uniformly for theta<=w<=b.  q(w)-t^2 is
# the integral of f^2+2tf and the pair integral restricted x+y<=w.
# In replacing pair cell sum by midpoint, boundary disagreement lies in
# |x+y-w|<=step, whose abs-integral is <=2 step WV/lo.
prefix=np.r_[0,np.cumsum(cv,dtype=np.int64)]
ix0=np.searchsorted(S,T); ix1=np.searchsorted(S,H,side='right')
qdelta_min=Q(int(w1.sum())+int(prefix[ix0:ix1+1].min()),B)
qdelta_err=eps1+eps2+2*step*WV/lo
assert qdelta_min-qdelta_err>Q(528,10000)
print('lower q(w)-t^2',float(qdelta_min-qdelta_err))

# Scalar exact necessary parameter/derivative bounds for
# delta(w)=(alpha(w)-1)/(1-log(w/theta)), w>=theta.
pmax=(b-T0)/T0
amax=2/(g*(h-b)); amin=2/(g*(h-T0))
ader=2/(g*(h-b)**2)
dmax=(amax-1)/(1-pmax)
ddmax=ader/(1-pmax)+(amax-1)/(T0*(1-pmax)**2)
assert 1<amin<=amax<Q(22,10) and pmax<Q(3,10)
assert dmax<2 and ddmax<34
assert dmax*pmax<Q(1,2)
Lw=ddmax*pmax+dmax/T0
assert Lw<20
# p(v) at scale B by same certified eight-term log used in base proof.
# Exact truncation/rounding error <50/B for z<=.2.
def logpos(v):
    v=np.maximum(v,T)
    z=(v-T)*B//(v+T)
    assert np.max(z)<=B//5
    z2=z*z//B; p=z.copy(); ans=p.copy()
    for j in range(1,8):
        p=p*z2//B; ans=ans+p//(2*j+1)
    return 2*ans
def proof_kernel(s):
    acc=np.zeros(len(s),dtype=np.int64)
    for w in range(T+Wst//2,H,Wst):
        pp=int(logpos(np.int64(w)))
        # alpha(w) scaled, exact division, no floating computation.
        al=2*B*g.denominator*D//(g.numerator*(coord(h)-w))
        dl=(al-B)*B//(B-pp)
        assert 0<=dl<2*B
        di=pp-logpos(np.int64(w)-s)
        assert 0<=di.min()<=di.max()<B//2
        acc+=np.where(w>=s,dl*di//B,0)
    assert acc.max()<m*B//2 and int(acc.max())*g.numerator<2**63
    return acc*g.numerator//(24000*g.denominator)

pX=proof_kernel(X); pS=proof_kernel(S)
# r_delta(s) = g*int_{theta}^{b} 1_{s<=w} delta(w)
#             (p(w)-p(w-s))dw, Lipschitz in s <=
# g*((b-theta)*dmax/theta + .5) accounting for endpoint.
Ls=g*((b-T0)*dmax/T0+Q(1,2))
# Midpoint integration w error: at most one crossing cell, pay .5*step;
# on other cells Lw*step/2. Fixed point logpos error 50/B, alpha 1/B,
# delta error < 150/B; integrand error <500/B, final kernel floor <1/B.
err_w=g*((b-T0)*Lw*wstep/2+wstep/2+(b-T0)*Q(500,B))+Q(1,B)
# Kernel magnitude < .5*g*(b-theta)<1.
assert Q(1,2)*g*(b-T0)<1
err_delta=Ls*step*(W1/2+WV**2)+err_w*(W1+WV**2)+eps1+eps2
err0=g*step*(W1/2+WV**2)+10*Q(abs1+abs2,B**2)+(eps1+eps2)
q0=Q(inner(w1,r0(X))+inner(cv,r0(S)),B**2)+c*d0*d0
qd=Q(inner(w1,pX)+inner(cv,pS),B**2)
upper=q0+qd+err0+err_delta
print('base',float(q0),'correction',float(qd),'errors',float(err0),float(err_delta),'upper',float(upper))
assert upper<Q(-3,2500),upper
# Uniform bound on F=(X+t)^2 on S.  With two positive marks, both
# lie in first positive bin; three exceed b.  In all cases X<=1.
pos=lo+17*(hi-lo)/24
assert 3*pos>b and b-pos<lo+18*(hi-lo)/24 and 2*f[17]<1
assert all(abs(F)<=6*(lo+i*(hi-lo)/24) for i,F in enumerate(f))
assert max((6*b-d0)**2,(1+d0)**2)<3
print('TV lower',float((-upper)/3))
assert (-upper)/3>Q(1,2500)
