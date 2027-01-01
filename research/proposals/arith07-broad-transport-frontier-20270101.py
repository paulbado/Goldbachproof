#!/usr/bin/env python3
"""Exact broad-b frontier for arith06 signed dual; no floating optimization."""
from fractions import Fraction as F
import importlib.util
from pathlib import Path
from sympy import Poly
s=importlib.util.spec_from_file_location('a06',Path(__file__).with_name('arith06-signed-corner-exact-reference-20270101.py'))
a=importlib.util.module_from_spec(s);s.loader.exec_module(a);m=a.m
cc,_,_,co,ll,gg=m.DATA[-1]
c=F(cc);ws=list(map(F,m.WS));Q=[F(x,m.SCALE) for x in co];lam=F(ll,m.SCALE);g=[F(x,m.SCALE) for x in gg]
plateau=m.gv(ws,g,m.a0);delta=plateau-m.gv(ws,g,m.u)

def high_deficit(K):
    """Lower/upper intervals for H(K), including K >= a0+1."""
    tot=F(0),F(0);D=6-K
    for w0,w1 in zip(ws,ws[1:]):
        l=max(m.z,K-w1);r=min(F(1),K-w0,K) # t=K-w
        if r<=l or K-(l+r)/2>=m.a0:continue
        A,B=m.coeff_at(ws,g,K-(l+r)/2)
        # f(K-t)=plateau-A-B*K+B*t
        log1=m.logbr(r/l);log2=m.logbr((D-3*l)/(D-3*r))
        gam=m.scale(F(12,D),m.add(log1,log2))
        tot=m.add(tot,m.add(m.scale(plateau-A-B*K,gam),m.scale(4*B,log2)))
    return tot

assert c==F('.074') and lam>0 and delta==F('0.505610936805')
assert all(v==plateau for w,v in zip(ws,g) if w>=m.a0) and m.a0 in ws
assert m.verify(c,ws,Q,lam,g)==363
# Extend to arbitrary 0<=S<=w<=2: only new diagonal S=w>K1 needs checking.
p=Poly(m.rr(-lam/2-plateau)+m.rr(3*c*(lam-F('.5')))*m.x+m.rr(9*c*c)*m.x**2-sum(m.rr(q)*m.x**j for j,q in enumerate(Q)),m.x)
assert m.strict_positive(p,m.K1/(3*c),F(2)/(3*c))
assert (1-m.z)*48/(3-F(2))**2 < 9
assert high_deficit(2)==(0,0)
V=a.lb_shift(c,Q,'MV')+a.ref0(ws,g)[0]
assert V>F('.00598537035154')
H0=high_deficit(m.K0)
# Independent exact comparison: direct H0 + base-low terms agrees with original ref0 interval.
low=(m.b*m.gv(ws,g,m.u),)*2
for w0,w1 in zip(ws,ws[1:]):
    l=max(F(0),w0);r=min(m.u,w1)
    if r<=l:continue
    A,B=m.coeff_at(ws,g,(l+r)/2)
    tmp=m.add(m.scale(A+B/2-m.gv(ws,g,m.u),m.nu_br(l,r)),(-2*B*(r-l),-2*B*(r-l)))
    low=m.add(low,tmp)
alt=m.add(m.add(low,((1-m.b)*plateau,)*2),m.scale(-1,H0));old=a.ref0(ws,g)
assert max(alt[0],old[0])<=min(alt[1],old[1]),(alt,old)
# Table columns: K lower bound, b ceilings for h=.03,.05,.074. Strict common U/Ugrid are independent of K.
rows=[('5/3','.3112','.3147','.3163'),('1.67','.3145','.3180','.3196'),('1.674','.3183','.3218','.3234'),('1.678','.3218','.3253','.3270'),('1.68','.3236','.3271','.3287'),('1.70','.3380','.3415','.3431'),('7/4','.3518','.3553','.3569')]
cols=[('.03','.00178','.001775'),('.05','.00246','.002455'),('.074','.00275','.002745')]
for Kstr,*bs in rows:
    K=F(Kstr); H=high_deficit(K)
    gain=max(F(0),H0[0]-H[1]) # positivity rigorously from monotonicity, even K=K0
    print('K',Kstr,'H gain >=',float(gain),end=' ')
    for bstr,(hstr,Ustr,Ugstr) in zip(bs,cols):
        b,h,U,Ug=map(F,(bstr,hstr,Ustr,Ugstr))
        W=V+gain-delta*(b-m.b)-m.cap_tail(c,h,'IW')
        mu=c*h-h*h/2
        assert W>U and U/F('1.0005')>Ug>mu,(K,b,h,float(W-U))
        print('b',bstr,'h',hstr,'W>',float(W),end='; ')
    print(flush=True)
# Numerical falsification search for enlarged domain, separate from exact proof.
from random import Random
R=Random(2027010107)
for j in range(2000):
    w=F(2*R.randrange(10001),10000);S=w*F(R.randrange(10001),10000)
    assert (w-F('.5'))*(S+lam)>=sum(q*(S/(3*c))**i for i,q in enumerate(Q))+m.gv(ws,g,w)
# Sample monotonic H over the complete expanded support; rational intervals, positive gap on non-flat samples.
prev=H0
for j in range(1,101):
    K=m.K0+(2-m.K0)*F(j,100);v=high_deficit(K)
    assert v[1]<=prev[0]+F(1,10**14),(K,v,prev)
    prev=v
print('364 exact Sturm checks, 2000 synthetic enlarged transport rows, 100 H(K) checks passed; no Lean claimed.')
# Independent necessary lower b from inherited common six-defect budget (not used above).
for Kstr, *bs in rows:
    K=F(Kstr);D=6-K
    G=m.scale(12,m.add(m.scale(-m.z/D,m.logbr(1/m.z)), m.scale(F(1,3)-m.z/D,m.logbr((D-3*m.z)/(D-3)))))
    M=m.add((2*m.u,)*2,m.scale(-2*(F('.5')-m.u),m.logbr(F('.5')/(F('.5')-m.u))))
    bmin=m.scale(1/(K-m.u-m.z),m.add((K-F('.5')-m.z,)*2,m.scale(-1,m.add(G,M))))
    assert bmin[1]-bmin[0]<F(1,10**14)
    print('K',Kstr,'necessary b >=',float(bmin[0]))
