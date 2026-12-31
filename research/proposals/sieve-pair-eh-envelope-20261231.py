from fractions import Fraction as F
from math import ceil
K=F(5,3)
a=F(2,3)
delta=F(1,3000)
h=F(93,100)
S=[h+F(10,16),K-delta,K-delta]
T=[S[0]-a,S[1]-a,S[2]-F(11,16)]
ratio=[F(3,2)*s*(1-a/t) for s,t in zip(S,T)]
level=[K-t+2*t/(3*s) for s,t in zip(S,T)]
assert ratio==[F(124089,213200),F(4994001,5998000),F(9363127,11746000)]
assert level==[F(648911,559800),F(16000999,14997000),F(10792291,9998000)]
discount=[F(4179,10000),F(1673,10000),F(2028,10000)]
assert all(F(1,2)<r<F(5,6) and r<1-d for r,d in zip(ratio,discount))
assert all(F(1)<l<F(4,3) for l in level)
assert F(3,2)*K*(1-a)==F(5,6)
assert K-1+F(2,3)/K==F(16,15)
def group(u,t):
    s=u+t
    return ceil(16*(min(u,h)+min(t,h)-h+(max(F(0),2*h/3-s/2) if s<=K-F(1,2) else 0)))
def rel(u,t,theta=F(1)):
    return F(3,2)*(theta-K+t)*(int(t>=a)+int(u>=a)*u/t)
# Approach group maxima from the strict interior with u>a.
for idx in range(3):
    for e in [F(1,10**k) for k in range(5,12)]:
        u=(a if idx<2 else F(11,16))+e
        t=T[idx]-2*e
        assert F(1,2)<u<t<1 and u+t<K-delta and group(u,t)==idx+10
        r=rel(u,t)
        assert ratio[idx]-20*e<r<ratio[idx]
        assert rel(u,t,level[idx])<=1
# Exact rational grid diagnostics, not proof of global inequalities.
d=360
count=0
for i in range(d//2+1,d):
    for j in range(i+1,d):
        u,t=F(i,d),F(j,d)
        if u+t>K-delta:continue
        g=group(u,t)
        if g not in (10,11,12):continue
        idx=g-10
        r=rel(u,t)
        assert r<=ratio[idx]
        assert rel(u,t,level[idx])<=1
        # Compare both positive denominators (if opposite switch admissible):
        if u>a: assert u*(t-a)>t*(u-a)
        count+=1
for g,r,l,dsc in zip((10,11,12),ratio,level,discount):
    print(g,'ratio',r,float(r),'allowed discount',float(dsc),'level threshold',l,float(l))
print('strict interior and',count,'rational grid diagnostics passed')
