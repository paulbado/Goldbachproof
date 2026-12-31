#!/usr/bin/env python3
"""Exact rational enclosure of a signed C second moment. No floating proof steps."""
from fractions import Fraction as Q
from functools import lru_cache
import sys
K=Q(5,3); a=Q(379,1500); b=Q(223,600)
g=Q(1000000,138159); c=Q(161,1161); theta=Q(33,125)
delta=Q(sys.argv[1]) if len(sys.argv)>1 else Q(1,10)
assert 0<=delta<=Q(17,100)
scale=10**12
def floor(x): return Q((x*scale).__floor__(),scale)
def ceil(x): return Q((x*scale).__ceil__(),scale)
@lru_cache(None)
def logbounds(x):
    assert x>=1
    z=(x-1)/(x+1)
    N=12
    low=2*sum((z**(2*i+1)/Q(2*i+1) for i in range(N)),Q(0))
    hi=low+2*z**(2*N+1)/(Q(2*N+1)*(1-z*z))
    return floor(low),ceil(hi)
@lru_cache(None)
def Lbounds(x):
    x=max(theta,x)
    lo,hi=logbounds(x/theta)
    return x*lo-x+theta,x*hi-x+theta
@lru_cache(None)
def rbounds(s):
    l=min(max(a,s),b)
    p0,p1=Lbounds(b); pl0,pl1=Lbounds(l)
    q0,q1=Lbounds(b-s); ql0,ql1=Lbounds(l-s)
    lo=1-g*((b-l)+delta*(q1-ql0-p0+pl1))
    hi=1-g*((b-l)+delta*(q0-ql1-p1+pl0))
    assert 0<lo<=hi
    return floor(lo),ceil(hi)
def cells(a,b,step):
    ans=[]
    while a<b:
        y=min(a+step,b)
        lo,hi=logbounds(y/a)
        ans.append((a,y,lo,hi));a=y
    return ans
def first(cells):
    lo=hi=Q(0)
    for x,y,l,h in cells:
        lo+=l*rbounds(x)[0]
        hi+=h*rbounds(y)[1]
    return floor(lo),ceil(hi)
def second(A,B):
    lo=hi=Q(0)
    for x,y,l,h in A:
        for z,w,m,n in B:
            lo+=l*m*rbounds(x+z)[0]
            hi+=h*n*rbounds(y+w)[1]
    return floor(lo),ceil(hi)
def report(a,b):
    print(a,*(float(t) for t in b))
if __name__=='__main__':
    assert g*(b-a)==1-c
    A=cells(Q('.06'),Q('.18'),Q('.0005'))
    B=cells(Q('.20'),Q('.2499'),Q('.0005'))
    assert max(A[-1][1],B[-1][1])*2<Q(1,2)
    R1,R2=first(A),first(B)
    T11,T12,T22=second(A,A),second(A,B),second(B,B)
    for label,X in zip(('R_I','R_J','T_II','T_IJ','T_JJ'),(R1,R2,T11,T12,T22)):
        report(label,X)
    # E_C (3*N_I - 5*N_J - 12/5)^2.
    # = (9-72/5)R1 + (25+24)R2 +9*T11-30*T12+25*T22 + (144/25)c
    E= -Q(27,5)*R1[0]+49*R2[1]+9*T11[1]-30*T12[0]+25*T22[1]+Q(144,25)*c
    print('delta',delta,'rational upper bound', E, float(E))
    if delta==Q(1,10): assert E < -Q(87,1000)
    if delta==0: assert E < -Q(255,1000)
    if delta==Q(13,100): assert E < -Q(36,1000)
    print('Certified strictly negative: ', E<0)
    if delta<=Q(13,100): assert E<0
    # Integer lattice support: (L-2)(L-3)>=0 for every integer L.
    U=-6*R1[0]+50*R2[1]+9*T11[1]-30*T12[0]+25*T22[1]+6*c
    print("Integer cut upper",U,float(U))
    if delta==Q(1,10): assert U < -Q(12,100)
    if delta==Q(13,100): assert U < -Q(7,100)
    if delta==Q(17,100): assert U < -Q(6,1000)
