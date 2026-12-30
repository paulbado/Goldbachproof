"""Addendum 1 check (#161): harmonic upper-tail cut, comment 8233923341.
Run from research/proposals on #121 head (ad27f92 or later):
  python ../audits/claude-2026-12-30-audit-121-transport-htail.py
Uses the repo refined subcells and logb enclosure, independent of the comment code."""
import runpy,json,sys
from fractions import Fraction as F
from pathlib import Path
root=Path('.').resolve()
j=runpy.run_path(str(root/'chatgpt-2026-12-30-wall-II-continuum-joint.py'))
b0=j['b0'];d=j['d'];h=j['h'];L=j['L'];wb=j['wb']
print('d',d,'h',h,'L',L[:5],'wb0',wb(0),'wb4',wb(4))
ids=((0,1),(3,1));R=F(13,160);l=wb(0)[0];y=wb(4)[1]
on=j['refined'](ids);print('subcells',len(on),on[0])
U=F(0)
for tt,wt in on:
    ll=max(l,tt,tt+R)
    if ll<y: U+=wt*2*j['logb']((h-ll)/(h-y))[1]
print('RHS upper',float(U))
D=json.load(open('chatgpt-2026-12-30-wall-II-harmonic-transport-witness.json'))
tot=F(0);idx=[]
for i,p in enumerate(D['points']):
    g,n,w,r,z,W=p[0],p[1],F(p[2]),F(p[3]),F(p[4]),F(p[5])
    T=b0['tupleT'](n,ids)
    if g<5 and T and r>=R: tot+=T*W;idx.append((i,g,n,p[3]))
print(idx);print('raw',tot,float(tot),'lower',float(tot*(1-F(23,10**6))),'gap',float(tot*(1-F(23,10**6))-U))
# also r just below R?
near=[(i,p[3]) for i,p in enumerate(D['points']) if p[0]<5 and b0['tupleT'](p[1],ids) and F(p[3])<R]
print('below R',near[:10])
