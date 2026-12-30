#!/usr/bin/env python3
"""Exact rational margins and conservative cell lower deficit bounds for adaptive mixed cap."""
from fractions import Fraction as F
D=F
loK,hiK=F(5,3),F('1.68')
alpha=F('.0005'); eps=F('.00001'); delta=F('.00005')
lam=F('.1598'); cap=2/lam
u0,u1=F('.501'),F('.647'); s0,s1=F('1.291'),F('1.414')
w0,w1=loK-s1,hiK-s0
# Mixed large conductor
mhi=[alpha, (F('.682')-(hiK-1)-eps)/2, (1-F('.80')-eps)/2,
     1-hiK/2-lam-eps]
assert min(mhi)==F('.00019')
# Small conductor theta<=.42
mlo=[w0-alpha-F('.15'), w0-alpha-F('.42')/2,F('.15')/2,
     min((u0-F('.42'))/2,s0/2-F('.42')-alpha)]
assert min(mlo)>F('.03')
# g=(theta-u)_+/2+delta. In A, derivative margin at theta<=u
# then theta<=h+eps, theta-u>0. Max cofactor demand at theta=h+eps.
A=[min(3*w0-u1,4-hiK-3*F('.772'))-3*alpha-4*eps-6*delta,
   min(F('.42'),u0)-w1-2*delta,
   min(w0,1-F('.772'))-alpha-eps-2*delta]
# In B, t>=.772, 1.28+3u-4t>=.004 gives u>=.604
uB=F('.604')
wBmax=hiK-uB-F('.772')
assert wBmax==F('.304')
# B low theta <=.62: g<=.00805; B high theta: 2-difference
B1=[3*w0-3*alpha-F('.62')-6*(F('.62')-uB)/2-6*delta,
    min(F('.42'),uB)-wBmax-2*delta,
    w0-alpha-(F('.62')-uB)-2*delta]
B2=[min(4*w0-u1,F('.004'))-4*alpha-8*eps-14*delta,
    min(F('.62')-2*wBmax,F('.002'))-2*delta,
    min(w0,2-hiK+uB-F('.80'))-alpha-2*eps-4*delta]
assert all(v>0 for v in mhi+mlo+A+B1+B2)
print('cap:',cap,float(cap))
for n,v in [('high',mhi),('small',mlo),('A',A),('B1',B1),('B2',B2)]:
    print(n, [str(i) for i in v], [float(i) for i in v])

def inside_A(u,s):
    t=s-u
    return u0<=u<=u1 and s0<=s<=s1 and F('.682')<=t<=F('.772')
def inside_B(u,s):
    t=s-u
    return (u0<=u<=u1 and s0<=s<=s1 and F('.772')<=t<=F('.80')
            and F('1.28')+3*u-4*t>=F('.004') and 3*u+2*t>=F('3.362'))
old=[(F('.580'),F('.610'),F('1.295'),F('1.350')),
     (F('.627'),F('.665'),F('1.350'),F('1.397')),
     (F('.628'),F('.690'),F('1.397'),F('1.414'))]
def inside_old(u,s,j):
    a,b,c,d=old[j]; return a<=u<=b and c<=s<=d

def bound(rho,xl,xh,yl,yh):
    # Rounded-down rational on a grid, avoids very large rational denominator sums.
    scale=10**13
    totA=totB=totUnion=0; areaA=areaB=areaUnion=0
    step=F('.001')
    for i in range(146):
        l=F('.501')+i*step; r=l+step
        if l<xl or r>xh: continue
        for j in range(123):
            b=F('1.291')+j*step; top=b+step
            if b<yl or top>yh: continue
            corners=((l,b),(l,top),(r,b),(r,top))
            isA=all(inside_A(*p) for p in corners)
            isB=all(inside_B(*p) for p in corners)
            isOld=any(all(inside_old(*p,k) for p in corners) for k in range(3))
            if not (isA or isB or isOld): continue
            assert 2*r<b
            val=max(0,step**2*(rho-cap/(l*(b-l))))
            n=(scale*val).__floor__()
            if isA: totA+=n; areaA+=1
            if isB: totB+=n; areaB+=1
            if isA or isB or isOld: totUnion+=n; areaUnion+=1
    return ([F(totA,scale),F(totB,scale),F(totUnion,scale)],
            [areaA,areaB,areaUnion])
f1=bound(F('.875')/(F('.146')*F('.119')),F('.501'),F('.647'),F('1.295'),F('1.414'))
f2=bound(F('.866')/(F('.1444')*F('.1189')),F('.501'),F('.6454'),F('1.291'),F('1.4099'))
for n,(vals,areas) in [('original',f1),('translation',f2)]:
    print(n, [str(v) for v in vals], [float(v) for v in vals], areas)
assert f1[0][-1]>F('.15')
assert f2[0][-1]>F('.14')
# Parent's adaptive donor field, previous-three-rectangle countermodel.
# Use exact table; cells trimmed in both coordinates by 1e-6.
from pathlib import Path
import runpy
p=Path(__file__).with_name('chatgpt-2026-12-30-wall-II-mixed-redistribution.py')
if p.exists():
    donor=runpy.run_path(str(p))
    cells=donor['cells']
    totals=0; nbad=0; maxdef=(F(0),None); scale=10**13; step=F('.001')
    for i in range(146):
        l=F('.501')+i*step; r=l+step
        for j in range(123):
            b=F('1.291')+j*step; top=b+step
            corners=((l,b),(l,top),(r,b),(r,top))
            if not (all(inside_A(*x) for x in corners) or all(inside_B(*x) for x in corners)):
                continue
            h=next((h for a,c,d,e,h in cells if a<=l<r<=c and d<=b<top<=e),0)
            assert 2*r<b
            diff=h-cap/(l*(b-l))
            if diff>0:
                totals+=(scale*step**2*diff).__floor__(); nbad+=1
                if diff>maxdef[0]: maxdef=(diff,(l,r,b,top,h))
    print('adaptive table deficit:',F(totals,scale),float(F(totals,scale)), 'positive cells:',nbad)
    print('max deficit density:',maxdef)
    assert F(totals,scale)>F('.01')
