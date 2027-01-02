"""Exact single top-subbin cut, independent of floating optimization.
Targets: all-row strict BV mixed conditional count moments.
Run beside existing PR #121 support files and the 381-atom certified witness.
"""
from pathlib import Path
from fractions import Fraction as F
from math import floor,ceil
import runpy,json,sys
root=Path(__file__).resolve().parent
m=runpy.run_path(str(root/'chatgpt-2026-12-30-wall-II-mixed-slack-flow.py'))
f=m['f'];b0=m['b0'];j=m['j'];D=m['D'];L=m['L'];U=m['U'];d=m['d'];h=m['h'];slack=m['slack'];T=b0['tupleT']
# One marked subbin J=(7/80,1/10] within B0=(1/20,1/10].
a=F(3,80);l=L[0]+a;u=U[0];assert l==F(7,80) and u==F(1,10)
# LP-proposed coefficients, now an explicit rational array, independent of the optimizer.
beta=[((),'1','0.01171449'),((),'Z2','-10.599258943'),(((1,1),),'Z','0.946507152'),(((1,1),),'Z2','4.848300311'),(((2,1),),'RZ','5.249124608'),(((3,1),),'RZ','14.672126094'),(((4,1),),'Z','0.068113305'),(((5,1),),'1','-0.002888758'),(((0,2),),'Z2','1.406971946'),(((0,1),(3,1)),'1','-0.005925743'),(((1,2),),'Z','-2.454691066'),(((1,1),(2,1)),'1','-0.112599953'),(((0,2),(1,1)),'1','-0.063066278')]
# All constants checked directly via inherited rational log bounds.
tab={(): (F(1),F(1))}|{lab[1]:(lo,hi) for lab,lo,hi in f['eq'] if lab[0]=='T'}
llo,lhi=j['logb'](U[0]/L[0]);slo,shi=j['logb'](u/l)
fac={'1':(0,F(1)),'R':(1,d),'Z':(1,F(1,2)),'R2':(2,3*d*d/2),'RZ':(2,5*d/6),'Z2':(2,F(1,2))}
rows=[]
for ids,typ,b in beta:
    b=F(b);lo,hi=tab[ids];count=dict(ids).get(0,0);k,fr=fac[typ]
    assert sum(U[i]*n for i,n in ids)+U[0]+k*d<h
    rows.append((ids,typ,b,lo*(1+count/lhi)*slo*fr,hi*(1+count/llo)*shi*fr))
lo=sum(b*(l0 if b>=0 else u0) for ids,typ,b,l0,u0 in rows)
norm=sum(abs(b)*u0 for ids,typ,b,l0,u0 in rows)
assert norm>0
A=json.load(open(sys.argv[1] if len(sys.argv)>1 else 'chatgpt-2026-12-30-wall-II-shared-flow-intermediate-witness.json'))
pts=[b0['point'](p[:5]) for p in A['points']];W=[F(p[-1]) for p in A['points']];err=[F(A['correction_bound'])*v if i in A['basis'] else F(0) for i,v in enumerate(W)]
for integer in [False,True]:
    H=[]
    for p in pts:
        n=p[1];S=slack(p);B=sum(n[i]*D[i] for i in range(1,len(n)))
        L0=max(F(0),(S-B-n[0]*a)/(D[0]-a));U0=min(F(n[0]),S/a)
        if integer:L0=ceil(L0);U0=floor(U0)
        assert L0<=U0,(p,L0,U0)
        Q=sum(b*T(n,ids)*m['fact'](p,typ) for ids,typ,b,l0,u0 in rows)
        H.append(Q*(U0 if Q>=0 else L0))
    sup=sum(w*v+e*abs(v) for w,e,v in zip(W,err,H));gap=(lo-sup)/norm
    print('integer' if integer else 'fractional','target lower',float(lo),'support upper',float(sup),'norm upper',float(norm),'relative defect lower',float(gap))
    assert gap>(F('.47578') if integer else F('.37185'))

if len(sys.argv)>2:
    X=[[F(v) for v in x] for x in json.load(open(sys.argv[2]))['x']]
    assert len(X)==len(pts)
    for p,x in zip(pts,X):
        assert len(x)==len(D) and sum(x)==slack(p)
        assert all(0<=v<=D[k]*p[1][k] for k,v in enumerate(x))
    old=[]
    for key,l0,u0 in m['target_rows']('oldmix'):
        v=[m['rowfactor'](p,key)*x[key[1]] for p,x in zip(pts,X)]
        low=sum((w-e)*t for w,e,t in zip(W,err,v))
        high=sum((w+e)*t for w,e,t in zip(W,err,v))
        old.append(max(1-low/u0,high/l0-1))
    for key,u0 in m['selected_rows']('sel'):
        v=[m['rowfactor'](p,key)*x[key[1]] for p,x in zip(pts,X)]
        high=sum((w+e)*t for w,e,t in zip(W,err,v))
        old.append(high/u0-1)
    upper=max(old)
    print('oldmixsel exact primal upper',float(upper))
    assert upper<F('.1101503')
    assert gap-upper>F('.3656305')
    print('integer-mark strict normalized gain >',float(gap-upper))
