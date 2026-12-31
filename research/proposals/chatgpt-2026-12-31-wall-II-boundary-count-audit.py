"""Exact unconditioned whole-bin top/bottom boundary occupancy audit."""
from fractions import Fraction as F
from pathlib import Path
import runpy,json,sys
root=Path(__file__).resolve().parent
m=runpy.run_path(str(root/'chatgpt-2026-12-30-wall-II-mixed-slack-flow.py'))
f=m['f'];b0=m['b0'];j=m['j'];D=m['D'];L=m['L'];U=m['U'];slack=m['slack']
for path in sys.argv[1:]:
    A=json.load(open(path));pts=[b0['point'](p[:5]) for p in A['points']];W=[F(p[-1]) for p in A['points']];err=[F(A['correction_bound'])*v if i in A['basis'] else F(0) for i,v in enumerate(W)]
    print(path,'points',len(pts))
    for side in ['top','bottom']:
        S=[sum(n*dd for n,dd in zip(p[1],D))-slack(p) if side=='top' else slack(p) for p in pts]
        z=sum((w-e) for p,w,e,s in zip(pts,W,err,S) if s==0 and sum(p[1])>0)
        b=sum((w-e)*sum(u*n for u,n in zip(U,p[1])) for p,w,e,s in zip(pts,W,err,S) if s==0)
        print(side,'boundary mass ≥',float(z),'weighted ≥',float(b))
        for eps in [F(1,320),F(1,640),F(1,1280),F(1,2560)]:
            cap=sum(u*j['logb'](u/(u-eps) if side=='top' else (l+eps)/l)[1] for l,u in zip(L,U));actual=sum((w-e)*(p[2]-p[3]) for p,w,e,s in zip(pts,W,err,S) if s<eps)
            print(' eps',str(eps),'weighted upper',float(cap),'lower',float(actual),'gap',float(actual-cap))
            if eps==F(1,2560):
                if len(pts)==381:assert actual-cap>F('.01179069' if side=='top' else '.00447304')
                if len(pts)==297:assert actual-cap>F('.01471613' if side=='top' else '.00956897')
