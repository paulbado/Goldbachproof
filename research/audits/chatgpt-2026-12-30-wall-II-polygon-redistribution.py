"""Rational verification of a second adaptive insertion and shape-wide upper tests.
Only stdlib. The sparse exception table is fixed data, not LP-dependent.
"""
from fractions import Fraction as F
from itertools import product
from math import floor,ceil
from pathlib import Path
import json
MIX=F(10000,799)
OLD=[(580,610,1295,1350),(627,665,1350,1397),(628,690,1397,1414)]
def meets(i,j):
    # integer .001 grid. Conservative intersection test for every controlled region.
    u,s=i+1,j+1; t0=j-u;t1=s-i
    base=u>=501 and i<=647 and s>=1291 and j<=1414
    A=base and t1>=682 and t0<=772
    B=base and t1>=772 and t0<=800 and 1276+7*u-4*j>=0 and u+2*s>=3362
    return A or B or any(u>=a and i<=b and s>=c and j<=d for a,b,c,d in OLD)
def covered(i,j,D):
    pts=list(product([i,i+1],[j,j+1]))
    def A(u,s):
        t=s-u
        return 501*D<=1000*u<=647*D and 1291*D<=1000*s<=1414*D and 682*D<=1000*t<=772*D
    def B(u,s):
        t=s-u
        return 501*D<=1000*u<=647*D and 1291*D<=1000*s<=1414*D and 772*D<=1000*t<=800*D and 1276*D+3000*u-4000*t>=0 and 3000*u+2000*t>=3362*D
    return all(A(u,s) for u,s in pts) or all(B(u,s) for u,s in pts) or any(all(a*D<=1000*u<=b*D and c*D<=1000*s<=d*D for u,s in pts) for a,b,c,d in OLD)
# exact upper for any field on triangle and cap C on uncovered portion;
# safe overcount cells meeting diagonal, use min u(s-u) at endpoints & s lower.
def upper(C,U,D=1000,low=F('.5')):
    S=10**12; sum_int=0;cells=0
    lo=int(low*D); hi=int(U*D)
    assert F(lo,D)==low and F(hi,D)==U
    for j in range(1291*D//1000,1414*D//1000):
        for i in range(lo,hi):
            if 2*i>=j+1:continue
            den=min(i*(j-i),(i+1)*(j-i-1))
            assert den>0
            ctrl=covered(i,j,D);cells+=int(ctrl)
            cap=MIX if ctrl else C
            # s<= (j+1)/D, ∆area=1/D², den/=D².
            sum_int+=ceil(cap*F(j+1,D)*S/den)
    return F(sum_int,S),cells
def split_upper():
    S=10**12; D=1000; bins=[0,0,0,0]
    for j in range(1291,1414):
        for i in range(500,707):
            if 2*i>=j+1:continue
            z=F(j+1,D*min(i*(j-i),(i+1)*(j-i-1)))
            if covered(i,j,D):
                bins[0]+=ceil(MIX*z*S)
            else:
                lo,hi=j-i-1,j-i+1
                # Overcount boundary cells in both adjacent bands.
                if lo<=682:bins[1]+=ceil(z*S)
                if lo<=800 and hi>=682:bins[2]+=ceil(z*S)
                if hi>=800:bins[3]+=ceil(z*S)
    c=list(map(lambda x:F(x,S),bins))
    assert c==list(map(F,['.347170479012','.004391419702','.014828240400','.020420870944']))
    assert c[0]+26*c[1]+20*(c[2]+c[3])<F(7,6)
    print('split coefficients',c,'gap with (26,20,20)',float(F(7,6)-c[0]-26*c[1]-20*(c[2]+c[3])))
    return c
def verify():
    exc=json.loads(Path(__file__).with_name('chatgpt-2026-12-30-wall-II-polygon-redistribution-exceptions.json').read_text())
    exceptions={(i,j):k for i,j,k in exc}; assert len(exc)==len(exceptions)
    mass=F(0); moment=F(0); used=set(); s_density={}; first={}; second={}; ratio_max=F(0); ctrl_max=F(0)
    E=F(1,10**6); dx=F(1,1000)
    for i in range(501,707):
        for j in range(1291,1414):
            if 2*(i+1)>j:continue
            cap=MIX if meets(i,j) else F(26)
            b,d=F(i+1,1000),F(j+1,1000)
            top=floor((cap-1)*10/(b*(d-b)))
            h10=exceptions.get((i,j),top)
            if (i,j) in exceptions:used.add((i,j))
            assert 0<=h10<=top
            # Also respect inherited asymmetric one-root cap, whose available
            # level lambda < 1+K-2s; at K=5/3+o(1) use strict margin.
            den_old=1+F(5,3)-2*F(j,1000)
            if den_old>0:
                h10=min(h10,floor((2/den_old-1)*10/(b*(d-b))))
            h=F(max(0,h10-1),10) # extra .1 reserve on every nonzero cell
            if not h:continue
            a,c=F(i,1000),F(j,1000)
            assert a>=F('.501') and d-a<=F('.913') and 2*(b-E)<c+E
            assert F(5,3)-d>F('.252')
            ratio=1+h*b*(d-b); assert ratio<cap
            if den_old>0:assert ratio<2/den_old
            ratio_max=max(ratio_max,ratio)
            if meets(i,j):ctrl_max=max(ctrl_max,ratio)
            area=(dx-2*E)**2
            mass+=h*area;moment+=h*area*(c+d)/2
            # bound trimmed field by untrimmed one for margins.
            s_density[j]=s_density.get(j,F(0))+h*dx
            first[i]=first.get(i,F(0))+h*dx
            t=j-i
            second[t]=second.get(t,F(0))+h*dx
    assert used==set(exceptions)
    # second marginal continuous triangular peaks at grid knots
    maxmargin=F(0)
    for x in range(500,932):
        for side in [0,1]:
            M=first.get(x-1 if side==0 else x,F(0))+second.get(x,F(0))
            if M:maxmargin=max(maxmargin,M+F(1000,x))
    # between knots M is affine, 8-1/x is concave, so checking endpoints suffices.
    assert maxmargin<F('7.96')
    bvgap=min(F(2)/(F(j+1,1000)+F(1,2)-F(5,3))-F(3,5)-v for j,v in s_density.items())
    assert bvgap>F('.03')
    assert F('.86')<mass<F('.94')
    assert moment>F(7,6)+F('.008')
    for name,v in [('mass',mass),('weighted high log',moment),('excess',moment-F(7,6)),('max combined marginal incl original',maxmargin),('BV slack',bvgap),('max local ratio',ratio_max),('controlled max ratio',ctrl_max)]:
        print(name,v,float(v))
    return mass,moment
if __name__=='__main__':
    for name,C,U,D in [('narrow old support',F(26),F('.647'),1000),('narrow expanded support',F(26),F('.654'),1000),('full conditional complement cap',F('21.5'),F('.707'),1000)]:
        v,n=upper(C,U,D)
        print(name,'upper',v,float(v),'gap',float(F(7,6)-v),'controlled cells',n)
        assert v<F(7,6)
    split_upper()
    verify()
