"""Exact interval upper bound on conditional cap26 I envelope (no asym cap)."""
from fractions import Fraction as F
from math import floor
from itertools import product
edges=list(map(F,['1.291','1.30','1.31','1.32','1.33','1.34','1.35','1.36','1.364','1.37','1.38','1.39','1.40','1.41','1.414']))
H2=list(map(F,['.315095','.304188','.298329','.292224','.285851','.279198','.272245','.308734','.187438','.185396','.194516','.202137','.207745','.239173']))
H3=list(map(F,['.072807','.068527','.066239','.063841','.061335','.058709','.055955','.069274','.057674','.049059','.046678','.043589','.040144','.054254']))
def ceil(x):return -floor(-x)
def log_bounds(z):
    assert z>=1
    h=(z-1)/(z+1)
    a=2*sum(h**(2*i+1)/F(2*i+1) for i in range(30))
    return a,a+2*h**61/(F(61)*(1-h*h))
H1=[F(0)]*8+[F(floor(log_bounds(c/F('.182'))[0]*10**6),10**6) for c in map(F,['.2866','.2766','.2666','.2566','.2466','.2426'])]
H=[sum(x) for x in zip(H1,H2,H3)]
assert all(0<x<1 for x in H)
K0,K1=F(5,3),F(42,25)
MIX=F(10000,799);lam=F('.1599')
D=4000; B=10**12
OLD=[(580,610,1295,1350),(627,665,1350,1397),(628,690,1397,1414)]
def covered(i,j):
    pts=list(product([i,i+1],[j,j+1]))
    def A(u,s):
        t=s-u
        return 501*D<=1000*u<=647*D and 1291*D<=1000*s<=1414*D and 682*D<=1000*t<=772*D
    def BB(u,s):
        t=s-u
        return 501*D<=1000*u<=647*D and 1291*D<=1000*s<=1414*D and 772*D<=1000*t<=800*D and 1276*D+3000*u-4000*t>=0 and 3000*u+2000*t>=3362*D
    return all(A(u,s) for u,s in pts) or all(BB(u,s) for u,s in pts) or any(all(a*D<=1000*u<=b*D and c*D<=1000*s<=d*D for u,s in pts) for a,b,c,d in OLD)
cols=[]
for j in range(int(edges[0]*D),int(edges[-1]*D)):
    s0,s1=F(j,D),F(j+1,D)
    k=next(i for i in range(len(H)) if edges[i]<=s0 and s1<=edges[i+1])
    V=[0,0]
    for i in range(D//2,int(edges[-1]*D/2)):
        if 2*i>=j+1:continue
        den=min(i*(j-i),(i+1)*(j-i-1))
        # u width 1/D, reciprocal-product bound D²/den.
        V[int(covered(i,j))]+=ceil(F(D*B,den))
    d1=2/lam*log_bounds(2*s1-1)[1]/s1
    d1=F(ceil(d1*B),B)
    cols.append((s0,s1,H[k],d1,F(V[0],B),F(V[1],B)))

def bound(k1,C=F(26)):
    sum_up=0
    for s0,s1,h,d,c0,c1 in cols:
        E=2/(s0+F('.5')-k1)
        assert E>d
        cap=min(C*c0+MIX*c1,(1-h)*E+h*d)
        sum_up+=ceil(cap*s1*B/D)
    return F(sum_up,B)

n=80; lo=None;bad=0
for i in range(n):
    a=K0+(K1-K0)*F(i,n); b=K0+(K1-K0)*F(i+1,n)
    M=bound(b); gap=a-F('.5')-M
    if lo is None or gap<lo[0]:lo=(gap,a,b,M)
    if gap<=0:bad+=1
print('Worst exact gap',lo,'approx',list(map(float,lo)),'bad intervals',bad)
assert bad==0 and lo[0]>F('.001')
for K in [K0,F('1.67'),F('1.675'),K1]:
    M=bound(K)
    print('point certificate',K,float(M),'gap',float(K-F('.5')-M))
for C in map(F,['26','25.5','25','24.5','24']):
    U=bound(K1,C)
    print('uniform fixed-budget conditional cap',C,float(U),float(F(7,6)-U))
U=bound(K1,F('25.35'));print('cap25.35 uniform',float(U),float(F(7,6)-U))
assert U<F(7,6)
assert lo[0]==F(5023049251,3000000000000)
# Verify the H2,H3 table against the corresponding exact companion masses,
# not against decimal outputs. Both local filenames and repo names supported.
from pathlib import Path
import runpy,contextlib,io
here=Path(__file__).resolve().parent
names=[('chatgpt-2026-12-31-wall-II-dominant-two-largest.py','sieve-dominant-two-largest-20261231.py'),('chatgpt-2026-12-31-wall-II-dominant-three-largest.py','sieve-dominant-three-largest-20261231.py')]
mods=[]
for options in names:
    p=next(here/n for n in options if (here/n).is_file())
    with contextlib.redirect_stdout(io.StringIO()):mods.append(runpy.run_path(str(p)))
for i,(a,b) in enumerate(zip(edges,edges[1:])):
    assert H2[i]<=mods[0]['mass'](a,b,a>=F('1.364'))[0]
    assert H3[i]<=mods[1]['mass'](a,b)[0]
print('Both H tables verified against exact companion outputs')
